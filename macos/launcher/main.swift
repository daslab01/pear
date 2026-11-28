// Pear macOS launcher.
//
// Starts the R/Shiny app (Contents/Resources/launch.R) with the system's Rscript, waits for Shiny's
// "Listening on http://127.0.0.1:<port>" line and shows the app in a window. Security choices:
//   * Rscript is looked for in fixed system locations only, and PATH puts system folders first.
//   * Only a URL on 127.0.0.1 with a port is ever loaded; the window can't be navigated anywhere else
//     (http/https links open in the default browser, everything else is blocked).
//   * R is started with an argument array (no shell), and is stopped when the app quits.
// Build: macos/build_app.sh
import Cocoa
import WebKit

let appName = "Pear"
let rscriptCandidates = [
    "/Library/Frameworks/R.framework/Resources/bin/Rscript",   // CRAN installer
    "/opt/homebrew/bin/Rscript",                                // Homebrew, Apple silicon
    "/usr/local/bin/Rscript",                                   // Homebrew, Intel / CRAN symlink
]
let safePath = "/usr/bin:/bin:/usr/sbin:/sbin:/Library/Frameworks/R.framework/Resources/bin:/opt/homebrew/bin:/usr/local/bin"
let maxDroppedPaths = 20

// A WKWebView that takes file/folder drops itself instead of letting WebKit load (navigate to) the
// dropped file. Only the dropped paths and the drop point are handed on; the files are never opened
// or read here. Other drags (text, in-page drags) go to WebKit as usual.
final class DropWebView: WKWebView {
    /// Called with absolute POSIX paths and the drop point in CSS px from the viewport's top-left.
    var onFileDrop: (([String], Double, Double) -> Void)?
    private var handlingFileDrag = false

    override init(frame: CGRect, configuration: WKWebViewConfiguration) {
        super.init(frame: frame, configuration: configuration)
        registerForDraggedTypes([.fileURL])
    }
    required init?(coder: NSCoder) { fatalError("not used") }

    private func fileURLs(_ info: NSDraggingInfo) -> [URL] {
        let opts: [NSPasteboard.ReadingOptionKey: Any] = [.urlReadingFileURLsOnly: true]
        let urls = info.draggingPasteboard.readObjects(forClasses: [NSURL.self], options: opts) as? [URL] ?? []
        return urls.filter { $0.isFileURL }
    }

    // A file drag is one from outside this view whose pasteboard holds file URLs.
    private func isFileDrag(_ info: NSDraggingInfo) -> Bool {
        if let src = info.draggingSource as? NSView, src === self || src.isDescendant(of: self) { return false }
        return !fileURLs(info).isEmpty
    }

    override func draggingEntered(_ sender: NSDraggingInfo) -> NSDragOperation {
        handlingFileDrag = isFileDrag(sender)
        return handlingFileDrag ? .copy : super.draggingEntered(sender)
    }
    override func draggingUpdated(_ sender: NSDraggingInfo) -> NSDragOperation {
        handlingFileDrag ? .copy : super.draggingUpdated(sender)
    }
    override func draggingExited(_ sender: NSDraggingInfo?) {
        if handlingFileDrag { handlingFileDrag = false } else { super.draggingExited(sender) }
    }
    override func prepareForDragOperation(_ sender: NSDraggingInfo) -> Bool {
        handlingFileDrag ? true : super.prepareForDragOperation(sender)
    }
    override func performDragOperation(_ sender: NSDraggingInfo) -> Bool {
        guard handlingFileDrag else { return super.performDragOperation(sender) }
        let paths = fileURLs(sender).prefix(maxDroppedPaths).map { $0.standardizedFileURL.path }.filter { $0.hasPrefix("/") }
        guard !paths.isEmpty else { return false }
        let p = convert(sender.draggingLocation, from: nil)
        let xPt = p.x - bounds.minX
        let yPt = isFlipped ? p.y - bounds.minY : bounds.maxY - p.y
        var scale = Double(pageZoom) * Double(magnification)
        if !scale.isFinite || scale <= 0 { scale = 1 }
        onFileDrop?(Array(paths), Double(xPt) / scale, Double(yPt) / scale)
        return true
    }
    override func concludeDragOperation(_ sender: NSDraggingInfo?) {
        if handlingFileDrag { handlingFileDrag = false } else { super.concludeDragOperation(sender) }
    }
}

final class AppDelegate: NSObject, NSApplicationDelegate, WKNavigationDelegate, WKUIDelegate {
    var window: NSWindow!
    var web: DropWebView!
    var rProcess: Process?
    var appURL: URL?
    var log = ""
    var lineBuffer = ""
    let supportDir: URL = {
        let base = FileManager.default.urls(for: .applicationSupportDirectory, in: .userDomainMask)[0]
        return base.appendingPathComponent(appName, isDirectory: true)
    }()

    // MARK: start-up
    func applicationDidFinishLaunching(_ notification: Notification) {
        buildMenu()
        let cfg = WKWebViewConfiguration()
        cfg.websiteDataStore = .nonPersistent()          // nothing cached between runs
        web = DropWebView(frame: .zero, configuration: cfg)
        web.navigationDelegate = self
        web.uiDelegate = self
        web.onFileDrop = { [weak self] paths, x, y in self?.deliverDrop(paths: paths, x: x, y: y) }
        window = NSWindow(contentRect: NSRect(x: 0, y: 0, width: 1400, height: 900),
                          styleMask: [.titled, .closable, .miniaturizable, .resizable], backing: .buffered, defer: false)
        window.title = appName
        window.contentView = web
        window.setFrameAutosaveName("PearMainWindow")
        if !window.setFrameUsingName("PearMainWindow") { window.center() }
        window.makeKeyAndOrderFront(nil)
        NSApp.activate(ignoringOtherApps: true)
        migrateOldSupportFolder()
        startR()
    }

    // Earlier builds kept their data in "Das_lab_spectral"; copy it once (never move or delete it).
    func migrateOldSupportFolder() {
        let fm = FileManager.default
        let old = supportDir.deletingLastPathComponent().appendingPathComponent("Das_lab_spectral", isDirectory: true)
        if !fm.fileExists(atPath: supportDir.path) && fm.fileExists(atPath: old.path) {
            try? fm.copyItem(at: old, to: supportDir)
        }
        try? fm.createDirectory(at: supportDir, withIntermediateDirectories: true)
    }

    func startR() {
        guard let rscript = rscriptCandidates.first(where: { FileManager.default.isExecutableFile(atPath: $0) }) else {
            showMessage(title: "R is not installed",
                        body: "Pear runs on R. Install R for macOS from cran.r-project.org/bin/macosx (choose the Apple silicon or Intel build to match this Mac), then open Pear again.",
                        logText: "")
            return
        }
        guard let res = Bundle.main.resourceURL else { return }
        let p = Process()
        p.executableURL = URL(fileURLWithPath: rscript)
        p.arguments = ["--vanilla", res.appendingPathComponent("launch.R").path,
                       res.appendingPathComponent("app").path, supportDir.path]
        var env = ProcessInfo.processInfo.environment
        env["PATH"] = safePath
        env["LANG"] = env["LANG"] ?? "en_GB.UTF-8"
        env["LC_CTYPE"] = "en_US.UTF-8"   // Pear's text is UTF-8 whatever the Mac's region settings
        env["PEAR_VERSION"] = Bundle.main.infoDictionary?["CFBundleShortVersionString"] as? String ?? "unknown"
        env["LC_ALL"] = nil
        p.environment = env
        p.currentDirectoryURL = supportDir
        let pipe = Pipe()
        p.standardOutput = pipe
        p.standardError = pipe
        pipe.fileHandleForReading.readabilityHandler = { [weak self] h in
            let d = h.availableData
            guard !d.isEmpty, let s = String(data: d, encoding: .utf8) else { return }
            DispatchQueue.main.async { self?.consume(s) }
        }
        p.terminationHandler = { [weak self] proc in
            DispatchQueue.main.async { self?.rExited(status: proc.terminationStatus) }
        }
        showMessage(title: "Starting Pear…",
                    body: "The first start installs the R packages Pear needs into your Application Support folder. This can take 10–20 minutes; later starts take a few seconds.",
                    logText: "")
        do { try p.run(); rProcess = p } catch {
            showMessage(title: "Could not start R", body: error.localizedDescription, logText: "")
        }
    }

    // R's output, line by line: kept for the log, and watched for Shiny's address.
    func consume(_ s: String) {
        log += s
        if log.count > 200_000 { log = String(log.suffix(150_000)) }
        lineBuffer += s
        var lines = lineBuffer.components(separatedBy: "\n")
        lineBuffer = lines.removeLast()
        for line in lines where appURL == nil {
            if let u = shinyURL(from: line) { appURL = u; web.load(URLRequest(url: u)); return }
        }
        if appURL == nil { updateLog() }
    }

    // Accept exactly "Listening on http://127.0.0.1:<port>" and nothing else.
    func shinyURL(from line: String) -> URL? {
        let t = line.trimmingCharacters(in: .whitespacesAndNewlines)
        guard let re = try? NSRegularExpression(pattern: "^Listening on (http://127\\.0\\.0\\.1:([0-9]{2,5}))/?$"),
              let m = re.firstMatch(in: t, range: NSRange(t.startIndex..., in: t)),
              let r = Range(m.range(at: 1), in: t), let pr = Range(m.range(at: 2), in: t),
              let port = Int(t[pr]), (1024...65535).contains(port),
              let u = URL(string: String(t[r])), u.host == "127.0.0.1", u.scheme == "http" else { return nil }
        return u
    }

    func rExited(status: Int32) {
        rProcess = nil
        if NSApp.isRunning && !quitting {
            showMessage(title: "Pear stopped",
                        body: "The R process ended (exit status \(status)). The log below says why. Fix the problem and open Pear again; use Help › Copy Log to share it.",
                        logText: log)
        }
    }

    // MARK: status pages (text is inserted with textContent, never as HTML)
    func showMessage(title: String, body: String, logText: String) {
        appURL = nil
        let payload = (try? JSONSerialization.data(withJSONObject: ["t": title, "b": body, "l": logText])) ?? Data("{}".utf8)
        let json = String(data: payload, encoding: .utf8) ?? "{}"
        let html = """
        <!doctype html><meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'">
        <style>body{font:15px -apple-system,sans-serif;margin:48px;color:#222;background:#FBF8EF}
        @media (prefers-color-scheme:dark){body{color:#eee;background:#1e1e1e}}
        pre{white-space:pre-wrap;font:12px ui-monospace,monospace;background:rgba(127,127,127,.12);padding:12px;border-radius:8px;max-height:60vh;overflow:auto}</style>
        <h2 id=t></h2><p id=b></p><pre id=l></pre>
        <script>var d=\(json);document.getElementById('t').textContent=d.t;document.getElementById('b').textContent=d.b;
        var l=document.getElementById('l');l.textContent=d.l;l.style.display=d.l?'block':'none';
        window.setLog=function(s){l.textContent=s;l.style.display=s?'block':'none';l.scrollTop=l.scrollHeight;};</script>
        """
        web.loadHTMLString(html, baseURL: nil)
    }

    func updateLog() {
        guard let data = try? JSONSerialization.data(withJSONObject: [String(log.suffix(20_000))]),
              let arr = String(data: data, encoding: .utf8) else { return }
        web.evaluateJavaScript("window.setLog && window.setLog(\(arr)[0])", completionHandler: nil)
    }

    // Dropped files/folders: hand the paths to the app page only (passed as data, never spliced into code).
    func deliverDrop(paths: [String], x: Double, y: Double) {
        guard appURL != nil, let cur = web.url, isAppURL(cur) else { return }
        web.callAsyncJavaScript("if (window.pearDrop) window.pearDrop(paths, x, y);",
                                arguments: ["paths": paths, "x": x, "y": y],
                                in: nil, in: .page, completionHandler: nil)
    }

    // MARK: navigation policy
    func isAppURL(_ u: URL) -> Bool {
        guard let a = appURL else { return false }
        return u.scheme == "http" && u.host == "127.0.0.1" && u.port == a.port
    }

    func webView(_ webView: WKWebView, decidePolicyFor action: WKNavigationAction,
                 decisionHandler: @escaping (WKNavigationActionPolicy) -> Void) {
        guard let u = action.request.url else { decisionHandler(.cancel); return }
        if isAppURL(u) || u.absoluteString == "about:blank" { decisionHandler(.allow); return }
        if u.scheme == "about" || (appURL == nil && action.navigationType == .other && u.scheme == nil) {
            decisionHandler(.allow); return                     // our own status page
        }
        if (u.scheme == "http" || u.scheme == "https") && action.navigationType == .linkActivated {
            NSWorkspace.shared.open(u)                          // ordinary links: default browser
        }
        decisionHandler(.cancel)
    }

    // target=_blank / window.open: http(s) to the browser, never a new in-app window
    func webView(_ webView: WKWebView, createWebViewWith configuration: WKWebViewConfiguration,
                 for action: WKNavigationAction, windowFeatures: WKWindowFeatures) -> WKWebView? {
        if let u = action.request.url, u.scheme == "http" || u.scheme == "https", !isAppURL(u) { NSWorkspace.shared.open(u) }
        return nil
    }

    func webView(_ webView: WKWebView, runJavaScriptAlertPanelWithMessage message: String,
                 initiatedByFrame frame: WKFrameInfo, completionHandler: @escaping () -> Void) {
        let a = NSAlert(); a.messageText = message; a.runModal(); completionHandler()
    }

    func webView(_ webView: WKWebView, runJavaScriptConfirmPanelWithMessage message: String,
                 initiatedByFrame frame: WKFrameInfo, completionHandler: @escaping (Bool) -> Void) {
        let a = NSAlert(); a.messageText = message; a.addButton(withTitle: "OK"); a.addButton(withTitle: "Cancel")
        completionHandler(a.runModal() == .alertFirstButtonReturn)
    }

    // <input type=file> (Shiny fileInput)
    func webView(_ webView: WKWebView, runOpenPanelWith parameters: WKOpenPanelParameters,
                 initiatedByFrame frame: WKFrameInfo, completionHandler: @escaping ([URL]?) -> Void) {
        let p = NSOpenPanel()
        p.allowsMultipleSelection = parameters.allowsMultipleSelection
        p.canChooseDirectories = parameters.allowsDirectories
        p.canChooseFiles = true
        completionHandler(p.runModal() == .OK ? p.urls : nil)
    }

    func webViewWebContentProcessDidTerminate(_ webView: WKWebView) {
        if let u = appURL { web.load(URLRequest(url: u)) }
    }

    // MARK: menus
    func buildMenu() {
        let main = NSMenu()
        func sub(_ title: String, _ items: [NSMenuItem]) {
            let m = NSMenu(title: title); items.forEach { m.addItem($0) }
            let it = NSMenuItem(); it.submenu = m; main.addItem(it)
        }
        func item(_ t: String, _ a: Selector?, _ k: String = "", _ target: AnyObject? = nil) -> NSMenuItem {
            let i = NSMenuItem(title: t, action: a, keyEquivalent: k); i.target = target; return i
        }
        sub(appName, [item("About \(appName)", #selector(NSApplication.orderFrontStandardAboutPanel(_:))), .separator(),
                      item("Hide \(appName)", #selector(NSApplication.hide(_:)), "h"),
                      item("Quit \(appName)", #selector(NSApplication.terminate(_:)), "q")])
        sub("Edit", [item("Undo", Selector(("undo:")), "z"), item("Redo", Selector(("redo:")), "Z"), .separator(),
                     item("Cut", #selector(NSText.cut(_:)), "x"), item("Copy", #selector(NSText.copy(_:)), "c"),
                     item("Paste", #selector(NSText.paste(_:)), "v"), item("Select All", #selector(NSText.selectAll(_:)), "a")])
        sub("View", [item("Reload", #selector(reload), "r", self)])
        sub("Window", [item("Minimise", #selector(NSWindow.performMiniaturize(_:)), "m"),
                       item("Zoom", #selector(NSWindow.performZoom(_:)))])
        sub("Help", [item("Open Plugins & Templates Folder", #selector(openSupport), "", self),
                     item("Copy Log", #selector(copyLog), "", self)])
        NSApp.mainMenu = main
    }

    @objc func reload() { if let u = appURL { web.load(URLRequest(url: u)) } else { web.reload() } }
    @objc func openSupport() { NSWorkspace.shared.open(supportDir) }
    @objc func copyLog() { NSPasteboard.general.clearContents(); NSPasteboard.general.setString(log, forType: .string) }

    // MARK: shutdown: stop R (SIGTERM, then SIGKILL after 3 s)
    var quitting = false
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func applicationWillTerminate(_ notification: Notification) {
        quitting = true
        guard let p = rProcess, p.isRunning else { return }
        p.terminate()
        let deadline = Date().addingTimeInterval(3)
        while p.isRunning && Date() < deadline { usleep(50_000) }
        if p.isRunning { kill(p.processIdentifier, SIGKILL) }
    }
}

let app = NSApplication.shared
let delegate = AppDelegate()
app.delegate = delegate
app.setActivationPolicy(.regular)
app.run()
