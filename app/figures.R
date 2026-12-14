# Tab "Figures": free-form A4 pages of plots from the gating tree, for papers and talks. Panels are placed in mm,
# drawn by the same code and gates as the Gate tab (gate edits there update them), and exported as vector PDF or
# 600-dpi PNG exactly as shown. Kept in state.rds (st$figs = list of figures, each with its panels).
# fig_server runs inside gate_server (gate_ui.R), on its state g and helpers (lay_view, axes_for, tree_choices, ...).
FIG_TAB <- "3. Figures"
FIG_PXMM <- 3.2; FIG_GRID <- 5; FIG_M <- 10; FIG_GAP <- 5; FIG_SIDE <- 60; FIG_PT <- 7   # screen px / mm; snap grid, page margin, gap, new panel (mm); font (pt)
FIG_PAGES <- list(portrait = c(210, 297), landscape = c(297, 210))   # A4, mm
FIG_TYPES <- c("Pseudocolour" = "pseudo", "Contour + outliers" = "contour", "Dot (black)" = "dot")
FIG_DOTS <- c("Fine (0.25 pt)" = "0.25", "Small (0.5 pt)" = "0.5", "Medium (1 pt)" = "1", "Large (1.5 pt)" = "1.5")
FIG_CSS <- "
#fig_page { position: relative; margin: 0 auto; background-color: #fff; box-shadow: 0 2px 12px rgba(0,0,0,.25);
  background-image: radial-gradient(#d5dbe3 1px, transparent 1px); outline: none; }
#fig_page.dragover, #g_biv.dragover { outline: 3px dashed #2c7be5; }
#fig_page .fig-panel { position: absolute; cursor: move; outline: 1px dashed transparent; user-select: none; touch-action: none; }
#fig_page .fig-panel:hover { outline-color: #9aa9bb; }
#fig_page .fig-panel.sel { outline: 2px solid #2c7be5; }
#fig_page .fig-panel.drop { outline: 3px solid #e83e8c; background: rgba(232,62,140,.06); }
#fig_page .fig-panel img { width: 100%; height: 100%; display: block; pointer-events: none; }
#fig_page .fig-rs { position: absolute; right: -6px; bottom: -6px; width: 12px; height: 12px; border-radius: 2px; background: #2c7be5;
  cursor: nwse-resize; display: none; }
#fig_page .fig-panel.sel .fig-rs, #fig_page .fig-panel:hover .fig-rs { display: block; }
#fig_page .fig-panel.text .fig-rs { display: none !important; }
#fig_page.tmode, #fig_page.tmode .fig-panel { cursor: text; }
#fig_page .fig-band { position: absolute; border: 1px dashed #2c7be5; background: rgba(44,123,229,.08); pointer-events: none; }
#fig_page .fig-tedit { position: absolute; z-index: 5; min-width: 140px; padding: 0 2px; border: 1px solid #2c7be5; font-family: Helvetica, Arial, sans-serif; }
#fig_tbtn.active { background: #2c7be5; color: #fff; }
.fig-pop { padding: 2px 6px; border-radius: 4px; cursor: grab; user-select: none; }
.fig-pop:hover { background: #eaf2ff; }
"
# the page is drawn in the browser from "fig_page" (panel boxes in mm + their images); moving / resizing happens here
# and is sent on release. Selection: click, ⇧/⌘-click to add, drag a box on the empty page, ⌘A. Text tool (button or
# T): click the page, type, Enter. Populations ([data-figpop], also the Gate tab's list) are dragged with HTML drag-and-drop.
FIG_JS <- "
(function() {
  var S = null, drag = null, band = null, tmode = false;
  function pg() { return document.getElementById('fig_page'); }
  function send(n, v) { Shiny.setInputValue(n, v, {priority: 'event'}); }
  function find(id) { return S.panels.filter(function(p) { return p.id === id; })[0]; }
  function box(id) { return document.querySelector('#fig_page .fig-panel[data-id=\"' + id + '\"]'); }
  function place(d, p) { var k = S.pxmm; d.style.left = p.x * k + 'px'; d.style.top = p.y * k + 'px'; d.style.width = p.w * k + 'px'; d.style.height = p.h * k + 'px'; }
  function select(ids) { S.sel = ids; document.querySelectorAll('#fig_page .fig-panel').forEach(function(d) { d.classList.toggle('sel', ids.indexOf(d.dataset.id) >= 0); }); send('fig_sel', ids); }
  function snap(v, e, p) { var g = e.altKey || p.label ? 1 : S.grid; return Math.round(v / g) * g; }
  function geom(ps) { var o = {}; ['id', 'x', 'y', 'w', 'h'].forEach(function(f) { o[f] = ps.map(function(p) { return p[f]; }); }); send('fig_geom', o); }
  function mm(e) { var r = pg().getBoundingClientRect(); return [(e.clientX - r.left) / S.pxmm, (e.clientY - r.top) / S.pxmm]; }
  function textMode(on) { tmode = on; pg().classList.toggle('tmode', on); var b = document.getElementById('fig_tbtn'); if (b) b.classList.toggle('active', on); }
  window.figTextMode = function() { if (S) textMode(!tmode); };
  function edit(x, y, p) {   // type a label in place at (x, y) mm; p = the label being edited
    var t = document.createElement('input'), done = false; t.className = 'fig-tedit'; t.value = p ? p.label : '';
    t.style.left = x * S.pxmm + 'px'; t.style.top = y * S.pxmm + 'px'; t.style.fontSize = (p ? p.tsize : 8) * 25.4 / 72 * S.pxmm + 'px';
    if (p) box(p.id).style.visibility = 'hidden';
    pg().appendChild(t); setTimeout(function() { t.focus(); t.select(); }, 0);
    function fin(ok) { if (done) return; done = true; var v = t.value.trim(); t.remove(); textMode(false); if (p && box(p.id)) box(p.id).style.visibility = '';
      if (ok && (v || p) && !(p && v === p.label)) send('fig_tedit', {id: p ? p.id : '', x: x, y: y, text: v}); }
    t.addEventListener('keydown', function(e) { e.stopPropagation(); if (e.key === 'Enter') fin(true); else if (e.key === 'Escape') fin(false); });
    t.addEventListener('blur', function() { fin(true); });
  }
  Shiny.addCustomMessageHandler('fig_sel', function(ids) { if (!S) return; S.sel = [].concat(ids);
    document.querySelectorAll('#fig_page .fig-panel').forEach(function(d) { d.classList.toggle('sel', S.sel.indexOf(d.dataset.id) >= 0); }); });
  Shiny.addCustomMessageHandler('fig_page', function(s) {
    S = s; var el = pg(), k = S.pxmm; el.innerHTML = '';
    el.style.width = S.w * k + 'px'; el.style.height = S.h * k + 'px'; el.style.backgroundSize = 2 * S.grid * k + 'px ' + 2 * S.grid * k + 'px';
    S.panels.forEach(function(p) {
      var d = document.createElement('div'); d.className = 'fig-panel' + (p.label ? ' text' : '') + (S.sel.indexOf(p.id) >= 0 ? ' sel' : ''); d.dataset.id = p.id; place(d, p);
      d.title = p.label ? 'Drag to move; double-click to edit the text' : 'Drag to move, blue corner to resize. Click an axis to change it; double-click to open in the Gate tab' + (p.hist ? '. Drop a plot or population here to overlay it' : '');
      var img = document.createElement('img'); img.src = p.src; d.appendChild(img);
      var r = document.createElement('div'); r.className = 'fig-rs'; d.appendChild(r); el.appendChild(d);
    });
  });
  function under(e, self) {   // the panel under the pointer, other than the one being dragged
    var hit = document.elementsFromPoint(e.clientX, e.clientY);
    for (var i = 0; i < hit.length; i++) { var d = hit[i].closest && hit[i].closest('#fig_page .fig-panel'); if (d && d !== self) return d; }
    return null;
  }
  document.addEventListener('pointerdown', function(e) {
    var el = pg(); if (!S || !el || e.button !== 0 || !el.contains(e.target) || e.target.classList.contains('fig-tedit')) return;
    if (tmode) { var a = mm(e); e.preventDefault(); return edit(a[0], a[1] - 2, null); }
    var d = e.target.closest('.fig-panel'); el.focus({preventScroll: true});
    if (!d) { var b = mm(e); band = {x: b[0], y: b[1], add: e.shiftKey || e.metaKey || e.ctrlKey, div: null}; e.preventDefault(); return; }
    var id = d.dataset.id, p = find(id), rs = e.target.classList.contains('fig-rs'), mod = !rs && (e.shiftKey || e.metaKey || e.ctrlKey);
    if (mod) { if (S.sel.indexOf(id) >= 0) return select(S.sel.filter(function(i) { return i !== id; })); select(S.sel.concat([id])); }
    else if (S.sel.indexOf(id) < 0) select([id]);
    var grp = (rs ? [id] : S.sel).map(function(i) { var q = find(i); return {p: q, d: box(i), o: {x: q.x, y: q.y, w: q.w, h: q.h}}; });
    drag = {d: d, p: p, rs: rs, mod: mod, sx: e.clientX, sy: e.clientY, o: {x: p.x, y: p.y, w: p.w, h: p.h}, grp: grp, moved: false, over: null};
    d.setPointerCapture(e.pointerId); e.preventDefault();
  });
  document.addEventListener('pointermove', function(e) {
    if (band) { var a = mm(e); if (!band.div) { band.div = document.createElement('div'); band.div.className = 'fig-band'; pg().appendChild(band.div); }
      band.r = {x: Math.min(band.x, a[0]), y: Math.min(band.y, a[1]), w: Math.abs(a[0] - band.x), h: Math.abs(a[1] - band.y)}; place(band.div, band.r); return; }
    if (!drag) return; var p = drag.p, o = drag.o, dx = (e.clientX - drag.sx) / S.pxmm, dy = (e.clientY - drag.sy) / S.pxmm;
    if (!drag.moved && Math.abs(dx) + Math.abs(dy) < 1) return; drag.moved = true;
    if (drag.rs) { p.w = Math.max(20, Math.min(S.w - p.x, snap(o.w + dx, e, p))); p.h = e.shiftKey ? Math.min(p.w, S.h - p.y) : Math.max(20, Math.min(S.h - p.y, snap(o.h + dy, e, p))); place(drag.d, p); return; }
    var mx = snap(o.x + dx, e, p) - o.x, my = snap(o.y + dy, e, p) - o.y;   // the whole selection moves by the same step, kept on the page
    drag.grp.forEach(function(q) { mx = Math.min(Math.max(mx, -q.o.x), S.w - q.o.w - q.o.x); my = Math.min(Math.max(my, -q.o.y), S.h - q.o.h - q.o.y); });
    drag.grp.forEach(function(q) { q.p.x = q.o.x + mx; q.p.y = q.o.y + my; place(q.d, q.p); });
    var t = drag.grp.length === 1 && !p.label ? under(e, drag.d) : null; if (t && !find(t.dataset.id).hist) t = null;
    if (t !== drag.over) { if (drag.over) drag.over.classList.remove('drop'); if (t) t.classList.add('drop'); drag.over = t; }
  });
  document.addEventListener('pointerup', function(e) {
    if (band) { var b = band, r = b.r; band = null; if (b.div) b.div.remove();
      var hit = !r || r.w + r.h < 1 ? [] : S.panels.filter(function(p) { return p.x < r.x + r.w && p.x + p.w > r.x && p.y < r.y + r.h && p.y + p.h > r.y; }).map(function(p) { return p.id; });
      return select(b.add ? S.sel.concat(hit.filter(function(i) { return S.sel.indexOf(i) < 0; })) : hit); }
    if (!drag) return; var d = drag, p = d.p; drag = null;
    if (!d.moved) {   // a click: select; in the axis margins (mm from the left / bottom edge), pick that axis's marker
      if (d.mod) return; select([p.id]); if (p.label) return;
      var r = d.d.getBoundingClientRect(), mx = (e.clientX - r.left) / S.pxmm, my = (r.bottom - e.clientY) / S.pxmm;
      if (mx < 8 && my > 7) send('fig_axclick', {id: p.id, axis: 'y'}); else if (my < 7 && mx > 8) send('fig_axclick', {id: p.id, axis: 'x'});
      return;
    }
    if (d.over) { d.over.classList.remove('drop'); send('fig_merge', {from: p.id, to: d.over.dataset.id}); return; }
    geom(d.grp.map(function(q) { return q.p; }));
  });
  document.addEventListener('dblclick', function(e) { var d = e.target.closest && e.target.closest('#fig_page .fig-panel'); if (!d) return; var p = find(d.dataset.id);
    if (!p.label) send('fig_dbl', p.id); else if (p.label.indexOf('\\n') < 0) edit(p.x, p.y, p); });
  document.addEventListener('keydown', function(e) {
    if (!S || !pg() || !pg().offsetParent) return;   // Figures tab not shown
    var t = e.target.tagName; if (t === 'INPUT' || t === 'TEXTAREA' || t === 'SELECT' || e.target.isContentEditable) return;
    var cmd = e.metaKey || e.ctrlKey;
    if (cmd && e.key === 'z') { send('fig_undo', Date.now()); e.preventDefault(); return; }
    if (cmd && e.key === 'a') { send('fig_selall', Date.now()); e.preventDefault(); return; }   // every plot on every page, not labels
    if (e.key === 'Escape') { textMode(false); select([]); return; }
    if (!cmd && e.key.toLowerCase() === 't') { textMode(!tmode); e.preventDefault(); return; }
    if (!S.sel.length) return;
    if (e.key === 'Delete' || e.key === 'Backspace') { send('fig_del', S.sel); e.preventDefault(); return; }
    var mv = {ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1]}[e.key]; if (!mv) return;
    var st = e.shiftKey ? S.grid : 1, mx = mv[0] * st, my = mv[1] * st, ps = S.sel.map(find).filter(Boolean);
    ps.forEach(function(p) { mx = Math.min(Math.max(mx, -p.x), S.w - p.w - p.x); my = Math.min(Math.max(my, -p.y), S.h - p.h - p.y); });
    ps.forEach(function(p) { p.x += mx; p.y += my; place(box(p.id), p); }); geom(ps); e.preventDefault();
  });
  // populations dragged from the Figures or Gate tab's list: onto the page (new plot), a histogram panel or the Gate tab's histogram (overlay)
  document.addEventListener('dragstart', function(e) { var r = e.target.closest && e.target.closest('[data-figpop]');
    if (r) { e.dataTransfer.setData('text/plain', r.dataset.figpop); e.dataTransfer.effectAllowed = 'copy'; } });
  function zone(e) { return e.target.closest && e.target.closest('#fig_page, #g_biv'); }
  document.addEventListener('dragover', function(e) { var z = zone(e); if (z) { e.preventDefault(); z.classList.add('dragover'); } });
  document.addEventListener('dragleave', function(e) { var z = zone(e); if (z && !z.contains(e.relatedTarget)) z.classList.remove('dragover'); });
  document.addEventListener('drop', function(e) {
    var z = zone(e); if (!z) return; e.preventDefault(); z.classList.remove('dragover');
    var pop = e.dataTransfer.getData('text/plain'); if (!pop) return;
    if (z.id === 'g_biv') return send('g_hdrop', pop);
    if (!S) return; var r = z.getBoundingClientRect(), d = e.target.closest('.fig-panel');
    send('fig_drop', {pop: pop, x: (e.clientX - r.left) / S.pxmm, y: (e.clientY - r.top) / S.pxmm, branch: e.shiftKey, onto: d ? d.dataset.id : ''});
  });
})();
"

# ---- gating-strategy figure: the whole hierarchy as same-size square panels in a fixed grid, A4 portrait (mm) ----
GS_NAME <- "Gating strategy"; GS_COLS <- 4; GS_ROWS <- 5; GS_SIDE <- 40; GS_X0 <- 10; GS_Y0 <- 20; GS_DX <- 50; GS_DY <- 55
GS_HEAD <- c(Live = "Live cells")   # panel heading when it isn't the population's own name
# tree: the gating tree (population, parent, x, y); pre: list(population = c(X, Y)) of the pre-gating plots that have a
# gate, in order. -> one row per panel: pre-gating first, then depth-first from Live (each lineage together), one panel
# per population with child gates and per axis pair those children are gated on; heading, page / row / col, x / y / w / h
strategy_spec <- function(tree, pre = list(), cols = GS_COLS, rows = GS_ROWS) {
  p <- names(pre); xa <- unname(vapply(pre, `[`, "", 1)); ya <- unname(vapply(pre, `[`, "", 2)); seen <- character()
  walk <- function(q) { if (q %in% seen) return(); seen <<- c(seen, q)   # seen: a malformed tree (cycle) can't loop
    r <- unique(tree[tree$parent == q, c("x", "y"), drop = FALSE])
    p <<- c(p, rep(q, nrow(r))); xa <<- c(xa, r$x); ya <<- c(ya, r$y)
    for (k in unique(tree$population[tree$parent == q])) walk(k) }
  if (length(tree) && nrow(tree)) walk("Live")
  i <- seq_along(p) - 1; slot <- i %% (cols * rows); r <- slot %/% cols + 1; cl <- slot %% cols + 1
  data.frame(pop = p, xa = xa, ya = ya, heading = ifelse(p %in% names(GS_HEAD), GS_HEAD[p], p), page = i %/% (cols * rows) + 1,
             row = r, col = cl, x = GS_X0 + (cl - 1) * GS_DX, y = GS_Y0 + (r - 1) * GS_DY, w = rep(GS_SIDE, length(p)), h = rep(GS_SIDE, length(p)),
             stringsAsFactors = FALSE)
}

# a panel more than half covered by a later one on its page is hidden on screen but would show through in the PDF
# (left by rows re-made before runs were tagged); dropped when an experiment is loaded
fig_unhide <- function(F) { ps <- F$panels; pg <- vapply(ps, function(p) p$page %||% 1, 0)
  hid <- vapply(seq_along(ps), function(i) { a <- ps[[i]]; later <- seq_along(ps) > i & pg == pg[i]
    any(vapply(ps[later], function(b) max(0, min(a$x + a$w, b$x + b$w) - max(a$x, b$x)) * max(0, min(a$y + a$h, b$y + b$h) - max(a$y, b$y)) > a$w * a$h / 2, TRUE)) }, TRUE)
  F$panels <- ps[!hid]; F }

fig_ui <- function() sidebarLayout(
  sidebarPanel(width = 3, tags$style(FIG_CSS), tags$script(HTML(FIG_JS)),
    div(style = "display:flex;gap:6px;align-items:end",
        selectInput("fig_which", "Figure", "Figure 1", width = "100%"),
        div(style = "margin-bottom:15px;display:flex;flex-wrap:wrap;gap:3px", actionButton("fig_new", "+ New"), actionButton("fig_dupf", "Duplicate", title = "A copy of this figure, to rename and change"),
            actionButton("fig_ren", "Rename"),
            actionButton("fig_rm", "Delete"))),
    uiOutput("fig_status"),
    div(style = "margin:0 0 10px;display:flex;flex-wrap:wrap;gap:3px",
        actionButton("fig_gsbuild", "Build gating-strategy figure", icon = icon("sitemap"),
                     title = "Every gated level of the hierarchy, one square plot each, on A4 (concatenated sample); then edit it like any figure"),
        actionButton("fig_gsre", "Rebuild from current gates", title = "Makes the gating-strategy figure again from the tree as it is now; your edits to it are replaced (⌘Z undoes)")),
    strong("Populations"),
    helpText(style = "margin-top:2px", "Drag one onto the page: a plot of it, on the axes its gates were drawn on. Drop it on a histogram",
             "to overlay it. ⇧ Shift-drag (or tick below): it and every gated plot below it."),
    uiOutput("fig_hier"),
    checkboxInput("fig_branch", "Dragging adds the whole branch below"),
    selectInput("fig_dsample", "New plots show events from", MERGED),
    selectInput("fig_dtype", "New plots as", FIG_TYPES),
    hr(), uiOutput("fig_insp")),
  mainPanel(width = 9, uiOutput("fig_strat"), uiOutput("fig_gsnote"),
    div(style = "display:flex;gap:14px;align-items:end;flex-wrap:wrap",
        radioButtons("fig_orient", "A4 page", c(Portrait = "portrait", Landscape = "landscape"), inline = TRUE),
        selectInput("fig_dot", "Dot size", FIG_DOTS, "0.5", width = 140),
        div(style = "margin-bottom:5px", checkboxInput("fig_letters", "Panel letters (A, B, C… in reading order)", TRUE)),
        div(style = "margin-bottom:15px", tags$button(id = "fig_tbtn", type = "button", class = "btn btn-default", onclick = "figTextMode()",
              title = "Then click the page where the label goes, type, Enter. Shortcut: T", icon("font"), "Text"),
            actionButton("fig_pprev", "◀", title = "Previous page"), span(style = "padding:0 4px", textOutput("fig_pinfo", inline = TRUE)),
            actionButton("fig_pnext", "▶", title = "Next page"), actionButton("fig_padd", "+ Page", title = "A blank page after this one"),
            actionButton("fig_pdel", "Delete page", title = "This page and its panels (⌘Z undoes)"),
            actionButton("fig_tidy", "Tidy into rows", title = "Lines the panels up in rows, in reading order, 5 mm apart"),
            actionButton("fig_undo", "Undo", title = "⌘Z"),
            actionButton("fig_pdf", "Export PDF", icon = icon("file-pdf")), actionButton("fig_png", "Export PNG (600 dpi)", icon = icon("image")))),
    helpText("Drag a panel to move it (5 mm grid; hold ⌥ for 1 mm), its blue corner to resize (⇧ keeps it square). Click a panel to",
             "edit it on the left, or click its axis to change the marker (Y: or a histogram of X). Select several with ⇧/⌘-click, a box",
             "dragged on the empty page, or ⌘A (every plot on every page): edits on the left then apply to all of them, and they move together. Text (or T): click",
             "the page and type a label; double-click it to edit. Drag a panel onto a histogram to overlay them. Double-click a plot:",
             "open in the Gate tab; gate edits there update the figure. Delete removes the selection, arrows nudge it, ⌘Z undoes.",
             "Exports are exactly what is shown, saved in the experiment's _gating folder."),
    div(style = "overflow:auto;max-height:85vh;background:#e9ecef;padding:24px;border-radius:4px", div(id = "fig_page", tabindex = 0)))
)

fig_server <- function(input, output, session) {
  fig_img <- new.env()   # panel id -> last image, redrawn only when the panel or what it shows changes
  undo <- new.env()      # figure name -> its earlier versions (last 30 edits), this session
  names_sent <- NULL
  fig0 <- function(name) list(name = name, orient = "portrait", letters = TRUE, dot = "0.5", panels = list())
  figs <- function() { fs <- g$st$figs; if (length(fs)) fs else list(fig0("Figure 1")) }
  fig_names <- function() vapply(figs(), `[[`, "", "name")
  fig_k <- function() max(1, match(g$fname, fig_names()), na.rm = TRUE)
  cur_fig <- function() figs()[[fig_k()]]
  fig_size <- function(F) FIG_PAGES[[F$orient]]
  pids <- function(F) vapply(F$panels, `[[`, "", "id")
  mod_fig <- function(f) { F0 <- cur_fig(); F <- f(F0); if (identical(F, F0)) return(invisible())
    undo[[F0$name]] <- head(c(list(F0), undo[[F0$name]]), 30)
    fs <- figs(); fs[[fig_k()]] <- F; mod_st(function(st) { st$figs <- fs; st }) }
  fsel <- function(ids) { ids <- unlist(ids); g$fsels <- ids; g$fsel <- if (length(ids)) ids[length(ids)] }
  sel_ids <- function(p) {   # the selected panels an edit of p (the one in the editor) applies to: those of its sort (label or not)
    F <- cur_fig(); k <- match(unique(c(p$id, g$fsels)), pids(F)); k <- k[!is.na(k)]
    pids(F)[k][vapply(F$panels[k], function(q) (q$kind == "text") == (p$kind == "text"), TRUE)] }
  sel_panel <- function() { F <- cur_fig(); k <- match(g$fsel %||% "", pids(F));   # NULL after a delete: no panel
    if (!is.na(k)) F$panels[[k]] }
  mod_panel <- function(id, f) mod_fig(function(F) { for (k in na.omit(match(id, pids(F)))) F$panels[[k]] <- f(F$panels[[k]]); F })   # id: one or several
  fig_set <- function(field, v) mod_fig(function(F) { F[[field]] <- v; F })
  fig_clamp <- function(p, s) { p$w <- min(p$w, s[1]); p$h <- min(p$h, s[2])
    p$x <- min(max(p$x, 0), s[1] - p$w); p$y <- min(max(p$y, 0), s[2] - p$h); p }

  # ---- panels: list(id, x, y, w, h (mm), kind "plot" / "stat", pop, xa, ya (HIST = histogram of xa), sample ("" =
  # concatenated), type, gates, title ("" = automatic), xr / yr (raw range, NULL = automatic), col + layers (histogram
  # overlays: list(pop, sample, col)), norm, offset, stat "freq" / "mfi") ----
  fig_panel <- function(pop, xa, ya, sample = "", type = "pseudo", layers = list())
    list(id = "", x = 0, y = 0, w = FIG_SIDE, h = FIG_SIDE, kind = "plot", pop = pop, xa = xa, ya = ya, sample = sample, type = type,
         gates = TRUE, title = "", xr = NULL, yr = NULL, col = LAYER_COLS[1], layers = layers, norm = "mode", offset = FALSE, stat = "freq")
  new_id <- function(F, i = 1) paste0("p", suppressWarnings(max(c(0, as.integer(sub("^p", "", pids(F)))), na.rm = TRUE)) + i)
  fig_fit <- function(p) {   # a text label's box: its text at its size, plus 1 mm around
    pdf(NULL); on.exit(dev.off()); par(ps = p$tsize, font = if (p$bold) 2 else 1)
    w <- strwidth(p$text, "inches") * 25.4 + 2; h <- length(strsplit(p$text, "\n")[[1]]) * 1.25 * p$tsize / 72 * 25.4 + 2
    if (p$vert) { p$w <- h; p$h <- w } else { p$w <- w; p$h <- h }; p }
  fig_label <- function(text, x, y) fig_fit(modifyList(fig_panel("", "", ""), list(kind = "text", text = text, tsize = 8, bold = FALSE, vert = FALSE, x = x, y = y)))
  pop_axes <- function(p) if (p %in% names(PRE_POPS)) pre_axes(p) else axes_for(p)
  fpage <- reactiveVal(1)   # the page shown; panels carry page (missing = 1), figures npages (blank pages count too)
  pg_of <- function(p) p$page %||% 1
  fig_npages <- function(F) max(c(1, F$npages, vapply(F$panels, pg_of, 0)))
  cur_page <- function() min(fpage(), fig_npages(cur_fig()))
  on_page <- function(F, n = cur_page()) which(vapply(F$panels, pg_of, 0) == n)
  fig_slot <- function(F, w, h, from = c(0, 0)) {   # first free spot for a w x h panel, in reading order from `from`, then from the top
    s <- fig_size(F); sn <- function(v) FIG_GRID * round(v / FIG_GRID)
    xs <- seq(FIG_M, max(FIG_M, s[1] - FIG_M - w), FIG_GRID); ys <- seq(FIG_M, max(FIG_M, s[2] - FIG_M - h), FIG_GRID)
    free <- function(x, y) all(vapply(F$panels[on_page(F)], function(q) x >= q$x + q$w || x + w <= q$x || y >= q$y + q$h || y + h <= q$y, TRUE))
    x0 <- sn(from[1]); y1 <- ys[ys >= sn(from[2])][1]
    for (y in c(ys[ys >= sn(from[2])], ys[ys < sn(from[2])])) for (x in xs[xs >= if (isTRUE(y == y1)) x0 else 0]) if (free(x, y)) return(c(x, y))
    c(FIG_M, FIG_M)   # page full: on top of the others
  }
  fig_add <- function(ps, at = c(0, 0)) {
    F <- cur_fig()
    for (i in seq_along(ps)) { p <- ps[[i]]; p$id <- new_id(F); p$rows <- NULL; p$page <- cur_page(); xy <- fig_slot(F, p$w, p$h, at); p$x <- xy[1]; p$y <- xy[2]
      F$panels <- c(F$panels, list(p)) }
    mod_fig(function(F0) F); fsel(tail(pids(F), length(ps))); g$finsp <- g$finsp + 1
  }
  fig_layer <- function(id, new) {   # overlay (pop, sample) layers on histogram panel id; ones already on it are skipped
    mod_panel(id, function(p) { for (l in new) {
      L <- c(list(list(pop = p$pop, sample = p$sample, col = p$col)), p$layers)
      if (!any(vapply(L, function(o) o$pop == l$pop && o$sample == l$sample, TRUE)))
        p$layers <- c(p$layers, list(list(pop = l$pop, sample = l$sample, col = next_col(L)))) }; p })
    fsel(id); g$finsp <- g$finsp + 1
  }
  branch_plots <- function(pop) {   # c(population, X, Y) of pop's plot and of every gated plot below it, in tree order
    t <- g$st$tree; pre <- names(PRE_POPS); k <- match(pop, pre)
    below <- if (!is.na(k) || pop == "Live") c("Live", t$population) else c(pop, descendants(t, pop))
    r <- unique(t[t$parent %in% below, c("parent", "x", "y")])
    out <- c(if (!is.na(k)) lapply(pre[k:length(pre)], function(p) c(p, pre_axes(p))), lapply(seq_len(nrow(r)), function(i) unlist(r[i, ], use.names = FALSE)))
    if (length(out)) out else list(c(pop, pop_axes(pop)))
  }
  fig_parent <- function(p) { pre <- c(names(PRE_POPS), "Live"); k <- match(p, pre)
    if (!is.na(k)) return(if (k > 1) pre[k - 1] else NA_character_); g$st$tree$parent[match(p, g$st$tree$population)] }

  # ---- drawing: one panel on the current device (screen image, PDF or PNG page) ----
  smp_short <- function(rel) ifelse(nzchar(rel), sub("_20[0-9]{2}(_[0-9]{2}){5}$", "", sub("( AutoSpectral)?[.]fcs$", "", basename(rel))), "concatenated")   # no acquisition timestamp
  trunc_s <- function(s, n) ifelse(nchar(s) > n, paste0(substr(s, 1, n - 2), ".."), s)
  ax_lab <- function(a) { ch <- unname(g$st$panel[a]); if (length(ch) == 1 && !is.na(ch)) paste(a, sub("-A$", "", ch)) else a }   # "c-MET FITC"
  fig_title <- function(p) switch(p$kind,
    stat = sprintf("%s: %s", p$pop, if (p$stat == "freq") "% of parent" else paste("median", ax_lab(p$xa))),
    paste0(p$pop, if (p$ya != HIST && nzchar(p$sample) && !isTRUE(p$rowlab)) paste0("  ", trunc_s(smp_short(p$sample), 26))))   # rowlab: the file is in the row's label
  fig_lim <- function(p, a) {   # plotted range of axis a: the panel's own, else the Gate tab's for that marker, else one file on the concatenated sample's axes
    v <- p[[paste0(a, "a")]]; r <- p[[paste0(a, "r")]]; if (length(r) == 2) return(ax_fwd(r, v))
    user_lim(v) %||% (if (nzchar(p$sample)) concat_lim(p$pop, p$xa, if (p$ya == HIST) p$xa else p$ya)[[a]])
  }
  fig_draw <- function(p, letter, dot, ppi = NULL) {
    if (p$kind == "text") { par(mar = rep(0, 4)); plot.new()
      return(text(.5, .5, p$text, cex = p$tsize / FIG_PT, font = if (p$bold) 2 else 1, srt = if (p$vert) 90 else 0, xpd = NA)) }
    par(mar = c(2.4, 2.7, 1.3, .6), mgp = c(1.35, .3, 0), tcl = -.2, cex = 1, cex.axis = .85, cex.lab = 1, cex.main = 1, font.main = 1)
    main <- if (nzchar(p$title)) p$title else fig_title(p)
    empty <- function(msg) { plot.new(); title(main); text(.5, .5, msg); box() }
    if (p$kind == "stat") fig_stat(p, main)
    else if (p$ya == HIST) fig_hist(p, main, empty)
    else { v <- lay_view(p$pop, p$xa, p$ya, if (nzchar(p$sample)) p$sample)
      if (is.null(v) || length(v$xv) < 10) empty(if (is.null(v)) "population or file gone" else "too few events")
      else { dens_plot(v$xv, v$yv, ax_lab(p$xa), ax_lab(p$ya), main = main, dot = dot, logax = c(p$xa, p$ya) %in% SCATTER, cof = c(cof_of(p$xa), cof_of(p$ya)),
                       lim = list(x = fig_lim(p, "x"), y = fig_lim(p, "y")), type = p$type, sq = FALSE, ppi = ppi)
             if (p$gates) v$draw() } }
    if (nzchar(letter)) { op <- par(xpd = NA); text(grconvertX(.02, "nfc"), grconvertY(.98, "nfc"), letter, adj = c(0, 1), font = 2, cex = 1.6); par(op) }
  }
  fig_hist <- function(p, main, empty) {   # filled curves; legend = each layer and its median (raw); offset = stacked, first on top
    L <- c(list(list(pop = p$pop, sample = p$sample, col = p$col)), p$layers)
    for (k in seq_along(L)) L[[k]]$v <- layer_vals(L[[k]], p$xa)
    L <- Filter(function(l) length(l$v) >= 10, L); if (!length(L)) return(empty("too few events"))
    xr <- fig_lim(p, "x") %||% rng(unlist(lapply(L, `[[`, "v"))); norm <- if (p$offset) "mode" else p$norm
    H <- lapply(L, function(l) hist_curve(l$v, xr, norm)); n <- length(H); step <- if (p$offset) 60 else 0
    plot(xr, c(0, 1.05 * (max(unlist(lapply(H, `[[`, "y")), 1) + step * (n - 1))), type = "n", axes = FALSE, xaxs = "i", yaxs = "i", main = main,
         xlab = ax_lab(p$xa), ylab = if (p$offset) "" else if (norm == "mode") "% of max" else "Events")
    for (k in seq_len(n)) { h <- H[[k]]; b <- step * (n - k)
      polygon(c(h$x[1], h$x, h$x[length(h$x)]), b + c(0, h$y, 0), col = adjustcolor(L[[k]]$col, .25), border = L[[k]]$col, lwd = 1.2) }
    draw_axis(1, p$xa %in% SCATTER, cof_of(p$xa)); if (!p$offset) axis(2, las = 1); box(bty = "l")
    one <- function(f) length(unique(vapply(L, `[[`, "", f))) == 1   # name layers by what differs between them
    nm <- vapply(L, function(l) if (one("pop") && !one("sample")) smp_short(l$sample) else if (one("sample")) l$pop else layer_label(l), "")
    legend("topright", sprintf("%s  %s", trunc_s(nm, 24), vapply(L, function(l) med_raw(l$v, p$xa), "")), text.col = vapply(L, `[[`, "", "col"),
           bty = "n", cex = .85, title = "median", title.col = "grey40")
  }
  fig_stat <- function(p, main) {   # one point per stained file (50,000-event subsample, as Review)
    s <- stained()$rel; up <- fig_parent(p$pop)
    val <- vapply(s, function(rel) { v <- lay_view(p$pop, p$xa, p$xa, rel); if (is.null(v) || !length(v$xv)) return(NA_real_)
      if (p$stat == "mfi") return(ax_inv(median(v$xv), p$xa))
      100 * length(v$xv) / max(1, if (is.na(up)) length(v$xv) else length(lay_view(up, p$xa, p$xa, rel)$xv)) }, 0)
    lab <- trunc_s(smp_short(s), 26); plot.new(); y <- rev(seq_along(s))
    par(mai = c(par("mai")[1], min(max(strwidth(lab, "inches", cex = .85)) + .08, .5 * par("fin")[1]), par("mai")[3:4]))
    plot.window(range(c(0, val), na.rm = TRUE) * c(1, 1.12), c(.4, length(s) + .6))
    title(main = main, xlab = if (p$stat == "freq") "% of parent" else paste("median", ax_lab(p$xa)))
    segments(0, y, val, y, col = "grey75"); points(val, y, pch = 19, col = p$col, cex = .9)
    text(val, y, format(signif(val, 3), big.mark = ","), pos = 4, cex = .7, xpd = NA)
    axis(1); axis(2, y, lab, las = 1, tick = FALSE, cex.axis = .85); box(bty = "l")
  }
  fig_order <- function(F) { k <- which(vapply(F$panels, `[[`, "", "kind") != "text")   # plots in reading order (labels left out)
    k[order(vapply(F$panels[k], pg_of, 0), vapply(F$panels[k], function(p) round(p$y / 10), 0), vapply(F$panels[k], `[[`, 0, "x"))] }
  fig_letters <- function(F) { l <- character(length(F$panels)); if (isFALSE(F$letters)) return(l)
    o <- fig_order(F); l[o] <- c(LETTERS, paste0("A", LETTERS))[seq_along(o)]; l }
  fig_key <- function() { st <- g$st; list(g$loaded, st$gates, st$overrides, st$gate_batch, st$tree, st$geom, st$geom_override, st$geom_batch, st$cof, comp_of(st), st$axrange, st$panel) }
  fig_png <- function(p, letter, dot) {   # screen image of panel p at its size in mm (same fonts as the export), cached
    pr <- max(2, session$clientData$pixelratio %||% 1);   # ragg drops axis text at 1x (~81 dpi): draw at 2x at least, the browser scales down
    key <- hash(list(p[setdiff(names(p), c("x", "y"))], letter, dot, pr, fig_key()))
    if (!identical(fig_img[[p$id]]$key, key)) {
      f <- tempfile(fileext = ".png"); on.exit(unlink(f))
      ragg::agg_png(f, p$w, p$h, units = "mm", res = FIG_PXMM * 25.4 * pr, pointsize = FIG_PT)
      tryCatch(fig_draw(p, letter, as.numeric(dot)), error = function(e) { plot.new(); text(.5, .5, paste("Can't draw:", conditionMessage(e)), cex = .8) },
               finally = dev.off())
      fig_img[[p$id]] <- list(key = key, uri = paste0("data:image/png;base64,", gsub("[\r\n]", "", jsonlite::base64_enc(readBin(f, "raw", file.size(f))))))
    }
    fig_img[[p$id]]$uri
  }
  observe({   # the page, while the Figures tab is shown
    req(g$st, identical(input$main_tab, FIG_TAB)); F <- cur_fig(); s <- fig_size(F); lt <- fig_letters(F)
    ps <- withProgress(message = "Drawing figure", value = .5, lapply(on_page(F), function(k) { p <- F$panels[[k]]
      list(id = p$id, x = p$x, y = p$y, w = p$w, h = p$h, hist = p$kind == "plot" && p$ya == HIST,
           label = if (p$kind == "text") p$text else "", tsize = p$tsize %||% 8, src = fig_png(p, lt[k], F$dot %||% "0.5")) }))
    session$sendCustomMessage("fig_page", list(w = s[1], h = s[2], pxmm = FIG_PXMM, grid = FIG_GRID, sel = as.list(isolate(g$fsels)), panels = ps))
  })

  output$fig_pinfo <- renderText({ req(g$st); sprintf("Page %d of %d", cur_page(), fig_npages(cur_fig())) })
  go_page <- function(n) { fpage(n); fsel(NULL) }
  observeEvent(input$fig_pprev, go_page(max(1, cur_page() - 1)))
  observeEvent(input$fig_pnext, go_page(min(fig_npages(cur_fig()), cur_page() + 1)))
  observeEvent(input$fig_padd, { req(g$st); n <- cur_page()
    mod_fig(function(F) { F$npages <- fig_npages(F) + 1; F$panels <- lapply(F$panels, function(p) { if (pg_of(p) > n) p$page <- pg_of(p) + 1; p }); F }); go_page(n + 1) })
  observeEvent(input$fig_pdel, { req(g$st); n <- cur_page(); F0 <- cur_fig()
    if (fig_npages(F0) == 1) return(showNotification("A figure has at least one page: delete its panels instead.", type = "warning"))
    mod_fig(function(F) { F$npages <- fig_npages(F) - 1; F$panels <- lapply(F$panels[vapply(F$panels, pg_of, 0) != n], function(p) { if (pg_of(p) > n) p$page <- pg_of(p) - 1; p }); F })
    go_page(max(1, n - 1)) })

  # ---- figures: pick, new, rename, delete; page settings ----
  output$fig_status <- renderUI(if (is.null(g$st)) div(style = "color:#b00;font-weight:600;margin-bottom:8px", "Load an experiment in 2. Gate first (Load / resume)."))
  observeEvent(g$loaded, { g$fname <- NULL; fsel(NULL); names_sent <<- NULL; rm(list = ls(fig_img), envir = fig_img); rm(list = ls(undo), envir = undo)
    updateSelectInput(session, "fig_dsample", choices = tree_choices()) })
  observe({ req(g$st); n <- fig_names(); if (!isTRUE(g$fname %in% n)) g$fname <- n[1]
    if (!identical(n, names_sent)) { names_sent <<- n; updateSelectInput(session, "fig_which", choices = n, selected = isolate(g$fname)) } })
  observeEvent(input$fig_which, if (input$fig_which %in% fig_names()) { g$fname <- input$fig_which; fsel(NULL) })
  observeEvent(g$fname, { req(g$st); F <- cur_fig(); fpage(1); updateSelectInput(session, "fig_which", selected = g$fname)
    updateRadioButtons(session, "fig_orient", selected = F$orient); updateCheckboxInput(session, "fig_letters", value = !isFALSE(F$letters))
    updateSelectInput(session, "fig_dot", selected = F$dot %||% "0.5") })
  observeEvent(input$fig_orient, { req(g$st); s <- FIG_PAGES[[input$fig_orient]]
    mod_fig(function(F) { F$orient <- input$fig_orient; F$panels <- lapply(F$panels, fig_clamp, s); F }) }, ignoreInit = TRUE)
  observeEvent(input$fig_letters, { req(g$st); fig_set("letters", input$fig_letters) }, ignoreInit = TRUE)
  observeEvent(input$fig_dot, { req(g$st); fig_set("dot", input$fig_dot) }, ignoreInit = TRUE)
  observeEvent(input$fig_new, { req(g$st); n <- fig_names(); nm <- paste("Figure", length(n) + 1); while (nm %in% n) nm <- paste0(nm, "+")
    mod_st(function(st) { st$figs <- c(figs(), list(fig0(nm))); st }); g$fname <- nm })
  ren_modal <- function() showModal(modalDialog(title = "Rename figure", textInput("fig_rname", NULL, cur_fig()$name),
    footer = tagList(modalButton("Cancel"), actionButton("fig_rok", "Rename", class = "btn-success"))))
  observeEvent(input$fig_ren, { req(g$st); ren_modal() })
  observeEvent(input$fig_dupf, { req(g$st); F <- cur_fig(); n <- fig_names(); nm <- paste(F$name, "copy"); while (nm %in% n) nm <- paste0(nm, "+")
    F$name <- nm; F$auto <- F$gs_key <- NULL   # a copy is the user's own figure, never rebuilt
    mod_st(function(st) { st$figs <- c(figs(), list(F)); st }); g$fname <- nm; ren_modal() })
  observeEvent(input$fig_rok, { nm <- trimws(input$fig_rname)
    if (!nzchar(nm) || nm %in% fig_names()[-fig_k()]) return(showNotification("Name empty or already used.", type = "error"))
    fig_set("name", nm); g$fname <- nm; removeModal() })
  observeEvent(input$fig_rm, { req(g$st); showModal(modalDialog(title = sprintf("Delete %s?", cur_fig()$name), "Its panels are removed; gates are not affected.",
    footer = tagList(modalButton("Cancel"), actionButton("fig_rmok", "Delete", class = "btn-danger")))) })
  observeEvent(input$fig_rmok, { k <- fig_k(); mod_st(function(st) { st$figs <- figs()[-k]; st }); g$fname <- NULL; fsel(NULL); removeModal() })
  observeEvent(input$fig_undo, { req(g$st); nm <- cur_fig()$name; u <- undo[[nm]]
    if (!length(u)) return(showNotification("Nothing to undo.", type = "warning"))
    undo[[nm]] <- u[-1]; fs <- figs(); fs[[fig_k()]] <- u[[1]]; mod_st(function(st) { st$figs <- fs; st }); g$fname <- u[[1]]$name; g$finsp <- g$finsp + 1 })
  observeEvent(input$fig_tidy, { req(g$st, length(cur_fig()$panels))
    mod_fig(function(F) { s <- fig_size(F); x <- y <- FIG_M; rowh <- 0
      for (k in intersect(fig_order(F), on_page(F))) { p <- F$panels[[k]]
        if (x > FIG_M && x + p$w > s[1] - FIG_M) { x <- FIG_M; y <- y + rowh + FIG_GAP; rowh <- 0 }
        F$panels[[k]]$x <- min(x, s[1] - p$w); F$panels[[k]]$y <- min(y, s[2] - p$h); x <- x + p$w + FIG_GAP; rowh <- max(rowh, p$h) }
      F }) })

  # ---- populations list (drag source) and adding panels ----
  output$fig_hier <- renderUI({ req(g$st); t <- g$st$tree
    row <- function(p, depth) div(class = "fig-pop", draggable = "true", `data-figpop` = p, style = sprintf("padding-left:%dpx", 6 + 14 * depth), p)
    walk <- function(p, depth) c(list(row(p, depth)), unlist(lapply(t$population[t$parent == p], walk, depth + 1), recursive = FALSE))
    div(style = "border:1px solid #ddd;border-radius:4px;max-height:320px;overflow-y:auto;font-size:13px;margin:4px 0 6px;padding:3px 0",
        lapply(names(PRE_POPS), row, 0), walk("Live", 0))
  })
  observeEvent(input$fig_drop, { d <- input$fig_drop; req(g$st, d$pop %in% lay_pops())
    F <- cur_fig(); k <- match(d$onto, pids(F))
    if (!is.na(k) && F$panels[[k]]$kind == "plot" && F$panels[[k]]$ya == HIST) return(fig_layer(d$onto, list(list(pop = d$pop, sample = F$panels[[k]]$sample))))
    a <- if (isTRUE(d$branch) || isTRUE(input$fig_branch)) branch_plots(d$pop) else list(c(d$pop, pop_axes(d$pop)))
    fig_add(lapply(a, function(a) fig_panel(a[1], a[2], a[3], sample_of(input$fig_dsample), input$fig_dtype)), at = c(d$x, d$y) - FIG_SIDE / 2)
  })
  observeEvent(input$g_lfig, { req(g$st, input$g_axx, input$g_axy)   # Gate tab: + Send to Figures
    fig_add(list(fig_panel(g$open, input$g_axx, input$g_axy, sample_of(tree_rel()), input$g_ptype %||% "pseudo", if (input$g_axy == HIST) g$hov else list())))
    showNotification(sprintf("Added to %s (Figures tab).", cur_fig()$name)) })
  observeEvent(input$fig_merge, { m <- input$fig_merge; F <- cur_fig(); k <- match(m$from, pids(F)); req(!is.na(k), m$to %in% pids(F))
    a <- F$panels[[k]]; fig_layer(m$to, c(list(list(pop = a$pop, sample = a$sample)), if (a$kind == "plot" && a$ya == HIST) a$layers))
    mod_fig(function(F) { F$panels <- F$panels[pids(F) != m$from]; F }) })

  # ---- the selected panel: page interactions and the editor on the left ----
  observeEvent(input$fig_sel, fsel(input$fig_sel), ignoreNULL = FALSE)
  observeEvent(input$fig_selall, { F <- cur_fig(); ids <- pids(F)[vapply(F$panels, `[[`, "", "kind") != "text"]; req(length(ids))
    fsel(ids); session$sendCustomMessage("fig_sel", as.list(ids)); g$finsp <- g$finsp + 1 })
  observeEvent(input$fig_geom, { E <- lapply(input$fig_geom, unlist); s <- fig_size(cur_fig())   # id, x, y, w, h: one value per moved panel
    mod_fig(function(F) { for (i in seq_along(E$id)) { e <- lapply(E, `[`, i); k <- match(e$id, pids(F)); if (is.na(k)) next; p <- F$panels[[k]]   # labels keep their fitted size
      F$panels[[k]] <- fig_clamp(modifyList(p, c(list(x = e$x, y = e$y), if (p$kind != "text") list(w = max(20, e$w), h = max(20, e$h)))), s) }; F })
    g$finsp <- g$finsp + 1 })
  fig_delete <- function(ids) { mod_fig(function(F) { F$panels <- F$panels[!pids(F) %in% ids]; F }); fsel(NULL) }
  observeEvent(input$fig_del, fig_delete(unlist(input$fig_del)))
  observeEvent(input$fig_delb, { req(g$fsels); fig_delete(g$fsels) })
  observeEvent(input$fig_dup, { F <- cur_fig(); ps <- F$panels[pids(F) %in% g$fsels]; req(length(ps))
    fig_add(ps, at = c(max(vapply(ps, function(p) p$x + p$w, 0)), min(vapply(ps, `[[`, 0, "y")))) })
  # one row per file: the selected plots are the template row; each chosen file gets a copy, labelled on the left
  observeEvent(input$fig_rows, { req(sel_panel()); s <- g$s; fmo <- grepl("FMO", basename(s$rel), ignore.case = TRUE) & !s$unstained
    r <- s$rel[order(s$unstained, fmo)]
    showModal(modalDialog(title = "One row per file", easyClose = TRUE,
      p("The selected plots become a row that is repeated for each file, top to bottom, at the same size and spacing; rows that",
        "don't fit continue on new pages after this one."),
      checkboxGroupInput("fig_rfiles", "Files", setNames(r, trunc_s(smp_short(r), 50)), s$rel[!s$unstained & !fmo]),
      checkboxInput("fig_rlab", "Label each row with the file name", TRUE),
      footer = tagList(modalButton("Cancel"), actionButton("fig_rowsok", "Make rows", class = "btn-success")))) })
  observeEvent(input$fig_rowsok, { files <- input$fig_rfiles; req(g$st); if (!length(files)) return(showNotification("Tick at least one file.", type = "warning"))
    F <- cur_fig(); sz <- fig_size(F); k <- intersect(na.omit(match(g$fsels, pids(F))), on_page(F)); k <- k[vapply(F$panels[k], `[[`, "", "kind") == "plot"]   # template: this page's
    if (!length(k)) return(showNotification("Select one or more plots first.", type = "warning")); removeModal()
    T <- F$panels[k]; v <- function(f) vapply(T, `[[`, 0, f); x0 <- min(v("x")); y0 <- min(v("y")); rowh <- max(v("y") + v("h")) - y0
    n <- length(files); T <- lapply(T, function(p) { p$rowlab <- isTRUE(input$fig_rlab); p })   # the file is in the row label, not every title
    labs <- if (isTRUE(input$fig_rlab)) lapply(files, function(fl) { l <- fig_label(trunc_s(smp_short(fl), 40), 0, 0); l$vert <- TRUE; l$tsize <- 7; fig_fit(l) })
    dx <- max(0, max(c(0, vapply(labs, `[[`, 0, "w"))) + 1 - x0)   # room on the left for the labels
    pg0 <- cur_page(); pg <- pg0; top <- y0; new <- list()
    for (i in seq_len(n)) {
      if (i > 1) { top <- top + rowh + FIG_GAP; if (top + rowh > sz[2] - FIG_M / 2) { pg <- pg + 1; top <- FIG_M } }   # full: next page, from the top
      for (p in T) { p$sample <- files[i]; p$x <- p$x + dx; p$y <- p$y - y0 + top; p$page <- pg; new <- c(new, list(p)) }
      if (length(labs)) { l <- labs[[i]]; l$x <- x0 + dx - l$w - 1; l$y <- top + max(0, rowh - l$h) / 2; l$page <- pg; new <- c(new, list(l)) } }
    for (i in seq_along(new)) { new[[i]]$id <- new_id(F, i); new[[i]]$rows <- new[[1]]$id }   # rows: which run made it
    prev <- unique(unlist(lapply(T, `[[`, "rows")))   # the template is a row of an earlier run: that whole run is replaced
    extra <- pg - pg0; if (extra) showNotification(sprintf("The rows continue on page%s %s.", if (extra > 1) "s" else "", paste(unique(c(pg0 + 1, pg)), collapse = "–")), duration = 10)
    mod_fig(function(F) {   # out go the template, the earlier run it came from, and what the new rows cover on this page (untagged older rows)
      over <- function(p) pg_of(p) == pg0 && any(vapply(new, function(q) q$page == pg0 && p$x < q$x + q$w && p$x + p$w > q$x && p$y < q$y + q$h && p$y + p$h > q$y, TRUE))
      gone <- seq_along(F$panels) %in% k | vapply(F$panels, function(p) isTRUE(p$rows %in% prev) || over(p), TRUE)
      pgs <- vapply(F$panels, pg_of, 0); freed <- setdiff(pgs[gone & pgs > pg0], pgs[!gone])   # later pages left empty: reused
      old <- lapply(F$panels[!gone], function(p) { n <- pg_of(p); if (n > pg0) p$page <- n + extra - sum(freed < n); p })   # later pages move back to make room
      F$npages <- fig_npages(F) + extra - length(freed); F$panels <- c(old, lapply(new, fig_clamp, sz)); F })
    fsel(vapply(Filter(function(p) p$kind == "plot", new), `[[`, "", "id")); g$finsp <- g$finsp + 1 })
  observeEvent(input$fig_tedit, { e <- input$fig_tedit; req(g$st); txt <- trimws(e$text); s <- fig_size(cur_fig())   # typed on the page
    if (nzchar(e$id)) { if (!nzchar(txt)) return(fig_delete(e$id)); mod_panel(e$id, function(p) fig_clamp(fig_fit(`[[<-`(p, "text", txt)), s)) }
    else { req(nzchar(txt)); p <- fig_label(txt, e$x, e$y); p$page <- cur_page(); mod_fig(function(F) { p$id <- new_id(F); F$panels <- c(F$panels, list(fig_clamp(p, s))); F })
      e$id <- new_id(cur_fig(), 0) }
    fsel(e$id); g$finsp <- g$finsp + 1 })
  fig_open <- function(id) { F <- cur_fig(); k <- match(id, pids(F)); req(!is.na(k)); p <- F$panels[[k]]
    a <- if (p$kind == "stat") pop_axes(p$pop) else c(p$xa, p$ya); if (p$ya == HIST) g$hov <- p$layers
    open_in_gate(p$pop, a[1], a[2], p$sample); updateNavbarPage(session, "main_tab", "2. Gate") }
  observeEvent(input$fig_dbl, fig_open(input$fig_dbl))
  observeEvent(input$fig_openb, { req(g$fsel); fig_open(g$fsel) })
  observeEvent(input$fig_axclick, { a <- input$fig_axclick; F <- cur_fig(); k <- match(a$id, pids(F)); req(!is.na(k)); p <- F$panels[[k]]
    req(p$kind == "plot", a$axis %in% c("x", "y")); fsel(p$id); g$faxpick <- a$axis
    showModal(modalDialog(title = sprintf("%s axis: plot which marker?", toupper(a$axis)), easyClose = TRUE, footer = modalButton("Cancel"),
      radioButtons("fig_axpick", NULL, c(lay_axes(), if (a$axis == "y") c("Histogram of X" = HIST)), p[[paste0(a$axis, "a")]], inline = TRUE))) })
  observeEvent(input$fig_axpick, { f <- paste0(g$faxpick, "a"); p <- sel_panel(); req(p, g$faxpick)
    if (!identical(p[[f]], input$fig_axpick)) { mod_panel(p$id, function(p) { p[[f]] <- input$fig_axpick; p }); g$finsp <- g$finsp + 1; removeModal() } })

  output$fig_insp <- renderUI({ g$finsp; req(g$st, g$fsel); p <- isolate(sel_panel()); req(p)
    isolate({ F <- cur_fig(); lt <- fig_letters(F)[match(p$id, pids(F))]; ax <- lay_axes(); tc <- tree_choices(); n <- length(sel_ids(p)) })
    many <- if (n > 1) div(class = "alert alert-info", style = "padding:6px 10px",
      sprintf("%d %s selected: a change here applies to all of them.", n, if (p$kind == "text") "labels" else "panels"))
    btns <- tagList(hr(), if (p$kind == "plot") div(style = "margin-bottom:8px", actionButton("fig_rows", "One row per file…", icon = icon("table-list"),
                      title = "Repeat the selected plots for each file, one labelled row per file")),
                    actionButton("fig_dup", "Duplicate"), if (p$kind != "text") actionButton("fig_openb", "Open in Gate"),
                    actionButton("fig_delb", "Delete", class = "btn-danger"))
    if (p$kind == "text") return(tagList(h4(style = "margin-top:0", "Text label"), many,
      textAreaInput("fig_text", "Text", p$text, rows = 2), numericInput("fig_tsize", "Size (pt)", p$tsize, 4, 36, 1, width = 110),
      checkboxInput("fig_bold", "Bold", p$bold), checkboxInput("fig_vert", "Vertical (reads bottom to top)", p$vert),
      numericInput("fig_pgno", "Page", pg_of(p), 1, NA, 1, width = 80), helpText("Double-click a label on the page to retype it there."), btns))
    smp <- if (nzchar(p$sample)) p$sample else MERGED; f <- function(v) if (length(v)) signif(v, 3) else NA
    layer <- function(l, i) div(style = "display:flex;align-items:center;gap:6px;margin:3px 0",
      tags$input(type = "color", value = l$col, style = "width:26px;height:20px;padding:0;border:0",
                 onchange = sprintf("Shiny.setInputValue('fig_lcol', {i: %d, col: this.value}, {priority: 'event'})", i)),
      span(layer_label(l)), if (i > 0) tags$a(href = "#", style = "color:#888;text-decoration:none", title = "Remove",
        onclick = sprintf("Shiny.setInputValue('fig_lrm', %d, {priority: 'event'}); return false;", i), "✕"))
    rng <- function(a, r) div(style = "display:flex;gap:6px", numericInput(paste0("fig_", a, "min"), paste(toupper(a), "min"), f(r[1]), width = 110),
                              numericInput(paste0("fig_", a, "max"), paste(toupper(a), "max"), f(r[2]), width = 110))
    hist_on <- sprintf("input.fig_kind == 'plot' && input.fig_ya == '%s'", HIST)
    tagList(
      h4(style = "margin-top:0", "Panel", lt, span(style = "font-size:12px;color:#888", p$id)), many,
      radioButtons("fig_kind", NULL, c("Plot" = "plot", "Statistic per file" = "stat"), p$kind, inline = TRUE),
      selectInput("fig_pop", "Population", lay_pops(), p$pop),
      selectInput("fig_xa", "X (statistic: the marker for MFI)", ax, p$xa),
      conditionalPanel("input.fig_kind == 'plot'",
        selectInput("fig_ya", "Y", c(ax, "Histogram of X" = HIST), p$ya),
        selectInput("fig_sample", "Events from", tc, smp)),
      conditionalPanel(sprintf("input.fig_kind == 'plot' && input.fig_ya != '%s'", HIST),
        selectInput("fig_type", "Plot as", FIG_TYPES, p$type), checkboxInput("fig_gates", "Show gates and %", p$gates),
        actionLink("fig_typeall", "Use this plot type for every plot in the figure")),
      conditionalPanel(hist_on,
        strong("Histograms"), layer(list(pop = p$pop, sample = p$sample, col = p$col), 0), lapply(seq_along(p$layers), function(i) layer(p$layers[[i]], i)),
        div(style = "display:flex;gap:6px;align-items:end", selectInput("fig_lsample", "Add this population from", tc, width = 230),
            div(style = "margin-bottom:15px", actionButton("fig_ladd", "+ Overlay"))),
        radioButtons("fig_norm", "Y axis", c("% of max (normalised to mode)" = "mode", "Events" = "count"), p$norm),
        checkboxInput("fig_offset", "Offset: stack the histograms (first on top)", p$offset)),
      conditionalPanel("input.fig_kind == 'stat'",
        radioButtons("fig_stat", NULL, c("% of parent" = "freq", "Median (MFI) of X, raw" = "mfi"), p$stat),
        helpText("One point per stained file, from its 50,000-event subsample; Run (Gate tab) gives the exact numbers.")),
      textInput("fig_title", "Title (blank = automatic)", p$title),
      div(style = "display:flex;gap:6px", numericInput("fig_w", "Width (mm)", p$w, 20, 297, 5, width = 110),
          numericInput("fig_h", "Height (mm)", p$h, 20, 297, 5, width = 110), numericInput("fig_pgno", "Page", pg_of(p), 1, NA, 1, width = 80)),
      conditionalPanel("input.fig_kind == 'plot'",
        strong("Axis ranges (raw intensity)"), helpText(style = "margin-top:0", "Blank = automatic, or the range set for that marker in the Gate tab."),
        rng("x", p$xr), conditionalPanel(sprintf("input.fig_ya != '%s'", HIST), rng("y", p$yr)),
        actionButton("fig_rset", "Apply ranges"), actionButton("fig_rauto", "Automatic")),
      btns)
  })
  # editor fields -> the selected panel (a re-drawn editor sends the panel's own values back: no change)
  fig_bind <- function(id, field, r = reactive(input[[id]])) { force(id); force(field); force(r)
    observeEvent(r(), { p <- sel_panel(); req(p); v <- r(); if (field == "sample") v <- sample_of(v)
      if (field %in% c("w", "h", "tsize", "page")) { req(is.numeric(v), is.finite(v)); v <- switch(field, tsize = min(36, max(4, v)), page = max(1, round(v)), max(20, v)) }
      if (field == "page" && pg_of(p) == v) return()
      if (field == "text") { v <- trimws(v); req(nzchar(v)) }
      if (!identical(p[[field]], v)) { s <- fig_size(cur_fig())
        mod_panel(sel_ids(p), function(q) { if (field == "pop" && identical(q$title, q$pop)) { q$title <- ""; q$rowlab <- TRUE }   # a title that was just the population follows it (no file added)
          q[[field]] <- v; fig_clamp(if (q$kind == "text") fig_fit(q) else q, s) }) } }, ignoreInit = TRUE) }
  for (f in c("kind", "pop", "xa", "ya", "sample", "type", "gates", "norm", "offset", "stat", "bold", "vert")) fig_bind(paste0("fig_", f), f)
  fig_bind("fig_pgno", "page", debounce(reactive(input$fig_pgno), 600))
  for (f in c("title", "w", "h", "text", "tsize")) local({ id <- paste0("fig_", f); fig_bind(id, f, debounce(reactive(input[[id]]), 600)) })
  observeEvent(input$fig_typeall, { p <- sel_panel(); req(p)
    mod_fig(function(F) { F$panels <- lapply(F$panels, function(q) { if (q$kind == "plot" && q$ya != HIST) q$type <- p$type; q }); F }) })
  observeEvent(input$fig_rset, { p <- sel_panel(); req(p)
    r <- function(a) { v <- c(input[[paste0("fig_", a, "min")]], input[[paste0("fig_", a, "max")]]); v <- as.numeric(v)
      if (length(v) < 2 || all(is.na(v))) NULL else if (anyNA(v) || v[1] >= v[2]) FALSE else v }
    rx <- r("x"); ry <- if (p$ya != HIST) r("y")
    if (isFALSE(rx) || isFALSE(ry)) return(showNotification("Range: two numbers, minimum below maximum (raw intensity, as on the axis), or both blank.", type = "error"))
    mod_panel(sel_ids(p), function(q) { q["xr"] <- list(rx); if (q$ya != HIST) q["yr"] <- list(ry); q }) })
  observeEvent(input$fig_rauto, { p <- sel_panel(); req(p); mod_panel(sel_ids(p), function(p) { p["xr"] <- list(NULL); p["yr"] <- list(NULL); p }); g$finsp <- g$finsp + 1 })
  observeEvent(input$fig_lcol, { l <- input$fig_lcol; req(g$fsel)
    mod_panel(g$fsel, function(p) { if (l$i == 0) p$col <- l$col else p$layers[[l$i]]$col <- l$col; p }) })
  observeEvent(input$fig_lrm, { req(g$fsel); mod_panel(g$fsel, function(p) { p$layers <- p$layers[-input$fig_lrm]; p }); g$finsp <- g$finsp + 1 })
  observeEvent(input$fig_ladd, { p <- sel_panel(); req(p, input$fig_lsample); fig_layer(p$id, list(list(pop = p$pop, sample = sample_of(input$fig_lsample)))) })

  # ---- gating-strategy figure: made from the tree by strategy_spec, then an ordinary figure (edit, move, export). It
  # remembers the tree it was made from (gs_key): when the tree changes, a rebuild is offered, never done unasked ----
  gs_pre <- function() { p <- Filter(function(p) !is.null(g$st$gates[[PRE_POPS[[p]][1]]]), names(PRE_POPS)); setNames(lapply(p, pre_axes), p) }
  gs_spec <- function() strategy_spec(g$st$tree, gs_pre())
  gs_key <- function(sp = gs_spec()) paste(sp$pop, sp$xa, sp$ya, sep = "|", collapse = ";")
  gs_k <- function() which(vapply(g$st$figs, function(F) identical(F$auto, "strategy"), TRUE))[1]   # NA: none yet
  gs_fig <- function(name) { sp <- gs_spec(); F <- fig0(name); F$auto <- "strategy"; F$gs_key <- gs_key(sp); F$npages <- max(1, sp$page)
    ps <- lapply(seq_len(nrow(sp)), function(i) { r <- sp[i, ]
      modifyList(fig_panel(r$pop, r$xa, r$ya), list(id = paste0("p", i), x = r$x, y = r$y, w = r$w, h = r$h, page = r$page, title = if (r$heading != r$pop) r$heading else "")) })
    labs <- lapply(seq_len(F$npages), function(k) { l <- fig_label(if (k == 1) "Gating strategy (concatenated sample)" else "Gating strategy (continued)", GS_X0, 8)
      l$tsize <- 9; l$bold <- TRUE; l <- fig_fit(l); l$page <- k; l$id <- paste0("p", nrow(sp) + k); l })
    F$panels <- c(ps, labs); F }
  gs_build <- function(rebuild = FALSE) { req(g$st); fs <- g$st$figs; k <- gs_k()
    if (!is.na(k) && !rebuild) { g$fname <- fs[[k]]$name; return(invisible()) }   # already made: show it
    nm <- if (!is.na(k)) fs[[k]]$name else { nm <- GS_NAME; n <- fig_names(); while (nm %in% n) nm <- paste0(nm, "+"); nm }
    F <- gs_fig(nm)
    if (!is.na(k)) { undo[[nm]] <- head(c(list(fs[[k]]), undo[[nm]]), 30); fs[[k]] <- F } else fs <- c(fs, list(F))
    mod_st(function(st) { st$figs <- fs; st$gs_made <- TRUE; st }); g$fname <- nm; fpage(1); fsel(NULL)
    showNotification(sprintf("%s: %d plots on %d A4 page(s), concatenated sample. Edit it like any figure%s.", nm, sum(vapply(F$panels, `[[`, "", "kind") == "plot"),
                             F$npages, if (rebuild) " (⌘Z undoes the rebuild)" else ""), duration = 10) }
  observeEvent(input$fig_gsbuild, gs_build())
  observeEvent(input$fig_gsre, { req(g$st); if (is.na(gs_k())) gs_build() else gs_build(rebuild = TRUE) })
  observeEvent(input$fig_gsre2, gs_build(rebuild = TRUE))
  observeEvent(list(input$main_tab, g$loaded), {   # first visit with a tree: made once per strategy (a deleted one stays deleted)
    req(g$st, identical(input$main_tab, FIG_TAB)); if (nrow(g$st$tree) && is.na(gs_k()) && !isTRUE(g$st$gs_made)) gs_build() }, priority = -1)
  output$fig_gsnote <- renderUI({ req(g$st); k <- gs_k(); req(!is.na(k), !identical(g$st$figs[[k]]$gs_key, gs_key()))
    div(class = "alert alert-warning", style = "padding:6px 10px;display:flex;gap:10px;align-items:center;flex-wrap:wrap",
        span(strong("Gating tree changed"), sprintf(" (populations or their axes) since '%s' was made. Rebuild gating-strategy figure? Your edits to it are replaced (⌘Z undoes).",
                                                    g$st$figs[[k]]$name)),
        actionButton("fig_gsre2", "Rebuild", class = "btn-warning btn-sm")) })

  # ---- export: the page as shown, one panel per region (par(fig)); PDF is vector apart from the dots (300 ppi) ----
  fig_export <- function(ext) {
    req(g$st); F <- cur_fig(); if (!length(F$panels)) return(showNotification("The figure is empty.", type = "warning"))
    s <- fig_size(F); lt <- fig_letters(F); np <- fig_npages(F)
    out <- strat_out(g$dir, g$st)
    f <- output_path(out, paste0(gsub("[^A-Za-z0-9_-]", "_", F$name), ext))
    stage <- private_dir(out, ".pear-figure-")
    on.exit(unlink(stage, recursive = TRUE))
    tmp <- file.path(stage, "page")   # PNG pages drawn as <tmp>_p1.png ... then copied: ragg reads the file name as a format (%d = page)
    if (ext == ".pdf") pdf(dev_file(file.path(stage, basename(f))), s[1] / 25.4, s[2] / 25.4, pointsize = FIG_PT, useDingbats = FALSE)   # a % in the folder: %%
    else ragg::agg_png(paste0(dev_file(tmp), "_p%d.png"), s[1], s[2], units = "mm", res = 600, pointsize = FIG_PT)
    device <- dev.cur()
    on.exit(if (device %in% dev.list()) dev.off(device), add = TRUE)
    withProgress(message = paste("Writing", basename(f)), value = 0, {
      for (pg in seq_len(np)) { par(fig = c(0, 1, 0, 1), mar = rep(0, 4)); plot.new()   # a new page
      for (k in on_page(F, pg)) { p <- fig_clamp(F$panels[[k]], s); incProgress(1 / length(F$panels))
        par(fig = c(p$x / s[1], (p$x + p$w) / s[1], 1 - (p$y + p$h) / s[2], 1 - p$y / s[2]), new = TRUE)
        tryCatch(fig_draw(p, lt[k], as.numeric(F$dot %||% "0.5"), ppi = if (ext == ".pdf") 300),
                 error = function(e) stop(sprintf("Panel %s: %s", lt[k], conditionMessage(e)), call. = FALSE)) } }
    })
    dev.off(device)
    if (ext == ".png") {
      fs <- if (np > 1) sub("[.]png$", sprintf("_p%d.png", seq_len(np)), f) else f
      fs <- vapply(basename(fs), function(name) output_path(out, name), "")
      for (i in seq_along(fs)) atomic_write(fs[i], function(to) {
        if (!file.copy(sprintf("%s_p%d.png", tmp, i), to)) stop("Could not save figure page ", i)
      })
      f <- fs[1]
    } else atomic_write(f, function(to) {
      if (!file.copy(file.path(stage, basename(f)), to)) stop("Could not save PDF.")
    })
    if (!isTRUE(getOption("pear.no_open"))) system2("/usr/bin/open", shQuote(f), wait = FALSE)   # option: tests, headless
    showNotification(paste("Saved", f), duration = 15)
  }
  export <- function(ext) tryCatch(fig_export(ext), error = function(e) {
    if (!inherits(e, "shiny.silent.error")) showNotification(conditionMessage(e), type = "error", duration = NULL)
  })
  observeEvent(input$fig_pdf, export(".pdf"))
  observeEvent(input$fig_png, export(".png"))
}
