# Mac app

- Build: `sh macos/build_app.sh` → `dist/Pear.app` and a release zip (needs `xcode-select --install`)
- `launcher/main.swift`: the window; starts R, shows the app, opens web links in your browser, stops R on quit
- `launch.R`: installs R packages into `~/Library/Application Support/Pear` on first start, then runs the app
- `icon/`: app icon (`icon.svg` is the source)
- Not notarised by Apple: first open needs **Open Anyway** (System Settings › Privacy & Security)
