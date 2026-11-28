# Building the Pear macOS app

```
sh macos/build_app.sh          # -> dist/Pear.app
```

Needs the Xcode Command Line Tools (`xcode-select --install`) and, to run, R ≥ 4.4 from
[cran.r-project.org](https://cran.r-project.org/bin/macosx/).

- `launcher/main.swift`: the window. It starts `launch.R` with Rscript (looked for only in
  `/Library/Frameworks/R.framework`, `/opt/homebrew/bin` and `/usr/local/bin`), waits for Shiny's
  `Listening on http://127.0.0.1:<port>` line and shows that page. The window never loads any other address:
  web links open in your browser. Quitting the app stops R.
- `launch.R`: installs missing R packages into `~/Library/Application Support/Pear/library` on first start
  (never touching the system R library), copies the bundled templates, then serves the app on 127.0.0.1.
  AutoSpectral and AutoSpectralRcpp are pinned to tested commits.
- `Info.plist`, `icon/`: bundle metadata and the icon (`icon/icon.svg` is the source; `make_variants.R` draws
  the alternatives).

The app is ad-hoc signed, not notarised by Apple, so on another Mac open it the first time with right-click ›
Open. Data from earlier builds (`~/Library/Application Support/Das_lab_spectral`) is copied, not moved, to the
`Pear` folder on first start.
