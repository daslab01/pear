# Pear

Spectral flow cytometry for the Cytek Aurora, made by the Das lab (UCL).

- **1. Unmix** (optional): raw SpectroFlo experiments, with [AutoSpectral](https://github.com/DrCytometer/AutoSpectral)
- **2. Gate**: single experiments or whole cohorts in batches
- **3. Figures**: A4 figures, including an automatic gating-strategy page

## Install (macOS 13+)

- Install [R](https://cran.r-project.org/bin/macosx/) (4.4 or newer)
- In Terminal: `xcode-select --install`
- Download Pear from [Releases](https://github.com/daslab01/pear/releases/latest), unzip, drag to Applications
- First open: System Settings › Privacy & Security › **Open Anyway**
- First start installs R packages (a few minutes)

## Use

- How each step works: [app/README.md](app/README.md)
- Reopen the last workspace from Gate, or choose **Save workspace copy…** to keep an independent analysis in a named folder. Include the referenced FCS folders when sharing or archiving.

## For developers

- Run from R: `shiny::runApp("app")`
- Tests: `Rscript tests/testthat.R` (run on every push)
- Build the Mac app: `sh macos/build_app.sh`
- Release: `git tag vX.Y.Z && git push origin vX.Y.Z` (GitHub builds and publishes it)

## Credits

- Abhi Das and Max Sewell, Das lab, UCL
- Unmixing: AutoSpectral and AutoSpectralRcpp, Oliver Burton and the Adrian Liston lab
- Licence: [GNU AGPL v3](LICENSE)
- Security: see [SECURITY.md](SECURITY.md)
