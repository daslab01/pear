# Pear

A desktop app for spectral flow cytometry on the Cytek Aurora, built by the Das lab at UCL for our own
studies: unmixing raw SpectroFlo experiments with [AutoSpectral](https://github.com/DrCytometer/AutoSpectral),
gating cohorts run in batches (study › batch › file gates), comparison with SpectroFlo's own unmixing, and
publication figures, including an automatic A4 gating-strategy figure.

Pear is bespoke to our workflow. For a general-purpose, open-source spectral cytometry app, see
[Honeychrome](https://honeychrome.cytkit.com/).

## Install (macOS)

**Download the latest version from [Releases](https://github.com/daslab01/pear/releases/latest)**
(`Pear-<version>-macOS.zip`, Apple silicon and Intel, macOS 13+). The release page has step-by-step install
instructions. In short:

1. Install R ≥ 4.4 from [cran.r-project.org](https://cran.r-project.org/bin/macosx/) and the Xcode Command
   Line Tools (`xcode-select --install`).
2. Unzip Pear and drag it to Applications. The first time, macOS blocks it (it is not notarised by Apple):
   open System Settings › Privacy & Security and click **Open Anyway**.
3. The first start installs the R packages Pear needs (a few minutes).

Build it yourself instead: `sh macos/build_app.sh` makes `dist/Pear.app`. Or run it from R:
`shiny::runApp("app", launch.browser = TRUE)`.

**Making a new release** (maintainers): update the code, check the tests pass, then
`git tag v2026.12.01 && git push origin v2026.12.01`. GitHub builds the app and publishes the release by itself.

How to use every step: [`app/README.md`](app/README.md).

## Tests

```
Rscript tests/testthat.R
```

They run on every push (GitHub Actions). Tests use synthetic FCS files only; no patient data is ever
committed (see `.gitignore`).

## Security

Pear is a single-user desktop app. It serves only on 127.0.0.1 and refuses requests from other web origins.
Saved state files are loaded only if they contain plain data. Only open experiment folders and plugins from
people you trust: files in the plugins folder are run as R code. Please report security problems privately to
the maintainers rather than in a public issue.

## Credits and licence

Developed by Abhi Das and Max Sewell (Das lab, UCL). Unmixing uses AutoSpectral and AutoSpectralRcpp by
Oliver Burton and the Adrian Liston lab.

Copyright (C) 2026 Abhi Das and Max Sewell. Free software under the
[GNU Affero General Public License v3.0](LICENSE), the same licence as AutoSpectral.
