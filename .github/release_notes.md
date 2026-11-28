## Download and install (macOS 13 or later, Apple silicon or Intel)

1. **Install R** (4.4 or newer) from [cran.r-project.org/bin/macosx](https://cran.r-project.org/bin/macosx/), choosing the build for your Mac (Apple silicon or Intel).
2. **Install the Xcode Command Line Tools**: open Terminal and run `xcode-select --install`. Pear needs them once, to build AutoSpectral.
3. **Download `Pear-…-macOS.zip`** below, double-click it, and drag **Pear** into your Applications folder.
4. **Open it the first time.** Pear is not notarised by Apple, so macOS will say it can't check it:
   - Double-click Pear, then click **Done** (or **OK**) on the warning.
   - Open **System Settings › Privacy & Security**, scroll down to the message about Pear, and click **Open Anyway**. Confirm with your password.
   - After that, Pear opens normally.
5. **First start takes a few minutes**: Pear installs the R packages it needs into `~/Library/Application Support/Pear`. Later starts take seconds.

How to use it: see [app/README.md](https://github.com/daslab01/pear/blob/main/app/README.md).

Pear reads only the experiment folders you open and serves on this computer only (127.0.0.1). It goes online only to download R packages (CRAN, Bioconductor, GitHub) on first start; your data never leaves your Mac.
Free software under the GNU AGPL v3. Developed by Abhi Das and Max Sewell, Das lab, UCL.
