# Security

Please report security problems **privately**: on this repository's **Security** tab, click
**Report a vulnerability**. Do not open a public issue. We aim to reply within two weeks.

Pear is a single-user desktop app. It serves only on 127.0.0.1, accepts requests only from its own window, and
loads saved state files only if they hold plain data. Files in the plugins folder are run as R code, so only add
plugins, and only open experiment folders, from people you trust.

Never attach patient data or FCS files to an issue or a report.
