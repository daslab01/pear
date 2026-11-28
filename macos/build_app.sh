#!/bin/sh
# Builds Pear.app from this repository:  sh macos/build_app.sh  [output folder, default: dist]  [version]
# Makes dist/Pear.app (runs on Apple silicon and Intel Macs) and dist/Pear-<version>-macOS.zip for a release.
# Needs the Xcode Command Line Tools (xcode-select --install). The app is ad-hoc signed, not notarised by Apple:
# see "Install" in README.md for how to open it the first time.
set -eu
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=${1:-"$ROOT/dist"}
VERSION=${2:-$(date +%Y.%m.%d)}
APP="$OUT/Pear.app"
TMP=$(mktemp -d)

rm -rf "$APP" "$OUT"/Pear-*-macOS.zip
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
for arch in arm64 x86_64; do
  swiftc -O -swift-version 5 -target "$arch-apple-macos13.0" -framework Cocoa -framework WebKit \
    -o "$TMP/Pear-$arch" "$ROOT/macos/launcher/main.swift"
done
lipo -create -output "$APP/Contents/MacOS/Pear" "$TMP/Pear-arm64" "$TMP/Pear-x86_64"
rm -rf "$TMP"
cp -R "$ROOT/app" "$APP/Contents/Resources/app"
cp "$ROOT/macos/launch.R" "$APP/Contents/Resources/launch.R"
cp "$ROOT/macos/icon/AppIcon.icns" "$APP/Contents/Resources/AppIcon.icns"
cp "$ROOT/LICENSE" "$APP/Contents/Resources/LICENSE"
sed "s/__VERSION__/$VERSION/g" "$ROOT/macos/Info.plist" > "$APP/Contents/Info.plist"
# Never ship lab data or caches
find "$APP/Contents/Resources/app" \( -name '*.rds' -o -name '*.fcs' -o -name '*.FCS' -o -name '.DS_Store' \) -delete
codesign --force --deep --options runtime -s - "$APP"
codesign --verify --deep --strict "$APP"
# ditto keeps the bundle's signature and permissions intact inside the zip
( cd "$OUT" && ditto -c -k --keepParent Pear.app "Pear-$VERSION-macOS.zip" )
echo "Built $APP and $OUT/Pear-$VERSION-macOS.zip ($VERSION; $(lipo -archs "$APP/Contents/MacOS/Pear"))"
