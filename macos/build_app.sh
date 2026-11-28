#!/bin/sh
# Builds Pear.app from this repository:  sh macos/build_app.sh  [output folder, default: dist]
# Needs the Xcode Command Line Tools (xcode-select --install). The app is ad-hoc signed: on another Mac,
# right-click › Open the first time (it is not notarised by Apple).
set -eu
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=${1:-"$ROOT/dist"}
APP="$OUT/Pear.app"
VERSION=$(date +%Y.%m.%d)

rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
swiftc -O -swift-version 5 -target "$(uname -m)-apple-macos13.0" \
  -framework Cocoa -framework WebKit \
  -o "$APP/Contents/MacOS/Pear" "$ROOT/macos/launcher/main.swift"
cp -R "$ROOT/app" "$APP/Contents/Resources/app"
cp "$ROOT/macos/launch.R" "$APP/Contents/Resources/launch.R"
cp "$ROOT/macos/icon/AppIcon.icns" "$APP/Contents/Resources/AppIcon.icns"
sed "s/__VERSION__/$VERSION/g" "$ROOT/macos/Info.plist" > "$APP/Contents/Info.plist"
# Files the app should never ship (lab data, caches)
find "$APP/Contents/Resources/app" \( -name '*.rds' -o -name '*.fcs' -o -name '.DS_Store' \) -delete
codesign --force --deep --options runtime -s - "$APP"
codesign --verify --deep --strict "$APP"
echo "Built $APP ($VERSION)"
