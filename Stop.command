#!/usr/bin/env bash
# macOS: double-click in Finder to stop this project's web app.
cd "$(dirname "$0")" || exit 1
./app.sh stop
echo; echo "You can close this window."
