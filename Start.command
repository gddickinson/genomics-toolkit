#!/usr/bin/env bash
# macOS: double-click in Finder to start this project's web app and open it in the browser.
# The first start may take a minute (it sets up .venv). The app keeps running after this window closes.
cd "$(dirname "$0")" || exit 1
if ./app.sh start --open; then
  echo; echo "You can close this window. To stop the app, double-click Stop.command."
else
  echo; read -r -p "Something went wrong (see above). Press Return to close."
fi
