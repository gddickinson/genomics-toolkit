#!/usr/bin/env bash
# Start the web app in the background and open it in the browser (first use sets up .venv). Options: --port N
exec "$(dirname "$0")/app.sh" start --open "$@"
