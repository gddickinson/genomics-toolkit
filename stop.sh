#!/usr/bin/env bash
# Stop the web app started from this folder.
exec "$(dirname "$0")/app.sh" stop "$@"
