#!/usr/bin/env bash
# Genomics & Variant Analysis Toolkit (genokit): start and stop the local web app (macOS and Linux).
#   ./app.sh start [--open] [--port N]   start in the background (log: .run/web.log); nothing happens if already running
#   ./app.sh stop                        stop it (also one started by the Project Hub from this folder)
#   ./app.sh status                      is it running, and where
#   ./app.sh restart [--open] [--port N]
# Shortcuts: ./start.sh (start and open the browser), ./stop.sh. Python: $PYTHON, else ./.venv, else python3 if it has
# the packages in requirements-web.txt; otherwise the first start creates ./.venv and installs them there.
# Windows, or to run in this terminal: python run_web.py
cd "$(dirname "$0")" || exit 1
HERE="$(pwd -P)"
NAME="Genomics & Variant Analysis Toolkit (genokit)"
PORT=8274
RUN=.run
PIDFILE="$RUN/web.pid"
LOG="$RUN/web.log"
CHECK="import genokit.web.app"
cmd="${1:-}"; shift || true
OPEN=0
PORT_GIVEN=0
while [ $# -gt 0 ]; do
  case "$1" in
    --open) OPEN=1 ;;
    --port) PORT="$2"; PORT_GIVEN=1; shift ;;
    --port=*) PORT="${1#--port=}"; PORT_GIVEN=1 ;;
    *) echo "unknown option: $1"; exit 2 ;;
  esac
  shift
done
# stop/status/restart use the port of the last start unless --port is given
[ $PORT_GIVEN = 0 ] && [ "$cmd" != start ] && [ -f "$RUN/web.port" ] && PORT="$(cat "$RUN/web.port")"
URL="http://127.0.0.1:$PORT/"

pick_python() {
  for p in "${PYTHON:-}" .venv/bin/python; do
    [ -n "$p" ] && [ -x "$p" ] && "$p" -c "$CHECK" 2>/dev/null && { echo "$p"; return 0; }
  done
  command -v python3 >/dev/null && python3 -c "$CHECK" 2>/dev/null && { echo python3; return 0; }
  return 1
}

install_venv() {
  local base=""
  for p in python3.12 python3.13 python3; do command -v "$p" >/dev/null && { base="$p"; break; }; done
  [ -n "$base" ] || { echo "No python3 found. Install Python 3.12+ and try again." >&2; return 1; }
  echo "First start: creating .venv with $base and installing requirements-web.txt (a few minutes)..." >&2
  "$base" -m venv .venv && .venv/bin/python -m pip install -q --upgrade pip &&
    .venv/bin/python -m pip install -q -r requirements-web.txt || {
      echo "Install failed. Use Python 3.12+, or set PYTHON=/path/to/python that has requirements-web.txt." >&2; return 1; }
  echo .venv/bin/python
}

# PIDs listening on our port whose working folder is this project (so we never stop someone else's server).
our_pids() {
  local pid
  for pid in $(lsof -nP -t -iTCP:"$PORT" -sTCP:LISTEN 2>/dev/null); do
    [ "$(lsof -a -p "$pid" -d cwd -Fn 2>/dev/null | sed -n 's/^n//p')" = "$HERE" ] && echo "$pid"
  done
  if [ -f "$PIDFILE" ]; then
    pid="$(cat "$PIDFILE")"
    kill -0 "$pid" 2>/dev/null && echo "$pid"
  fi
}

running() { [ -n "$(our_pids | sort -u)" ]; }

port_taken() { [ -n "$(lsof -nP -t -iTCP:"$PORT" -sTCP:LISTEN 2>/dev/null)" ]; }

open_url() {
  if command -v open >/dev/null; then open "$URL"; elif command -v xdg-open >/dev/null; then xdg-open "$URL" >/dev/null 2>&1; fi
}

do_start() {
  if running; then
    echo "$NAME is already running: $URL"
    [ $OPEN = 1 ] && open_url
    return 0
  fi
  if port_taken; then
    echo "Port $PORT is in use by another program. Try: ./app.sh start --port $((PORT + 100))" >&2
    return 1
  fi
  local py
  py="$(pick_python)" || py="$(install_venv)" || return 1
  mkdir -p "$RUN"
  nohup "$py" -u run_web.py --port "$PORT" >"$LOG" 2>&1 &
  echo $! >"$PIDFILE"
  echo "$PORT" >"$RUN/web.port"
  local i
  for i in $(seq 1 60); do
    if curl -sf -o /dev/null "${URL}api/info"; then
      echo "$NAME is running: $URL   (stop: ./stop.sh, log: $LOG)"
      [ $OPEN = 1 ] && open_url
      return 0
    fi
    kill -0 "$(cat "$PIDFILE")" 2>/dev/null || break
    sleep 0.5
  done
  echo "$NAME did not start. Last lines of $LOG:" >&2
  tail -15 "$LOG" >&2
  do_stop >/dev/null
  return 1
}

do_stop() {
  local pids pid
  pids="$(our_pids | sort -u)"
  if [ -z "$pids" ]; then
    rm -f "$PIDFILE"
    echo "$NAME is not running."
    return 0
  fi
  for pid in $pids; do pkill -TERM -P "$pid" 2>/dev/null; kill -TERM "$pid" 2>/dev/null; done
  for _ in $(seq 1 20); do running || break; sleep 0.25; done
  for pid in $(our_pids | sort -u); do kill -KILL "$pid" 2>/dev/null; done
  rm -f "$PIDFILE" "$RUN/web.port"
  echo "$NAME stopped."
}

do_status() {
  if running; then echo "$NAME is running: $URL (pid $(our_pids | sort -u | xargs))"
  else echo "$NAME is not running (port $PORT)."; return 3; fi
}

case "$cmd" in
  start) do_start ;;
  stop) do_stop ;;
  status) do_status ;;
  restart) do_stop >/dev/null; do_start ;;
  *) sed -n 2,9p "$0"; exit 2 ;;
esac
