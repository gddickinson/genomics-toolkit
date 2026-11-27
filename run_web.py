"""Start the Genomics & Variant Analysis Toolkit web app on http://127.0.0.1:8274 (local only).

Usage: python run_web.py [--port 8274] [--reload] [--host 127.0.0.1]
(--host 0.0.0.0 only inside a container, where the port is published to this computer.)
"""
import argparse

import uvicorn


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--port", type=int, default=8274)
    ap.add_argument("--reload", action="store_true")
    ap.add_argument("--host", default="127.0.0.1")
    a = ap.parse_args()
    uvicorn.run("genokit.web.app:app", host=a.host, port=a.port, reload=a.reload)


if __name__ == "__main__":
    main()
