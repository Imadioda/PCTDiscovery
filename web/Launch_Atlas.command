#!/bin/bash
# Double-click on macOS, or run: bash web/Launch_Atlas.command
set -eu
cd "$(dirname "$0")"
exec python3 - <<'PY'
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import os, threading, webbrowser
from pathlib import Path
root=Path("dist").resolve()
if not (root/"index.html").is_file(): raise SystemExit("Missing web/dist. From web/ run: npm ci && npm run build")
with ThreadingHTTPServer(("127.0.0.1",0),partial(SimpleHTTPRequestHandler,directory=str(root))) as server:
    url=f"http://127.0.0.1:{server.server_port}/"
    print(f"PCT Discovery · Open {url}\nKeep this terminal open. Press Ctrl-C to stop.", flush=True)
    threading.Timer(.3,lambda:webbrowser.open(url)).start()
    try: server.serve_forever()
    except KeyboardInterrupt: pass
PY
