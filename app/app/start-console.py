#!/usr/bin/env python3
"""
Serve the built console and open it in the browser.

The production bundle is a modern ES-module app with a module worker, so it
has to be served over HTTP -- browsers refuse module scripts and workers on
file:// pages. This script picks a free port, serves app/dist and opens the
console.

    python3 start-console.py            # the built bundle
    python3 start-console.py --port 9000
"""
import http.server
import os
import socket
import sys
import threading
import webbrowser

HERE = os.path.dirname(os.path.abspath(__file__))
DIST = os.path.join(HERE, "dist")


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=DIST, **kwargs)

    def end_headers(self):
        # the console is a research tool: never serve a stale bundle
        self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def log_message(self, *args):
        pass


def free_port(preferred: int) -> int:
    for port in range(preferred, preferred + 40):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
            try:
                sock.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    return 0


def main() -> int:
    if not os.path.isdir(DIST):
        print("The bundle is missing. Build it first:  cd app && npm run build", file=sys.stderr)
        return 1
    port = 8765
    if "--port" in sys.argv:
        try:
            port = int(sys.argv[sys.argv.index("--port") + 1])
        except (IndexError, ValueError):
            pass
    port = free_port(port)
    url = "http://127.0.0.1:%d/" % port
    server = http.server.ThreadingHTTPServer(("127.0.0.1", port), Handler)
    print("Tornado Lab console: %s" % url)
    print("Ctrl+C stops the server.")
    threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
