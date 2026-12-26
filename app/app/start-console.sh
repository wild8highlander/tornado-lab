#!/bin/sh
# Serve the built console and open it in the browser.
cd "$(dirname "$0")" || exit 1
exec python3 start-console.py "$@"
