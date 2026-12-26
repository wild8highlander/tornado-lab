#!/usr/bin/env bash
# Tor - LAB -- double-click / run launcher (opens the interactive menu)
cd "$(dirname "$0")"
if [ -f tor_lab_cli.py ]; then
  exec python3 tor_lab_cli.py "$@"
fi
# fallback: the physics core alone (original menu)
exec python3 master_equation.py "$@"
