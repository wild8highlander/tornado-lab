#!/usr/bin/env bash
# Tornado master equation lab v3 -- double-click / run launcher (opens the menu)
cd "$(dirname "$0")"
exec python3 master_equation.py "$@"
