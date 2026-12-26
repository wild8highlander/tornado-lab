@echo off
rem Tor - LAB -- double-click launcher (opens the interactive menu)
cd /d "%~dp0"
if exist tor_lab_cli.py (
  python tor_lab_cli.py %*
) else (
  python master_equation.py %*
)
pause
