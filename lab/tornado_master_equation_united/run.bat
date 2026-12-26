@echo off
rem Tornado master equation lab v3 -- double-click launcher (opens the menu)
cd /d "%~dp0"
python master_equation.py %*
pause
