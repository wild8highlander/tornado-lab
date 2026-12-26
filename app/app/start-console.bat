@echo off
rem Serve the built console and open it in the browser.
cd /d "%~dp0"
python start-console.py %*
