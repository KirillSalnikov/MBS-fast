@echo off
setlocal
powershell.exe -NoProfile -STA -ExecutionPolicy RemoteSigned -File "%~dp0grapher-worker.ps1" -LocalBuild
set "rc=%ERRORLEVEL%"
pause
exit /b %rc%
