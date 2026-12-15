@echo off
setlocal
set "resume="
if /i "%~1"=="/resume" set "resume=/resume"
if not exist "%~dp0Build-GPJ.js" goto fallback
if not exist "%SystemRoot%\System32\cscript.exe" goto fallback
"%SystemRoot%\System32\cscript.exe" //nologo //E:JScript "%~dp0Build-GPJ.js" %resume%
goto done
:fallback
powershell.exe -NoProfile -STA -ExecutionPolicy RemoteSigned -File "%~dp0grapher-worker.ps1" -LocalBuild
:done
set "rc=%ERRORLEVEL%"
if not "%rc%"=="0" echo Check the error above and Build-GPJ.log. Use Build-GPJ-PowerShell.cmd for the alternate method.
pause
exit /b %rc%
