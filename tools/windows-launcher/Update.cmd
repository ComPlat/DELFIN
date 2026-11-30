@echo off
setlocal
cd /d "%~dp0"
rem Updates an installed DELFIN app with this package. The same checks and
rem steps as Install.cmd: the package is checked, only the program files are
rem replaced; saved connections, keys and settings stay as they are.
if not exist "%LOCALAPPDATA%\DELFIN Launcher\DELFIN.ps1" goto notinstalled
echo DELFIN - update
echo.
call "%~dp0Install.cmd"
exit /b %errorlevel%
:notinstalled
echo DELFIN is not installed on this PC yet.
echo Double-click Install.cmd instead: it installs it.
pause
exit /b 1
