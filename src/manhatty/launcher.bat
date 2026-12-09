@echo off
rem manhatty launcher: opens this site with saving of notes and highlights on (a small helper on this computer only).
rem Needs Python and manhatty: asks before installing either; updates manhatty when the copy in this folder is newer.
rem Close this window to stop the helper.
setlocal
title manhatty
cd /d "%~dp0"
set "SITE=%~dp0."
set "PY="
set "WHL="
set "STAMP="
for %%W in ("%~dp0shared\install\manhatty-*.whl") do (set "WHL=%%~fW" & set "STAMP=%%~zW %%~tW")
set "MARK=%LOCALAPPDATA%\manhatty\installed.txt"

rem ---- 1. Python (MANHATTY_PYTHON: a given python.exe)
if defined MANHATTY_PYTHON set "PY="%MANHATTY_PYTHON%""
if defined PY goto have_python
py -3 -c "import sys" >nul 2>&1 && set "PY=py -3"
if not defined PY python -c "import sys" >nul 2>&1 && set "PY=python"
if defined PY goto have_python
echo.
echo  Python is not installed on this computer. manhatty needs it to save notes.
echo.
choice /c YN /m " Install Python now (from Microsoft winget, for this user only)"
if errorlevel 2 goto readonly
winget install -e --id Python.Python.3.12 --scope user --accept-package-agreements --accept-source-agreements
rem this window does not see the new PATH yet: look for the per-user install
for /d %%D in ("%LOCALAPPDATA%\Programs\Python\Python3*") do if exist "%%D\python.exe" set "PY="%%D\python.exe""
if not defined PY goto failed

:have_python
rem ---- 2. manhatty: installed? then update it if the copy in this folder changed; else ask to install
%PY% -c "import manhatty.notes" >nul 2>&1 && goto update
echo.
echo  manhatty is not installed. It runs the small helper that saves notes.
echo.
choice /c YN /m " Install manhatty now (with pip)"
if errorlevel 2 goto readonly
if defined WHL goto install_whl
%PY% -m pip install --disable-pip-version-check "git+https://github.com/AlsammanAlsamman/manhatty.git"
goto installed
:install_whl
%PY% -m pip install --disable-pip-version-check "%WHL%"
:installed
%PY% -c "import manhatty.notes" >nul 2>&1 || goto failed
goto mark

:update
if not defined WHL goto run
set "LAST="
if exist "%MARK%" set /p LAST=<"%MARK%"
if "%LAST%"=="%STAMP%" goto run
echo  Updating manhatty from this folder...
%PY% -m pip install --no-deps --force-reinstall --quiet --disable-pip-version-check "%WHL%"

:mark
if not defined WHL goto run
if not exist "%LOCALAPPDATA%\manhatty" mkdir "%LOCALAPPDATA%\manhatty"
>"%MARK%" echo %STAMP%

:run
rem ---- 3. open the site; notes are saved in shared\notes\ of this folder
echo.
echo  manhatty is open in your browser. Keep this window open while you work; close it to stop.
echo  Notes being saved are listed below.
echo.
%PY% -m manhatty serve "%SITE%" --port 8711 --open
goto end

:readonly
echo.
echo  Opening read-only: notes are shown but cannot be added.
start "" "%~dp0index.html"
timeout /t 4 >nul
goto end

:failed
echo.
echo  Installation did not finish. Opening read-only.
start "" "%~dp0index.html"
pause
:end
endlocal
