@echo off
setlocal
title QIAcuity RFU viewer
cd /d "%~dp0"

echo.
echo   QIAcuity RFU viewer
echo   ===================
echo.

rem ---- find a Python -------------------------------------------------------
set "PY="
py -3 -c "" >nul 2>nul
if not errorlevel 1 set "PY=py -3"
if defined PY goto :havepy
python -c "" >nul 2>nul
if not errorlevel 1 set "PY=python"
if defined PY goto :havepy

echo   Python was not found on this computer.
echo.
echo   Install Python 3 from  https://www.python.org/downloads/
echo   and tick "Add python.exe to PATH" in the installer.
echo   Then run this file again.
echo.
pause
exit /b 1

rem ---- make sure numpy and pandas are there --------------------------------
:havepy
%PY% -c "import numpy, pandas" >nul 2>nul
if not errorlevel 1 goto :run

echo   This needs the numpy and pandas packages, which are not installed yet.
echo.
set /p "ANS=  Install them now (a one-off, about 60 MB)? [Y/n] "
if /i "%ANS%"=="n" goto :skipdeps
echo.
%PY% -m pip install --upgrade numpy pandas
echo.
%PY% -c "import numpy, pandas" >nul 2>nul
if not errorlevel 1 goto :run

echo   That did not work. Try this in a terminal and read what it says:
echo       %PY% -m pip install numpy pandas
echo.
pause
exit /b 1

:skipdeps
echo.
echo   The viewer cannot start without them.
echo.
pause
exit /b 1

rem ---- run it --------------------------------------------------------------
:run
echo   Starting up. A browser window should open by itself; if it does not,
echo   go to  http://127.0.0.1:8765/
echo.
echo   Leave this window open while you work. Close it to stop the server.
echo.
%PY% app.py %*
set "RC=%ERRORLEVEL%"
echo.
if "%RC%"=="0" goto :stopped

echo   The server stopped with an error (code %RC%).
echo.
echo   If it mentions the address already being in use, the viewer is most
echo   likely already running in another window. To run a second copy anyway:
echo       "%~nx0" --port 8766
echo.
pause
exit /b %RC%

:stopped
echo   Server stopped.
echo.
pause
