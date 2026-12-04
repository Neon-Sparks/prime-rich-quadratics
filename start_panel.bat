@echo off
rem Starts the prime-rich-quadratics control panel in your web browser.
rem Double-click this file, or run it from a terminal. Extra options are passed on, e.g.  start_panel.bat --port 9000
setlocal
cd /d "%~dp0"
title Prime-rich quadratics - control panel

rem --- find Python ---------------------------------------------------------
set "PY="
python --version >nul 2>&1 && set "PY=python"
if not defined PY (
    py -3 --version >nul 2>&1 && set "PY=py -3"
)
if not defined PY (
    echo Python was not found.
    echo Install Python 3.11 or later from https://www.python.org/downloads/
    echo and tick "Add python.exe to PATH" during the installation. Then run this file again.
    echo.
    pause
    exit /b 1
)
for /f "delims=" %%v in ('%PY% --version 2^>^&1') do echo Using %%v

rem --- required packages (numpy, matplotlib) --------------------------------
%PY% -c "import numpy, matplotlib" >nul 2>&1
if errorlevel 1 (
    echo.
    echo The packages numpy and matplotlib are needed and are not installed.
    choice /c YN /m "Install them now with pip"
    if errorlevel 2 (
        echo Not installed. The panel cannot start without them.
        pause
        exit /b 1
    )
    %PY% -m pip install numpy matplotlib
    if errorlevel 1 (
        echo pip could not install them. See the message above.
        pause
        exit /b 1
    )
)

rem --- graphics-card package (cupy): only needed to run searches ------------
%PY% -c "import cupy" >nul 2>&1
if errorlevel 1 (
    echo.
    echo cupy is not installed. Without it you can check formulas and browse the results,
    echo but not run searches or self-tests. It needs an NVIDIA graphics card, and the download
    echo is large ^(about 1 to 2 GB with the CUDA parts^).
    choice /c YN /m "Install cupy now"
    if not errorlevel 2 (
        %PY% -m pip install "cupy-cuda12x[ctk]"
    )
)

rem --- start ------------------------------------------------------------------
echo.
echo Starting the control panel. Your browser should open by itself; if it does not,
echo open the address printed below. Keep this window open while you use the panel.
echo Closing this window, or pressing Ctrl+C, stops the panel and any search it is running.
echo.
%PY% panel\panel.py %*
echo.
echo The panel has stopped.
pause
