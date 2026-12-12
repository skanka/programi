@echo off
setlocal
title HRMS Ficus carica - instalirane na desktop versiyata
cd /d "%~dp0\.."
set "ROOT=%CD%"
echo ==============================================================
echo   HRMS Ficus carica + Fragmentno studio - DESKTOP instalirane
echo ==============================================================
echo.
set "PY="
for %%V in (3.12 3.11 3.13 3.10) do (
  if not defined PY (
    py -%%V -c "import sys" >nul 2>&1 && set "PY=py -%%V"
  )
)
if not defined PY (
  python -c "import sys; assert sys.version_info>=(3,10)" >nul 2>&1 && set "PY=python"
)
if not defined PY (
  echo [!] Ne e nameren Python 3.10 - 3.13.
  echo     Iztegli Python 3.12 ot https://www.python.org/downloads/windows/
  echo     i pri instaliraneto otbelyazhi "Add python.exe to PATH".
  pause
  exit /b 1
)
echo Izpolzvam: %PY%
if not exist "%ROOT%\.venv\Scripts\python.exe" (
  echo Sazdavane na otdelna sreda .venv ...
  %PY% -m venv "%ROOT%\.venv" || (echo [!] Neuspeshno sazdavane na .venv & pause & exit /b 1)
)
set "VPY=%ROOT%\.venv\Scripts\python.exe"
"%VPY%" -m pip install --upgrade pip
echo.
echo [1/3] Osnovni paketi (HRMS analizator + Fragmentno studio)...
"%VPY%" -m pip install -r "%ROOT%\desktop\requirements-desktop.txt" || (echo [!] Greshka pri instalirane & pause & exit /b 1)
echo.
echo [2/3] Chetene na Thermo .raw (fisher-py, .NET)...
"%VPY%" -m pip install fisher-py
if errorlevel 1 echo [!] fisher-py ne se instalira - .raw shte se chete prez .mzML.
echo.
echo [3/3] Paketi za ostanalite programi v portala (ne sa zadalzhitelni)...
"%VPY%" -m pip install -r "%ROOT%\requirements.txt"
if errorlevel 1 echo [!] Nyakoi dopalnitelni paketi ne se instaliraha - HRMS i Studioto rabotyat i bez tyah.
echo.
echo Sazdavane na preki patishta na rabotniya plot...
"%VPY%" "%ROOT%\desktop\make_shortcuts.py"
echo.
echo ==============================================================
echo   Gotovo! Na rabotniya plot ima 3 ikoni:
echo     HRMS Ficus carica  /  Fragmentno studio  /  Laboratoren portal
echo   Ili startirai s Start_Desktop.bat
echo ==============================================================
pause
