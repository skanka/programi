@echo off
cd /d "%~dp0\.."
if not exist ".venv\Scripts\python.exe" (
  echo Purvo startirai desktop\Install_Desktop.bat
  pause
  exit /b 1
)
set "APP=%~1"
if "%APP%"=="" set "APP=portal"
".venv\Scripts\python.exe" "desktop\ficus_desktop.py" --app %APP%
