@echo off
cd /d "%~dp0\.."
where git >nul 2>&1
if errorlevel 1 (
  echo Git ne e instaliran. Iztegli noviya ZIP ot GitHub ^(skanka/programi^) i go razarhivirai
  echo varhu tazi papka - papkata .venv i tvoite danni ostavat.
  pause
  exit /b 0
)
git pull
".venv\Scripts\python.exe" -m pip install -r "desktop\requirements-desktop.txt"
echo Obnovyavaneto e gotovo.
pause
