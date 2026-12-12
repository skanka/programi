@echo off
title Fragmentno studio
cd /d "%~dp0"
where python >nul 2>&1
if errorlevel 1 (
  echo [!] Python ne e nameren. Instalirai Python 3.12 ot python.org ^(s "Add python.exe to PATH"^).
  pause
  exit /b 1
)
python -c "import streamlit, rdkit, pyteomics, psims, lxml, openpyxl, plotly, scipy" >nul 2>&1
if errorlevel 1 (
  echo Parvo puskane - instalirane na lipsvashtite paketi...
  python -m pip install -r "hrms_ficus\requirements.txt"
  python -m pip install xlsxwriter
)
python -c "import fisher_py" >nul 2>&1
if errorlevel 1 python -m pip install fisher-py >nul 2>&1
echo.
echo Programata se otvarya v brauzara. Ne zatvaryai tozi prozorec, dokato rabotish.
echo.
python -m streamlit run "fragment_studio\app.py" --server.maxUploadSize 4000 --browser.gatherUsageStats false
pause
