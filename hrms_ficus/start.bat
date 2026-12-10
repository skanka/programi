@echo off
chcp 65001 >nul
echo ============================================
echo   HRMS Polyphenol Analyzer - Startirane
echo ============================================
echo Proverka na neobhodimite Python paketi...
python -m pip install --upgrade pip >nul 2>&1
python -m pip install -r requirements.txt
echo.
echo Paket za direktno chetene na Thermo .raw (fisher-py)...
python -m pip install fisher-py
if errorlevel 1 echo [!] fisher-py ne se instalira - .raw shte se chete prez .mzML ili konvertor.
echo.
echo Sled nqkolko sekundi shte se otvori v brauzara vi!
echo (Ako se otvori praten prozorec, prosto go ostavi otvoren - toi e serverat na programata)
echo.
streamlit run app.py
pause
