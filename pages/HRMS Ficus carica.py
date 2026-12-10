# -*- coding: utf-8 -*-
"""Страница на портала: HRMS/MS анализатор за Ficus carica.

Самата програма е в папка hrms_ficus/ (може да се пуска и самостоятелно с
`streamlit run hrms_ficus/app.py` или с hrms_ficus/start.bat). Тази страница само я
изпълнява вътре в портала.
"""
import os
import runpy
import sys

_APP_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "hrms_ficus")
if _APP_DIR not in sys.path:
    sys.path.insert(0, _APP_DIR)

runpy.run_path(os.path.join(_APP_DIR, "app.py"), run_name="__main__")
