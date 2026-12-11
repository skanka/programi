# -*- coding: utf-8 -*-
"""Страница на портала: Фрагментно студио (анализ на фрагментните йони върху структурата).
Самата програма е в папка fragment_studio/ (може и самостоятелно:
`streamlit run fragment_studio/app.py`)."""
import os
import runpy
import sys

_APP_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "fragment_studio")
if _APP_DIR not in sys.path:
    sys.path.insert(0, _APP_DIR)

runpy.run_path(os.path.join(_APP_DIR, "app.py"), run_name="__main__")
