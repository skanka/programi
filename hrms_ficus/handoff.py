# -*- coding: utf-8 -*-
"""
handoff.py
==========
Предаване на отворения спектър от HRMS анализатора към Фрагментното студио.

Streamlit пази данните отделно за всеки раздел (таб) на браузъра и за всеки сървър.
Ако двете програми са отворени в различни раздели или пуснати поотделно, те не
„виждат“ паметта си. Затова последният отворен спектър (и най-вероятният кандидат)
се записват и във файл на диска, който другата програма прочита.
"""
import datetime
import json
import os
import tempfile

HANDOFF_PATH = os.path.join(tempfile.gettempdir(), "hrms_ficus_handoff.json")


def _read():
    try:
        with open(HANDOFF_PATH, "r", encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return {}


def _write(data):
    try:
        tmp = HANDOFF_PATH + ".tmp"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False)
        os.replace(tmp, HANDOFF_PATH)
    except Exception:
        pass


def save_spectrum(spec):
    """spec: active_spectrum от HRMS (df, label, source, precursor, rt, key)."""
    try:
        df = spec["df"]
        data = _read()
        data["spectrum"] = {
            "label": spec.get("label", ""), "source": spec.get("source", ""),
            "precursor": spec.get("precursor"), "rt": spec.get("rt"),
            "key": [str(k) for k in spec.get("key", [])],
            "peaks": [[float(m), float(i)] for m, i in zip(df["m/z"], df["Rel. Abundance"])],
            "saved": datetime.datetime.now().strftime("%H:%M:%S %d.%m.%Y")}
        _write(data)
    except Exception:
        pass


def save_candidate(name, formula, precursor_mz=None, adduct=None):
    data = _read()
    data["candidate"] = {"name": str(name), "formula": str(formula), "precursor": precursor_mz,
                         "adduct": adduct,
                         "saved": datetime.datetime.now().strftime("%H:%M:%S %d.%m.%Y")}
    _write(data)


def load():
    """{'spectrum': {...}, 'candidate': {...}} — каквото е записано (може да е празно)."""
    return _read()
