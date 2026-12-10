# -*- coding: utf-8 -*-
"""
project_store.py
=================
Управление на "проекти" — именувани папки, в които потребителят трупа
анализирани масспектри с резултатите от идентификацията им. Всичко се
записва трайно в projects.json до app.py, така че при следващо отваряне
на програмата проектите и историята остават налични.
"""

import json
import os
import datetime

PROJECTS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "projects.json")
# Извиква се след всеки запис (напр. синхронизация с GitHub); задава се от app.py
ON_SAVE = None


def _load_all():
    if not os.path.exists(PROJECTS_PATH):
        return {}
    try:
        with open(PROJECTS_PATH, "r", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return {}


def _save_all(data):
    with open(PROJECTS_PATH, "w", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
    if ON_SAVE:
        try:
            ON_SAVE(PROJECTS_PATH)
        except Exception:
            pass


def list_projects():
    return sorted(_load_all().keys())


def create_project(name, description=""):
    name = (name or "").strip()
    if not name:
        return False
    data = _load_all()
    if name in data:
        return False
    data[name] = {
        "created": datetime.datetime.now().isoformat(timespec="seconds"),
        "description": description,
        "spectra": [],
    }
    _save_all(data)
    return True


def delete_project(name):
    data = _load_all()
    if name in data:
        del data[name]
        _save_all(data)


def get_project(name):
    return _load_all().get(name)


def add_spectrum_record(project_name, record):
    """record: dict, напр. {filename, precursor_mz, ionization_mode,
    top_compound, top_formula, top_confidence, n_fragments, notes}"""
    data = _load_all()
    if project_name not in data:
        data[project_name] = {
            "created": datetime.datetime.now().isoformat(timespec="seconds"),
            "description": "", "spectra": [],
        }
    record = dict(record)
    record["saved_at"] = datetime.datetime.now().isoformat(timespec="seconds")
    data[project_name]["spectra"].append(record)
    _save_all(data)


def delete_spectrum_record(project_name, index):
    data = _load_all()
    if project_name in data and 0 <= index < len(data[project_name]["spectra"]):
        data[project_name]["spectra"].pop(index)
        _save_all(data)


def update_spectrum_note(project_name, index, note):
    data = _load_all()
    if project_name in data and 0 <= index < len(data[project_name]["spectra"]):
        data[project_name]["spectra"][index]["notes"] = note
        _save_all(data)


def project_stats(project_name):
    proj = get_project(project_name)
    if not proj:
        return {"n_spectra": 0, "n_identified": 0}
    spectra = proj.get("spectra", [])
    n_identified = sum(1 for s in spectra if s.get("top_compound") and s.get("top_compound") != "—")
    return {"n_spectra": len(spectra), "n_identified": n_identified}
