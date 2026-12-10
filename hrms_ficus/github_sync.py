# -*- coding: utf-8 -*-
"""
github_sync.py
==============
Трайно записване на библиотеката, добавените съединения и проектите обратно в
GitHub хранилището — нужно при работа в Streamlit Community Cloud, където
файловата система се нулира при всяко рестартиране на приложението.

Включва се само ако в Streamlit „Secrets“ има:
    GITHUB_TOKEN  = "github_pat_..."   (fine-grained токен с Contents: Read and write)
    GITHUB_REPO   = "потребител/хранилище"
    GITHUB_BRANCH = "main"             (по избор)
Без тях програмата работи нормално, а файловете се пазят само локално.
"""

import base64
import os

APP_DIR = os.path.dirname(os.path.abspath(__file__))


def _repo_root():
    """Коренът на git хранилището (програмата може да е в подпапка, напр. hrms_ficus/).
    Може да се зададе и изрично с GITHUB_SUBDIR (пътят на програмата в хранилището)."""
    sub = None
    try:
        import streamlit as st
        sub = st.secrets.get("GITHUB_SUBDIR")
    except Exception:
        pass
    sub = sub or os.environ.get("GITHUB_SUBDIR")
    if sub is not None:
        root = APP_DIR
        for _ in [p for p in sub.strip("/").split("/") if p]:
            root = os.path.dirname(root)
        return root
    d = APP_DIR
    while True:
        if os.path.exists(os.path.join(d, ".git")):
            return d
        parent = os.path.dirname(d)
        if parent == d:
            return APP_DIR
        d = parent


def _cfg():
    token = repo = None
    branch = "main"
    try:
        import streamlit as st
        sec = st.secrets
        token = sec.get("GITHUB_TOKEN")
        repo = sec.get("GITHUB_REPO")
        branch = sec.get("GITHUB_BRANCH", "main")
    except Exception:
        pass
    token = token or os.environ.get("GITHUB_TOKEN")
    repo = repo or os.environ.get("GITHUB_REPO")
    branch = os.environ.get("GITHUB_BRANCH", branch)
    return token, repo, branch


def configured():
    token, repo, _ = _cfg()
    return bool(token and repo)


def status_text():
    token, repo, branch = _cfg()
    if token and repo:
        return f"включена → {repo} ({branch})"
    return "изключена (файловете се пазят само на този компютър/сървър)"


def push_file(local_path, message=None):
    """Качва (създава или обновява) един файл в хранилището. Връща (успех, текст)."""
    token, repo, branch = _cfg()
    if not (token and repo):
        return False, "GitHub синхронизацията не е настроена."
    import requests
    rel = os.path.relpath(os.path.abspath(local_path), _repo_root()).replace(os.sep, "/")
    url = f"https://api.github.com/repos/{repo}/contents/{rel}"
    headers = {"Authorization": f"Bearer {token}", "Accept": "application/vnd.github+json"}
    try:
        r = requests.get(url, headers=headers, params={"ref": branch}, timeout=20)
        sha = r.json().get("sha") if r.status_code == 200 else None
        with open(local_path, "rb") as fh:
            content = base64.b64encode(fh.read()).decode("ascii")
        body = {"message": message or f"Обновено от програмата: {rel}",
                "content": content, "branch": branch}
        if sha:
            body["sha"] = sha
        r = requests.put(url, headers=headers, json=body, timeout=30)
        if r.status_code in (200, 201):
            return True, f"{rel} е записан в GitHub."
        return False, f"GitHub отказа ({r.status_code}): {r.json().get('message', '')}"
    except Exception as e:
        return False, f"Грешка при връзката с GitHub: {e}"
