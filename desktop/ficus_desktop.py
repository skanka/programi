# -*- coding: utf-8 -*-
"""
Десктоп версия на лабораторния портал (HRMS анализатор Ficus carica + Фрагментно студио).

Стартира Streamlit сървъра локално (само на този компютър, 127.0.0.1) и го показва в
собствен прозорец — без браузърни раздели, без облак, без лимит за качване. Файловете
(.raw/.mzML, библиотеката, проектите) се четат и записват директно на диска.

Прозорец (по ред на предпочитание):
  1. pywebview — истински native прозорец (ако е инсталиран);
  2. Microsoft Edge / Google Chrome в режим „приложение“ (--app) — отделен прозорец без
     адресна лента, със собствен профил;
  3. браузърът по подразбиране.
Когато прозорецът се затвори, сървърът се спира.

Стартиране:  python desktop/ficus_desktop.py      (или Start_Desktop.bat)
Параметри:   --app hrms|studio|portal   коя програма да се отвори (по подразбиране portal)
             --browser                  без pywebview, директно в Edge/Chrome
             --no-window                само сървър (за проверка)
"""
import argparse
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.request
import webbrowser

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
APPS = {
    "portal": os.path.join(ROOT, "main_app.py"),
    "hrms": os.path.join(ROOT, "hrms_ficus", "app.py"),
    "studio": os.path.join(ROOT, "fragment_studio", "app.py"),
}
TITLE = "Лабораторен софтуер — HRMS Ficus carica"
LOG = os.path.join(tempfile.gettempdir(), "ficus_desktop_server.log")


def free_port(start=8611):
    for p in range(start, start + 200):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            try:
                s.bind(("127.0.0.1", p))
                return p
            except OSError:
                continue
    raise RuntimeError("Няма свободен порт.")


def start_server(script, port):
    cmd = [sys.executable, "-m", "streamlit", "run", script,
           "--server.port", str(port), "--server.address", "127.0.0.1",
           "--server.headless", "true", "--browser.gatherUsageStats", "false",
           "--server.maxUploadSize", "4000", "--server.fileWatcherType", "none",
           "--global.developmentMode", "false"]
    flags = 0
    if os.name == "nt":
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
    log = open(LOG, "w", encoding="utf-8")
    return subprocess.Popen(cmd, cwd=os.path.dirname(script), stdout=log, stderr=subprocess.STDOUT,
                            creationflags=flags)


def wait_ready(port, proc, timeout=180):
    url = f"http://127.0.0.1:{port}/_stcore/health"
    t0 = time.time()
    while time.time() - t0 < timeout:
        if proc.poll() is not None:
            return False
        try:
            with urllib.request.urlopen(url, timeout=2) as r:
                if r.status == 200:
                    return True
        except Exception:
            time.sleep(0.5)
    return False


def splash_message(text):
    print(text, flush=True)


def find_app_browser():
    """Edge или Chrome (за режим --app)."""
    cands = []
    if os.name == "nt":
        pf = [os.environ.get(k, "") for k in ("PROGRAMFILES(X86)", "PROGRAMFILES", "LOCALAPPDATA")]
        for base in pf:
            if not base:
                continue
            cands += [os.path.join(base, "Microsoft", "Edge", "Application", "msedge.exe"),
                      os.path.join(base, "Google", "Chrome", "Application", "chrome.exe")]
    elif sys.platform == "darwin":
        cands += ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                  "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge"]
    for name in ("msedge", "microsoft-edge", "google-chrome", "chromium", "chromium-browser", "chrome"):
        p = shutil.which(name)
        if p:
            cands.append(p)
    return next((c for c in cands if c and os.path.exists(c)), None)


def open_window(url, mode):
    """Показва приложението; връща, когато прозорецът е затворен (ако може да се проследи)."""
    if mode == "auto":
        try:
            import webview      # pywebview
            webview.create_window(TITLE, url, width=1500, height=950, min_size=(1000, 700))
            webview.start()
            return True
        except Exception as e:
            splash_message(f"pywebview не е наличен ({e.__class__.__name__}) — отварям в Edge/Chrome.")
    exe = find_app_browser()
    if exe:
        profile = os.path.join(os.path.expanduser("~"), ".ficus_desktop_profile")
        os.makedirs(profile, exist_ok=True)
        p = subprocess.Popen([exe, f"--app={url}", f"--user-data-dir={profile}",
                              "--no-first-run", "--no-default-browser-check",
                              "--window-size=1500,950", "--disable-features=Translate"])
        p.wait()                 # отделен профил -> процесът живее, докато прозорецът е отворен
        return True
    webbrowser.open(url)
    input("Програмата е отворена в браузъра. Натисни Enter тук, за да я спреш...")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--app", choices=list(APPS), default="portal")
    ap.add_argument("--browser", action="store_true")
    ap.add_argument("--no-window", action="store_true")
    a = ap.parse_args()
    script = APPS[a.app]
    port = free_port()
    splash_message(f"Стартиране на сървъра (порт {port})…")
    proc = start_server(script, port)
    try:
        if not wait_ready(port, proc):
            splash_message(f"Сървърът не стартира. Виж лога: {LOG}")
            try:
                print(open(LOG, encoding="utf-8").read()[-3000:])
            except Exception:
                pass
            if os.name == "nt":
                input("Натисни Enter...")
            return 1
        url = f"http://127.0.0.1:{port}"
        splash_message(f"Готово: {url}")
        if a.no_window:
            return 0
        open_window(url, "browser" if a.browser else "auto")
        return 0
    finally:
        if proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(10)
            except Exception:
                proc.kill()


if __name__ == "__main__":
    sys.exit(main())
