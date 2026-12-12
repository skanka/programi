# -*- coding: utf-8 -*-
"""Създава преки пътища на работния плот (Windows) за десктоп версията."""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PYW = os.path.join(ROOT, ".venv", "Scripts", "pythonw.exe")
LAUNCHER = os.path.join(HERE, "ficus_desktop.py")
ICON = os.path.join(HERE, "ficus.ico")
ITEMS = [("HRMS Ficus carica", "hrms"), ("Fragmentno studio", "studio"),
         ("Laboratoren portal", "portal")]


def ps_quote(s):
    return "'" + s.replace("'", "''") + "'"


def main():
    if os.name != "nt":
        print("Преките пътища се създават само под Windows.")
        return 0
    lines = ["$s = New-Object -ComObject WScript.Shell",
             "$d = [Environment]::GetFolderPath('Desktop')"]
    for name, app in ITEMS:
        args = f'"{LAUNCHER}" --app {app}'
        lines += [f"$l = $s.CreateShortcut((Join-Path $d {ps_quote(name + '.lnk')}))",
                  f"$l.TargetPath = {ps_quote(PYW)}",
                  f"$l.Arguments = {ps_quote(args)}",
                  f"$l.WorkingDirectory = {ps_quote(ROOT)}",
                  f"$l.IconLocation = {ps_quote(ICON)}",
                  "$l.Save()"]
    fd, path = tempfile.mkstemp(suffix=".ps1")
    with os.fdopen(fd, "w", encoding="utf-8-sig") as f:
        f.write("\r\n".join(lines))
    r = subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", path])
    os.remove(path)
    print("Преките пътища са създадени." if r.returncode == 0 else "Неуспех при създаването.")
    return r.returncode


if __name__ == "__main__":
    sys.exit(main())
