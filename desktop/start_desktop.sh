#!/usr/bin/env bash
# Linux / macOS: инсталиране (при първо пускане) и стартиране на десктоп версията
set -e
cd "$(dirname "$0")/.."
if [ ! -x .venv/bin/python ]; then
  python3 -m venv .venv
  .venv/bin/pip install -U pip
  .venv/bin/pip install -r desktop/requirements-desktop.txt
  .venv/bin/pip install fisher-py || echo "fisher-py не се инсталира (нужен е mono) — ползвай .mzML"
  .venv/bin/pip install -r requirements.txt || true
fi
exec .venv/bin/python desktop/ficus_desktop.py --app "${1:-portal}"
