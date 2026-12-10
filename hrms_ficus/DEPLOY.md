# ☁️ Качване в GitHub и пускане в Streamlit Community Cloud

> **Текуща настройка:** програмата е в хранилището **skanka/programi**, папка `hrms_ficus/`, и е
> модул на лабораторния портал (`main_app.py` → бутон „🔬 HRMS анализатор — Ficus carica“ →
> `pages/HRMS Ficus carica.py`). Пакетите са добавени в общия `requirements.txt`. Ако порталът
> вече е пуснат в Streamlit Cloud, той се обновява сам след `git push` — не е нужно отделно
> приложение. За трайно записване от облака в Secrets сложи
> `GITHUB_REPO = "skanka/programi"` (виж т. 3); пътят `hrms_ficus/` се открива автоматично
> (или се задава с `GITHUB_SUBDIR = "hrms_ficus"`).
>
> Стъпките по-долу важат, ако искаш програмата като **самостоятелно** хранилище/приложение
> (тогава Main file path е `app.py`; в портала — `main_app.py`).

## 1. Хранилище в GitHub

1. Влез в <https://github.com> → **New repository**.
   * Име: напр. `hrms-ficus-analyzer`
   * **Private** (препоръчително — вътре са твоята библиотека и проекти) или Public.
   * **НЕ** отбелязвай „Add a README“ — хранилището трябва да е празно.
2. На компютъра (в папката на програмата) — с инсталиран Git (<https://git-scm.com>):

   ```bat
   cd C:\път\до\HRMS_Ficus_Analyzer
   git remote add origin https://github.com/ТВОЕТО-ИМЕ/hrms-ficus-analyzer.git
   git branch -M main
   git push -u origin main
   ```

   (Хранилището вече е инициализирано и има първи commit — затова е само `remote add` и `push`.)
   Ако Git поиска парола, използвай Personal Access Token, не паролата на акаунта.

   *Без команден ред:* GitHub Desktop → File → Add local repository → избери папката →
   Publish repository.

**Какво НЕ се качва** (виж `.gitignore`): суровите данни (`.raw`, `.mzML`), кешът
`lcms_cache/`, `.streamlit/secrets.toml`. **Качват се:** кодът, базата, библиотеката
`library/reference_library.xlsx`, `user_compounds.json` и `projects.json`, ако съществуват.

## 2. Streamlit Community Cloud

1. <https://share.streamlit.io> → вход с GitHub акаунта → **Create app** →
   **Deploy a public app from GitHub**.
2. Repository: `ТВОЕТО-ИМЕ/hrms-ficus-analyzer` · Branch: `main` · Main file path: `app.py`.
3. **Advanced settings → Python version: 3.12**.
4. **Deploy**. Първото пускане инсталира пакетите от `requirements.txt` (RDKit е най-бавен —
   няколко минути).

Всеки `git push` към `main` обновява приложението автоматично.

## 3. Трайно записване от облака обратно в GitHub (препоръчително)

Файловата система в Streamlit Cloud се нулира при всяко рестартиране — без тази стъпка
добавените в програмата съединения, промените в библиотеката и проектите се губят.

1. GitHub → Settings → Developer settings → **Personal access tokens → Fine-grained tokens →
   Generate new token**.
   * Repository access: **Only select repositories** → твоето хранилище.
   * Permissions → Repository permissions → **Contents: Read and write**.
   * Копирай токена (започва с `github_pat_`).
2. share.streamlit.io → приложението → **⋮ → Settings → Secrets** → постави:

   ```toml
   GITHUB_TOKEN = "github_pat_..."
   GITHUB_REPO = "ТВОЕТО-ИМЕ/hrms-ficus-analyzer"
   GITHUB_BRANCH = "main"
   ```
3. Save. В страничния панел долу ще пише „GitHub синхронизация: включена“. Всяко записване
   на библиотеката, добавено съединение или проект става commit в хранилището.

> ⚠️ Ако работиш и локално, преди да пуснеш `start.bat` направи `git pull`, за да вземеш
> промените, направени от облака (иначе следващият ти `push` ще конфликтира).

## 4. Ограничения на облачната версия

| | Локално (`start.bat`, Windows) | Streamlit Cloud |
|---|---|---|
| Thermo `.raw` директно | ✅ (`fisher-py` + .NET Framework) | ✅ (`fisher-py` + Mono от `packages.txt`) |
| Посочване на папка на компютъра | ✅ | ❌ само качване на файлове |
| Големи файлове | ограничено от RAM на компютъра | ~1 GB RAM за цялото приложение |
| Достъп от всякъде / споделяне | само на този компютър | ✅ линк |

`.raw` → `.mzML`: ProteoWizard **msconvert** (<https://proteowizard.sourceforge.io>) с филтър
*Peak Picking (vendor)* за MS1 и MS2.

## 5. Локално със същото хранилище

```bat
git clone https://github.com/ТВОЕТО-ИМЕ/hrms-ficus-analyzer.git
cd hrms-ficus-analyzer
start.bat
```

За синхронизация и от локалната версия: създай `.streamlit/secrets.toml` (виж
`.streamlit/secrets.toml.example`) със същите три реда — файлът не се качва в GitHub.
