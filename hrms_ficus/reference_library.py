# -*- coding: utf-8 -*-
"""
reference_library.py
====================
Референтна (спектрална) библиотека — собствени MS/MS спектри и фрагментни йони.

Източници, които се обединяват:
  1. Excel таблица `library/reference_library.xlsx` — попълва се ръчно; един ред =
     един референтен спектър (съединение + адукт + фрагменти).
  2. Съединенията, добавени от програмата с референтен спектър (user_compounds.json).
  3. Всякакви .msp файлове в папка `library/` (формат на MoNA, GNPS, MassBank, MS-DIAL).

Как се използва при идентификацията:
  * спектрално сходство (cosine върху корен от интензитетите) между измерения
    MS/MS спектър и всеки референтен спектър със същия прекурсор и полярност;
  * фрагментите на референтния спектър стават „диагностични йони“ на това
    съединение във фрагментационния модел;
  * съвпадение на RT + спектър със СОБСТВЕН стандарт = Ниво 1.
"""

import math
import os
import re

import pandas as pd

from polyphenol_db import EXTENDED_ADDUCTS, compute_mass

APP_DIR = os.path.dirname(os.path.abspath(__file__))
LIB_DIR = os.path.join(APP_DIR, "library")
LIB_XLSX = os.path.join(LIB_DIR, "reference_library.xlsx")

# Колони на Excel таблицата (с допустими алтернативни имена)
COLUMNS = ["Име", "Формула", "Клас", "Полярност", "Адукт", "Прекурсор m/z", "RT (мин)",
           "Фрагменти", "Собствен стандарт", "Източник", "Бележки"]
_ALIASES = {
    "Име": ["име", "name", "съединение", "compound"],
    "Формула": ["формула", "formula", "брутна формула"],
    "Клас": ["клас", "class"],
    "Полярност": ["полярност", "polarity", "ion mode", "ionmode", "режим"],
    "Адукт": ["адукт", "adduct", "precursor type", "precursortype", "йон"],
    "Прекурсор m/z": ["прекурсор m/z", "прекурсор", "precursor m/z", "precursor", "precursormz",
                      "m/z", "молекулен йон", "молекулен йон m/z"],
    "RT (мин)": ["rt (мин)", "rt", "rt (min)", "време на задържане", "retention time"],
    "Фрагменти": ["фрагменти", "fragments", "фрагментни йони", "ms2", "ms/ms", "peaks"],
    "Собствен стандарт": ["собствен стандарт", "стандарт", "standard", "own standard"],
    "Източник": ["източник", "source", "reference", "литература"],
    "Бележки": ["бележки", "notes", "коментар"],
}

EXAMPLE_ROWS = [
    ["ПРИМЕР – Rutin (quercetin-3-O-rutinoside)", "C27H30O16", "Флавонол гликозид", "-",
     "[M-H]-", 609.1461, None, "300.0276; 301.0354; 271.0248; 255.0299; 151.0037", "не",
     "литературни йони (без интензитети) — замени с твоя спектър", "изтрий примерите"],
    ["ПРИМЕР – Chlorogenic acid (5-CQA)", "C16H18O9", "Хидроксициннамова к-на", "-",
     "[M-H]-", 353.0878, None, "191.0561:100; 179.0350:5; 135.0452:3", "не",
     "литература", "формат с интензитети m/z:интензитет"],
    ["ПРИМЕР – Psoralen", "C11H6O3", "Фуранокумарин", "+", "[M+H]+", 187.0390, None,
     "143.0491; 131.0491; 115.0542", "не", "литература", ""],
]

INSTRUCTIONS = [
    ["Колона", "Какво се пише", "Пример"],
    ["Име", "Име на съединението (задължително)", "Rutin"],
    ["Формула", "Неутрална брутна формула. Ако я има, съединението влиза и в базата за "
                "търсене по маса.", "C27H30O16"],
    ["Клас", "Химичен клас (незадължително)", "Флавонол гликозид"],
    ["Полярност", "+ или - (може и pos/neg). Ако е празно, се взема от адукта.", "-"],
    ["Адукт", "[M-H]-, [M+H]+, [M+FA-H]-, [M+Na]+, [M+NH4]+, [M+Cl]-, [2M-H]- …", "[M-H]-"],
    ["Прекурсор m/z", "Измереното m/z на молекулния йон. Ако е празно, се смята от формулата "
                      "и адукта.", "609.1461"],
    ["RT (мин)", "Време на задържане при ТВОИТЕ хроматографски условия (незадължително)", "9.80"],
    ["Фрагменти", "Фрагментни йони, разделени с ; (точка и запетая). Интензитет по желание "
                  "след двоеточие. Десетичната запетая също се приема.",
     "300.0276:100; 301.0354:60; 151.0037:12"],
    ["Собствен стандарт", "да = спектърът и RT са от стандарт, пуснат при същите условия "
                          "(позволява Ниво 1)", "да"],
    ["Източник", "Откъде е спектърът (статия, база, собствено измерване)", "Ammar et al. 2015"],
    ["Бележки", "Свободен текст", ""],
]


# ==========================================================
# ПАРСВАНЕ
# ==========================================================
_NUM = re.compile(r"\d+(?:[.,]\d+)?(?:[eE][+-]?\d+)?")


def _num(x):
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return None if (isinstance(x, float) and math.isnan(x)) else float(x)
    s = str(x).strip().replace(",", ".")
    try:
        return float(s)
    except ValueError:
        m = _NUM.search(str(x))
        return float(m.group().replace(",", ".")) if m else None


def _decimals(tok):
    tok = tok.replace(",", ".")
    return len(tok.split(".")[1]) if "." in tok else 0


def parse_fragments(text):
    """'301.0354:100; 151.0037:20' / '301,0354 100' / '301.0354; 151.0037' -> [(mz, int)].

    Без интензитет -> 100. В една клетка двойка от две числа се чете като
    (m/z, интензитет), освен ако второто число има ≥3 десетични знака — тогава и
    двете са m/z (напр. '301.0354, 151.0037')."""
    if text is None or (isinstance(text, float) and math.isnan(text)):
        return []
    out = []
    for chunk in re.split(r"[;\n|]+", str(text)):
        toks = _NUM.findall(chunk)
        if not toks:
            continue
        if ":" in chunk or "=" in chunk:
            pairs = [(toks[i], toks[i + 1] if i + 1 < len(toks) else None)
                     for i in range(0, len(toks), 2)]
        elif len(toks) == 2 and _decimals(toks[1]) < 3:
            pairs = [(toks[0], toks[1])]
        else:
            pairs = [(t, None) for t in toks]
        for mz, it in pairs:
            m = _num(mz)
            if m is None or m <= 0:
                continue
            out.append((m, _num(it) if it is not None else 100.0))
    return out


def fragments_to_text(frags):
    return "; ".join(f"{m:.4f}:{i:g}" for m, i in frags)


def _polarity(pol, adduct):
    p = str(pol or "").strip().lower()
    if p in ("-", "−", "neg", "negative", "негативна", "негативен", "отрицателна", "n"):
        return "-"
    if p in ("+", "pos", "positive", "позитивна", "позитивен", "положителна", "p"):
        return "+"
    a = str(adduct or "").strip()
    if a.endswith("-") or a.endswith("⁻"):
        return "-"
    if a.endswith("+") or a.endswith("⁺"):
        return "+"
    return ""


def _norm_adduct(a):
    a = str(a or "").strip().replace("⁻", "-").replace("⁺", "+").replace("−", "-")
    a = a.replace(" ", "")
    fix = {"[M+HCOO]-": "[M+FA-H]-", "[M+CHO2]-": "[M+FA-H]-", "[M-H2O-H]-": "[M-H-H2O]-",
           "[M-H2O+H]+": "[M+H-H2O]+", "M-H": "[M-H]-", "M+H": "[M+H]+"}
    return fix.get(a, a)


def _yes(x):
    return str(x or "").strip().lower() in ("да", "yes", "y", "1", "true", "x", "✓")


def make_entry(name, formula="", cls="", polarity="", adduct="", precursor_mz=None, rt=None,
               fragments=None, is_standard=False, source="", notes="", origin="excel"):
    adduct = _norm_adduct(adduct)
    pol = _polarity(polarity, adduct)
    if not adduct and pol:
        adduct = "[M-H]-" if pol == "-" else "[M+H]+"
    formula = str(formula or "").strip()
    pmz = _num(precursor_mz)
    if (pmz is None or pmz <= 0) and formula and adduct in EXTENDED_ADDUCTS:
        m = compute_mass(formula)
        if m > 0:
            n, shift = EXTENDED_ADDUCTS[adduct]
            pmz = n * m + shift
    frags = fragments if isinstance(fragments, list) else parse_fragments(fragments)
    return {"name": str(name).strip(), "formula": formula, "class": str(cls or "").strip(),
            "polarity": pol, "adduct": adduct, "precursor_mz": pmz,
            "rt": _num(rt), "fragments": sorted(frags), "is_standard": bool(is_standard),
            "source": str(source or "").strip(), "notes": str(notes or "").strip(),
            "origin": origin}


def _map_columns(df):
    low = {str(c).strip().lower(): c for c in df.columns}
    mapping = {}
    for canon, alts in _ALIASES.items():
        for a in [canon.lower()] + alts:
            if a in low:
                mapping[low[a]] = canon
                break
    return df.rename(columns=mapping)


def read_excel_library(path=LIB_XLSX):
    """Връща (списък записи, списък предупреждения)."""
    if not path or not os.path.exists(path):
        return [], []
    xl = pd.ExcelFile(path)
    sheet = next((s for s in xl.sheet_names if s.lower() in ("библиотека", "library")),
                 xl.sheet_names[0])
    df = _map_columns(pd.read_excel(xl, sheet_name=sheet))
    return dataframe_to_entries(df)


def dataframe_to_entries(df):
    entries, warns = [], []
    df = _map_columns(df)
    for i, r in df.iterrows():
        name = r.get("Име")
        if name is None or (isinstance(name, float) and math.isnan(name)) or not str(name).strip():
            continue
        if str(name).strip().upper().startswith("ПРИМЕР"):
            continue                    # примерните редове не влизат в търсенето
        g = lambda k: (None if k not in r or (isinstance(r[k], float) and math.isnan(r[k]))
                       else r[k])
        e = make_entry(name, g("Формула") or "", g("Клас") or "", g("Полярност"), g("Адукт"),
                       g("Прекурсор m/z"), g("RT (мин)"), g("Фрагменти"),
                       _yes(g("Собствен стандарт")), g("Източник") or "", g("Бележки") or "",
                       origin="Excel")
        if e["formula"] and compute_mass(e["formula"]) <= 0:
            warns.append(f"ред {i + 2}: невалидна формула '{e['formula']}' — ползва се само "
                         f"прекурсорът")
            e["formula"] = ""
        if not e["precursor_mz"]:
            warns.append(f"ред {i + 2} ({e['name']}): няма прекурсор m/z и не може да се "
                         f"изчисли (липсва формула или адукт) — пропуснат")
            continue
        if not e["polarity"]:
            warns.append(f"ред {i + 2} ({e['name']}): неизвестна полярност — пропуснат")
            continue
        entries.append(e)
    return entries, warns


def entries_to_dataframe(entries):
    return pd.DataFrame([{
        "Име": e["name"], "Формула": e["formula"], "Клас": e["class"],
        "Полярност": e["polarity"], "Адукт": e["adduct"],
        "Прекурсор m/z": round(e["precursor_mz"], 4) if e["precursor_mz"] else None,
        "RT (мин)": e["rt"], "Фрагменти": fragments_to_text(e["fragments"]),
        "Собствен стандарт": "да" if e["is_standard"] else "не",
        "Източник": e["source"], "Бележки": e["notes"]} for e in entries], columns=COLUMNS)


def write_excel_library(df, path=LIB_XLSX):
    """Записва таблицата + лист с инструкции (форматиран)."""
    from openpyxl.styles import Alignment, Font, PatternFill
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df = _map_columns(df.copy())
    for c in COLUMNS:
        if c not in df.columns:
            df[c] = None
    df = df[COLUMNS]
    with pd.ExcelWriter(path, engine="openpyxl") as w:
        df.to_excel(w, sheet_name="Библиотека", index=False)
        pd.DataFrame(INSTRUCTIONS[1:], columns=INSTRUCTIONS[0]).to_excel(
            w, sheet_name="Инструкции", index=False)
        ws = w.sheets["Библиотека"]
        widths = [38, 14, 20, 10, 12, 14, 10, 60, 16, 30, 30]
        for j, wd in enumerate(widths):
            ws.column_dimensions[chr(65 + j)].width = wd
        for cell in ws[1]:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="1C4FA1")
            cell.alignment = Alignment(wrap_text=True, vertical="center")
        ws.freeze_panes = "B2"
        wi = w.sheets["Инструкции"]
        for col, wd in zip("ABC", (20, 80, 40)):
            wi.column_dimensions[col].width = wd
        for cell in wi[1]:
            cell.font = Font(bold=True)
        for row in wi.iter_rows(min_row=2):
            for cell in row:
                cell.alignment = Alignment(wrap_text=True, vertical="top")


def ensure_template(path=LIB_XLSX):
    if not os.path.exists(path):
        write_excel_library(pd.DataFrame(EXAMPLE_ROWS, columns=COLUMNS), path)


# ---------- MSP (MoNA / GNPS / MassBank / MS-DIAL) ----------
def read_msp(path, origin=None):
    entries, cur, peaks, in_peaks = [], {}, [], False

    def flush():
        if cur.get("name") and peaks:
            ion = cur.get("ionmode", "")
            e = make_entry(cur["name"], cur.get("formula", ""), "", ion,
                           cur.get("precursortype", cur.get("precursor_type", "")),
                           cur.get("precursormz"), cur.get("retentiontime"), list(peaks),
                           False, cur.get("comment", os.path.basename(path))[:120], "",
                           origin or os.path.basename(path))
            if e["precursor_mz"] and e["polarity"]:
                entries.append(e)

    with open(path, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                if cur:
                    flush()
                cur, peaks, in_peaks = {}, [], False
                continue
            if in_peaks and re.match(r"^\d", line):
                toks = re.split(r"[\s;:,]+", line)
                try:
                    peaks.append((float(toks[0]), float(toks[1]) if len(toks) > 1 else 100.0))
                except ValueError:
                    pass
                continue
            if ":" in line:
                k, v = line.split(":", 1)
                k = k.strip().lower().replace(" ", "")
                if k == "numpeaks":
                    in_peaks = True
                else:
                    cur[k] = v.strip()
        if cur:
            flush()
    return entries


def read_library_folder(folder=LIB_DIR):
    out = []
    if os.path.isdir(folder):
        for f in sorted(os.listdir(folder)):
            if f.lower().endswith(".msp"):
                try:
                    out += read_msp(os.path.join(folder, f))
                except Exception:
                    pass
    return out


def entries_from_user_compounds(compounds):
    out = []
    for c in compounds:
        for rs in c.get("ref_spectra", []) or []:
            out.append(make_entry(
                c.get("name", ""), c.get("formula", ""), c.get("class", ""),
                rs.get("polarity"), rs.get("adduct"), rs.get("precursor_mz"), rs.get("rt"),
                [tuple(x) for x in rs.get("fragments", [])], rs.get("is_standard", False),
                rs.get("source", "добавено от програмата"), c.get("notes", ""),
                origin="добавено в програмата"))
    return [e for e in out if e["precursor_mz"] and e["polarity"]]


# ==========================================================
# ПРИКАЧВАНЕ КЪМ БАЗАТА ЗА ТЪРСЕНЕ ПО МАСА
# ==========================================================
def attach_to_db(db, entries):
    """Нов списък: съединенията от библиотеката с формула влизат в базата, а
    референтните им фрагменти се закачат като `ref_spectra` (стават диагностични
    йони). Съществуващ запис със същото име и формула получава спектъра."""
    index = {}
    for i, c in enumerate(db):
        index[((c.get("name") or "").strip().lower(), c.get("formula", ""))] = i
    out = list(db)
    copied = set()
    for e in entries:
        if not e["formula"] or not e["fragments"]:
            continue
        rs = {"polarity": e["polarity"], "adduct": e["adduct"], "precursor_mz": e["precursor_mz"],
              "rt": e["rt"], "fragments": e["fragments"], "is_standard": e["is_standard"],
              "source": e["source"]}
        key = (e["name"].strip().lower(), e["formula"])
        if key in index:
            i = index[key]
            if i not in copied:
                out[i] = dict(out[i])
                out[i]["ref_spectra"] = list(out[i].get("ref_spectra", []) or [])
                copied.add(i)
            if rs not in out[i]["ref_spectra"]:
                out[i]["ref_spectra"].append(rs)
        else:
            m = compute_mass(e["formula"])
            if m <= 0:
                continue
            new = {"name": e["name"], "name_bg": e["name"], "formula": e["formula"],
                   "class": e["class"] or "Референтна библиотека", "mass": m,
                   "adduct_included": False, "source": f"Референтна библиотека ({e['origin']})",
                   "refs": [e["source"]] if e["source"] else [], "ref_spectra": [rs]}
            index[key] = len(out)
            copied.add(len(out))
            out.append(new)
    return out


# ==========================================================
# СПЕКТРАЛНО СХОДСТВО
# ==========================================================
def spectral_similarity(q_mz, q_int, ref_frags, precursor_mz, tol_ppm=10.0, min_da=0.005):
    """Cosine върху корен квадратен от интензитетите (стандартът в метаболомиката),
    с алчно сдвояване на пиковете. Прекурсорът и изотопите му се изключват.
    Връща dict: cosine, n_matched, n_ref, frac, pairs [(q_mz, ref_mz)]."""
    lim = (precursor_mz or 1e9) - 1.0
    q = [(m, i) for m, i in zip(q_mz, q_int) if m < lim and i > 0]
    r = [(m, i) for m, i in ref_frags if m < lim and i > 0]
    if not q or not r:
        return {"cosine": 0.0, "n_matched": 0, "n_ref": len(r), "frac": 0.0, "pairs": []}
    qmax = max(i for _, i in q)
    rmax = max(i for _, i in r)
    q = [(m, i / qmax) for m, i in q]
    r = [(m, i / rmax) for m, i in r]
    used, dot, pairs = set(), 0.0, []
    for rm, ri in sorted(r, key=lambda t: -t[1]):
        tol = max(rm * tol_ppm / 1e6, min_da)
        best, bd = None, None
        for k, (qm, qi) in enumerate(q):
            if k in used:
                continue
            d = abs(qm - rm)
            if d <= tol and (bd is None or d < bd):
                best, bd = k, d
        if best is not None:
            used.add(best)
            dot += math.sqrt(q[best][1] * ri)
            pairs.append((q[best][0], rm))
    nq = math.sqrt(sum(i for _, i in q))
    nr = math.sqrt(sum(i for _, i in r))
    cos = dot / (nq * nr) if nq and nr else 0.0
    return {"cosine": round(min(1.0, cos), 3), "n_matched": len(pairs), "n_ref": len(r),
            "frac": len(pairs) / len(r), "pairs": pairs}


def search_library(entries, precursor_mz, q_mz, q_int, polarity, tol_ppm=10.0, rt=None,
                   rt_tol=0.2, min_cos=0.7, min_matched=2):
    """Всички референтни спектри със същия прекурсор и полярност, оценени срещу
    измерения спектър. Най-доброто съвпадение е първо."""
    hits = []
    for e in entries:
        if e["polarity"] and polarity and e["polarity"] != polarity:
            continue
        if not e["precursor_mz"] or not e["fragments"]:
            continue
        ppm = (precursor_mz - e["precursor_mz"]) / e["precursor_mz"] * 1e6
        if abs(ppm) > tol_ppm:
            continue
        sim = spectral_similarity(q_mz, q_int, e["fragments"], precursor_mz, tol_ppm)
        rt_ok = None
        if rt is not None and e["rt"] is not None:
            rt_ok = abs(rt - e["rt"]) <= rt_tol
        need = min(min_matched, sim["n_ref"])
        passed = sim["cosine"] >= min_cos and sim["n_matched"] >= max(1, need)
        score = 100 * (0.65 * sim["cosine"] + 0.35 * sim["frac"])
        score -= 5 * min(abs(ppm) / max(tol_ppm, 1e-6), 1.0)
        if rt_ok is True:
            score += 8
        elif rt_ok is False:
            score -= 15
        if passed and e["is_standard"] and rt_ok:
            level = "Ниво 1 — потвърдена (собствен стандарт: MS/MS + RT)"
        elif passed and rt_ok is not False:
            level = "Ниво 2a — библиотечен спектър"
        elif passed:
            level = "Ниво 2a? — спектърът съвпада, но RT не"
        else:
            level = "под прага на сходство"
        hits.append({"entry": e, "ppm": round(ppm, 2), "rt_ok": rt_ok, "passed": passed,
                     "score": round(max(0.0, min(100.0, score)), 1), "level": level, **sim})
    hits.sort(key=lambda h: (-h["passed"], -h["score"]))
    return hits


def hits_table(hits):
    return pd.DataFrame([{
        "Съединение": h["entry"]["name"], "Формула": h["entry"]["formula"] or "—",
        "Адукт": h["entry"]["adduct"], "Δ прекурсор (ppm)": h["ppm"],
        "Сходство (cosine)": h["cosine"],
        "Съвпаднали фрагменти": f"{h['n_matched']}/{h['n_ref']}",
        "Оценка": h["score"], "Ниво": h["level"],
        "Източник": f"{h['entry']['origin']}: {h['entry']['source']}"[:80]} for h in hits])


def pick_labels(mz, inten, n=25, min_rel=2.0):
    """Кои пикове да получат етикет с m/z: най-интензивните, без застъпване."""
    mz = [float(m) for m in mz]
    a = [abs(float(i)) for i in inten]
    if not mz:
        return []
    top = max(a) or 1.0
    span = (max(mz) - min(mz)) or 1.0
    order = sorted(range(len(mz)), key=lambda k: -a[k])
    kept = []
    for k in order:
        if a[k] < min_rel / 100 * top or len(kept) >= n:
            break
        if all(abs(mz[k] - mz[j]) > 0.01 * span for j in kept):
            kept.append(k)
    return kept


def _label_stems(fig, mz, y, side=1, n=20, color="#212529"):
    import plotly.graph_objects as go
    idx = pick_labels(mz, y, n)
    if not idx:
        return
    fig.add_trace(go.Scatter(
        x=[mz[k] for k in idx], y=[y[k] for k in idx], mode="text",
        text=[f"{mz[k]:.4f}" for k in idx], textposition="top center" if side > 0 else "bottom center",
        textfont=dict(size=10, color=color), showlegend=False, hoverinfo="skip"))


def mirror_figure(q_mz, q_int, hit, title=""):
    """Огледална графика: измереният спектър нагоре, референтният надолу."""
    import plotly.graph_objects as go
    e = hit["entry"]
    qmax = max(q_int) if len(q_int) else 1
    rmax = max(i for _, i in e["fragments"]) if e["fragments"] else 1
    matched_q = {round(p[0], 4) for p in hit["pairs"]}
    matched_r = {round(p[1], 4) for p in hit["pairs"]}
    fig = go.Figure()
    for m, i in zip(q_mz, q_int):
        col = "#1c4fa1" if round(m, 4) in matched_q else "#adb5bd"
        fig.add_trace(go.Scatter(x=[m, m], y=[0, i / qmax * 100], mode="lines",
                                 line=dict(color=col, width=2), showlegend=False,
                                 hovertemplate=f"измерен {m:.4f}<extra></extra>"))
    for m, i in e["fragments"]:
        col = "#f76707" if round(m, 4) in matched_r else "#ffc078"
        fig.add_trace(go.Scatter(x=[m, m], y=[0, -i / rmax * 100], mode="lines",
                                 line=dict(color=col, width=2), showlegend=False,
                                 hovertemplate=f"референтен {m:.4f}<extra></extra>"))
    _label_stems(fig, [m for m, _ in zip(q_mz, q_int)], [i / qmax * 100 for i in q_int], +1)
    _label_stems(fig, [m for m, _ in e["fragments"]],
                 [-i / rmax * 100 for _, i in e["fragments"]], -1)
    fig.add_hline(y=0, line_color="#495057", line_width=1)
    fig.update_layout(
        title=title or f"Измерен (горе) срещу {e['name']} (долу) · cosine {hit['cosine']:.2f} · "
                       f"{hit['n_matched']}/{hit['n_ref']} фрагмента",
        xaxis_title="m/z", yaxis_title="Относителен интензитет (%)", height=340,
        margin=dict(t=50, b=40), yaxis=dict(range=[-110, 110]))
    return fig
