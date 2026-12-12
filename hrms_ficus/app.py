# -*- coding: utf-8 -*-
import streamlit as st
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import bisect
import re
import io
import itertools
import os
import numpy as np

from polyphenol_db import (
    ATOMIC_MASSES, MASS_ELECTRON, MASS_PROTON,
    IONIZATION_MODES, POSITIVE_MODES, NEGATIVE_MODES, ALL_MODES,
    KNOWN_LOSS_NAMES, CONJUGATE_LOSSES, format_ion_formula,
    compute_mass, formula_ratios, is_chemically_plausible, rdbe,
    parse_formula, compute_mz, database_table, search_by_mass,
    get_full_database, get_all_classes, get_all_parts,
    EXTENDED_ADDUCTS, adduct_set_for, opposite_polarity_set,
    add_user_compound, delete_user_compound, load_user_compounds,
    FICUS_UNRESOLVED,
)
import project_store
import theoretical_ms
import fragmentation as frag
import lcms_reader as lcms
import reference_library as reflib
import spectral_db as sdb
import pubchem_ms
import github_sync
import polyphenol_db as _pdb
import handoff

try:
    from streamlit_ketcher import st_ketcher
    KETCHER_AVAILABLE = True
except ImportError:
    KETCHER_AVAILABLE = False

st.set_page_config(page_title="Advanced HRMS Polyphenol Analyzer", layout="wide", page_icon="🔬")

# ==========================================================
# СЪВМЕСТИМОСТ МЕЖДУ ВЕРСИИТЕ НА STREAMLIT
# ==========================================================
# В по-новите версии `use_container_width` е заменен с `width="stretch"` и
# връща предупреждение за остаряло API. Изборът се прави веднъж, при
# стартиране, така че програмата работи и със стари, и с нови версии.
try:
    _ST_VER = tuple(int(x) for x in st.__version__.split(".")[:2])
except Exception:
    _ST_VER = (1, 32)
WIDE = {"width": "stretch"} if _ST_VER >= (1, 49) else {"use_container_width": True}


# ==========================================================
# ЗАБРАНА ЗА АВТОМАТИЧЕН ПРЕВОД НА БРАУЗЪРА
# ==========================================================
# Google Translate в Chrome подменя текста в страницата; React (на който е
# направен Streamlit) после не намира собствените си елементи и пада с
# "NotFoundError: Failed to execute 'removeChild' on 'Node'". Затова страницата
# се маркира като български текст, който не се превежда.
def _no_browser_translate():
    """Маркира страницата lang=bg / translate=no. Работи с новите (st.html с
    JavaScript) и със старите версии на Streamlit (components.html)."""
    js = """<script>
try {
  const d = window.parent.document;
  d.documentElement.setAttribute("lang", "bg");
  d.documentElement.setAttribute("translate", "no");
  d.documentElement.classList.add("notranslate");
  if (!d.querySelector('meta[name="google"]')) {
    const m = d.createElement("meta"); m.name = "google"; m.content = "notranslate";
    d.head.appendChild(m);
  }
} catch (e) {}
</script>"""
    import inspect
    try:
        if "unsafe_allow_javascript" in inspect.signature(st.html).parameters:
            st.html(js, unsafe_allow_javascript=True)
            return
    except Exception:
        pass
    try:
        import streamlit.components.v1 as _components
        _components.html(js, height=0)
    except Exception:
        pass

_no_browser_translate()

# Работи ли програмата в Streamlit Community Cloud (там хранилището е в /mount/src)?
IS_CLOUD = os.path.isdir("/mount/src") or os.environ.get("HRMS_CLOUD") == "1"

# ==========================================================
# РАБОТНИ МЕСТА (навигация) И ЗАПАЗВАНЕ НА ПОЛЕТАТА
# ==========================================================
PAGES = {"🧪 LC-MS анализ": "lcms", "🔬 Спектър и идентификация": "spectrum",
         "📚 База и библиотека": "library", "🧰 Инструменти": "tools", "📁 Проекти": "projects"}
PAGE_LABELS = list(PAGES)
# Преход към друго работно място, поискан от бутон при предишното изпълнение
if "_nav_goto" in st.session_state:
    st.session_state["nav"] = st.session_state.pop("_nav_goto")

# Streamlit забравя стойностите на полетата, които не са на екрана. Повторното им
# записване ги запазва при смяна на работното място (папка, файл, настройки...).
_NO_PERSIST = {"lc_run_auto", "lc_open_feat", "lc_man_open1", "lc_man_open2",
               "lc_batch_run", "lc_upload", "lc_back", "lc_install_thermo"}
_PERSIST_PREFIXES = ("lc_", "keep_", "precursor_pick_", "precursor_manual_", "peak_sort",
                     "spec_use_blank", "spec_blank_fold", "spec_blank_ppm", "s1", "s2", "s3",
                     "quick_mz", "quick_mode", "quick_tol", "smiles_manual_input", "pred_mode",
                     "min_frag_mass", "db_browse_q", "lib_up_mode", "save_project_choice",
                     "save_note", "spec_lib_mirror")
for _k in list(st.session_state.keys()):
    if (isinstance(_k, str) and _k.startswith(_PERSIST_PREFIXES) and _k not in _NO_PERSIST
            and not _k.startswith("lc_upload")):
        try:
            st.session_state[_k] = st.session_state[_k]
        except Exception:
            pass


# ==========================================================
# ТЪМНА ТЕМА (CSS toggle)
# ==========================================================
if "dark_mode" not in st.session_state:
    st.session_state.dark_mode = False

DARK_CSS = """
<style>
.stApp { background-color: #0e1117; color: #e6e6e6; }
[data-testid="stSidebar"] { background-color: #161a23; }
.stDataFrame { background-color: #1c1f26; }
</style>
"""
if st.session_state.dark_mode:
    st.markdown(DARK_CSS, unsafe_allow_html=True)

if "ms_levels" not in st.session_state:
    st.session_state.ms_levels = []   # [{level, precursor_mz, df}]


# ==========================================================
# ПОМОЩНИ ФУНКЦИИ — ЕЛЕМЕНТЕН СЪСТАВ
# ==========================================================
def get_dbe_hint(d):
    if d == 0:
        return "Алифатна (наситена) верига."
    elif d == 1:
        return "1 двойна връзка (C=C или C=O) ИЛИ 1 пръстен."
    elif d == 2:
        return "2 двойни връзки, 2 пръстена ИЛИ 1 пръстен + 1 двойна връзка."
    elif d >= 4:
        hint = "Възможен АРОМАТЕН ПРЪСТЕН (мин. DBE 4)."
        if d > 4:
            hint += f" + още {d - 4} степени на ненаситеност."
        return hint
    return f"{d} пръстена/двойни връзки."


def auto_element_limits(neutral_mass):
    """Горни граници на броя атоми, СЪОБРАЗЕНИ С МАСАТА.

    Предишната версия използваше фиксирани max_c=30 / max_o=10, заради което
    съединения като рутин (C27H30O16, [M-H]- 609) бяха принципно ненамираеми —
    16-те кислорода надхвърляха тавана. Сега таванът се изчислява от самата
    маса: най-много колкото атома физически се побират в нея.
    """
    m = max(neutral_mass, 1.0)
    max_c = min(90, int(m / 12.0) + 1)
    max_o = min(40, int(m / 15.9949) + 1)
    max_n = min(10, int(m / 14.0031) + 1)
    max_s = min(4, int(m / 31.9721) + 1)
    return max_c, max_o, max_n, max_s


def get_formulas(target_mz, tolerance_ppm, mode="[M+H]+",
                 max_c=None, max_o=None, strict_ratios=True,
                 hc_range=(0.3, 2.5), oc_range=(0.0, 1.2),
                 allow_n=False, allow_s=False, max_results=400,
                 allow_radical=False):
    """Възможни брутни формули за дадено m/z.

    Алгоритъм: обхождат се само C, O (и по избор N, S), а броят водороди се
    ИЗЧИСЛЯВА от остатъчната маса, вместо да се обхожда още един цикъл. Това
    сваля сложността от O(C·O·H) до O(C·O) и позволява по-широки граници без
    забавяне.
    """
    if target_mz <= 0:
        return []
    adduct_mass = IONIZATION_MODES.get(mode, MASS_PROTON)
    target_neutral = target_mz - adduct_mass
    if target_neutral <= 0:
        return []

    auto_c, auto_o, auto_n, auto_s = auto_element_limits(target_neutral)
    max_c = auto_c if max_c is None else min(max_c, auto_c)
    max_o = auto_o if max_o is None else min(max_o, auto_o)
    max_n = auto_n if allow_n else 0
    max_s = auto_s if allow_s else 0

    mC, mH, mO = ATOMIC_MASSES["C"], ATOMIC_MASSES["H"], ATOMIC_MASSES["O"]
    mN, mS = ATOMIC_MASSES["N"], ATOMIC_MASSES["S"]
    tol_da = target_mz * tolerance_ppm / 1e6

    results = []
    for c in range(1, max_c + 1):
        rest_c = target_neutral - c * mC
        if rest_c < -tol_da:
            break
        for o in range(0, max_o + 1):
            rest_o = rest_c - o * mO
            if rest_o < -tol_da:
                break
            for n in range(0, max_n + 1):
                rest_n = rest_o - n * mN
                if rest_n < -tol_da:
                    break
                for s_at in range(0, max_s + 1):
                    rest = rest_n - s_at * mS
                    if rest < -tol_da:
                        break
                    h = int(round(rest / mH))
                    if h < 0 or h > 2 * c + 2 + n:
                        continue
                    calc_neutral = c * mC + h * mH + o * mO + n * mN + s_at * mS
                    calc_mz = calc_neutral + adduct_mass
                    error_ppm = abs(calc_mz - target_mz) / target_mz * 1e6
                    if error_ppm > tolerance_ppm:
                        continue
                    d = rdbe(c, h, o, n)
                    if d < 0:
                        continue
                    if not allow_radical and abs(d - round(d)) > 1e-6:
                        continue
                    if strict_ratios and not is_chemically_plausible(
                            c, h, o, hc_range, oc_range, n=n, allow_radical=allow_radical):
                        continue
                    counts = {"C": c, "H": h}
                    if o:
                        counts["O"] = o
                    if n:
                        counts["N"] = n
                    if s_at:
                        counts["S"] = s_at
                    neutral_formula = "".join(
                        f"{el}{cnt}" if cnt > 1 else el
                        for el, cnt in (("C", c), ("H", h), ("N", n), ("O", o), ("S", s_at))
                        if cnt > 0)
                    results.append({
                        "Целево m/z": round(target_mz, 4),
                        "Йонна Формула": format_ion_formula(0, 0, 0, mode, counts=counts),
                        "Неутрална Формула": neutral_formula,
                        "Грешка (ppm)": round(error_ppm, 2),
                        "DBE": d if abs(d - round(d)) > 1e-6 else int(round(d)),
                        "Структурна подсказка": get_dbe_hint(int(d)),
                    })
                    if len(results) >= max_results:
                        results.sort(key=lambda r: abs(r["Грешка (ppm)"]))
                        return results
    results.sort(key=lambda r: abs(r["Грешка (ppm)"]))
    return results


# ==========================================================
# ЗАГУБИ (ОТЦЕПВАНИЯ) — предварително изчислена таблица
# ==========================================================
@st.cache_data(show_spinner=False)
def _build_loss_table(max_c=16, max_h=32, max_o=10):
    """Сортирана таблица (маса, формула) на всички правдоподобни CHO загуби.

    Строи се веднъж и се търси с двоично търсене. Старият вариант правеше
    троен вложен цикъл (~4500 итерации) за ВСЯКА двойка пикове — при 100 пика
    това са над 20 милиона итерации на анализ.
    """
    table = []
    for c in range(0, max_c + 1):
        for o in range(0, max_o + 1):
            for h in range(0, max_h + 1):
                if c == 0 and h == 0 and o == 0:
                    continue
                if c > 0 and h > 2 * c + 2:
                    continue
                mass = (c * ATOMIC_MASSES["C"] + h * ATOMIC_MASSES["H"]
                        + o * ATOMIC_MASSES["O"])
                if mass > 400:
                    continue
                parts = []
                if c > 0:
                    parts.append(f"C{c}" if c > 1 else "C")
                if h > 0:
                    parts.append(f"H{h}" if h > 1 else "H")
                if o > 0:
                    parts.append(f"O{o}" if o > 1 else "O")
                table.append((mass, "".join(parts)))
    table.sort(key=lambda t: t[0])
    return table


def calculate_loss_formula(mass_diff, tolerance_da):
    """Най-подходящата формула на неутралната загуба + интерпретация.

    Първо се проверяват известните конюгатни загуби (гликозиди, сулфат,
    малонил) — те са по-информативни от суровата CHO комбинация.
    """
    # Разстоянието ¹³C-¹²C (1.00335) не е отцепване, а изотопен спътник.
    # Без тази проверка то се тълкува като "загуба на H" и замърсява картата.
    if abs(mass_diff - 1.0033548) <= max(tolerance_da, 0.004):
        return ("¹³C изотоп", abs(mass_diff - 1.0033548),
                "изотопен спътник M+1, а не неутрална загуба")
    if abs(mass_diff - 2.0067096) <= max(tolerance_da, 0.004):
        return ("¹³C₂ изотоп", abs(mass_diff - 2.0067096),
                "изотопен спътник M+2, а не неутрална загуба")

    best_conj = ("Неизвестна", float("inf"), "")
    for conj_name, (conj_mass, conj_comment) in CONJUGATE_LOSSES.items():
        err = abs(conj_mass - mass_diff)
        if err <= tolerance_da and err < best_conj[1]:
            best_conj = (conj_name, err, conj_comment)
    if best_conj[0] != "Неизвестна":
        return best_conj

    table = _build_loss_table()
    masses = [t[0] for t in table]
    lo = bisect.bisect_left(masses, mass_diff - tolerance_da)
    hi = bisect.bisect_right(masses, mass_diff + tolerance_da)
    best_formula, best_error = "Неизвестна", float("inf")
    for mass, formula in table[lo:hi]:
        err = abs(mass - mass_diff)
        if err < best_error:
            best_error, best_formula = err, formula
    if best_formula == "Неизвестна":
        return best_conj
    name, comment = KNOWN_LOSS_NAMES.get(best_formula, ("", ""))
    return best_formula, best_error, (f"{name} — {comment}" if name else comment)


def find_all_losses(mzs, tolerance_ppm=10.0, max_loss=150, max_pairs=8000):
    """Карта на всички отцепвания между пиковете.

    Толерансът е в ppm и се превръща в Da спрямо ПО-ВИСОКОТО m/z от двойката —
    там е реалната скала на измерването. Грешката също се докладва в ppm,
    отнесена към същото m/z, за да е сравнима с останалите таблици.
    """
    losses_results = []
    mzs = sorted(set(mzs), reverse=True)
    n_pairs = 0
    for i in range(len(mzs)):
        for j in range(i + 1, len(mzs)):
            mz_hi, mz_lo = mzs[i], mzs[j]
            mass_diff = mz_hi - mz_lo
            if mass_diff > max_loss:
                continue
            n_pairs += 1
            if n_pairs > max_pairs:
                return losses_results
            tol_da = mz_hi * tolerance_ppm / 1e6
            formula, err_da, comment = calculate_loss_formula(mass_diff, tol_da)
            desc = f"- {formula}" if formula != "Неизвестна" else "Сложна/Неизвестна загуба"
            if comment:
                desc += f" ({comment})"
            losses_results.append({
                "От йон (m/z)": round(mz_hi, 4),
                "Към фрагмент (m/z)": round(mz_lo, 4),
                "Загуба (\u0394 m/z)": round(mass_diff, 4),
                "Формула на загубата": formula,
                "Описание / Интерпретация": desc,
                "Грешка (ppm)": (round(err_da / mz_hi * 1e6, 2)
                                 if err_da != float("inf") else None),
                "Грешка (Da)": round(err_da, 5) if err_da != float("inf") else None,
            })
    return losses_results


# ==========================================================
# ИДЕНТИФИКАЦИЯ
# ==========================================================
def identify_precursor(mz, mode, tolerance_ppm, db, max_conjugates=2,
                       adducts=None):
    """Съпоставя m/z с базата — през всеки адукт от избраната полярност,
    директно или през гликозидни/фаза-II конюгати.

    `adducts` е списък от имена от EXTENDED_ADDUCTS. По подразбиране се обхожда
    целият набор на полярността на `mode`: неутрален лактон като лолиолида може
    изобщо да не даде [M−H]⁻, а да се види само като формиатен адукт [M+HCOO]⁻
    или като димер [2M−H]⁻ — при търсене само по един адукт такова съединение
    просто не се намира.

    Търсенето е обърнато: за всяка комбинация адукт × конюгат се търси веднъж в
    сортиран индекс по маса (двоично търсене), вместо за всяко съединение да се
    пробват всички комбинации.
    """
    if mz <= 0:
        return []
    if adducts is None:
        adducts = adduct_set_for(mode)
    tol_da = mz * tolerance_ppm / 1e6
    is_positive = any(a.endswith("+") for a in adducts)
    matches = []
    seen = set()

    # --- преформирани катиони (антоцианини) ---
    # Флавилиевият катион не присъединява протон и не може да даде [M-H]-,
    # затова в негативен режим изобщо не се предлага.
    if is_positive:
        for cmpd in db:
            if not cmpd.get("adduct_included"):
                continue
            ion_mass = cmpd["mass"] - MASS_ELECTRON
            err_ppm = abs(ion_mass - mz) / mz * 1e6
            if err_ppm <= tolerance_ppm:
                key = (cmpd["name"], "cation")
                if key not in seen:
                    seen.add(key)
                    matches.append({**cmpd, "match_type": "директен катион (преформиран йон)",
                                    "adduct": "M+", "error_ppm": round(err_ppm, 2),
                                    "n_conjugates": 0, "conjugates": []})

    neutral_db = [c for c in db if not c.get("adduct_included")]

    conj_items = list(CONJUGATE_LOSSES.items())
    conj_combos = [((), 0.0)]
    if max_conjugates >= 1:
        conj_combos += [((n,), m[0]) for n, m in conj_items]
    if max_conjugates >= 2:
        for (n1, (m1, _)), (n2, (m2, _)) in itertools.combinations_with_replacement(conj_items, 2):
            conj_combos.append(((n1, n2), m1 + m2))

    for adduct in adducts:
        n_mol, shift = EXTENDED_ADDUCTS[adduct]
        neutral_from_ion = (mz - shift) / n_mol
        if neutral_from_ion <= 50:
            continue
        tol_neutral = tol_da / n_mol

        for names, total_conj in conj_combos:
            residual = neutral_from_ion - total_conj
            if residual <= 50:
                continue
            for cmpd in search_by_mass(neutral_db, residual, tol_neutral):
                calc_mz = n_mol * (cmpd["mass"] + total_conj) + shift
                err_ppm = abs(calc_mz - mz) / mz * 1e6
                if err_ppm > tolerance_ppm:
                    continue
                if not names:
                    label = adduct
                elif len(names) == 1:
                    label = f"{adduct} + {names[0]}"
                elif names[0] == names[1]:
                    label = f"{adduct} + 2x {names[0]}"
                else:
                    label = f"{adduct} + " + " + ".join(names)
                key = (cmpd["name"], label)
                if key in seen:
                    continue
                seen.add(key)
                matches.append({**cmpd, "match_type": label, "adduct": adduct,
                                "error_ppm": round(err_ppm, 2),
                                "n_conjugates": len(names), "conjugates": list(names)})

    # Подредба: първо основният адукт, после броят конюгати, накрая точността.
    def _adduct_rank(a):
        try:
            return adducts.index(a)
        except ValueError:
            return len(adducts)

    matches.sort(key=lambda m: (m["n_conjugates"], _adduct_rank(m.get("adduct", "")),
                                m["error_ppm"]))
    return matches


# Кои неутрални отцепвания се очакват при даден кандидат. Освен явните
# гликозидни окончания се разпознават и тривиалните имена на гликозиди
# (рутин, изокверцетин, витексин...), които иначе не съдържат думата "гликозид".
def evaluate_candidate(candidate, precursor_mz, peak_mzs, intensities, polarity,
                       tol_ppm):
    """Пълна оценка на един кандидат срещу наблюдавания спектър.

    Заменя предишната `confirm_with_fragments`, която само броеше няколко общи
    загуби. Сега всеки пик се тълкува през фрагментационния модел: диагностични
    литературни йони на ядрото, стъпаловидно отцепване на захарите, класови
    загуби, а за останалите — дали изобщо са съставими от атомите на кандидата.
    """
    return frag.annotate_spectrum(
        candidate, precursor_mz, peak_mzs, polarity, tol_ppm,
        conjugates=candidate.get("conjugates", []), intensities=intensities)


def score_candidate(match, summary, mode, tolerance_ppm=10.0):
    """Доверие в кандидата — четири независими източника на доказателство.

    Точността по маса вече НЕ е основното: тя стига до 35 т., защото всички
    изомери с еднаква брутна формула я получават еднаква и тя не различава
    нищо. Тежестта е преместена там, където наистина се решава кой е
    кандидатът — доколко спектърът се обяснява с него.

        до 35 т. — точност по маса на прекурсора спрямо толеранса
        до 25 т. — дял от интензитета на спектъра, обяснен с този кандидат
        до 30 т. — диагностични литературни йони на точно това ядро
        до 10 т. — съединението е реално докладвано в Ficus carica
      минус       — необяснени интензивни пикове, конюгати, екзотичен адукт
    """
    tol = max(tolerance_ppm, 1e-6)
    score = 35.0 * max(0.0, 1.0 - match["error_ppm"] / tol)
    score += 25.0 * summary.get("explained_intensity_frac", 0.0)
    n_diag = summary.get("n_diagnostic", 0)
    if summary.get("has_reference_ions"):
        score += 30.0 * min(1.0, n_diag / 2.0)
    else:
        # няма литературни йони за това ядро -> заместваме с по-слабото
        # доказателство от класовите/захарните правила, но с по-нисък таван
        score += 15.0 * min(1.0, summary.get("n_rule_matched", 0) / 3.0)

    src = match.get("source", "")
    if "Ficus" in src or "преглед" in src:
        score += 10.0

    n_peaks = max(1, summary.get("n_peaks", 0))
    frac_unexplained = summary.get("n_unexplained", 0) / n_peaks
    score -= 20.0 * frac_unexplained

    score -= 10.0 * match["n_conjugates"]
    _adduct = match.get("adduct", "")
    if _adduct.startswith("[2M"):
        score -= 12.0
    elif "H2O" in _adduct:
        score -= 8.0
    elif _adduct not in ("[M+H]+", "[M-H]-", "M+", "M+• (EI)"):
        score -= 5.0
    if match.get("is_gcms") and mode != "M (неутрална, без адукт)":
        score -= 30.0
    return max(0.0, min(100.0, score))


def identification_level(summary, score):
    """Ниво на идентификация по смисъла на Metabolomics Standards Initiative
    (Sumner et al. 2007). Софтуерът не може да достигне Ниво 1 — то изисква
    сравнение с референтен стандарт при същите условия."""
    if summary.get("n_diagnostic", 0) >= 2 and score >= 75:
        return ("Ниво 2 — предполагаема структура",
                "съвпадат ≥2 диагностични йона от литературата за това ядро")
    if summary.get("n_rule_matched", 0) >= 2 and score >= 55:
        return ("Ниво 3 — предполагаем клас съединения",
                "фрагментацията пасва на класа, но не определя еднозначно изомера")
    return ("Ниво 4 — само точна маса",
            "няма фрагментно потвърждение — само съвпадение по маса")


def confidence_label(score):
    """Прагове, съобразени със състава на оценката: съвпадение само по точна
    маса, без нито един обяснен фрагмент, не може да мине за 'висока'."""
    if score >= 80:
        return "Висока", "#1e7d34", "#e6f9ec"
    elif score >= 50:
        return "Средна", "#a67c00", "#fff8e1"
    return "Ниска", "#666666", "#f2f2f2"


def isotope_check(df, precursor_mz, candidate_c_count, tol_da=0.01):
    """Търси M+1 пик и оценява приблизителния брой въглероди по интензитета му."""
    m1_target = precursor_mz + 1.003355
    match = df[(df["m/z"] >= m1_target - tol_da) & (df["m/z"] <= m1_target + tol_da)]
    if match.empty:
        return None
    m0_row = df[(df["m/z"] >= precursor_mz - tol_da) & (df["m/z"] <= precursor_mz + tol_da)]
    if m0_row.empty:
        return None
    i0 = m0_row["Rel. Abundance"].max()
    i1 = match["Rel. Abundance"].max()
    if i0 == 0:
        return None
    ratio_pct = (i1 / i0) * 100
    est_c = ratio_pct / 1.1
    consistent = abs(est_c - candidate_c_count) <= max(2, candidate_c_count * 0.35)
    return {"observed_ratio_pct": round(ratio_pct, 2), "estimated_c": round(est_c, 1),
            "candidate_c": candidate_c_count, "consistent": consistent}


# ==========================================================
# ЧЕТЕНЕ НА ФАЙЛ СЪС СПЕКТЪР
# ==========================================================
def read_spectrum_file(uploaded_file):
    """Гъвкав парсер на експортирани списъци с пикове.

    Разпознава разделителя и различни имена на колони, а ако файлът НЯМА
    заглавен ред (само две числови колони — често при експорт от MestreNova),
    се чете позиционно.
    """
    # Без seek(0) повторното четене при всяко пре-изчертаване на страницата
    # връща празен низ, защото четецът е останал в края на файла.
    uploaded_file.seek(0)
    raw = uploaded_file.read()
    text = raw.decode("utf-8", errors="ignore") if isinstance(raw, bytes) else raw
    if not text.strip():
        return None

    try:
        df = pd.read_csv(io.StringIO(text), sep=None, engine="python", on_bad_lines="skip")
    except Exception:
        return None
    df.columns = [str(c).strip() for c in df.columns]
    df = df.loc[:, ~df.columns.str.match(r"^Unnamed.*$|^$")]

    mz_priority = ["m/z", "mz", "m/z (da)", "mass", "m/z observed", "precursor m/z"]
    ab_priority = ["rel. abundance", "relative intensity", "intensity %", "intensity",
                   "abundance", "height"]

    def find_col(priority_list):
        cols_lower = {c.lower().strip(): c for c in df.columns}
        for pref in priority_list:
            if pref in cols_lower:
                return cols_lower[pref]
        return None

    mz_col = find_col(mz_priority)
    ab_col = find_col(ab_priority)

    if mz_col is None or ab_col is None:
        # файл без заглавен ред: чете се отново, позиционно
        try:
            df2 = pd.read_csv(io.StringIO(text), sep=None, engine="python",
                              header=None, on_bad_lines="skip")
        except Exception:
            return None
        num_cols = [c for c in df2.columns
                    if pd.to_numeric(df2[c], errors="coerce").notna().mean() > 0.8]
        if len(num_cols) < 2:
            return None
        df = df2[num_cols[:2]].copy()
        df.columns = ["m/z", "Rel. Abundance"]
    else:
        df = df[[mz_col, ab_col]].rename(columns={mz_col: "m/z", ab_col: "Rel. Abundance"})

    df["m/z"] = pd.to_numeric(df["m/z"], errors="coerce")
    df["Rel. Abundance"] = pd.to_numeric(df["Rel. Abundance"], errors="coerce")
    df = df.dropna(subset=["m/z", "Rel. Abundance"])
    df = df[df["m/z"] > 0]
    if df.empty:
        return None
    peak_max = df["Rel. Abundance"].max()
    if peak_max > 100 or peak_max <= 0:
        df["Rel. Abundance"] = df["Rel. Abundance"] / peak_max * 100
    return df.reset_index(drop=True)


def to_excel_bytes(sheets: dict):
    output = io.BytesIO()
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        wrote = False
        for name, df in sheets.items():
            if df is not None and not df.empty:
                df.to_excel(writer, sheet_name=name[:31], index=False)
                wrote = True
        if not wrote:
            pd.DataFrame({"—": ["няма данни"]}).to_excel(writer, sheet_name="Empty", index=False)
    return output.getvalue()


# ==========================================================
# ИДЕНТИФИКАЦИЯ НА ЕДИН СПЕКТЪР (обща за LC-MS, batch и др.)
# ==========================================================
MAIN_ADDUCTS = {"[M-H]-", "[M+H]+", "M+", "M+• (EI)"}
_H_ATOM = ATOMIC_MASSES["H"]


def _has_peak(target, pool, tol_ppm, exclude=None):
    tol = max(target * tol_ppm / 1e6, 0.001)
    for p in pool:
        if exclude is not None and abs(p - exclude) <= max(exclude * tol_ppm / 1e6, 0.001):
            continue
        if abs(p - target) <= tol:
            return True
    return False


def plausibility_reason(match, precursor_mz, pool, tol_ppm, annos=None, is_msms=False,
                        confirm_adducts=True):
    """Защо кандидатът е химически невъзможен или непотвърден (None = приет).

    Правила (строг режим):
      1. ESI йонизация изисква хетероатом (O/N/S/P) — въглеводородите не дават
         [M−H]⁻, [M+H]⁺ или адукти; изключение е GC-MS/EI.
      2. Загуба на вода ([M−H−H2O]⁻, [M+H−H2O]⁺) изисква поне 2 O и 4 H.
      3. Адукт, различен от [M−H]⁻/[M+H]⁺, е приет само ако в данните има и
         ДРУГ йон на същата молекула (напр. [M−H]⁻ до [M+HCOO]⁻, мономер до димер).
      4. Хипотетичен конюгат (захар/ацил, който го НЯМА в базата като цяло
         съединение) е приет само с основния адукт И ако се вижда йонът на
         аглукона (отцепване на целия конюгат) — иначе е измислица.
      5. При MS/MS: ако най-интензивен фрагмент (≥40 %) не може да се състави от
         атомите на кандидата, кандидатът противоречи на спектъра.
    """
    adduct = match.get("adduct", "")
    conj = list(match.get("conjugates", []) or [])
    if adduct == "M+• (EI)":
        return None
    counts = dict(parse_formula(match["formula"]))
    for cname in conj:
        for el, n in frag.parse(frag.CONJUGATE_FORMULAS.get(cname, "")).items():
            counts[el] = counts.get(el, 0) + n
    if sum(counts.get(e, 0) for e in ("O", "N", "S", "P")) == 0 and not match.get("adduct_included"):
        return "няма хетероатом (O/N/S) — не се йонизира чрез ESI"
    if "H2O" in adduct and (counts.get("O", 0) < 2 or counts.get("H", 0) < 4):
        return "загуба на H2O е невъзможна при този елементен състав"
    if conj and adduct not in MAIN_ADDUCTS:
        return f"адукт {adduct} + хипотетичен конюгат — двойна спекулация, не се приема"

    neutral = match["mass"] + sum(CONJUGATE_LOSSES[c][0] for c in conj)
    if adduct not in MAIN_ADDUCTS and adduct in EXTENDED_ADDUCTS and confirm_adducts:
        others = [x for x in adduct_set_for(adduct)
                  if x != adduct and EXTENDED_ADDUCTS[x][0] == 1 and "H2O" not in x]
        if not any(_has_peak(neutral + EXTENDED_ADDUCTS[x][1], pool, tol_ppm, precursor_mz)
                   for x in others):
            main = "[M-H]-" if adduct.endswith("-") else "[M+H]+"
            return (f"{adduct} не е потвърден — в данните липсва друг йон на същата молекула "
                    f"(напр. {main} при m/z {neutral + EXTENDED_ADDUCTS[main][1]:.4f})")

    if conj:
        shift = EXTENDED_ADDUCTS.get(adduct, (1, 0.0))[1]
        agl = match["mass"] + shift
        cands = [agl, agl - _H_ATOM] if adduct.endswith("-") else [agl, agl + _H_ATOM]
        if not any(_has_peak(t, pool, tol_ppm, precursor_mz) for t in cands):
            return (f"хипотетичен конюгат ({' + '.join(conj)}) без потвърждение: в спектъра "
                    f"няма йона на аглукона при m/z {agl:.4f}")

    if is_msms and annos:
        bad = [a for a in annos if a.get("Вид") == "необяснен" and a.get("Интензитет (%)", 0) >= 40]
        if bad:
            b0 = max(bad, key=lambda a: a["Интензитет (%)"])
            return (f"фрагментът m/z {b0['m/z']:.4f} ({b0['Интензитет (%)']:.0f} %) не може да се "
                    f"образува от атомите на {match['formula']} — противоречи на спектъра")
    return None


def filter_candidates(ranked, precursor_mz, pool, tol_ppm, is_msms=False, strict=True,
                      confirm_adducts=True):
    """Разделя [(score, summary, match, annos)] на приети и отхвърлени (с причина)."""
    if not strict:
        return ranked, []
    kept, rejected = [], []
    for item in ranked:
        why = plausibility_reason(item[2], precursor_mz, pool, tol_ppm, item[3], is_msms,
                                  confirm_adducts)
        if why:
            rejected.append((item, why))
        else:
            kept.append(item)
    return kept, rejected


def rejected_table(rejected):
    return pd.DataFrame([{
        "Съединение": m.get("name_bg") or m["name"], "Формула": m["formula"],
        "Тип съвпадение": m["match_type"], "Грешка (ppm)": m["error_ppm"],
        "Причина за отхвърляне": why} for (sc, summ, m, an), why in rejected])


def rank_candidates(precursor_mz, frag_mzs, intensities, mode, tol_ppm, db,
                    max_conj, adducts, pool=None, is_msms=False, strict=True, pol=None):
    """Всички кандидати за прекурсора, оценени срещу спектъра и филтрирани.
    Връща (приети [(score, summary, match, annotations)], отхвърлени [(item, причина)])."""
    matches = identify_precursor(precursor_mz, mode, tol_ppm, db, max_conj, adducts)
    if pol is None:
        pol = "-" if mode in NEGATIVE_MODES else "+"
    out = []
    for m in matches:
        annos, summ = evaluate_candidate(m, precursor_mz, frag_mzs, intensities, pol, tol_ppm)
        out.append((score_candidate(m, summ, mode, tol_ppm), summ, m, annos))
    out.sort(key=lambda t: -t[0])
    if pool is None:
        pool = list(frag_mzs)
    return filter_candidates(out, precursor_mz, pool, tol_ppm, is_msms, strict)


def main_adducts_for(mode):
    """Молекулният йон за режима: [M−H]⁻, [M+H]⁺ (и преформираните катиони) или M+• (EI)."""
    if mode in NEGATIVE_MODES:
        return ["[M-H]-"]
    if str(mode).startswith("M ("):
        return ["M+• (EI)"]
    return ["[M+H]+"]


ION_ONLY_LEVEL = "Ниво 3 — само молекулен йон (точна маса)"


def ion_only_rank(precursor_mz, frag_mzs, intensities, mode, tol_ppm, db, pol=None):
    """Кандидати САМО по молекулния йон: основният адукт, без хипотетични конюгати и без
    филтриране по фрагментите. Подредени по грешката в ppm (фрагментите само подреждат
    изомерите с еднаква маса). Изключват се само невъзможните за ESI (без хетероатом)."""
    ranked, _ = rank_candidates(precursor_mz, frag_mzs, intensities, mode, tol_ppm, db, 0,
                                main_adducts_for(mode), strict=False, pol=pol)
    kept = []
    for item in ranked:
        m = item[2]
        cnt = dict(parse_formula(m["formula"]))
        if (m.get("adduct") != "M+• (EI)" and not m.get("adduct_included")
                and sum(cnt.get(e, 0) for e in ("O", "N", "S", "P")) == 0):
            continue
        kept.append(item)
    kept.sort(key=lambda t: (t[2]["error_ppm"], -t[0]))
    return kept, []


def lcms_identify_feature(feat, spec_mz, spec_int, mode, tol_ppm, db, max_conj, adducts,
                          ms1_pool=None, is_msms=False, strict=True, lib_hits=None,
                          ion_only=False, odb_hits=None):
    """Идентификация на един хроматографски пик по спектъра му.
    Връща (ред_за_таблицата, DataFrame_с_кандидатите, DataFrame_с_отхвърлените)."""
    pmz = round(float(feat["mz"]), 4)
    mz4 = [round(float(m), 4) for m in spec_mz]
    ints = {m: float(v) for m, v in zip(mz4, spec_int)}
    frag_mzs = [m for m in mz4 if abs(m - pmz) > 1e-6]
    pool = list(frag_mzs) + [float(x) for x in (ms1_pool if ms1_pool is not None else [])]
    if ion_only:
        ranked, rejected = ion_only_rank(pmz, frag_mzs, ints, mode, tol_ppm, db)
    else:
        ranked, rejected = rank_candidates(pmz, frag_mzs, ints, mode, tol_ppm, db, max_conj,
                                           adducts, pool=pool, is_msms=is_msms, strict=strict)
    row = {"Най-вероятно съединение": "—", "Формула": "—", "Адукт": "—",
           "Грешка (ppm)": None, "Диагн. йони": 0, "Обяснен инт. (%)": 0.0,
           "Доверие": 0.0, "Ниво на доверие": "—", "Ниво MSI": "—",
           "Изомери със същата формула": "", "Кандидати": 0,
           "Отхвърлени (невъзможни/непотвърдени)": len(rejected)}
    cand_rows = []
    for sc, summ, m, _a in ranked[:15]:
        cand_rows.append({
            "Съединение": m.get("name_bg") or m["name"], "Клас": m["class"],
            "Формула": m["formula"], "Тип съвпадение": m["match_type"],
            "Грешка (ppm)": m["error_ppm"], "Диагн. йони": summ["n_diagnostic"],
            "Обяснени пикове": f"{summ['n_peaks'] - summ['n_unexplained']}/{summ['n_peaks']}",
            "Обяснен инт. (%)": round(100 * summ["explained_intensity_frac"], 1),
            "Доверие": round(sc, 1),
            "Ниво MSI": ION_ONLY_LEVEL if ion_only else identification_level(summ, sc)[0],
            "Цитати": "; ".join(m.get("refs", []))[:100] or "—"})
    if ranked:
        sc, summ, m, _a = ranked[0]
        same = [ (x[2].get("name_bg") or x[2]["name"]) for x in ranked[1:]
                 if x[2]["formula"] == m["formula"]]
        row.update({
            "Най-вероятно съединение": m.get("name_bg") or m["name"],
            "Формула": m["formula"], "Адукт": m["match_type"],
            "Грешка (ppm)": m["error_ppm"], "Диагн. йони": summ["n_diagnostic"],
            "Обяснен инт. (%)": round(100 * summ["explained_intensity_frac"], 1),
            "Доверие": round(sc, 1), "Ниво на доверие": confidence_label(sc)[0],
            "Ниво MSI": identification_level(summ, sc)[0].split(" —")[0],
            "Изомери със същата формула": ", ".join(dict.fromkeys(same))[:150],
            "Кандидати": len(ranked)})
    row["Основание"] = "правила + фрагментация" if ranked else "—"
    if ion_only and ranked:
        sc0 = min(float(row["Доверие"] or 0), 60.0)
        row.update({"Основание": "само молекулен йон (точна маса)", "Доверие": round(sc0, 1),
                    "Ниво на доверие": confidence_label(sc0)[0], "Ниво MSI": "Ниво 3"})
    best_lib = next((h for h in (lib_hits or []) if h["passed"]), None)
    row["Библиотека"] = (f"{best_lib['entry']['name'][:40]} · cos {best_lib['cosine']:.2f} · "
                         f"{best_lib['n_matched']}/{best_lib['n_ref']}" if best_lib
                         else ("под прага" if lib_hits else "—"))
    if best_lib:
        e = best_lib["entry"]
        sc = max(float(row["Доверие"] or 0), best_lib["score"])
        row.update({"Най-вероятно съединение": e["name"],
                    "Формула": e["formula"] or row["Формула"], "Адукт": e["adduct"],
                    "Грешка (ppm)": abs(best_lib["ppm"]), "Доверие": round(sc, 1),
                    "Ниво на доверие": confidence_label(sc)[0],
                    "Ниво MSI": best_lib["level"].split(" —")[0],
                    "Основание": "библиотечен спектър"})
    best_odb = next((h for h in (odb_hits or []) if h["passed"]), None)
    row["Отворена база"] = (f"{best_odb['name'][:40]} · {best_odb['score'] * 100:.0f} % · "
                            f"{best_odb['db']}" if best_odb else ("под прага" if odb_hits else "—"))
    if best_odb and not best_lib:
        sc = max(min(float(row["Доверие"] or 0), 60.0) if ion_only else float(row["Доверие"] or 0),
                 100 * best_odb["score"])
        row.update({"Най-вероятно съединение": best_odb["name"],
                    "Формула": best_odb["formula"] or row["Формула"],
                    "Адукт": best_odb["adduct"] or row["Адукт"],
                    "Грешка (ppm)": abs(best_odb["ppm"]), "Доверие": round(sc, 1),
                    "Ниво на доверие": confidence_label(sc)[0], "Ниво MSI": "Ниво 2a",
                    "Основание": f"спектър от {best_odb['db']} ({best_odb['score'] * 100:.0f} %)"})
    return row, pd.DataFrame(cand_rows), rejected_table(rejected)


_LC_FIRST = ["№", "RT (мин)", "m/z", "Най-вероятно съединение", "Формула", "Доверие",
             "Ниво на доверие", "Ниво MSI", "Основание", "Библиотека", "Отворена база", "Адукт", "Грешка (ppm)",
             "Спектър", "Спектър от", "Проба/бланк", "Бележка"]
_LC_FMT = {"RT (мин)": "{:.2f}", "m/z": "{:.4f}", "Височина": "{:.2e}", "Площ": "{:.2e}",
           "Доверие": "{:.1f}", "Грешка (ppm)": "{:.2f}", "Обяснен инт. (%)": "{:.1f}"}


def lcms_style(df):
    """Подредба (отговорът отляво) + форматиране на числата + оцветяване."""
    cols = [c for c in _LC_FIRST if c in df.columns] + [c for c in df.columns if c not in _LC_FIRST]
    df = df[cols]
    fmt = {c: f for c, f in _LC_FMT.items() if c in df.columns}
    fmt.update({c: "{:.2e}" for c in df.columns if str(c).startswith("Височина:")})
    return df.style.apply(lcms_highlight, axis=1).format(fmt, na_rep="—")


def lcms_highlight(row):
    c = {"Висока": "#e6f9ec", "Средна": "#fff8e1", "Ниска": "#f2f2f2"}.get(
        row.get("Ниво на доверие"), "")
    if row.get("Бележка"):
        c = "#f3eefa" if not c or row.get("Ниво на доверие") != "Висока" else c
    return [f"background-color: {c}; color: #1e1e1e" if c else ""] * len(row)




# ==========================================================
# РЕФЕРЕНТНА БИБЛИОТЕКА И СИНХРОНИЗАЦИЯ С GITHUB
# ==========================================================
def sync_to_github(path):
    if github_sync.configured():
        ok, msg = github_sync.push_file(path)
        try:
            st.toast(("☁️ " if ok else "⚠️ ") + msg)
        except Exception:
            pass


_pdb.ON_SAVE = sync_to_github
project_store.ON_SAVE = sync_to_github


@st.cache_data(show_spinner=False)
def _cached_excel_library(path, mtime):
    return reflib.read_excel_library(path)


@st.cache_data(show_spinner=False)
def _cached_msp_library(signature):
    return reflib.read_library_folder()


def load_reference_library():
    """(записи от Excel, записи от добавените съединения, записи от .msp, предупреждения)"""
    try:
        reflib.ensure_template()
    except Exception:
        pass
    xl, warns = [], []
    if os.path.exists(reflib.LIB_XLSX):
        try:
            xl, warns = _cached_excel_library(reflib.LIB_XLSX, os.path.getmtime(reflib.LIB_XLSX))
        except Exception as e:
            warns = [f"Excel библиотеката не може да бъде прочетена: {e}"]
    sig = tuple(sorted((f, os.path.getmtime(os.path.join(reflib.LIB_DIR, f)))
                       for f in (os.listdir(reflib.LIB_DIR) if os.path.isdir(reflib.LIB_DIR) else [])
                       if f.lower().endswith(".msp")))
    msp = _cached_msp_library(sig) if sig else []
    user = reflib.entries_from_user_compounds(load_user_compounds())
    return xl, user, msp, warns


@st.cache_resource(show_spinner="Зареждане на отворените спектрални бази…")
def _load_open_dbs(sig):
    out = []
    for path, _mt in sig:
        try:
            d = sdb.SpecDB.load(path)
            d.path = path
            out.append(d)
        except Exception:
            pass
    return out


def open_dbs():
    return _load_open_dbs(tuple((p, os.path.getmtime(p)) for p in sdb.list_dbs()))


def odb_identity(precursor_mz, mz_list, int_list, pol):
    if not (use_open_db and OPEN_DBS):
        return []
    return sdb.identity_search(OPEN_DBS, np.asarray(mz_list, float), np.asarray(int_list, float),
                               float(precursor_mz), -1 if pol == "-" else 1,
                               prec_ppm=odb_prec_ppm, frag_tol=odb_frag_tol,
                               min_score=lib_min_cos)


def odb_analog(precursor_mz, mz_list, int_list, pol):
    if not (use_open_db and use_analog and OPEN_DBS):
        return []
    return sdb.analog_search(OPEN_DBS, np.asarray(mz_list, float), np.asarray(int_list, float),
                             float(precursor_mz), -1 if pol == "-" else 1,
                             frag_tol=odb_frag_tol, min_score=lib_min_cos,
                             prec_ppm=odb_prec_ppm)


import re as _re
_CODE_NAME = _re.compile(r"^[A-Z]{1,5}[-_]?\d{3,}")


@st.cache_data(show_spinner=False, ttl=7 * 24 * 3600)
def _pubchem_title(inchikey):
    """Тривиалното име по InChIKey (PubChem); при липса на интернет — празно."""
    import json as _json
    import urllib.request as _ur
    try:
        url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/"
               f"{inchikey}/property/Title/JSON")
        with _ur.urlopen(url, timeout=6) as r:
            return _json.load(r)["PropertyTable"]["Properties"][0].get("Title", "")
    except Exception:
        return ""


def _display_name(h):
    """Някои записи в MassBank (напр. RIKEN „NP-000062“) са с кодови имена —
    тогава се взема името от PubChem по InChIKey."""
    if h.get("_named") or not _CODE_NAME.match(h["name"]):
        return h["name"]
    h["_named"] = True
    t = _pubchem_title(h["inchikey"]) if h["inchikey"] else ""
    return f"{t} [{h['name']}]" if t else f"{h['name']} (кодово име — виж PubChem)"


def odb_table(hits):
    return pd.DataFrame([{
        "Съединение": _display_name(h),
        "Формула": h["formula"] or "—", "Адукт": h["adduct"] or "—",
        "Съвпадение (%)": round(100 * h["score"], 1),
        "Фрагменти": f"{h['n_matched']}/{h['n_query']}",
        **({"Молекулен йон": f"{h['ref_prec']:.4f} (Δ {h['delta']:+.4f} Da — различен)",
            "Δ (Da)": h["delta"], "Тълкуване на Δ": (h["explain"][0]["text"] if h.get("explain") else "неизвестна"),
            "Предполагаема формула": (h["explain"][0]["formula"] if h.get("explain") else "") or "—"}
           if h["kind"] == "analog" else {"Молекулен йон": f"{h['ref_prec']:.4f} ({h['ppm']:+.2f} ppm ✔)"}),
        "Приет": "✔" if h["passed"] else "",
        "База": f"{h['db']} {h['id']}", "Уред": h["instr"] or "—",
        "PubChem": (f"https://pubchem.ncbi.nlm.nih.gov/#query={h['inchikey']}" if h["inchikey"]
                    else None)} for h in hits])


def odb_mirror(q_mz, q_int, hit, prec):
    rm, ri = sdb.ref_spectrum(OPEN_DBS, hit)
    qm, qi = sdb.prepare_query(np.asarray(q_mz, float), np.asarray(q_int, float), prec)
    fig = go.Figure()
    mq = {a for a, _ in hit["pairs"]}
    mr = {b for _, b in hit["pairs"]}
    for k, (m, i) in enumerate(zip(qm, qi / max(qi.max(), 1e-9) * 100)):
        fig.add_trace(go.Scatter(x=[m, m], y=[0, i], mode="lines", showlegend=False,
                                 line=dict(color="#1c4fa1" if k in mq else "#adb5bd", width=2),
                                 hovertemplate=f"проба {m:.4f}<extra></extra>"))
    for k, (m, i) in enumerate(zip(rm, ri / max(ri.max(), 1e-9) * 100)):
        fig.add_trace(go.Scatter(x=[m, m], y=[0, -i], mode="lines", showlegend=False,
                                 line=dict(color="#e8590c" if k in mr else "#ced4da", width=2),
                                 hovertemplate=f"{hit['name'][:30]} {m:.4f}<extra></extra>"))
    reflib._label_stems(fig, list(qm), list(qi / max(qi.max(), 1e-9) * 100), +1)
    reflib._label_stems(fig, list(rm), list(-ri / max(ri.max(), 1e-9) * 100), -1)
    fig.update_yaxes(range=[-118, 118])
    fig.update_layout(height=330, margin=dict(t=30, b=40), template="plotly_white",
                      title=f"горе: пробата · долу: {hit['name'][:60]} ({hit['db']})",
                      xaxis_title="m/z", yaxis_title="√ интензитет (%)")
    return fig


def show_open_db(precursor_mz, mz_list, int_list, pol, key, allow_analog=True):
    """Секция „Отворени бази“: идентично търсене, а ако няма съвпадение — аналози.
    Връща (най-добро идентично приeто съвпадение или None, списък аналози)."""
    if not use_open_db:
        return None, []
    if not OPEN_DBS:
        st.markdown("#### 🌐 Отворени спектрални бази")
        c1, c2 = st.columns([3, 1.3])
        c1.info("Няма заредена отворена база. Изтегли MassBank (~106 000 спектъра, ~1 мин) — или "
                "внеси MoNA/GNPS от **📚 Библиотека → 🌐 Отворени бази**.")
        if c2.button("⬇️ Изтегли MassBank сега", key=f"odb_quick_dl_{key}"):
            bar = st.progress(0.0, text="Изтегляне…")

            def _pg(stage, n, total):
                if stage == "download" and total:
                    bar.progress(min(1.0, n / total), text=f"Изтегляне… {n / 1e6:.0f} / {total / 1e6:.0f} MB")
                elif stage != "download":
                    bar.progress(1.0, text=f"Обработка… {n} спектъра")
            try:
                sdb.download_massbank(_pg)
                _load_open_dbs.clear()
                st.rerun()
            except Exception as e:
                bar.empty()
                st.error(f"Неуспешно изтегляне: {e}")
        return None, []
    st.markdown("#### 🌐 Отворени спектрални бази ("
                + ", ".join(f"{d.name}: {len(d):,}".replace(",", " ") for d in OPEN_DBS) + " спектъра)")
    ids = odb_identity(precursor_mz, mz_list, int_list, pol)
    st.caption(f"Стъпка 1 — молекулен йон {precursor_mz:.4f} ± {odb_prec_ppm:g} ppm: "
               f"{len(ids)} съединения в базата. Стъпка 2 — сравнение на масспектъра "
               f"(cosine, праг {lib_min_cos * 100:.0f} %).")
    for _h in ids[:6]:
        _h["name"] = _display_name(_h)
    best = next((h for h in ids if h["passed"]), None)
    analogs = []
    if best:
        st.success("✅ " + sdb.describe(best))
    else:
        if ids:
            st.warning(f"Молекулният йон съвпада (≤ {odb_prec_ppm:g} ppm) с {len(ids)} "
                       f"съединения, но масспектърът не съвпада с никое над "
                       f"{lib_min_cos * 100:.0f} % — няма идентификация от базата.")
        else:
            st.caption(f"Няма съединение с молекулен йон в рамките на {odb_prec_ppm:g} ppm.")
        analogs = odb_analog(precursor_mz, mz_list, int_list, pol) if allow_analog else []
        for _h in analogs[:6]:
            _h["name"] = _display_name(_h)
        ok = [h for h in analogs if h["passed"]]
        if ok:
            st.info("🔀 Структурен аналог (молекулният йон е РАЗЛИЧЕН — не е идентификация, а "
                    "насока): " + sdb.describe(ok[0]))
        elif use_analog and allow_analog:
            st.caption("Няма и структурен аналог над прага (modified cosine).")
    shown = ids if ids else analogs
    if shown:
        st.dataframe(odb_table(shown), **WIDE, hide_index=True,
                     column_config={"PubChem": st.column_config.LinkColumn(
                         "PubChem", display_text="отвори")})
        opts = [f"{i + 1}. {h['name'][:60]} · {h['score'] * 100:.0f} %" for i, h in enumerate(shown)]
        pick = st.selectbox("Огледален спектър:", opts, key=f"odb_pick_{key}")
        st.plotly_chart(odb_mirror(mz_list, int_list, shown[opts.index(pick)], precursor_mz),
                        **WIDE, key=f"odb_fig_{key}")
    return best, analogs


def label_bars(fig, mz, inten, n=25, min_rel=2.0):
    """Числените m/z стойности над пиковете на спектъра."""
    mz = list(map(float, mz))
    inten = list(map(float, inten))
    idx = reflib.pick_labels(mz, inten, n, min_rel)
    if idx:
        fig.add_trace(go.Scatter(x=[mz[k] for k in idx], y=[inten[k] for k in idx], mode="text",
                                 text=[f"{mz[k]:.4f}" for k in idx], textposition="top center",
                                 textfont=dict(size=10), showlegend=False, hoverinfo="skip"))
        fig.update_yaxes(range=[0, max(inten) * 1.12])
    return fig


def peaks_table(mz, inten, prec=None):
    """Таблица с числените стойности на фрагментите (и загубата от прекурсора)."""
    d = pd.DataFrame({"m/z": np.round(np.asarray(mz, float), 4),
                      "Интензитет (%)": np.round(np.asarray(inten, float), 1)})
    if prec:
        d["Загуба от прекурсора (Da)"] = np.round(float(prec) - d["m/z"], 4)
    return d.sort_values("m/z", ascending=False).reset_index(drop=True)


# ----------------------------------------------------------------- изключени йони
def _excl_global():
    out = []
    for t in re.split(r"[;,\s]+", str(st.session_state.get("keep_excl_global", "") or "")):
        try:
            if t:
                out.append(float(t))
        except ValueError:
            pass
    return out


def _excl_sig():
    return (tuple(_excl_global()), float(st.session_state.get("keep_excl_ppm", 10.0) or 10.0))


def apply_exclusions(mz, inten, extra=()):
    """Маха йоните, които потребителят е изключил (глобално или за този спектър)."""
    mz = np.asarray(mz, float)
    inten = np.asarray(inten, float)
    ex = list(_excl_global()) + [float(x) for x in extra]
    if not ex or not len(mz):
        return mz, inten
    ppm = float(st.session_state.get("keep_excl_ppm", 10.0) or 10.0)
    keep = np.ones(len(mz), bool)
    for x in ex:
        keep &= np.abs(mz - x) > max(x * ppm / 1e6, 0.0005)
    return mz[keep], inten[keep]


def _mirror(q_mz, q_int, prec, rm, ri, pairs, title):
    qm, qi = sdb.prepare_query(np.asarray(q_mz, float), np.asarray(q_int, float), prec)
    fig = go.Figure()
    mq = {a for a, _ in pairs}
    mr = {b for _, b in pairs}
    for k, (m, i) in enumerate(zip(qm, qi / max(qi.max(), 1e-9) * 100)):
        fig.add_trace(go.Scatter(x=[m, m], y=[0, i], mode="lines", showlegend=False,
                                 line=dict(color="#1c4fa1" if k in mq else "#adb5bd", width=2),
                                 hovertemplate=f"проба {m:.4f}<extra></extra>"))
    for k, (m, i) in enumerate(zip(rm, ri / max(ri.max(), 1e-9) * 100)):
        fig.add_trace(go.Scatter(x=[m, m], y=[0, -i], mode="lines", showlegend=False,
                                 line=dict(color="#e8590c" if k in mr else "#ced4da", width=2),
                                 hovertemplate=f"референция {m:.4f}<extra></extra>"))
    reflib._label_stems(fig, list(qm), list(qi / max(qi.max(), 1e-9) * 100), +1)
    reflib._label_stems(fig, list(rm), list(-ri / max(ri.max(), 1e-9) * 100), -1)
    fig.update_yaxes(range=[-118, 118])
    fig.update_layout(height=330, margin=dict(t=30, b=40), template="plotly_white", title=title,
                      xaxis_title="m/z", yaxis_title="√ интензитет (%)")
    return fig


@st.cache_data(show_spinner=False, ttl=7 * 24 * 3600)
def _pc_cid(name, inchikey):
    return pubchem_ms.cid_for(name, inchikey)


@st.cache_data(show_spinner=False, ttl=7 * 24 * 3600)
def _pc_spectra(cid):
    return pubchem_ms.spectra_for(cid)


def _pubchem_candidates(precursor_mz, odb_hits):
    """Стъпка 1: само съединения, чийто молекулен йон съвпада (≤ odb_prec_ppm)."""
    out, seen = [], set()
    for h in odb_hits or []:
        if h.get("inchikey") and abs(h["ppm"]) <= odb_prec_ppm:
            k = h["inchikey"][:14]
            if k not in seen:
                seen.add(k)
                out.append({"name": h["name"], "inchikey": h["inchikey"], "formula": h["formula"],
                            "ppm": h["ppm"], "from": h["db"]})
    kept, _ = ion_only_rank(precursor_mz, [], {}, ionization_mode, odb_prec_ppm, DB)
    for _sc, _su, m, _an in kept:
        key = (m.get("name") or "").lower()
        if key in seen:
            continue
        seen.add(key)
        out.append({"name": m["name"], "inchikey": "", "formula": m["formula"],
                    "ppm": m["error_ppm"], "from": "база Ficus/библиотека"})
    return out[:10]


def show_pubchem(precursor_mz, mz_list, int_list, pol, key, odb_hits=None):
    st.markdown("#### 🧪 PubChem")
    cands = _pubchem_candidates(precursor_mz, odb_hits)
    if not cands:
        st.caption(f"Няма съединение с молекулен йон в рамките на {odb_prec_ppm:g} ppm — "
                   f"няма какво да се търси в PubChem.")
        return None
    st.caption(f"Стъпка 1 — молекулен йон ± {odb_prec_ppm:g} ppm: "
               + ", ".join(c["name"][:40] for c in cands)
               + ". Стъпка 2 — техните MS/MS спектри в PubChem (онлайн).")
    sig = (round(float(precursor_mz), 4), tuple(np.round(np.asarray(mz_list, float), 3)), pol,
           odb_prec_ppm, odb_frag_tol, lib_min_cos, tuple(c["name"] for c in cands))
    store = st.session_state.setdefault("_pc_results", {})
    run = use_pubchem_auto or st.button("🔎 Сравни с PubChem", key=f"pc_btn_{key}")
    if run and sig not in store:
        rows, err = [], None
        bar = st.progress(0.0, text="PubChem…")
        for k, c in enumerate(cands):
            bar.progress(k / len(cands), text=f"PubChem: {c['name'][:40]}…")
            try:
                cid = _pc_cid(c["name"], c["inchikey"])
                if not cid:
                    rows.append({**c, "cid": None, "res": []})
                    continue
                res = pubchem_ms.compare(_pc_spectra(cid), mz_list, int_list,
                                         float(precursor_mz), pol, odb_prec_ppm, odb_frag_tol,
                                         lib_min_cos)
                rows.append({**c, "cid": cid, "res": res})
            except pubchem_ms.PubChemError as e:
                err = str(e)
                break
        bar.empty()
        if err:
            st.error(f"{err}. Провери интернет връзката (в облака/локално).")
            return None
        store[sig] = rows
    rows = store.get(sig)
    if rows is None:
        return None
    flat = [(r, s) for r in rows for s in r["res"]]
    flat.sort(key=lambda t: (-t[1]["passed"], -t[1]["score"]))
    best = next(((r, s) for r, s in flat if s["passed"]), None)
    if best:
        r, s = best
        st.success(f"✅ PubChem: молекулният йон съвпада ({r['ppm']:+.2f} ppm) и масспектърът "
                   f"съвпада {s['score'] * 100:.0f} % със спектъра на **{r['name']}** "
                   f"(CID {r['cid']}, източник {s['source'] or '—'}; {s['n_matched']}/{s['n_ref']} "
                   f"фрагмента)." + (" ⚠️ Спектърът в PubChem е с номинални маси (±0.5 Da) — "
                                      "по-слабо доказателство." if s["nominal"] else ""))
    elif flat:
        st.warning("Кандидатите имат спектри в PubChem, но никой не съвпада над "
                   f"{lib_min_cos * 100:.0f} %.")
    no_spec = [r["name"] for r in rows if r["cid"] and not r["res"]]
    no_cid = [r["name"] for r in rows if not r["cid"]]
    if no_spec:
        st.caption("В PubChem няма подходящ MS/MS спектър (полярност/прекурсор) за: "
                   + ", ".join(n[:40] for n in no_spec))
    if no_cid:
        st.caption("Не са намерени в PubChem по име: " + ", ".join(n[:40] for n in no_cid))
    if flat:
        df = pd.DataFrame([{
            "Кандидат": r["name"], "CID": r["cid"], "Молекулен йон (ppm)": r["ppm"],
            "Съвпадение (%)": round(100 * s["score"], 1),
            "Фрагменти": f"{s['n_matched']}/{s['n_ref']}",
            "Точност": "номинална (±0.5 Da)" if s["nominal"] else "точна маса",
            "Прекурсор в записа": s["prec_note"], "Източник": s["source"] or "—",
            "Уред": s["instrument"] or "—", "Приет": "✔" if s["passed"] else "",
            "PubChem": f"https://pubchem.ncbi.nlm.nih.gov/compound/{r['cid']}"} for r, s in flat[:20]])
        st.dataframe(df, **WIDE, hide_index=True, column_config={
            "PubChem": st.column_config.LinkColumn("PubChem", display_text="отвори")})
        opts = [f"{i + 1}. {r['name'][:50]} · {s['source']} · {s['score'] * 100:.0f} %"
                for i, (r, s) in enumerate(flat[:20])]
        pick = st.selectbox("Огледален спектър (PubChem):", opts, key=f"pc_pick_{key}")
        r, s = flat[opts.index(pick)]
        st.plotly_chart(_mirror(mz_list, int_list, precursor_mz, s["ref_mz"], s["ref_it"],
                                s["pairs"], f"горе: пробата · долу: {r['name'][:50]} "
                                            f"(PubChem, {s['source']})"),
                        **WIDE, key=f"pc_fig_{key}")
    return best


def lib_search(precursor_mz, mz_list, int_list, pol, rt=None):
    """Търсене в референтната библиотека с текущите настройки."""
    if not LIB_ALL:
        return []
    # Времето на задържане НЕ се използва (различни колони/градиенти в литературата).
    return reflib.search_library(LIB_ALL, float(precursor_mz), [float(x) for x in mz_list],
                                 [float(x) for x in int_list], pol, id_tolerance_ppm, None,
                                 0.0, lib_min_cos, 2)


def show_library_hits(hits, q_mz, q_int, key):
    """Таблица + огледална графика за съвпаденията с библиотеката."""
    if not hits:
        return
    passed = [h for h in hits if h["passed"]]
    if passed:
        h = passed[0]
        st.success(f"📗 Библиотечно съвпадение: **{h['entry']['name']}** · cosine "
                   f"{h['cosine']:.2f} · {h['n_matched']}/{h['n_ref']} фрагмента · {h['level']}")
    else:
        st.warning("В библиотеката има референтен спектър със същия прекурсор, но фрагментите "
                   "не съвпадат достатъчно (под прага на сходство).")
    st.dataframe(reflib.hits_table(hits), **WIDE, hide_index=True)
    k = st.selectbox("Огледална графика за:", range(len(hits)),
                     format_func=lambda i: f"{hits[i]['entry']['name']} (cos {hits[i]['cosine']:.2f})",
                     key=key)
    fig = reflib.mirror_figure(list(q_mz), list(q_int), hits[k])
    fig.update_layout(template="plotly_dark" if st.session_state.dark_mode else "plotly_white")
    st.plotly_chart(fig, **WIDE)


# ==========================================================
# СТРАНИЧЕН ПАНЕЛ — НАСТРОЙКИ (важат за всички работни места)
# ==========================================================
with st.sidebar:
    st.markdown("### 🔬 HRMS · *Ficus carica*")
    st.toggle("🌙 Тъмна тема", key="dark_mode")

    with st.expander("⚡ Йонизация", expanded=True):
        # GC-MS / EI: няма адукт — молекулният йон M⁺• се сравнява директно с
        # неутралната маса (разликата от масата на електрона е под разделителната
        # способност на GC-MS).
        polarity = st.radio("Полярност / вид анализ",
                            ["Позитивна (+)", "Негативна (-)", "GC-MS / EI (M⁺•)"],
                            horizontal=False, key="polarity_radio")
        if polarity.startswith("Позитивна"):
            mode_options = POSITIVE_MODES
            fragment_mode = "Fragment+"
        elif polarity.startswith("Негативна"):
            mode_options = NEGATIVE_MODES
            fragment_mode = "Fragment-"
        else:
            mode_options = ["M (неутрална, без адукт)"]
            fragment_mode = "Fragment+"
        ionization_mode = st.selectbox("Основен адукт на прекурсора", mode_options, index=0)
        is_gcms_mode = ionization_mode == "M (неутрална, без адукт)"
        if is_gcms_mode:
            st.caption("GC-MS режим: сравнява се направо с неутралната (моноизотопна) маса. "
                       "Летливите съединения не получават наказание в оценката.")

    with st.expander("🎯 Идентификация", expanded=False):
        id_tolerance_ppm = st.number_input("Толеранс за идентификация (ppm)", min_value=0.5,
                                           max_value=50.0, value=10.0, step=0.5)
        id_method = st.radio(
            "Метод на идентификация",
            ["📗 Библиотека, иначе само молекулен йон", "🧩 Правила + фрагментация (строго)"],
            key="keep_id_method",
            help="📗 Ако в референтната библиотека има съединение със същия молекулен йон и "
                 "спектърът съвпада (cosine ≥ прага) — то е резултатът (Ниво 2a). Ако няма — "
                 "кандидатите са само по молекулния йон ([M−H]⁻ / [M+H]⁺, точна маса, без "
                 "хипотетични захари и адукти), Ниво 3. 🧩 Досегашният строг режим: база + "
                 "правила за фрагментация.")
        LIB_ION = id_method.startswith("📗")
        strict_id = st.checkbox(
            "Строга идентификация (препоръчително)", value=True, disabled=LIB_ION,
            help="Кандидатът се приема само ако молекулният йон И спектърът го позволяват: "
                 "хипотетична захар/ацил (без цялото съединение в базата) — само ако се вижда "
                 "йонът на аглукона; адукт различен от [M−H]⁻/[M+H]⁺ (формиат, Cl, Na, димер, "
                 "−H2O) — само ако в данните има и друг йон на същата молекула; никога адукт + "
                 "хипотетична захар; без ESI-йони на въглеводороди; MS/MS фрагмент, който не "
                 "може да се образува от атомите на кандидата, го изключва. Отхвърлените се "
                 "виждат отделно, с причината.")
        search_all_adducts = st.checkbox(
            "Търси през всички адукти на полярността", value=True,
            help="Неутралните лактони и терпеноиди (лолиолид, марместин) нямат киселинен "
                 "протон и в негативен ESI често се виждат само като формиатен адукт "
                 "[M+HCOO]⁻ или като димер [2M−H]⁻. При изключена отметка се търси само "
                 "основният адукт.")
        adduct_list = (adduct_set_for(ionization_mode) if search_all_adducts
                       else [ionization_mode if ionization_mode in EXTENDED_ADDUCTS
                             else ("M+• (EI)" if is_gcms_mode else "[M+H]+")])
        st.caption("Търсени адукти: " + ", ".join(adduct_list))
        max_conjugates = st.slider("Макс. брой хипотетични конюгати", 0, 2, 2,
                                   help="Захари/ацили, добавени към съединение от базата. "
                                        "0 = само директни съвпадения. В строг режим се приемат "
                                        "само ако спектърът показва аглукона.")
        include_gcms = st.checkbox(
            "Включи и GC-MS съединенията", value=True,
            help="Летливите и мастните киселини идват от GC-MS/EI анализ. При ESI се търсят, "
                 "но получават наказание в оценката.")
        available_parts = get_all_parts()
        parts_filter = st.multiselect(
            "Част от растението", available_parts, default=available_parts,
            help="Ограничава базата до съединенията, докладвани в избраните части.")
        st.markdown("**📗 Референтна библиотека**")
        lib_min_cos = st.slider("Мин. спектрално сходство (cosine)", 0.3, 0.99, 0.7, 0.01,
                                help="Под този праг съвпадението с референтния спектър не се "
                                     "приема като идентификация.")
        st.caption("Времето на задържане (RT) не се използва при идентификацията — само "
                   "молекулният йон и масспектърът.")
        st.markdown("**🚫 Изключени йони**")
        st.text_input("Винаги изключвай тези m/z (замърсители, фон)", key="keep_excl_global",
                      placeholder="напр. 112.9856; 248.9603",
                      help="Тези йони се махат от ВСИЧКИ спектри преди идентификацията "
                           "(и в LC-MS таблицата). За един спектър — избери ги в самия спектър.")
        st.number_input("толеранс (ppm)", 1.0, 100.0, 10.0, 1.0, key="keep_excl_ppm")
        st.markdown("**🌐 Отворени бази (MassBank / MoNA / GNPS)**")
        use_open_db = st.checkbox("Търси в отворените бази", value=True, key="keep_use_odb",
                                  help="Сравнение на спектъра (cosine) с всички спектри със същия "
                                       "прекурсор в изтеглените/внесените бази.")
        use_analog = st.checkbox("Ако няма съвпадение — търси структурни аналози", value=True,
                                 key="keep_use_analog",
                                 help="Modified cosine: сходна фрагментация при прекурсор, "
                                      "изместен с Δ; Δ се тълкува (CH2, O, хексоза, …).")
        odb_prec_ppm = st.number_input(
            "1) Молекулен йон — макс. грешка (ppm)", 1.0, 50.0, 10.0, 0.5, key="keep_odb_ppm",
            help="Основно правило: от базата се вземат САМО спектрите, чийто молекулен йон "
                 "(прекурсор) се различава от твоя с не повече от толкова ppm. Едва след това "
                 "се сравнява масспектърът (фрагментите).")
        use_pubchem_auto = st.checkbox(
            "🧪 Сравнявай автоматично и с PubChem (онлайн, по-бавно)", value=False,
            key="keep_pc_auto",
            help="За съединенията, чийто молекулен йон съвпада, се изтеглят MS/MS спектрите "
                 "им от PubChem (NIST, HMDB, MoNA…) и се сравняват. Без отметката — с бутон.")
        odb_frag_tol = st.number_input("2) Фрагменти — толеранс (Da)", 0.001, 0.1, 0.01, 0.001,
                                       format="%.3f", key="keep_odb_tol")

    with st.expander("🧮 Формули, фрагменти, загуби", expanded=False):
        tolerance_ppm = st.number_input("Толеранс формули (ppm)", min_value=0.1, max_value=50.0,
                                        value=5.0, step=0.5)
        tolerance_loss_ppm = st.number_input(
            "Толеранс за отцепвания (ppm)", min_value=1.0, max_value=200.0, value=10.0, step=1.0,
            help="Прилага се спрямо по-високото m/z от двойката пикове.")
        max_loss_da = st.number_input("Макс. маса на загуба (Da)", min_value=50, max_value=500,
                                      value=150, step=10)
        min_abundance = st.slider("Мин. Rel. Abundance (%) за фрагменти", 0.0, 100.0, 2.0,
                                  step=0.5)
        strict_ratios = st.checkbox("Филтрирай нереалистични формули (H/C, O/C)", value=True)
        hc_min, hc_max = st.slider("H/C граници", 0.0, 3.0, (0.3, 2.5), step=0.1)
        oc_min, oc_max = st.slider("O/C граници", 0.0, 2.0, (0.0, 1.2), step=0.1)
        col_ns1, col_ns2 = st.columns(2)
        with col_ns1:
            allow_n = st.checkbox("Разреши N", value=False,
                                  help="Нужно за аминокиселини, алкалоиди и азотсъдържащи метаболити.")
        with col_ns2:
            allow_s = st.checkbox("Разреши S", value=False)
        allow_radical = st.checkbox(
            "Разреши радикалови (нечетноелектронни) йони", value=is_gcms_mode,
            help="Полуцяло DBE — правило при EI (GC-MS); при ESI главно след загуба на CH3•.")


# ==========================================================
# ЗАГЛАВИЕ, БАЗА, БИБЛИОТЕКА, НАВИГАЦИЯ
# ==========================================================
DB_BASE = get_full_database(include_gcms=include_gcms, parts=parts_filter or None)
DB_ALL = get_full_database()
LIB_XL, LIB_USER, LIB_MSP, LIB_WARNS = load_reference_library()
LIB_ALL = LIB_XL + LIB_USER + LIB_MSP
OPEN_DBS = open_dbs()
# Съединенията от Excel библиотеката (с формула) влизат и в базата за търсене по маса,
# а референтните им фрагменти стават диагностични йони. Добавените от програмата
# съединения вече носят спектрите си.
DB = reflib.attach_to_db(DB_BASE, LIB_XL)

st.markdown("""<style>
.block-container {padding-top: 2.2rem; padding-bottom: 2rem;}
[data-testid="stSidebar"] [data-testid="stExpander"] summary p {font-weight: 600;}
div[data-testid="stMetricValue"] {font-size: 1.6rem;}
</style>""", unsafe_allow_html=True)
_t1, _t2 = st.columns([3, 2])
_t1.markdown("### 🔬 HRMS/MS анализатор — *Ficus carica*")
_t2.caption(f"🌿 База: **{len(DB)}** съединения (от {len(DB_ALL)}) · 📗 библиотека: "
            f"**{len(LIB_ALL)}** референтни спектъра · режим **{ionization_mode}** · "
            f"{id_tolerance_ppm:g} ppm" + (" · ☁️ облачна версия" if IS_CLOUD else ""))
if "nav" not in st.session_state:
    st.session_state["nav"] = PAGE_LABELS[0]
if hasattr(st, "segmented_control"):
    PAGE_LABEL = st.segmented_control("Работно място", PAGE_LABELS, key="nav",
                                      label_visibility="collapsed")
else:
    PAGE_LABEL = st.radio("Работно място", PAGE_LABELS, horizontal=True, key="nav",
                          label_visibility="collapsed")
# повторно натискане на активния бутон го „отмаркира“ -> оставаме на последното място
if PAGE_LABEL is None:
    PAGE_LABEL = st.session_state.get("_nav_last", PAGE_LABELS[0])
st.session_state["_nav_last"] = PAGE_LABEL
PAGE = PAGES[PAGE_LABEL]

with st.sidebar:
    st.divider()
    st.caption(f"GitHub синхронизация: {github_sync.status_text()}")

FORMATS_MD = '''
**Най-лесно — работно място „🧪 LC-MS анализ“.** Посочваш папката с файловете от хроматографа и
програмата чете оригиналните **Thermo .raw** (или **.mzML / .mzXML**) директно: хроматограма,
автоматично откриване на пиковете, MS/MS спектър на всеки пик и идентификация.

* **Thermo .raw** се чете с официалната Thermo RawFileReader библиотека (пакет `fisher-py`,
  който `start.bat` инсталира) — само в локалната версия под Windows. Ако това не стане,
  програмата ползва `.mzML` със същото име в папката или конвертира сама, ако на компютъра има
  ProteoWizard (msconvert) или ThermoRawFileParser.
* В облачната версия (Streamlit Cloud) файловете се качват — .raw и .mzML.
* `.sld` файловете са секвенции на Xcalibur — не съдържат спектри и не са нужни.
* Първото отваряне на голям .raw отнема време; после се пази компактно копие в `lcms_cache`.

**Единичен спектър:** експорт от MestReNova → Peak List като `.txt`/`.csv` с колони m/z и
интензитет (разпознават се и файлове без заглавен ред).
'''

# ==========================================================
# LC-MS ФАЙЛ ДИРЕКТНО (.raw / .mzML / .mzXML)
# ==========================================================
LC_POL = ("-" if ionization_mode in NEGATIVE_MODES
          else "+" if ionization_mode in POSITIVE_MODES else None)
_LAST_FOLDER_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 "lcms_last_folder.txt")


def _read_last_folder():
    try:
        with open(_LAST_FOLDER_FILE, "r", encoding="utf-8") as fh:
            return fh.read().strip()
    except Exception:
        return ""


def _save_last_folder(folder):
    try:
        if folder != _read_last_folder():
            with open(_LAST_FOLDER_FILE, "w", encoding="utf-8") as fh:
                fh.write(folder)
    except Exception:
        pass


def _lcms_get_run(path, max_peaks, keep=True):
    """Отваря LC-MS файл с прогрес лента. Пази последните отворени в паметта,
    а на диска — компактен кеш (lcms_cache/), така че второто отваряне е мигновено."""
    key = (os.path.abspath(path), os.path.getmtime(path), max_peaks)
    store = st.session_state.setdefault("_lcms_runs", {})
    if key in store:
        return store[key]
    prog = st.progress(0.0, text=f"Чета {os.path.basename(path)} …")
    try:
        run = lcms.open_run(path, max_peaks=max_peaks, progress=lambda f: prog.progress(
            min(1.0, max(0.0, f)), text=f"Чета {os.path.basename(path)} … {f * 100:.0f}%"))
    finally:
        prog.empty()
    if keep:
        while len(store) >= 4:
            store.pop(next(iter(store)))
        store[key] = run
    return run


def _lcms_get_sub(run, blank_run, pol, P):
    """Пробата с изваден бланк (кешира се в сесията)."""
    key = (run.path, run.n_scans, blank_run.path, blank_run.n_scans, pol, P["ppm"],
           P["rt_tol"], P["fold"])
    store = st.session_state.setdefault("_lcms_sub", {})
    if key not in store:
        prog = st.progress(0.0, text=f"Изваждане на бланка от {run.name} …")
        try:
            store.clear()
            store[key] = lcms.subtract_blank_run(
                run, blank_run, pol, P["ppm"], P["rt_tol"], P["fold"],
                progress=lambda f: prog.progress(min(1.0, f)))
        finally:
            prog.empty()
    return store[key]


def _lcms_process(run, pol, P, blank_run=None, progress_text="", orig_run=None):
    """Пикове -> спектри -> връзки -> бланк -> идентификация за един файл.
    `run` може да е с изваден бланк; `orig_run` е оригиналът (за съотношение проба/бланк)."""
    feats = lcms.find_features(
        run, pol, ppm=P["ppm"], min_rel_height=P["min_rel"] / 100.0,
        min_abs_height=P["min_abs"], min_scans=P["min_scans"],
        max_features=P["max_feats"], rt_range=P["rt_range"])
    prog = st.progress(0.0, text=progress_text or "Идентификация на пиковете…")
    for k, f in enumerate(feats):
        mz, it, info = lcms.feature_spectrum(run, f, pol, P["ppm"], P["prefer_ms2"],
                                             P["corr_min"])
        f["spec_mz"], f["spec_int"], f["spec_src"] = mz, it, info["source"]
        f["ms1_pool"] = info.get("ms1_pool", np.array([]))
        if blank_run is not None:
            bh = lcms.height_in_run(blank_run, f["mz"], f["rt"], pol, P["ppm"], P["rt_tol"])
            sh = (lcms.height_in_run(orig_run, f["mz"], f["rt"], pol, P["ppm"], 0.05)
                  if orig_run is not None else f["height"])
            f["blank_ratio"] = (sh / bh) if bh > 0 else float("inf")
        else:
            f["blank_ratio"] = None
        prog.progress((k + 1) / max(1, len(feats)),
                      text=f"{progress_text} пик {k + 1}/{len(feats)}")
    lcms.annotate_relationships(feats, pol, P["ppm"])
    for f in feats:
        _m, _i = apply_exclusions(f["spec_mz"], f["spec_int"])
        f["spec_mz"], f["spec_int"] = list(_m), list(_i)
        f["lib_hits"] = lib_search(f["mz"], f["spec_mz"], f["spec_int"], pol)
        f["odb_hits"] = odb_identity(f["mz"], f["spec_mz"], f["spec_int"], pol)
        f["ident"], f["cands"], f["rejected"] = lcms_identify_feature(
            f, f["spec_mz"], f["spec_int"], ionization_mode, id_tolerance_ppm, DB,
            max_conjugates, adduct_list, ms1_pool=f["ms1_pool"],
            is_msms=f["spec_src"].startswith("MS2"), strict=strict_id, lib_hits=f["lib_hits"],
            ion_only=LIB_ION, odb_hits=f["odb_hits"])
    prog.empty()
    feats.sort(key=lambda d: d["rt"])
    return feats


def _blank_text(ratio, fold):
    if ratio is None:
        return "—"
    if ratio == float("inf"):
        return "няма в бланка"
    return f"{ratio:.1f}×" + ("  ⚠ бланк" if ratio < fold else "")


def _open_in_detail(label, key, mz, it, precursor, source, ms1_pool=None, rt=None):
    """Изпраща спектъра в работно място „Спектър и идентификация“."""
    st.session_state.pop("_text_uid", None)
    st.session_state["_nav_goto"] = PAGE_LABELS[1]
    st.session_state["_handoff_key"] = None
    st.session_state["active_spectrum"] = {
        "kind": "lcms", "rt": rt,
        "ms1_pool": None if ms1_pool is None else [float(x) for x in ms1_pool],
        "df": pd.DataFrame({"m/z": np.round(np.asarray(mz, float), 4),
                            "Rel. Abundance": np.asarray(it, float)}),
        "precursor": round(float(precursor), 4), "label": label,
        "key": key, "source": source, "autorun": True}


if PAGE == "lcms":
    st.caption("Зарежда оригиналния файл от хроматографа (Thermo .raw, .mzML или .mzXML) — "
               "без изваждане на пикове в MestReNova. Програмата строи хроматограмата, сама "
               "открива пиковете, взема MS/MS спектъра на всеки (или съелуиращите йони от MS1, "
               "ако няма MS/MS) и го идентифицира спрямо базата.")

    if IS_CLOUD:
        st.info("☁️ Облачна версия: няма достъп до папките на компютъра ти — качи файловете "
                "(.raw или .mzML). Големи файлове (> ~300 MB) е по-добре да се анализират в "
                "локалната версия (start.bat), заради ограничената памет в облака.")
    lc_src = st.radio("Откъде:", ["📁 Папка на компютъра", "⬆️ Качи файл"],
                      horizontal=True, key="lc_src", index=1 if IS_CLOUD else 0)
    lc_files = []
    if lc_src.startswith("📁"):
        lc_folder = st.text_input(
            "Път до папката с файловете (може да се постави с „Copy as path“):",
            value=_read_last_folder(), key="lc_folder",
            placeholder=r"D:\MS-Ficus-Carica-2025\neg\neg")
        lc_folder = (lc_folder or "").strip().strip('"').strip("'")
        if lc_folder:
            if not os.path.isdir(lc_folder):
                st.error("Тази папка не съществува (или не е достъпна) на компютъра, на "
                         "който работи програмата.")
            else:
                _save_last_folder(lc_folder)
                lc_files = lcms.list_lcms_files(lc_folder)
                if not lc_files:
                    st.warning("В папката няма .raw / .mzML / .mzXML файлове.")
    else:
        if IS_CLOUD:
            st.caption("☁️ Облакът има около 1 GB памет. Файлове над ~300 MB могат да я надхвърлят — "
                       "тогава приложението се рестартира („Oh no. Error running app“). За големи "
                       "файлове използвай локалната версия (start.bat).")
        # Ключът се сменя след запис на диска: така полето се изпразва и Streamlit
        # освобождава паметта, заета от качения файл (иначе той остава в RAM).
        ups = st.file_uploader("Качи .raw / .mzML / .mzXML (един или няколко)",
                               type=["raw", "mzml", "mzxml"], accept_multiple_files=True,
                               key=f"lc_upload_{st.session_state.get('_lc_up_ver', 0)}")
        up_dir = os.path.join(lcms.DEFAULT_CACHE_DIR, "uploads")
        # Качените файлове се помнят за цялата сесия — полето за качване се изпразва при
        # смяна на раздела, но файловете остават заредени.
        _remembered = st.session_state.setdefault("_lc_uploaded", [])
        if ups:
            for u in ups:
                os.makedirs(up_dir, exist_ok=True)
                dst = os.path.join(up_dir, os.path.basename(u.name))
                if not os.path.exists(dst) or os.path.getsize(dst) != u.size:
                    with open(dst, "wb") as fh:
                        fh.write(u.getbuffer())
                if dst not in _remembered:
                    _remembered.append(dst)
            del ups
            st.session_state["_lc_up_ver"] = st.session_state.get("_lc_up_ver", 0) + 1
            st.rerun()
        lc_files = [p for p in _remembered if os.path.exists(p)]
        if lc_files:
            _r1, _r2 = st.columns([5, 1])
            _r1.caption("📂 Заредени файлове (остават и при смяна на раздела): "
                        + ", ".join(os.path.basename(p) for p in lc_files))
            if _r2.button("🗑️ Изчисти", key="lcu_clear", help="Премахни всички качени файлове"):
                for p in lc_files:
                    try:
                        os.remove(p)
                    except OSError:
                        pass
                st.session_state["_lc_uploaded"] = []
                st.rerun()
        st.caption("За големи .raw файлове на компютъра е по-бързо да посочиш папката — така "
                   "файлът не се копира.")

    if lc_files:
        is_blank = lambda p: any(w in os.path.basename(p).lower() for w in ("blank", "бланк"))
        samples = [p for p in lc_files if not is_blank(p)] or lc_files
        cA, cB = st.columns(2)
        lc_path = cA.selectbox("Проба:", samples, format_func=os.path.basename, key="lc_file")
        blank_opts = ["— без бланк —"] + lc_files
        blank_guess = next((p for p in lc_files if is_blank(p)), None)
        blank_sel = cB.selectbox(
            "Празна проба (blank) — пиковете, които са и в нея, се маркират:", blank_opts,
            index=blank_opts.index(blank_guess) if blank_guess else 0,
            format_func=lambda p: p if p.startswith("—") else os.path.basename(p),
            key="lc_blank")
        blank_path = None if blank_sel.startswith("—") else blank_sel
        bc1, bc2 = st.columns(2)
        do_subtract = bc1.checkbox(
            "➖ Премахни пиковете, които идват от бланка",
            value=False, key="lc_subtract", disabled=blank_path is None,
            help="От всеки MS1 скан на пробата се махат йоните, които присъстват и в бланка "
                 "около същото време (проба < праг × бланк). Всички останали пикове остават "
                 "непроменени. Прагът и RT прозорецът са в ⚙️ Настройки на откриването.")
        blank_view = bc2.radio("Бланк на графиката:", ["наложен", "огледален (надолу)", "скрит"],
                               horizontal=True, key="lc_blank_view",
                               disabled=blank_path is None)

        with st.expander("⚙️ Настройки на откриването на пиковете", expanded=False):
            s1, s2, s3 = st.columns(3)
            with s1:
                p_ppm = st.number_input("Масов толеранс за следите (ppm)", 1.0, 50.0, 10.0, 1.0,
                                        key="lc_ppm")
                p_min_rel = st.number_input(
                    "Мин. височина на пик (% от най-високия)", 0.01, 20.0, 0.2, 0.05,
                    key="lc_minrel", help="По-ниско = повече (и по-слаби) пикове.")
                p_min_abs = st.number_input("Мин. абсолютна височина (0 = без)", 0.0, 1e12, 0.0,
                                            1e4, key="lc_minabs", format="%.0f")
            with s2:
                p_min_scans = st.number_input("Мин. ширина на пик (брой сканове)", 2, 50, 4,
                                              key="lc_minscans")
                p_max_feats = st.number_input("Макс. брой пикове за идентификация", 5, 1000, 100,
                                              5, key="lc_maxfeats")
                p_rt_tol = st.number_input("RT толеранс бланк/между проби (мин)", 0.01, 2.0, 0.2,
                                           0.05, key="lc_rttol")
            with s3:
                p_prefer_ms2 = st.checkbox("Ползвай MS/MS спектъра, когато има", value=True,
                                           key="lc_ms2")
                p_corr = st.slider("Мин. корелация за съелуиращи йони (псевдо-MS/MS)", 0.5,
                                   0.99, 0.8, 0.01, key="lc_corr",
                                   help="Ако файлът няма MS/MS, спектърът на пика се сглобява "
                                        "от MS1 йоните, чиито хроматографски профили следват "
                                        "този на прекурсора.")
                p_fold = st.number_input("Пик е 'от бланка', ако проба/бланк <", 1.0, 100.0, 3.0,
                                         0.5, key="lc_fold")
                p_max_peaks = st.number_input("Макс. центроиди на скан при четене", 100, 5000, 600,
                                              100, key="lc_maxpeaks",
                                              help="Пазят се най-интензивните. Промяната "
                                                   "изисква повторно прочитане на файла.")

        try:
            run = _lcms_get_run(lc_path, int(p_max_peaks))
        except Exception as e:
            run = None
            st.error(f"Файлът не може да бъде прочетен:\n\n{e}")
            ok_thermo, msg_thermo = lcms.thermo_reader_status()
            if lc_path.lower().endswith(".raw") and not ok_thermo:
                if IS_CLOUD:
                    st.info("☁️ В облака четецът за .raw се инсталира при обновяване на "
                            "приложението (пакетите `fisher-py` от requirements.txt и "
                            "`mono-complete` от packages.txt). Ако току-що е обновено, изчакай "
                            "да приключи инсталацията и презареди (Reboot app от менюто ⋮). "
                            "Междувременно: качи .mzML (конвертиран с ProteoWizard msconvert).")
                else:
                    st.info("За директно четене на Thermo .raw е нужен пакетът `fisher-py`. "
                            "Инсталирай го с бутона (веднъж), после спри програмата и я пусни "
                            "отново. Алтернатива: `.mzML` файл със същото име до .raw файла.")
                    if st.button("📦 Инсталирай четеца за Thermo .raw (fisher-py)",
                                 key="lc_install_thermo"):
                        with st.spinner("Инсталиране на fisher-py…"):
                            ok_i, out_i = lcms.install_thermo_reader()
                        if ok_i:
                            st.success("Инсталиран. Спри програмата (затвори черния прозорец) "
                                       "и я пусни отново, после отвори файла пак.")
                        else:
                            st.error("Инсталирането не успя:")
                            st.code(out_i)
                st.caption(f"Техническа причина: {msg_thermo}")

        blank_run = None
        if run is not None and blank_path and blank_path != lc_path:
            try:
                blank_run = _lcms_get_run(blank_path, int(p_max_peaks))
            except Exception as e:
                st.warning(f"Бланкът не може да бъде прочетен: {e}")

        if run is not None:
            summ = run.summary()
            m1, m2, m3, m4, m5 = st.columns(5)
            m1.metric("Сканове", summ["Сканове общо"])
            m2.metric("MS1", summ["MS1"])
            m3.metric("MS/MS", summ["MS2 (MS/MS)"])
            m4.metric("Полярност", summ["Полярност"])
            m5.metric("RT (мин)", summ.get("RT (мин)", "—"))
            st.caption(f"Четец: {run.backend}" + (" · " + " ".join(run.notes) if run.notes else ""))

            file_pols = run.polarities()
            pol_ok = True
            if LC_POL is None:
                st.warning("В панела вляво е избран режим GC-MS / EI — за LC-MS файл избери "
                           "негативна или позитивна полярност.")
                pol_ok = False
                view_pol = file_pols[0] if file_pols else None
            elif file_pols and file_pols != ["?"] and LC_POL not in file_pols:
                other = "негативна (-)" if "-" in file_pols else "позитивна (+)"
                st.error(f"⚠️ Файлът е записан при **{other}** полярност, а в панела вляво е "
                         f"избрана другата. Смени „Полярност“ в ⚙️ Настройки, за да се "
                         f"идентифицират пиковете правилно.")
                pol_ok = False
                view_pol = file_pols[0]
            else:
                view_pol = LC_POL
            if len(file_pols) > 1:
                st.info("Файлът съдържа и двете полярности — показва се и се анализира тази, "
                        "която е избрана в панела вляво.")

            P = {"ppm": float(p_ppm), "min_rel": float(p_min_rel), "min_abs": float(p_min_abs),
                 "min_scans": int(p_min_scans), "max_feats": int(p_max_feats),
                 "rt_tol": float(p_rt_tol), "prefer_ms2": bool(p_prefer_ms2),
                 "corr_min": float(p_corr), "fold": float(p_fold), "rt_range": None}

            run_view = run
            if do_subtract and blank_run is not None and pol_ok:
                run_view = _lcms_get_sub(run, blank_run, view_pol, P)
                _nrm = f"{run_view.n_removed:,}".replace(",", " ")
                st.success(f"➖ Премахнати {_nrm} йона, които идват от бланка "
                           f"(проба < {P['fold']:g} × бланк, RT ±{P['rt_tol']:g} мин). "
                           f"Хроматограмата, пиковете и MS1 спектрите по-долу са без тях; "
                           f"останалите пикове не са променени.")

            rt_min, rt_max = float(run.rt.min()), float(run.rt.max())
            cc1, cc2, cc3 = st.columns([2, 2, 3])
            trace_kind = cc1.radio("Хроматограма:", ["BPC (базов пик)", "TIC (общ йонен ток)"],
                                   horizontal=True, key="lc_trace")
            xic_mz = cc2.number_input("XIC за m/z (0 = без):", 0.0, 5000.0, 0.0, format="%.4f",
                                      key="lc_xic")
            rt_win = cc3.slider("Обхват RT за анализа (мин):", rt_min, rt_max, (rt_min, rt_max),
                                key=f"lc_rtwin_{run.name}")
            if rt_win != (rt_min, rt_max):
                P["rt_range"] = rt_win
            chart_slot = st.empty()

            res_key = (run.path, run.n_scans, getattr(blank_run, "path", None), view_pol,
                       bool(run_view is not run), strict_id, LIB_ION,
                       use_open_db, len(OPEN_DBS), sum(len(d) for d in OPEN_DBS), odb_frag_tol,
                       odb_prec_ppm,
                       ionization_mode, id_tolerance_ppm, max_conjugates, tuple(adduct_list),
                       len(DB), len(LIB_ALL), lib_min_cos, _excl_sig(),
                       tuple(sorted((k, str(v)) for k, v in P.items())))
            lc_res = st.session_state.get("lc_results")
            have_res = bool(lc_res and lc_res["key"] == res_key)

            t_auto, t_manual, t_batch = st.tabs(
                ["🎯 Всички пикове автоматично", "🖐️ Ръчно избран участък",
                 "📦 Всички файлове в папката (сравнение на пробите)"])

            # ---------------- АВТОМАТИЧНО ----------------
            with t_auto:
                if st.button("🚀 Открий и идентифицирай всички пикове", type="primary",
                             disabled=not pol_ok, key="lc_run_auto"):
                    feats = _lcms_process(run_view, view_pol, P, blank_run, run.name,
                                          orig_run=run)
                    st.session_state["lc_results"] = {"key": res_key, "feats": feats}
                    lc_res, have_res = st.session_state["lc_results"], True
                elif lc_res and not have_res:
                    st.caption("Настройките или файлът са сменени — натисни бутона отново.")

                if have_res:
                    feats = lc_res["feats"]
                    rows = []
                    for i, f in enumerate(feats, 1):
                        r = {"№": i, "RT (мин)": round(f["rt"], 2), "m/z": round(f["mz"], 4),
                             "Височина": float(f"{f['height']:.3g}"),
                             "Площ": float(f"{f['area']:.3g}"),
                             "Спектър": f["spec_src"].split(" (")[0],
                             "Проба/бланк": _blank_text(f["blank_ratio"], P["fold"]),
                             "Бележка": f.get("note", "")}
                        r.update(f["ident"])
                        rows.append(r)
                    res_df = pd.DataFrame(rows)

                    n_ident = int((res_df["Най-вероятно съединение"] != "—").sum())
                    n_ms2 = int(res_df["Спектър"].str.startswith("MS2").sum())
                    st.success(f"Открити **{len(res_df)}** пика · със съвпадение в базата: "
                               f"**{n_ident}** · с MS/MS спектър: **{n_ms2}**")

                    f1, f2, f3, f4 = st.columns(4)
                    only_id = f1.checkbox("Само с кандидат в базата", value=False, key="lc_f_id")
                    hide_blank = f2.checkbox("Скрий пиковете от бланка", value=bool(blank_run),
                                             key="lc_f_blank")
                    hide_rel = f3.checkbox("Скрий in-source фрагменти / адукти", value=False,
                                           key="lc_f_rel")
                    sort_by = f4.selectbox("Подредба:", ["RT", "Височина", "Доверие"],
                                           key="lc_sort")
                    view = res_df.copy()
                    if only_id:
                        view = view[view["Най-вероятно съединение"] != "—"]
                    if hide_blank:
                        view = view[~view["Проба/бланк"].str.contains("бланк ⚠|⚠ бланк", regex=True)]
                    if hide_rel:
                        view = view[view["Бележка"] == ""]
                    view = view.sort_values(
                        {"RT": "RT (мин)", "Височина": "Височина", "Доверие": "Доверие"}[sort_by],
                        ascending=(sort_by == "RT"))
                    st.dataframe(lcms_style(view), **WIDE, hide_index=True,
                                 height=min(460, 38 + 35 * max(1, len(view))))
                    st.caption("Ниво MSI 2 = съвпадат ≥2 диагностични литературни йона; 3 = "
                               "фрагментацията пасва на класа; 4 = само точна маса. 'Спектър' "
                               "показва дали е ползван истински MS/MS скан или съелуиращите MS1 "
                               "йони. Лилавият фон = вероятно не е отделно съединение (виж "
                               "'Бележка').")

                    # износ: таблица + всички кандидати
                    long_rows = []
                    for i, f in enumerate(feats, 1):
                        cdf = f["cands"]
                        for _, c in cdf.iterrows():
                            long_rows.append({"№ пик": i, "RT (мин)": round(f["rt"], 2),
                                              "m/z": round(f["mz"], 4), **c.to_dict()})
                    spec_rows = [{"№ пик": i, "RT (мин)": round(f["rt"], 2),
                                  "Прекурсор m/z": round(f["mz"], 4), "Спектър": f["spec_src"],
                                  "m/z": round(float(m), 4), "Rel. Abundance": round(float(v), 2)}
                                 for i, f in enumerate(feats, 1)
                                 for m, v in zip(f["spec_mz"], f["spec_int"])]
                    rej_rows = [{"№ пик": i, "RT (мин)": round(f["rt"], 2),
                                 "m/z": round(f["mz"], 4), **r.to_dict()}
                                for i, f in enumerate(feats, 1)
                                if f.get("rejected") is not None
                                for _, r in f["rejected"].iterrows()]
                    st.download_button(
                        "⬇️ Изтегли резултата (.xlsx) — пикове, всички кандидати, спектри",
                        data=to_excel_bytes({"Pikove": res_df,
                                             "Vsichki_kandidati": pd.DataFrame(long_rows),
                                             "Spektri": pd.DataFrame(spec_rows),
                                             "Otxvarleni_kandidati": pd.DataFrame(rej_rows)}),
                        file_name=f"LCMS_{os.path.splitext(run.name)[0]}_identifikacia.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")

                    st.markdown("**Подробно за един пик**")
                    labels = [f"№{i} · RT {f['rt']:.2f} · m/z {f['mz']:.4f} · "
                              f"{f['ident']['Най-вероятно съединение'][:60]}"
                              for i, f in enumerate(feats, 1)]
                    pick = st.selectbox("Пик:", range(len(feats)), format_func=lambda k: labels[k],
                                        key="lc_pick")
                    fsel = feats[pick]
                    d1, d2 = st.columns([3, 2])
                    with d1:
                        sp = pd.DataFrame({"m/z": fsel["spec_mz"], "Rel. Abundance": fsel["spec_int"]})
                        fig_sp = px.bar(sp, x="m/z", y="Rel. Abundance",
                                        title=f"{fsel['spec_src']} — прекурсор {fsel['mz']:.4f}")
                        fig_sp.update_traces(marker_color="#4C78A8", width=1.2)
                        label_bars(fig_sp, sp["m/z"], sp["Rel. Abundance"], n=15)
                        fig_sp.update_layout(height=320, margin=dict(t=40, b=10),
                                             template="plotly_dark" if st.session_state.dark_mode
                                             else "plotly_white")
                        st.plotly_chart(fig_sp, **WIDE)
                        with st.expander("🔢 Числени стойности на фрагментите"):
                            st.dataframe(peaks_table(sp["m/z"], sp["Rel. Abundance"], fsel["mz"]),
                                         hide_index=True, **WIDE, height=240)
                    with d2:
                        st.write(f"**RT** {fsel['rt']:.2f} мин ({fsel['rt_start']:.2f}–"
                                 f"{fsel['rt_end']:.2f}) · **височина** {fsel['height']:.3g}")
                        if fsel.get("note"):
                            st.warning(fsel["note"])
                        if st.button("🔬 Отвори в пълния анализ (формули, загуби, изотопи, "
                                     "разчитане на пиковете)", key="lc_open_feat"):
                            _open_in_detail(
                                f"{run.name} · пик №{pick + 1} · RT {fsel['rt']:.2f} мин · "
                                f"m/z {fsel['mz']:.4f}",
                                ("feat", run.path, round(fsel["mz"], 4), round(fsel["rt"], 3)),
                                fsel["spec_mz"], fsel["spec_int"], fsel["mz"], fsel["spec_src"],
                                fsel.get("ms1_pool"), rt=fsel["rt"])
                            st.rerun()
                    if not fsel["cands"].empty:
                        st.dataframe(fsel["cands"], **WIDE, hide_index=True)
                    if fsel.get("lib_hits"):
                        show_library_hits(fsel["lib_hits"], fsel["spec_mz"], fsel["spec_int"],
                                          key="lc_lib_mirror")
                    show_open_db(fsel["mz"], list(fsel["spec_mz"]), list(fsel["spec_int"]),
                                 view_pol or ("-" if ionization_mode in NEGATIVE_MODES else "+"),
                                 "lc", allow_analog=not any(h["passed"] for h in (fsel.get("lib_hits") or [])))
                    if fsel.get("rejected") is not None and not fsel["rejected"].empty:
                        with st.expander(f"🚫 Отхвърлени кандидати ({len(fsel['rejected'])}) — "
                                         f"съвпадат по маса, но са невъзможни или непотвърдени"):
                            st.dataframe(fsel["rejected"], **WIDE, hide_index=True)
                    else:
                        st.info("Няма кандидат в базата за това m/z при избраните адукти и "
                                "толеранс. Възможна брутна формула можеш да видиш в пълния анализ.")

            # ---------------- РЪЧНО ----------------
            with t_manual:
                rt_b, y_b = (run_view.bpc if trace_kind.startswith("BPC") else run_view.tic)(
                    1, view_pol)
                cpk = lcms.find_chrom_peaks(rt_b, y_b, min_rel_height=0.02)
                how = st.radio("Участък:", ["пик от хроматограмата", "въведи RT ръчно"],
                               horizontal=True, key="lc_man_how")
                if how.startswith("пик") and cpk:
                    k = st.selectbox(
                        f"Пик (открити {len(cpk)}):", range(len(cpk)),
                        format_func=lambda j: f"RT {cpk[j]['RT апекс (мин)']:.2f} мин "
                                              f"({cpk[j]['RT от']:.2f}–{cpk[j]['RT до']:.2f}) · "
                                              f"{cpk[j]['Интензитет']:.2e}", key="lc_man_pk")
                    lo, hi = cpk[k]["RT от"], cpk[k]["RT до"]
                else:
                    r1, r2 = st.columns(2)
                    lo = r1.number_input("RT от (мин)", rt_min, rt_max, rt_min, 0.01, key="lc_lo")
                    hi = r2.number_input("RT до (мин)", rt_min, rt_max, min(rt_max, rt_min + 0.2),
                                         0.01, key="lc_hi")
                kind = st.radio("Спектър:", ["MS1 (осреднен в участъка)", "MS/MS в участъка"],
                                horizontal=True, key="lc_man_kind")
                if kind.startswith("MS1"):
                    mz, it = run_view.averaged_spectrum(lo, hi, view_pol, 1, P["ppm"])
                    if len(mz):
                        it = it / it.max() * 100
                        keep = it >= 0.1
                        mz, it = mz[keep], it[keep]
                        st.caption(f"{len(mz)} центроида · базов пик {mz[np.argmax(it)]:.4f}")
                        if st.button("🔬 Извади спектъра → пълен анализ", key="lc_man_open1"):
                            _open_in_detail(f"{run.name} · MS1 · RT {lo:.2f}–{hi:.2f} мин"
                                            + (" · без бланка" if run_view is not run else ""),
                                            ("ms1", run.path, round(lo, 3), round(hi, 3),
                                             run_view is not run),
                                            mz, it, mz[np.argmax(it)], "MS1 (осреднен)",
                                            rt=0.5 * (lo + hi))
                            st.rerun()
                    else:
                        st.info("Няма MS1 сканове в този участък.")
                else:
                    idx2 = run.scan_indices(2, view_pol, (lo, hi))
                    if len(idx2) == 0:
                        st.info("В този участък няма MS/MS сканове (файлът може да е само MS1).")
                    else:
                        precs = sorted(set(np.round(run.prec[idx2], 3).tolist()))
                        prec = st.selectbox(f"Прекурсор ({len(precs)} в участъка):", precs,
                                            format_func=lambda v: f"{v:.4f}", key="lc_man_prec")
                        sel2 = run.ms2_scans_for(prec, lo, hi, view_pol, 0.01)
                        mz, it = run.averaged_spectrum(0, 0, ppm=P["ppm"], idx=sel2)
                        if len(mz):
                            it = it / it.max() * 100
                            mz, it = mz[it >= 0.5], it[it >= 0.5]
                            if not np.any(np.abs(mz - prec) < 0.01):
                                mz, it = np.append(mz, prec), np.append(it, 1.0)
                            st.caption(f"{len(sel2)} MS/MS скана · {len(mz)} йона")
                            if st.button("🔬 Извади спектъра → пълен анализ", key="lc_man_open2"):
                                _open_in_detail(f"{run.name} · MS/MS {prec:.4f} · RT {lo:.2f}–"
                                                f"{hi:.2f} мин",
                                                ("ms2", run.path, prec, round(lo, 3)),
                                                mz, it, prec, f"MS2 ({len(sel2)} скана)",
                                                rt=0.5 * (lo + hi))
                                st.rerun()

            # ---------------- ПАПКА ----------------
            with t_batch:
                cand_files = [p for p in lc_files if p != blank_path]
                bsel = st.multiselect("Проби за обработка:", cand_files, default=cand_files,
                                      format_func=os.path.basename, key="lc_batch_files")
                st.caption("Всеки файл се обработва като в таб „Всички пикове“; после пиковете "
                           "се подравняват по m/z и RT между пробите и се прави таблица "
                           "съединение × проба (височина на пика). Липсващите стойности се "
                           "допълват с директно измерване в съответния файл.")
                if st.button("🚀 Обработи избраните файлове", disabled=not (pol_ok and bsel),
                             key="lc_batch_run"):
                    per_sample, paths = {}, {}
                    for n, p in enumerate(bsel, 1):
                        try:
                            r_p = _lcms_get_run(p, int(p_max_peaks), keep=False)
                        except Exception as e:
                            st.warning(f"{os.path.basename(p)}: {e}")
                            continue
                        pols = r_p.polarities()
                        if pols and pols != ["?"] and view_pol not in pols:
                            st.warning(f"{r_p.name}: друга полярност — пропуснат.")
                            continue
                        r_use = (lcms.subtract_blank_run(r_p, blank_run, view_pol, P["ppm"],
                                                         P["rt_tol"], P["fold"])
                                 if (do_subtract and blank_run is not None) else r_p)
                        fl = _lcms_process(r_use, view_pol, P, blank_run,
                                           f"[{n}/{len(bsel)}] {r_p.name}:", orig_run=r_p)
                        del r_use
                        per_sample[r_p.name] = fl
                        paths[r_p.name] = p
                        del r_p
                    groups = lcms.align_features(per_sample, P["ppm"], P["rt_tol"])
                    names = list(per_sample)
                    gprog = st.progress(0.0, text="Допълване на липсващите стойности…")
                    for n, name in enumerate(names):
                        missing = [g for g in groups if name not in g["members"]]
                        if missing:
                            r_p = _lcms_get_run(paths[name], int(p_max_peaks), keep=False)
                            for g in missing:
                                g.setdefault("filled", {})[name] = lcms.height_in_run(
                                    r_p, g["mz"], g["rt"], view_pol, P["ppm"], P["rt_tol"])
                            del r_p
                        gprog.progress((n + 1) / max(1, len(names)))
                    gprog.empty()
                    brows = []
                    for g in groups:
                        best_name = max(g["members"], key=lambda k: g["members"][k]["height"])
                        bf = g["members"][best_name]
                        row = {"RT (мин)": round(g["rt"], 2), "m/z": round(g["mz"], 4),
                               "Открит в (брой проби)": len(g["members"]),
                               "Спектър от": f"{best_name} ({bf['spec_src'].split(' (')[0]})",
                               "Проба/бланк": _blank_text(bf["blank_ratio"], P["fold"]),
                               "Бележка": bf.get("note", "")}
                        row.update(bf["ident"])
                        for name in names:
                            h = (g["members"][name]["height"] if name in g["members"]
                                 else g.get("filled", {}).get(name, 0.0))
                            row[f"Височина: {name}"] = float(f"{h:.3g}") if h else 0.0
                        brows.append(row)
                    bdf = pd.DataFrame(brows).sort_values("RT (мин)") if brows else pd.DataFrame()
                    st.session_state["lc_batch"] = {"df": bdf, "names": names,
                                                    "folder": os.path.dirname(bsel[0])}
                lb = st.session_state.get("lc_batch")
                if lb and not lb["df"].empty:
                    bdf = lb["df"]
                    st.success(f"{len(lb['names'])} проби · {len(bdf)} подравнени пика · "
                               f"идентифицирани: "
                               f"{int((bdf['Най-вероятно съединение'] != '—').sum())}")
                    bonly = st.checkbox("Само с кандидат в базата", value=True, key="lc_b_only")
                    bview = bdf[bdf["Най-вероятно съединение"] != "—"] if bonly else bdf
                    st.dataframe(lcms_style(bview), **WIDE, hide_index=True,
                                 height=min(460, 38 + 35 * max(1, len(bview))))
                    st.download_button(
                        "⬇️ Изтегли сравнението на пробите (.xlsx)",
                        data=to_excel_bytes({"Sravnenie_probi": bdf}),
                        file_name="LCMS_sravnenie_na_probite.xlsx",
                        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")

            # ---------------- ХРОМАТОГРАМА (накрая, за да носи маркерите) ----------------
            tr_fn = (lambda r: r.bpc) if trace_kind.startswith("BPC") else (lambda r: r.tic)
            rt_c, y_c = tr_fn(run)(1, view_pol)
            fig_c = go.Figure()
            sub_on = run_view is not run
            fig_c.add_trace(go.Scatter(
                x=rt_c, y=y_c, mode="lines", name=f"Проба: {run.name}",
                line=dict(color="#1c4fa1", width=1.6), opacity=0.35 if sub_on else 1.0))
            if blank_run is not None and blank_view != "скрит":
                rb, yb = tr_fn(blank_run)(1, view_pol)
                mirror = blank_view.startswith("огледален")
                fig_c.add_trace(go.Scatter(
                    x=rb, y=-yb if mirror else yb, mode="lines",
                    name=f"Бланк: {blank_run.name}" + (" (огледално)" if mirror else ""),
                    line=dict(color="#f76707", width=1.3), opacity=0.9,
                    fill="tozeroy" if mirror else None,
                    fillcolor="rgba(247,103,7,0.15)" if mirror else None))
                if mirror:
                    fig_c.add_hline(y=0, line_width=1, line_color="#555")
            if sub_on:
                rs, ys = tr_fn(run_view)(1, view_pol)
                fig_c.add_trace(go.Scatter(x=rs, y=ys, mode="lines", name="Проба без пиковете от бланка",
                                           line=dict(color="#0c8599", width=1.7)))
            if xic_mz > 0:
                rx, yx = run_view.xic(xic_mz, P["ppm"], view_pol)
                fig_c.add_trace(go.Scatter(x=rx, y=yx, mode="lines", name=f"XIC {xic_mz:.4f}",
                                           line=dict(color="#9c36b5", width=1.5)))
            lc_res = st.session_state.get("lc_results")
            if lc_res and lc_res["key"] == res_key and lc_res["feats"]:
                fs = lc_res["feats"]
                colors = {"Висока": "#2f9e44", "Средна": "#fab005", "Ниска": "#adb5bd"}
                fig_c.add_trace(go.Scatter(
                    x=[f["rt"] for f in fs], y=[f["height"] for f in fs], mode="markers",
                    name="открити пикове",
                    marker=dict(size=9, symbol="diamond",
                                color=[colors.get(f["ident"]["Ниво на доверие"], "#e9ecef")
                                       for f in fs], line=dict(width=1, color="#212529")),
                    text=[f"№{i} m/z {f['mz']:.4f}<br>{f['ident']['Най-вероятно съединение'][:50]}"
                          f"<br>доверие {f['ident']['Доверие']}" for i, f in enumerate(fs, 1)],
                    hoverinfo="text+x"))
            if P["rt_range"]:
                fig_c.add_vrect(x0=P["rt_range"][0], x1=P["rt_range"][1], fillcolor="#4C78A8",
                                opacity=0.06, line_width=0)
            fig_c.update_layout(
                title=f"{'BPC' if trace_kind.startswith('BPC') else 'TIC'} · {run.name} · "
                      f"полярност {view_pol or '?'}",
                xaxis_title="Време на задържане (мин)", yaxis_title="Интензитет", height=380,
                margin=dict(t=50, b=40), legend=dict(orientation="h", y=-0.2),
                template="plotly_dark" if st.session_state.dark_mode else "plotly_white")
            chart_slot.plotly_chart(fig_c, **WIDE)



# ==========================================================
# РАБОТНО МЯСТО: СПЕКТЪР И ИДЕНТИФИКАЦИЯ
# ==========================================================
spectrum_source, spectrum_label, _current_file_id, lcms_spec = None, "—", None, None
if PAGE == "spectrum":
    _l1, _l2 = st.columns(2)
    _up = _l1.file_uploader("📄 Текстов спектър (TXT / TSV / CSV — напр. експорт от MestReNova)",
                            type=["txt", "tsv", "csv"], key="spec_upload")
    _bup = _l2.file_uploader("➖ Спектър на бланка (незадължително) — пиковете от него се махат",
                             type=["txt", "tsv", "csv"], key="spec_blank_upload")
    if _up is not None:
        _uid = (_up.name, _up.size)
        if st.session_state.get("_text_uid") != _uid:
            _d = read_spectrum_file(_up)
            if _d is None:
                st.error("Файлът трябва да съдържа разпознаваеми числови колони за m/z и "
                         "интензитет (виж 🧰 Инструменти → Формати).")
            else:
                st.session_state["_text_uid"] = _uid
                st.session_state["active_spectrum"] = {
                    "kind": "file", "df": _d, "label": _up.name, "source": "текстов файл",
                    "key": _uid, "precursor": None, "autorun": False, "ms1_pool": None,
                    "rt": None}
    if _bup is not None:
        _bid = (_bup.name, _bup.size)
        if (st.session_state.get("_text_blank") or {}).get("id") != _bid:
            _bd = read_spectrum_file(_bup)
            if _bd is not None:
                st.session_state["_text_blank"] = {"id": _bid, "df": _bd, "name": _bup.name}
    _act = st.session_state.get("active_spectrum")
    if _act and st.session_state.get("_handoff_key") != tuple(map(str, _act["key"])):
        handoff.save_spectrum(_act)          # за Фрагментното студио (и в друг раздел)
        st.session_state["_handoff_key"] = tuple(map(str, _act["key"]))
    if _act:
        spectrum_source, lcms_spec = _act["kind"], _act
        spectrum_label = _act["label"]
        _current_file_id = (_act["kind"],) + tuple(_act["key"])
    else:
        st.info("Няма зареден спектър. Качи текстов файл горе или отвори пик от "
                "**🧪 LC-MS анализ** (бутона „🔬 Отвори в пълния анализ“).")

    # Нов спектър -> изчистваме състоянието от предишния анализ
    if st.session_state.get("_file_id") != _current_file_id:
        st.session_state["_file_id"] = _current_file_id
        st.session_state["has_run"] = bool(spectrum_source == "lcms" and _act.get("autorun"))
        st.session_state["ms_levels"] = []
        st.session_state.pop("last_id_df", None)

if PAGE == "spectrum" and spectrum_source is not None:
    try:
        _h1, _h2, _h3 = st.columns([6, 1.2, 1.2])
        _h1.info(f"{'🧪' if spectrum_source == 'lcms' else '📄'} Анализира се: "
                 f"**{spectrum_label}** · спектър: {lcms_spec['source']}")
        if spectrum_source == "lcms" and _h2.button("⬅ LC-MS", key="spec_back",
                                                     help="Обратно към таблицата с пиковете"):
            st.session_state["_nav_goto"] = PAGE_LABELS[0]
            st.rerun()
        if _h3.button("✖ Затвори", key="close_active_spec"):
            st.session_state.pop("active_spectrum", None)
            st.session_state.pop("_text_uid", None)
            st.rerun()
        df = lcms_spec["df"].copy()
        _tb = st.session_state.get("_text_blank")
        if spectrum_source == "file" and _tb:
            _b1, _b2, _b3, _b4 = st.columns([4, 1.3, 1.3, 1])
            _use_tb = _b1.checkbox(f"➖ Премахни пиковете от бланка ({_tb['name']})", value=True,
                                   key="spec_use_blank")
            _bt_fold = _b2.number_input("праг: проба < × бланк", 1.0, 100.0, 3.0, 0.5,
                                        key="spec_blank_fold")
            _bt_ppm = _b3.number_input("толеранс (ppm)", 1.0, 50.0, 10.0, 1.0,
                                       key="spec_blank_ppm")
            if _b4.button("✖ бланк", key="spec_blank_clear"):
                st.session_state.pop("_text_blank", None)
                st.rerun()
            if _use_tb:
                _n0 = len(df)
                _m, _i, _nr = lcms.subtract_blank_spectrum(
                    df["m/z"].values, df["Rel. Abundance"].values, _tb["df"]["m/z"].values,
                    _tb["df"]["Rel. Abundance"].values, _bt_ppm, _bt_fold)
                df = pd.DataFrame({"m/z": _m, "Rel. Abundance": _i})
                st.caption(f"➖ Премахнати {_nr} от {_n0} пика, които идват от бланка; "
                           f"останалите не са променени. (Сравнението е в относителна скала — "
                           f"при LC-MS файлове то е по-точно.)")
        if df is None:
            st.error("Файлът трябва да съдържа разпознаваеми числови колони за m/z и интензитет "
                     "(виж инструкциите по-горе).")
            st.stop()

        df_filtered = df[df["Rel. Abundance"] >= min_abundance].copy()
        # Всички m/z се закръгляват на 4 знака: това е реалната разделителна
        # способност на HRMS експорта и прави всички таблици съпоставими.
        df_filtered["m/z"] = df_filtered["m/z"].round(4)
        df_filtered["Rel. Abundance"] = df_filtered["Rel. Abundance"].round(2)
        # 🚫 изключени йони: глобалните (панел вляво) + избраните за този спектър
        _ex_store = st.session_state.setdefault("_excluded_ions", {})
        _ex_key = str(_current_file_id)
        _all_opts = [f"{m:.4f}" for m in sorted(df_filtered["m/z"].tolist(), reverse=True)]
        _ex_def = [x for x in _ex_store.get(_ex_key, []) if x in _all_opts]
        _ex_sel = st.multiselect(
            "🚫 Изключи йони от този спектър (не участват в идентификацията и сравненията)",
            _all_opts, default=_ex_def, key=f"excl_{abs(hash(_ex_key)) % 10**9}",
            help="Напр. фонов/съвместно елуиращ йон или замърсител. Пазят се за този спектър.")
        _ex_store[_ex_key] = _ex_sel
        _n_before = len(df_filtered)
        _m2, _i2 = apply_exclusions(df_filtered["m/z"].values, df_filtered["Rel. Abundance"].values,
                                    [float(x) for x in _ex_sel])
        df_filtered = pd.DataFrame({"m/z": _m2, "Rel. Abundance": _i2})
        if len(df_filtered) < _n_before:
            st.caption(f"🚫 Изключени {_n_before - len(df_filtered)} йона.")
        if df_filtered.empty:
            st.warning("Няма пикове над избрания праг — намали 'Мин. Rel. Abundance' в панела вляво.")
            st.stop()

        st.subheader("📊 Визуализация на Масспектъра")
        fig = px.bar(df_filtered, x="m/z", y="Rel. Abundance",
                     hover_data=["m/z", "Rel. Abundance"],
                     labels={"Rel. Abundance": "Относителен интензитет (%)", "m/z": "m/z"},
                     title=f"MS Спектър (Филтриран над {min_abundance}%)")
        fig.update_traces(marker_color="#4C78A8", width=1.5)
        label_bars(fig, df_filtered["m/z"], df_filtered["Rel. Abundance"])
        fig.update_layout(xaxis_title="m/z", yaxis_title="Rel. Abundance (%)", height=460,
                          template="plotly_dark" if st.session_state.dark_mode else "plotly_white")
        st.plotly_chart(fig, **WIDE)
        with st.expander("🔢 Числени стойности на фрагментите", expanded=True):
            st.dataframe(peaks_table(df_filtered["m/z"], df_filtered["Rel. Abundance"],
                                     lcms_spec.get("precursor")),
                         hide_index=True, **WIDE, height=min(300, 38 + 35 * len(df_filtered)))

        # Прекурсорът се избира от падащ списък с ВСИЧКИ йони в спектъра.
        # По подразбиране е най-интензивният (базовият) пик, а не най-високото
        # m/z: най-високото m/z обикновено е изотопният пик M+1, върху който
        # нито идентификацията, нито генерирането на формули дават резултат.
        peaks_sorted = df_filtered.sort_values(by="Rel. Abundance", ascending=False)
        peak_options = [(float(r["m/z"]), float(r["Rel. Abundance"]))
                        for _, r in peaks_sorted.iterrows()]
        base_peak_mz = peak_options[0][0]
        highest_mz = float(df_filtered["m/z"].max())

        sort_choice = st.radio("Подредба на списъка с йони:",
                               ["по интензитет", "по m/z (низходящо)"],
                               horizontal=True, key="peak_sort")
        if sort_choice.startswith("по m/z"):
            peak_options = sorted(peak_options, key=lambda t: -t[0])

        def _peak_label(item):
            mz, ab = item
            tag = ""
            if abs(mz - base_peak_mz) < 1e-9:
                tag = "  ← базов пик"
            elif abs(mz - highest_mz) < 1e-9:
                tag = "  ← най-високо m/z"
            return f"{mz:.4f}   ({ab:.2f} %){tag}"

        col1, col2 = st.columns([3, 2])
        with col1:
            default_mz = base_peak_mz
            if spectrum_source == "lcms":
                # прекурсорът на LC-MS пика е известен; ако в MS/MS спектъра е под
                # прага на интензитет, се добавя в списъка
                default_mz = lcms_spec["precursor"]
                if not any(abs(mz - default_mz) < 5e-4 for mz, _ in peak_options):
                    peak_options.insert(0, (default_mz, 0.0))
            default_idx = min(range(len(peak_options)),
                              key=lambda i: abs(peak_options[i][0] - default_mz))
            _pk_key = abs(hash(_current_file_id)) % 10**8
            chosen = st.selectbox(
                f"Прекурсорен йон — избери от {len(peak_options)} пика в спектъра:",
                peak_options, index=default_idx, format_func=_peak_label,
                key=f"precursor_pick_{_pk_key}")
            manual = st.number_input(
                "…или въведи стойност ръчно (0 = ползвай избраната отгоре):",
                value=0.0, format="%.4f", key=f"precursor_manual_{_pk_key}")
            precursor_mz = manual if manual > 0 else chosen[0]
        with col2:
            st.info(f"Избран прекурсор: **{precursor_mz:.4f}**\n\n"
                    f"{len(df_filtered)} значими пика · режим {ionization_mode}")
            st.caption(f"Базов пик {base_peak_mz:.4f} · най-високо m/z {highest_mz:.4f}")

        # интензитетите са нужни на фрагментационния модел, за да смята какъв
        # ДЯЛ от спектъра се обяснява, а не само колко пика
        peak_intensities = {round(float(r["m/z"]), 4): float(r["Rel. Abundance"])
                            for _, r in df_filtered.iterrows()}
        polarity_sign = "-" if ionization_mode in NEGATIVE_MODES else "+"
        annotation_store = {}

        run_analysis = st.button("🚀 Анализирай всичко", type="primary")

        if run_analysis or st.session_state.get("has_run", False):
            st.session_state.has_run = True
            st.divider()

            fragment_mzs = df_filtered[df_filtered["m/z"] != precursor_mz]["m/z"].tolist()
            precursor_results, all_fragment_results, loss_results = [], [], []

            tabs = st.tabs(["🟢 Прекурсор & Формули", "🧩 Фрагменти", "📉 Карта на Загубите",
                            "🎯 Идентификация", "☢️ Изотопи", "🌳 MSⁿ / Фрагментационно дърво",
                            "📤 Износ"])

            # ---------------- TAB 1 ----------------
            with tabs[0]:
                st.subheader("Резултати за Прекурсорния йон")
                with st.spinner("Изчисляване на формули..."):
                    precursor_results = get_formulas(
                        precursor_mz, tolerance_ppm, mode=ionization_mode,
                        strict_ratios=strict_ratios, hc_range=(hc_min, hc_max),
                        oc_range=(oc_min, oc_max), allow_n=allow_n, allow_s=allow_s,
                        allow_radical=allow_radical)
                if precursor_results:
                    pdf = pd.DataFrame(precursor_results)
                    search_term = st.text_input("🔎 Търсене в таблицата (формула/DBE):", key="s1")
                    if search_term:
                        pdf = pdf[pdf.apply(lambda r: search_term.lower() in str(r).lower(), axis=1)]
                    st.dataframe(pdf, **WIDE)
                else:
                    st.warning("Няма намерени формули при този толеранс и тези H/C, O/C граници.")

            # ---------------- TAB 2 ----------------
            with tabs[1]:
                st.subheader("Елементарен състав на Фрагментите")
                progress = st.progress(0, text="Анализ на фрагменти...")
                for i, frag_mz in enumerate(fragment_mzs):
                    all_fragment_results.extend(get_formulas(
                        frag_mz, tolerance_ppm, mode=fragment_mode,
                        strict_ratios=strict_ratios, hc_range=(hc_min, hc_max),
                        oc_range=(oc_min, oc_max), allow_n=allow_n, allow_s=allow_s,
                        allow_radical=allow_radical, max_results=25))
                    if fragment_mzs:
                        progress.progress(min(1.0, (i + 1) / len(fragment_mzs)),
                                          text=f"Фрагмент {i+1}/{len(fragment_mzs)}")
                progress.empty()

                if all_fragment_results:
                    frag_df = pd.DataFrame(all_fragment_results)
                    search_term2 = st.text_input("🔎 Търсене в таблицата:", key="s2")
                    if search_term2:
                        frag_df = frag_df[frag_df.apply(
                            lambda r: search_term2.lower() in str(r).lower(), axis=1)]
                    st.dataframe(frag_df, **WIDE)
                else:
                    st.warning("Няма намерени формули.")

            # ---------------- TAB 3 ----------------
            with tabs[2]:
                st.subheader("Изчислени отцепвания между всички пикове")
                st.markdown(f"Формула на **всяка** загуба до {max_loss_da} Da между всеки два пика, "
                            f"включително разпознаване на гликозидни/фаза-II конюгати.")
                with st.spinner("Картографиране на отцепванията..."):
                    loss_results = find_all_losses([precursor_mz] + fragment_mzs,
                                                   tolerance_ppm=tolerance_loss_ppm,
                                                   max_loss=max_loss_da)

                if loss_results:
                    loss_df = pd.DataFrame(loss_results).sort_values(by="Загуба (\u0394 m/z)")
                    search_term3 = st.text_input("🔎 Търсене в таблицата:", key="s3")
                    if search_term3:
                        loss_df = loss_df[loss_df.apply(
                            lambda r: search_term3.lower() in str(r).lower(), axis=1)]

                    def highlight_formulas(row):
                        if row["Формула на загубата"] != "Неизвестна":
                            return ["background-color: #e6f9ec; color: #1e1e1e"] * len(row)
                        return [""] * len(row)

                    st.dataframe(loss_df.style.apply(highlight_formulas, axis=1),
                                 **WIDE)
                else:
                    st.info("Не са намерени загуби в рамките на този толеранс.")

            # ---------------- TAB 4: Идентификация ----------------
            with tabs[3]:
                st.subheader("🎯 Идентификация спрямо базата от Ficus carica")
                st.caption(f"Активна база: {len(DB)} съединения · толеранс {id_tolerance_ppm} ppm · "
                           f"части: {', '.join(parts_filter) if parts_filter else 'всички'}"
                           + (" · включително GC-MS съединенията"
                              + ("" if is_gcms_mode else " (с наказание в оценката)")
                              if include_gcms else " · GC-MS съединенията са изключени"))

                _lib_hits = lib_search(precursor_mz, df_filtered["m/z"].tolist(),
                                       df_filtered["Rel. Abundance"].tolist(), polarity_sign,
                                       rt=lcms_spec.get("rt"))
                _lib_best = next((h for h in (_lib_hits or []) if h["passed"]), None)
                if _lib_hits:
                    st.markdown("#### 📗 Референтна библиотека")
                    show_library_hits(_lib_hits, df_filtered["m/z"].tolist(),
                                      df_filtered["Rel. Abundance"].tolist(), key="spec_lib_mirror")
                elif LIB_ALL:
                    st.caption("📗 В референтната библиотека няма спектър с този прекурсор.")
                _odb_best, _odb_an = show_open_db(precursor_mz, df_filtered["m/z"].tolist(),
                                                  df_filtered["Rel. Abundance"].tolist(),
                                                  polarity_sign, "spec",
                                                  allow_analog=not _lib_best)
                _pc_best = show_pubchem(precursor_mz, df_filtered["m/z"].tolist(),
                                        df_filtered["Rel. Abundance"].tolist(), polarity_sign,
                                        "spec", odb_identity(precursor_mz,
                                                             df_filtered["m/z"].tolist(),
                                                             df_filtered["Rel. Abundance"].tolist(),
                                                             polarity_sign))
                _any_best = _lib_best or _odb_best or _pc_best
                if LIB_ION:
                    st.markdown("#### 🏁 Резултат")
                    if _lib_best:
                        _e = _lib_best["entry"]
                        st.success(
                            f"✅ **{_e['name']}** ({_e['formula'] or '—'}, {_e['adduct']}) — "
                            f"молекулният йон съвпада ({_lib_best['ppm']:+.2f} ppm) и спектърът "
                            f"съвпада с библиотечния (cosine {_lib_best['cosine']:.2f}, "
                            f"{_lib_best['n_matched']}/{_lib_best['n_ref']} фрагмента). "
                            f"{_lib_best['level']}. Източник: {_e['source'] or '—'}")
                    elif _odb_best:
                        st.success(f"✅ **{_odb_best['name']}** "
                                   f"({_odb_best['formula'] or '—'}) — съвпадение "
                                   f"{_odb_best['score'] * 100:.0f} % със спектъра от "
                                   f"{_odb_best['db']} ({_odb_best['ppm']:+.2f} ppm). Ниво 2a.")
                    elif _pc_best:
                        st.success(f"✅ **{_pc_best[0]['name']}** — молекулният йон и спектърът "
                                   f"съвпадат с PubChem (CID {_pc_best[0]['cid']}, "
                                   f"{_pc_best[1]['score'] * 100:.0f} %). Ниво 2a"
                                   + (" (номинален референтен спектър — по-слабо)."
                                      if _pc_best[1]["nominal"] else "."))
                    else:
                        _an_ok = [h for h in _odb_an if h["passed"]]
                        st.info("📗 Нито в локалната библиотека, нито в отворените бази има спектър, "
                                "който да съвпада по молекулен йон и фрагменти — кандидатите по-долу "
                                "са **само по молекулния йон** (точна маса, Ниво 3)."
                                + (f" Най-близкият структурен аналог: **{_an_ok[0]['name']}** "
                                   f"(виж горе)." if _an_ok else ""))
                elif _lib_hits:
                    st.markdown("#### 🧩 Идентификация по база + фрагментационни правила")
                _is_msms = (spectrum_source == "lcms"
                            and str(lcms_spec.get("source", "")).startswith("MS2"))
                _pool = df_filtered["m/z"].tolist()
                if spectrum_source == "lcms" and lcms_spec.get("ms1_pool") is not None:
                    _pool += list(lcms_spec["ms1_pool"])
                if LIB_ION:
                    st.markdown("#### 🎯 Кандидати само по молекулния йон"
                                + (" (за сравнение)" if _any_best else ""))
                    _kept, id_rejected = ion_only_rank(
                        precursor_mz, fragment_mzs, peak_intensities, ionization_mode,
                        id_tolerance_ppm, DB)
                else:
                    _kept, id_rejected = rank_candidates(
                        precursor_mz, fragment_mzs, peak_intensities, ionization_mode,
                        id_tolerance_ppm, DB, max_conjugates, adduct_list, pool=_pool,
                        is_msms=_is_msms, strict=strict_id)
                id_matches = [k[2] for k in _kept]
                id_df = pd.DataFrame()
                if id_rejected:
                    with st.expander(f"🚫 Отхвърлени кандидати ({len(id_rejected)}) — съвпадат "
                                     f"по маса, но са невъзможни или не се потвърждават от "
                                     f"спектъра"):
                        st.dataframe(rejected_table(id_rejected), **WIDE, hide_index=True)

                if not id_matches:
                    st.warning("Няма съвпадения в базата за този прекурсор при избраната "
                               "полярност.")
                    # Ако същото m/z съвпада в ОБРАТНАТА полярност, това почти винаги
                    # означава грешно избрана полярност или бъркотия с експорта —
                    # по-полезно е програмата да го каже, вместо потребителят сам да
                    # превключва напосоки.
                    _ok, _ = rank_candidates(
                        precursor_mz, fragment_mzs, peak_intensities, ionization_mode,
                        id_tolerance_ppm, DB, max_conjugates,
                        opposite_polarity_set(ionization_mode), pool=_pool, is_msms=_is_msms,
                        strict=strict_id, pol="+" if polarity_sign == "-" else "-")
                    other = [k[2] for k in _ok]
                    if other:
                        names_other = ", ".join(dict.fromkeys(
                            (o.get("name_bg") or o["name"]) for o in other[:4]))
                        st.error(
                            f"⚠️ Същото m/z ({precursor_mz:.4f}) обаче съвпада при "
                            f"**обратната полярност** — {other[0].get('adduct')} → "
                            f"{names_other}. Провери дали спектърът наистина е "
                            f"{'негативен' if ionization_mode in NEGATIVE_MODES else 'позитивен'}, "
                            f"дали при експорта не е взет пик от другата полярност, и дали "
                            f"избраният прекурсор е молекулният йон, а не фрагмент или "
                            f"изотопен пик.")
                    else:
                        st.caption("Не съвпада и при обратната полярност. Пробвай по-широк "
                                   "толеранс, друг прекурсорен пик, или добави съединението "
                                   "ръчно от страничния панел → 📚 База данни.")
                else:
                    rows = []
                    for m in id_matches:
                        annos, summary = evaluate_candidate(
                            m, precursor_mz, fragment_mzs, peak_intensities,
                            polarity_sign, id_tolerance_ppm)
                        score = score_candidate(m, summary, ionization_mode, id_tolerance_ppm)
                        label, _, _ = confidence_label(score)
                        msi_level, msi_why = identification_level(summary, score)
                        annotation_store[(m["name"], m["match_type"])] = annos
                        rows.append({
                            "Съединение": m.get("name_bg") or m["name"],
                            "Клас": m["class"],
                            "Част": ", ".join(m.get("parts", [])) or "—",
                            "Формула": m["formula"],
                            "Адукт": m.get("adduct", "—"),
                            "Тип съвпадение": m["match_type"],
                            "Грешка (ppm)": m["error_ppm"],
                            "Диагностични йони": summary["n_diagnostic"],
                            "Обяснени пикове": f"{summary['n_peaks'] - summary['n_unexplained']}"
                                               f"/{summary['n_peaks']}",
                            "Обяснен интензитет (%)": round(
                                100 * summary["explained_intensity_frac"], 1),
                            "Доверие (score)": round(score, 1),
                            "Ниво на доверие": label,
                            "Ниво на идентификация": msi_level,
                            "Цитати": "; ".join(m.get("refs", []))[:120] or "—",
                            "Източник": m["source"],
                            "_synonyms": "; ".join(m.get("aliases", [])) or "—",
                            "_msi_why": msi_why,
                            "_key": str((m["name"], m["match_type"])),
                        })
                    id_df = pd.DataFrame(rows).sort_values(by="Доверие (score)", ascending=False)
                    if LIB_ION:
                        id_df["Ниво на идентификация"] = ION_ONLY_LEVEL
                        id_df["_msi_why"] = ("само точната маса на молекулния йон; изомерите с "
                                             "еднаква формула не се различават")
                        id_df = id_df.sort_values(by=["Грешка (ppm)", "Доверие (score)"],
                                                  ascending=[True, False])

                    # HRMS не различава изомери с еднаква брутна формула, затова
                    # по подразбиране те се показват групирани, а не като
                    # десетки отделни "кандидати".
                    group_view = st.checkbox(
                        "Групирай кандидатите по брутна формула (препоръчително)", value=True,
                        help="Показването на структурни изомери като отделни кандидати създава "
                             "илюзия за избор, какъвто масспектърът не предлага.")

                    if group_view:
                        grouped = (id_df.groupby(["Формула", "Адукт", "Тип съвпадение"],
                                                  as_index=False)
                                   .agg({"Съединение": lambda s: " / ".join(dict.fromkeys(s))[:160],
                                         "Клас": lambda s: ", ".join(dict.fromkeys(s))[:60],
                                         "Част": lambda s: ", ".join(dict.fromkeys(s))[:40],
                                         "Грешка (ppm)": "min",
                                         "Диагностични йони": "max",
                                         "Обяснени пикове": "first",
                                         "Обяснен интензитет (%)": "max",
                                         "Доверие (score)": "max",
                                         "Ниво на доверие": "first",
                                         "Ниво на идентификация": "first"})
                                   .sort_values(by=(["Грешка (ppm)", "Доверие (score)"] if LIB_ION
                                                    else ["Доверие (score)"]),
                                                ascending=([True, False] if LIB_ION else [False])))
                        show_df = grouped[["Съединение", "Формула", "Клас", "Част",
                                           "Адукт", "Грешка (ppm)", "Диагностични йони",
                                           "Обяснени пикове", "Обяснен интензитет (%)",
                                           "Доверие (score)", "Ниво на доверие",
                                           "Ниво на идентификация"]]
                    else:
                        show_df = id_df.drop(
                            columns=[c for c in ("_synonyms", "_msi_why", "_key")
                                     if c in id_df.columns])

                    def highlight_confidence(row):
                        if row["Ниво на доверие"] == "Висока":
                            return ["background-color: #e6f9ec; color: #1e1e1e"] * len(row)
                        elif row["Ниво на доверие"] == "Средна":
                            return ["background-color: #fff8e1; color: #1e1e1e"] * len(row)
                        return ["background-color: #f2f2f2; color: #1e1e1e"] * len(row)

                    st.dataframe(show_df.style.apply(highlight_confidence, axis=1),
                                 **WIDE)
                    st.caption("Оценката е съставена от: до 60 т. точност по маса, до 30 т. "
                               "потвърждаващи фрагменти, до 10 т. за реално докладване в "
                               "Ficus carica; минус 10 т. за всеки конюгат. Съвпадение само "
                               "по точна маса, без нито един потвърждаващ фрагмент, не "
                               "надхвърля 70 т. — точната маса сама по себе си не е "
                               "идентификация.")

                    top = id_df.iloc[0]
                    if LIB_ION and _any_best:
                        st.caption("Идентификацията е по спектралната библиотека (горе). Таблицата показва "
                                   "всички съединения със същия молекулен йон — за сравнение.")
                    elif LIB_ION:
                        st.success(f"🎯 Кандидат по молекулния йон: **{top['Съединение']}** "
                                   f"({top['Формула']}, {top['Адукт']}) — грешка "
                                   f"{top['Грешка (ppm)']:.2f} ppm · Ниво 3 (само точна маса)")
                    else:
                        st.success(f"🏆 Най-вероятен кандидат: **{top['Съединение']}** "
                                   f"({top['Формула']}, {top['Тип съвпадение']}) — "
                                   f"доверие {top['Доверие (score)']}%")
                    if top["_synonyms"] != "—":
                        st.caption(f"Други изписвания в литературата: {top['_synonyms']}")
                    st.markdown(f"**{top['Ниво на идентификация']}** — {top['_msi_why']}. "
                                f"Ниво 1 (потвърдена структура) изисква сравнение с "
                                f"референтен стандарт при същите условия и не може да се "
                                f"постигне само от спектъра.")

                    annos = annotation_store.get(eval(top["_key"]), [])
                    if annos:
                        st.markdown("**Разчитане на спектъра за този кандидат** — всеки пик "
                                    "с приписана формула на йона, неутралната загуба и "
                                    "грешката в ppm:")
                        anno_df = pd.DataFrame(annos).sort_values(
                            by="Интензитет (%)", ascending=False)

                        def _hl_anno(row):
                            colors = {"диагностичен": "#d7f0dc", "захарен": "#e2eefb",
                                      "класов": "#fdf3d8", "подформула": "#f4f4f4",
                                      "изотоп": "#efe7f7", "необяснен": "#fce4e4"}
                            c = colors.get(row["Вид"], "")
                            return [f"background-color: {c}; color: #1e1e1e"] * len(row)

                        st.dataframe(anno_df.style.apply(_hl_anno, axis=1), **WIDE)
                        st.caption("🟩 диагностичен литературен йон за това ядро · "
                                   "🟦 отцепване на захар/конюгат · 🟨 характерна за класа "
                                   "загуба · ⬜ съвместим по състав, без известно правило · "
                                   "🟪 изотопен спътник (не се брои като фрагмент) · "
                                   "🟥 не се обяснява с този кандидат")
                    same_formula = id_df[id_df["Формула"] == top["Формула"]]
                    if len(same_formula) > 1:
                        others = list(same_formula["Съединение"].iloc[1:6])
                        st.info("⚠️ HRMS не различава структурни изомери с еднаква брутна формула. "
                                "Със същата формула съвпадат и: " + ", ".join(others) +
                                (" и др." if len(same_formula) > 6 else "") +
                                ". За еднозначна идентификация са нужни ретенционно време, "
                                "MS/MS фрагментация или референтен стандарт.")

                    # Диагностика за полярността. Проверява се не само когато няма
                    # НИКАКВО съвпадение, но и когато най-доброто е слабо: едно случайно
                    # попадение с ниска оценка иначе би скрило факта, че същото m/z пасва
                    # отлично при обратната полярност — а това почти винаги значи, че
                    # полярността е сбъркана или че при експорта е взет пик от другия run.
                    best_score = float(id_df["Доверие (score)"].max())
                    if best_score < 55:
                        _ok, _ = rank_candidates(
                            precursor_mz, fragment_mzs, peak_intensities, ionization_mode,
                            id_tolerance_ppm, DB, max_conjugates,
                            opposite_polarity_set(ionization_mode), pool=_pool,
                            is_msms=_is_msms, strict=strict_id,
                            pol="+" if polarity_sign == "-" else "-")
                        other_scored = [(k[0], k[2]) for k in _ok]
                        if other_scored and other_scored[0][0] > best_score + 15:
                            names_other = ", ".join(dict.fromkeys(
                                (o.get("name_bg") or o["name"]) for _, o in other_scored[:4]))
                            this_pol = ("негативен" if ionization_mode in NEGATIVE_MODES
                                        else "позитивен")
                            st.error(
                                f"⚠️ **Провери полярността.** При избрания {this_pol} режим "
                                f"най-доброто съвпадение е слабо ({best_score:.0f} т.), но "
                                f"същото m/z {precursor_mz:.4f} съвпада далеч по-добре при "
                                f"**обратната полярност** ({other_scored[0][0]:.0f} т., адукт "
                                f"{other_scored[0][1].get('adduct')}) → {names_other}.\n\n"
                                f"Най-честите причини: спектърът всъщност е от другата "
                                f"полярност; при експорта е взет пик от другия run; или "
                                f"избраният прекурсор не е молекулният йон, а фрагмент или "
                                f"изотопен пик.")

                st.session_state["last_id_df"] = id_df
                if isinstance(id_df, pd.DataFrame) and not id_df.empty:
                    _top = id_df.iloc[0]
                    handoff.save_candidate(_top["Съединение"], _top["Формула"], precursor_mz,
                                           _top.get("Адукт", None))

            # ---------------- TAB 5 ----------------
            with tabs[4]:
                st.subheader("☢️ Изотопна проверка (M+1)")
                st.caption("Сравнява интензитета на M+1 пика с очаквания принос от природния ¹³C.")
                default_c = 15
                last_id = st.session_state.get("last_id_df")
                if isinstance(last_id, pd.DataFrame) and not last_id.empty:
                    top_counts = parse_formula(last_id.iloc[0]["Формула"])
                    default_c = max(1, min(60, top_counts.get("C", 15)))
                candidate_c = st.number_input(
                    "Брой въглеродни атоми на кандидата:", min_value=1, max_value=60,
                    value=int(default_c), step=1,
                    help="Попълва се автоматично от най-вероятния кандидат в таб Идентификация.")
                iso_result = isotope_check(df, precursor_mz, candidate_c)
                if iso_result is None:
                    st.info("Не е открит M+1 пик в спектъра в рамките на толеранса — изотопната "
                            "проверка е неприложима.")
                else:
                    st.write(f"Наблюдаван M+1/M0 интензитет: **{iso_result['observed_ratio_pct']}%**")
                    st.write(f"Оценен брой въглеродни атоми: **~{iso_result['estimated_c']}**")
                    if iso_result["consistent"]:
                        st.success(f"✅ Съвместимо с {candidate_c} въглеродни атома.")
                    else:
                        st.warning(f"⚠️ Наблюдаваното изотопно съотношение не съвпада добре с "
                                   f"{candidate_c} C атома — провери кандидата или чистотата на пика.")

            # ---------------- TAB 6 ----------------
            with tabs[5]:
                st.subheader("🌳 MSⁿ йерархия и фрагментационно дърво")
                st.caption("Добави следващо MS ниво, като избереш фрагмент за нов 'прекурсор'.")

                if not st.session_state.ms_levels:
                    st.session_state.ms_levels = [{"level": 2, "precursor_mz": precursor_mz,
                                                   "df": df_filtered}]

                colA, colB = st.columns([2, 1])
                with colA:
                    frag_choice = st.selectbox(
                        "Избери фрагмент за следващо ниво:",
                        sorted(fragment_mzs, reverse=True) if fragment_mzs else [])
                with colB:
                    if st.button("➡️ Добави ниво (MSⁿ⁺¹)") and frag_choice:
                        next_level = st.session_state.ms_levels[-1]["level"] + 1
                        st.session_state.ms_levels.append({
                            "level": next_level, "precursor_mz": frag_choice, "df": df_filtered})
                        st.rerun()

                extra_file = st.file_uploader(
                    "Незадължително: качи отделен спектър за последното ниво",
                    type=["txt", "tsv", "csv"], key="msn_upload")
                if extra_file is not None and len(st.session_state.ms_levels) > 1:
                    new_df = read_spectrum_file(extra_file)
                    if new_df is not None:
                        st.session_state.ms_levels[-1]["df"] = \
                            new_df[new_df["Rel. Abundance"] >= min_abundance]
                        st.success("Спектърът за последното ниво е обновен.")

                if st.button("🔄 Изчисти MSⁿ нивата"):
                    st.session_state.ms_levels = []
                    st.rerun()

                st.markdown("**Йерархия:** " + " → ".join(
                    f"MS{lv['level']} ({lv['precursor_mz']:.4f})"
                    for lv in st.session_state.ms_levels))

                fig_tree = go.Figure()
                fig_tree.add_trace(go.Scatter(
                    x=list(range(len(st.session_state.ms_levels))),
                    y=[lv["precursor_mz"] for lv in st.session_state.ms_levels],
                    mode="lines+markers+text",
                    text=[f"MS{lv['level']}<br>{lv['precursor_mz']:.4f}"
                          for lv in st.session_state.ms_levels],
                    textposition="top center",
                    marker=dict(size=18, color="#4C78A8"), line=dict(color="#999", width=2)))
                fig_tree.update_layout(
                    title="Фрагментационна верига", xaxis=dict(visible=False), yaxis_title="m/z",
                    template="plotly_dark" if st.session_state.dark_mode else "plotly_white",
                    height=350)
                st.plotly_chart(fig_tree, **WIDE)

                for lv in st.session_state.ms_levels:
                    with st.expander(f"MS{lv['level']} — прекурсор {lv['precursor_mz']:.4f}"):
                        lv_formulas = get_formulas(
                            lv["precursor_mz"], tolerance_ppm, mode=fragment_mode,
                            strict_ratios=strict_ratios, hc_range=(hc_min, hc_max),
                            oc_range=(oc_min, oc_max), allow_n=allow_n, allow_s=allow_s,
                            allow_radical=allow_radical)
                        if lv_formulas:
                            st.dataframe(pd.DataFrame(lv_formulas), **WIDE)
                        else:
                            st.info("Няма намерени формули за това ниво.")

            # ---------------- TAB 7 ----------------
            with tabs[6]:
                st.subheader("📤 Износ на резултатите")
                id_export = st.session_state.get("last_id_df", pd.DataFrame())
                if isinstance(id_export, pd.DataFrame) and not id_export.empty:
                    id_export = id_export.drop(
                        columns=[c for c in ("_synonyms", "_msi_why", "_key")
                                 if c in id_export.columns])
                st.download_button(
                    "⬇️ Изтегли пълен Excel отчет (.xlsx)",
                    data=to_excel_bytes({
                        "Spectrum": df_filtered,
                        "Precursor_Formulas": pd.DataFrame(precursor_results),
                        "Fragment_Formulas": pd.DataFrame(all_fragment_results),
                        "Losses": pd.DataFrame(loss_results),
                        "Identification": id_export,
                    }),
                    file_name="HRMS_analiz_otchet.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
                st.download_button("⬇️ Изтегли филтрирания спектър (.csv)",
                                   data=df_filtered.to_csv(index=False).encode("utf-8"),
                                   file_name="spectrum_filtered.csv")

                st.divider()
                st.subheader("💾 Запази резултата в проект")
                projects_now = project_store.list_projects()
                if projects_now:
                    cur = st.session_state.get("current_project")
                    save_project_choice = st.selectbox(
                        "Проект:", projects_now,
                        index=projects_now.index(cur) if cur in projects_now else 0,
                        key="save_project_choice")
                    save_note = st.text_input("Бележка (незадължително):", key="save_note")
                    if st.button("💾 Запази в проект", key="save_to_project_btn"):
                        id_df_now = st.session_state.get("last_id_df", pd.DataFrame())
                        if isinstance(id_df_now, pd.DataFrame) and not id_df_now.empty:
                            top_row = id_df_now.iloc[0]
                            top_compound = top_row["Съединение"]
                            top_formula = top_row["Формула"]
                            top_confidence = top_row["Доверие (score)"]
                        else:
                            top_compound, top_formula, top_confidence = "—", "—", "—"
                        project_store.add_spectrum_record(save_project_choice, {
                            "filename": spectrum_label,
                            "precursor_mz": round(precursor_mz, 4),
                            "ionization_mode": ionization_mode,
                            "top_compound": top_compound,
                            "top_formula": top_formula,
                            "top_confidence": top_confidence,
                            "n_fragments": len(fragment_mzs),
                            "notes": save_note,
                        })
                        st.success(f"Записано в проект '{save_project_choice}'.")
                else:
                    st.caption("Няма създадени проекти. Създай проект от страничния панел → 📁 Проекти.")

    except Exception as e:
        st.error(f"Грешка при обработката: {type(e).__name__}: {e}")



if PAGE == "spectrum":
    st.divider()
    with st.expander("📦 Batch режим — анализ на няколко спектъра наведнъж"):
        st.caption("Качи няколко файла едновременно — за всеки се използва пикът с най-висок "
                   "интензитет като прекурсор.")
        _bf_new = st.file_uploader("Качи няколко файла", type=["txt", "tsv", "csv"],
                                   accept_multiple_files=True, key="batch")
        _bf_store = st.session_state.setdefault("_batch_files", {})
        for _f in _bf_new or []:
            _bf_store[_f.name] = _f.getvalue()

        class _NamedBytes(io.BytesIO):
            def __init__(self, name, data):
                super().__init__(data)
                self.name = name

        batch_files = [_NamedBytes(n, d) for n, d in _bf_store.items()]
        if batch_files:
            _c1, _c2 = st.columns([5, 1])
            _c1.caption("📂 Заредени: " + ", ".join(_bf_store))
            if _c2.button("🗑️ Изчисти", key="batch_clear"):
                st.session_state["_batch_files"] = {}
                st.rerun()
        if batch_files:
            batch_rows = []
            progress_b = st.progress(0, text="Batch анализ...")
            for i, bf in enumerate(batch_files):
                bdf = read_spectrum_file(bf)
                if bdf is not None and not bdf.empty:
                    b_precursor = float(bdf.loc[bdf["Rel. Abundance"].idxmax(), "m/z"])
                    b_frags = bdf[bdf["m/z"] != b_precursor]["m/z"].tolist()
                    b_int = {round(r["m/z"], 4): r["Rel. Abundance"] for _, r in bdf.iterrows()}
                    b_kept, _b_rej = rank_candidates(
                        b_precursor, b_frags, b_int, ionization_mode, id_tolerance_ppm, DB,
                        max_conjugates, adduct_list, pool=bdf["m/z"].tolist(), strict=strict_id)
                    if b_kept:
                        best_score, best_sum, best, _ = b_kept[0]
                        batch_rows.append({
                            "Файл": bf.name,
                            "Прекурсор (m/z)": round(b_precursor, 4),
                            "Най-вероятно съединение": best.get("name_bg") or best["name"],
                            "Клас": best["class"],
                            "Формула": best["formula"],
                            "Тип съвпадение": best["match_type"],
                            "Грешка (ppm)": best["error_ppm"],
                            "Диагностични йони": best_sum["n_diagnostic"],
                            "Обяснен интензитет (%)": round(
                                100 * best_sum["explained_intensity_frac"], 1),
                            "Доверие (score)": round(best_score, 1),
                        })
                    else:
                        batch_rows.append({
                            "Файл": bf.name, "Прекурсор (m/z)": round(b_precursor, 4),
                            "Най-вероятно съединение": "—", "Клас": "—", "Формула": "—",
                            "Тип съвпадение": "—", "Грешка (ppm)": "—",
                            "Диагностични йони": 0, "Обяснен интензитет (%)": 0,
                            "Доверие (score)": 0,
                        })
                progress_b.progress((i + 1) / len(batch_files))
            progress_b.empty()
            if batch_rows:
                batch_df = pd.DataFrame(batch_rows)
                st.dataframe(batch_df, **WIDE)
                st.download_button("⬇️ Изтегли batch резултат (.xlsx)",
                                   data=to_excel_bytes({"Batch_results": batch_df}),
                                   file_name="batch_identification.xlsx")


# ==========================================================
# РАБОТНО МЯСТО: БАЗА И БИБЛИОТЕКА
# ==========================================================
if PAGE == "library":
    t_db, t_add, t_lib, t_odb = st.tabs(["📚 База данни", "➕ Добави съединение (+ референтен спектър)",
                                         "📗 Референтна библиотека (Excel / MSP)",
                                         "🌐 Отворени бази (MassBank / MoNA / GNPS)"])
    with t_odb:
        st.caption("Отворените бази съдържат десетки хиляди експериментални MS/MS спектри. "
                   "Сравнението със спектъра ти е чиста математика (cosine / modified cosine) — "
                   "без изкуствен интелект и без ключове. Базите се пазят компактно в папка "
                   "`spectral_db` и се зареждат за секунди.")
        if OPEN_DBS:
            st.dataframe(pd.DataFrame([{
                "База": d.name, "Спектри": len(d),
                "Отрицателни": int((d.pol == -1).sum()), "Положителни": int((d.pol == 1).sum()),
                "Фрагменти (общо)": len(d.mz)} for d in OPEN_DBS]), **WIDE, hide_index=True)
        else:
            st.info("Още няма заредена отворена база.")
        o1, o2 = st.columns(2)
        with o1:
            st.markdown("**⬇️ MassBank (Европа/Япония), ~140 MB, ~100 000 спектъра**")
            st.caption("Изтегля се последната версия от GitHub (MassBank-data, NIST .msp) и се "
                       "превръща в компактна база (~15 MB). Лиценз: CC BY / CC BY-SA и др. — "
                       "при публикуване цитирай MassBank и записа (DB#).")
            if IS_CLOUD:
                st.caption("ℹ️ В облака базата се пази до рестартиране на приложението.")
            if st.button("⬇️ Изтегли / обнови MassBank", key="odb_dl_massbank"):
                bar = st.progress(0.0, text="Изтегляне…")

                def _pg(stage, n, total):
                    if stage == "download":
                        bar.progress(min(1.0, n / total) if total else 0.0,
                                     text=f"Изтегляне… {n / 1e6:.0f} / {total / 1e6:.0f} MB")
                    else:
                        bar.progress(1.0, text=f"Обработка… {n:,} спектъра".replace(",", " "))
                try:
                    _db, _path = sdb.download_massbank(_pg)
                    bar.empty()
                    _load_open_dbs.clear()
                    st.success(f"MassBank е заредена: {len(_db):,} спектъра.".replace(",", " "))
                    st.rerun()
                except Exception as e:
                    bar.empty()
                    st.error(f"Неуспешно изтегляне: {e}. Може да го изтеглиш ръчно от "
                             f"{sdb.MASSBANK_URL} и да го внесеш вдясно.")
        with o2:
            st.markdown("**📥 Внеси файл (MoNA, GNPS, MassBank, MS-DIAL…)**")
            st.caption("Формати: .msp (NIST/RIKEN), .mgf (GNPS), .json (MoNA / GNPS), също и .gz. "
                       "MoNA: mona.mass.bank.us → Downloads (напр. „LC-MS/MS Negative Mode“); "
                       "GNPS: external.gnps2.org/gnpslibrary (ALL_GNPS…mgf).")
            _odb_name = st.text_input("Име на базата", value="", key="odb_name",
                                      placeholder="напр. MoNA-neg, GNPS")
            _odb_up = st.file_uploader("Файл със спектри", type=["msp", "mgf", "json", "gz"],
                                       key="odb_upload")
            _odb_path = ""
            if not IS_CLOUD:
                _odb_path = st.text_input("…или път до голям файл на диска (без ограничение)",
                                          key="odb_path", placeholder=r"D:\Bazi\MoNA-export-LC-MS-MS_Negative_Mode.msp")
            if st.button("📥 Внеси", key="odb_import", disabled=not (_odb_up or _odb_path)):
                with st.spinner("Обработка на спектрите…"):
                    try:
                        if _odb_up is not None:
                            _db, _ = sdb.import_file(_odb_up.getvalue(), _odb_up.name,
                                                     _odb_name or None)
                        else:
                            _db, _ = sdb.import_file(_odb_path.strip().strip('"'),
                                                     os.path.basename(_odb_path.strip().strip('"')),
                                                     _odb_name or None)
                        _load_open_dbs.clear()
                        st.success(f"Внесени {len(_db):,} спектъра в „{_db.name}“.".replace(",", " "))
                        st.rerun()
                    except Exception as e:
                        st.error(f"Файлът не може да бъде прочетен: {e}")
        if OPEN_DBS:
            _del = st.selectbox("Премахни база", ["—"] + [d.name for d in OPEN_DBS], key="odb_del")
            if _del != "—" and st.button(f"🗑 Премахни „{_del}“", key="odb_del_btn"):
                for _d in OPEN_DBS:
                    if _d.name == _del and getattr(_d, "path", None) and os.path.exists(_d.path):
                        os.remove(_d.path)
                _load_open_dbs.clear()
                st.rerun()
        st.markdown("**Как се сравнява**")
        st.markdown(
            "- **Идентично търсене:** спектрите със същия прекурсор (± ppm) → cosine на "
            "√интензитетите → „Съвпадение 87 % със спектъра на X“.\n"
            "- **Структурни аналози (modified cosine):** ако няма съвпадение, се търсят спектри, "
            "чиито фрагменти съвпадат директно ИЛИ изместени с Δ = разликата на прекурсорите. "
            "Δ се тълкува: +14.0157 CH2 (метилиране), +15.9949 O, +162.0528 хексоза, "
            "+146.0579 рамноза, +86.0004 малонил, +162.0317 кафеоил и др. → „Това съединение го "
            "няма, но 90 % от фрагментите съвпадат с X + CH2“.")
    with t_db:
        st.caption("Пълният фитохимичен профил на Ficus carica от обединения литературен преглед "
                   "(листа, плод, латекс) плюс класическата база от полифеноли. За всяко съединение "
                   "са изчислени моноизотопната маса и m/z в двата режима на йонизация.")

        bcol1, bcol2, bcol3 = st.columns(3)
        with bcol1:
            browse_classes = st.multiselect("Клас:", get_all_classes(), default=[])
        with bcol2:
            browse_parts = st.multiselect("Част:", get_all_parts(), default=[])
        with bcol3:
            browse_query = st.text_input("Търсене по име / формула:", key="db_browse_q")

        browse_db = get_full_database(include_gcms=True, parts=browse_parts or None,
                                      classes=browse_classes or None)
        table = pd.DataFrame(database_table(browse_db))
        if browse_query and not table.empty:
            q = browse_query.lower()
            mask = (table["Съединение"].str.lower().str.contains(q, na=False, regex=False) |
                    table["Формула"].str.lower().str.contains(q, na=False, regex=False) |
                    table["Други изписвания"].str.lower().str.contains(q, na=False, regex=False))
            table = table[mask]

        st.markdown(f"**Намерени: {len(table)} съединения**")
        st.dataframe(table, **WIDE, height=380)
        st.download_button("⬇️ Изтегли базата като Excel (.xlsx)",
                           data=to_excel_bytes({"Baza_danni": table}),
                           file_name="ficus_carica_baza_danni.xlsx",
                           mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")

        if FICUS_UNRESOLVED:
            st.markdown(f"**⚠️ Съединения от таблицата БЕЗ формула: {len(FICUS_UNRESOLVED)}**")
            st.caption("За тези записи брутна формула не може да се определи еднозначно: или името "
                       "обозначава клас/смес/белтък, или структурата не следва от името в статията. "
                       "Умишлено не им е приписана формула — сгрешена формула в база за идентификация "
                       "е по-опасна от липсваща. Ако намериш формулата в първоизточника, добави "
                       "съединението ръчно от страничния панел → 📚 База данни.")
            st.dataframe(pd.DataFrame([{
                "Съединение": u["name"],
                "Клас": ", ".join(u["classes"]),
                "Част": ", ".join(u["parts"]),
                "Причина": u["reason"],
                "Цитати": "; ".join(u["refs"]),
            } for u in FICUS_UNRESOLVED]), **WIDE, height=220)



    # ---------------- ДОБАВЯНЕ НА СЪЕДИНЕНИЕ ----------------
    with t_add:
        st.caption("Добавените съединения се пазят трайно в `user_compounds.json`"
                   + (" и се записват в GitHub." if github_sync.configured() else ".")
                   + " Ако имаш референтен спектър (от стандарт или от статия), въведи и "
                     "фрагментните йони — те стават диагностични йони за това съединение и "
                     "спектърът участва в спектралното сравнение.")
        _adducts_all = list(EXTENDED_ADDUCTS.keys())
        with st.form("add_compound_form", clear_on_submit=True):
            a1, a2 = st.columns(2)
            new_name = a1.text_input("Име (English) *")
            new_name_bg = a2.text_input("Име (български)")
            a3, a4 = st.columns(2)
            new_formula = a3.text_input("Брутна формула * (напр. C15H10O7)")
            new_class = a4.selectbox("Клас", get_all_classes() + ["Друго / ново"])
            a5, a6 = st.columns(2)
            new_class_custom = a5.text_input("Ако си избрал 'Друго / ново' — въведи класа:")
            new_adduct_included = a6.checkbox("Формулата вече е йон (напр. антоцианидин катион)")
            new_notes = st.text_input("Бележки (незадължително)")
            st.markdown("**Референтен спектър (незадължително)**")
            r1, r2, r3 = st.columns(3)
            ref_adduct = r1.selectbox("Йон / адукт", _adducts_all,
                                      index=_adducts_all.index("[M-H]-"))
            ref_prec = r2.number_input("Прекурсор m/z (0 = изчисли от формулата)", 0.0, 5000.0,
                                       0.0, format="%.4f")
            ref_rt = r3.number_input("RT (мин, 0 = няма)", 0.0, 500.0, 0.0, 0.01)
            ref_frags = st.text_area(
                "Фрагментни йони — по един на ред: m/z или m/z интензитет (може и разделени с ;)",
                height=130, placeholder="300.0276 100\n301.0354 60\n151.0037 12")
            r4, r5 = st.columns(2)
            ref_std = r4.checkbox("Собствен стандарт при същите условия (позволява Ниво 1)")
            ref_src = r5.text_input("Източник на спектъра (статия, база, измерване)")
            submitted = st.form_submit_button("➕ Добави в базата", type="primary")
        if submitted:
            cls_final = (new_class_custom.strip() if new_class == "Друго / ново" else new_class)
            frags = reflib.parse_fragments(ref_frags)
            if not new_name or not new_formula:
                st.warning("Име и формула са задължителни.")
            elif compute_mass(new_formula) <= 0:
                st.error("Невалидна формула — провери изписването (напр. C15H10O7).")
            elif ref_frags.strip() and not frags:
                st.error("Фрагментните йони не могат да бъдат разчетени — пиши по един m/z на ред.")
            else:
                rs_list, ok = [], True
                if frags:
                    e = reflib.make_entry(new_name, new_formula, cls_final, "", ref_adduct,
                                          ref_prec or None, ref_rt or None, frags, ref_std, ref_src)
                    calc = reflib.make_entry(new_name, new_formula, "", "", ref_adduct)["precursor_mz"]
                    if ref_prec and calc and abs(ref_prec - calc) / calc * 1e6 > 50:
                        st.error(f"Прекурсорът {ref_prec:.4f} не отговаря на {new_formula} като "
                                 f"{ref_adduct} (очаквано {calc:.4f}). Провери адукта или формулата.")
                        ok = False
                    rs_list = [{"polarity": e["polarity"], "adduct": e["adduct"],
                                "precursor_mz": e["precursor_mz"], "rt": e["rt"],
                                "fragments": [[m, i] for m, i in e["fragments"]],
                                "is_standard": e["is_standard"], "source": e["source"]}]
                if ok:
                    add_user_compound(new_name, new_name_bg, new_formula, cls_final,
                                      new_adduct_included, new_notes, ref_spectra=rs_list)
                    st.session_state["_flash_add"] = (
                        f"Добавено: {new_name} ({new_formula})"
                        + (f" с {len(frags)} фрагментни йона" if frags else ""))
                    st.rerun()
        if st.session_state.get("_flash_add"):
            st.success(st.session_state.pop("_flash_add"))

        st.divider()
        user_compounds = load_user_compounds()
        st.markdown(f"**Добавени съединения ({len(user_compounds)})**")
        for idx, c in enumerate(user_compounds):
            n_sp = len(c.get("ref_spectra", []) or [])
            with st.expander(f"{c['name']} — {c['formula']} ({compute_mass(c['formula']):.4f} Da)"
                             f" · референтни спектри: {n_sp}"):
                for rs in c.get("ref_spectra", []) or []:
                    st.caption(f"{rs.get('adduct')} · прекурсор "
                               f"{(rs.get('precursor_mz') or 0):.4f} · RT {rs.get('rt') or '—'} · "
                               f"{'собствен стандарт · ' if rs.get('is_standard') else ''}"
                               f"{rs.get('source') or ''}")
                    st.code(reflib.fragments_to_text([tuple(x) for x in rs.get("fragments", [])]),
                            language=None)
                with st.form(f"add_spec_{idx}", clear_on_submit=True):
                    st.markdown("Добави още един референтен спектър:")
                    s1, s2, s3 = st.columns(3)
                    x_add = s1.selectbox("Йон / адукт", _adducts_all,
                                         index=_adducts_all.index("[M-H]-"), key=f"xa_{idx}")
                    x_prec = s2.number_input("Прекурсор m/z (0 = изчисли)", 0.0, 5000.0, 0.0,
                                             format="%.4f", key=f"xp_{idx}")
                    x_rt = s3.number_input("RT (мин, 0 = няма)", 0.0, 500.0, 0.0, 0.01,
                                           key=f"xr_{idx}")
                    x_fr = st.text_area("Фрагменти (по един на ред)", key=f"xf_{idx}", height=90)
                    x_std = st.checkbox("Собствен стандарт", key=f"xs_{idx}")
                    x_src = st.text_input("Източник", key=f"xsrc_{idx}")
                    if st.form_submit_button("➕ Добави спектъра"):
                        fr = reflib.parse_fragments(x_fr)
                        if not fr:
                            st.error("Няма разчетени фрагменти.")
                        else:
                            e = reflib.make_entry(c["name"], c["formula"], "", "", x_add,
                                                  x_prec or None, x_rt or None, fr, x_std, x_src)
                            _pdb.add_ref_spectrum(idx, {
                                "polarity": e["polarity"], "adduct": e["adduct"],
                                "precursor_mz": e["precursor_mz"], "rt": e["rt"],
                                "fragments": [[m, i] for m, i in e["fragments"]],
                                "is_standard": e["is_standard"], "source": e["source"]})
                            st.rerun()
                if st.button("🗑️ Изтрий съединението", key=f"del_{idx}"):
                    delete_user_compound(idx)
                    st.rerun()

    # ---------------- EXCEL / MSP БИБЛИОТЕКА ----------------
    with t_lib:
        st.markdown(
            "Таблица, която попълваш ръчно: **един ред = един референтен спектър** (съединение, "
            "адукт, прекурсор, RT, фрагментни йони). Пази се във файла "
            "`library/reference_library.xlsx` в папката на програмата — можеш да го отваряш и "
            "директно в Excel. Редовете, започващи с „ПРИМЕР“, не участват в търсенето.")
        m1, m2, m3 = st.columns(3)
        m1.metric("Спектри от Excel", len(LIB_XL))
        m2.metric("От добавените съединения", len(LIB_USER))
        m3.metric("От .msp файлове", len(LIB_MSP))
        for w in LIB_WARNS:
            st.warning(w)

        try:
            _raw_lib = pd.read_excel(reflib.LIB_XLSX, sheet_name=0)
            _raw_lib = reflib._map_columns(_raw_lib)
        except Exception:
            _raw_lib = pd.DataFrame(columns=reflib.COLUMNS)
        for c in reflib.COLUMNS:
            if c not in _raw_lib.columns:
                _raw_lib[c] = None
        _raw_lib = _raw_lib[reflib.COLUMNS]
        for c in ("Име", "Формула", "Клас", "Полярност", "Адукт", "Фрагменти",
                  "Собствен стандарт", "Източник", "Бележки"):
            _raw_lib[c] = _raw_lib[c].apply(lambda v: "" if v is None or (isinstance(v, float)
                                                                           and np.isnan(v)) else str(v))
        for c in ("Прекурсор m/z", "RT (мин)"):
            _raw_lib[c] = pd.to_numeric(_raw_lib[c], errors="coerce")
        _ver = st.session_state.setdefault("_lib_editor_ver", 0)
        edited = st.data_editor(
            _raw_lib, num_rows="dynamic", hide_index=True, key=f"lib_editor_{_ver}", **WIDE,
            column_config={
                "Фрагменти": st.column_config.TextColumn(
                    width="large", help="301.0354:100; 151.0037:20  (или само m/z, разделени с ;)"),
                "Полярност": st.column_config.SelectboxColumn(options=["-", "+"]),
                "Адукт": st.column_config.SelectboxColumn(options=list(EXTENDED_ADDUCTS.keys())),
                "Собствен стандарт": st.column_config.SelectboxColumn(options=["да", "не"]),
                "Прекурсор m/z": st.column_config.NumberColumn(format="%.4f"),
                "RT (мин)": st.column_config.NumberColumn(format="%.2f"),
            })
        b1, b2 = st.columns(2)
        if b1.button("💾 Запази промените в таблицата", type="primary", key="lib_save"):
            reflib.write_excel_library(edited)
            st.session_state["_lib_editor_ver"] = _ver + 1
            _cached_excel_library.clear()
            sync_to_github(reflib.LIB_XLSX)
            st.success("Библиотеката е записана.")
            st.rerun()
        with open(reflib.LIB_XLSX, "rb") as _fh:
            b2.download_button("⬇️ Изтегли Excel файла (за попълване в Excel)", _fh.read(),
                               file_name="reference_library.xlsx",
                               mime="application/vnd.openxmlformats-officedocument."
                                    "spreadsheetml.sheet")

        st.markdown("**⬆️ Внеси попълнен Excel**")
        u1, u2, u3 = st.columns([3, 2, 1])
        _lib_up = u1.file_uploader("Excel със същите колони", type=["xlsx"], key="lib_upload",
                                   label_visibility="collapsed")
        _lib_mode = u2.radio("Как:", ["добави редовете", "замени цялата таблица"],
                             key="lib_up_mode", horizontal=True)
        if _lib_up is not None and u3.button("Внеси", key="lib_import"):
            try:
                _new = reflib._map_columns(pd.read_excel(_lib_up, sheet_name=0))
                _ents, _w = reflib.dataframe_to_entries(_new)
                _merged = (_new if _lib_mode.startswith("замени")
                           else pd.concat([edited, _new], ignore_index=True))
                reflib.write_excel_library(_merged)
                st.session_state["_lib_editor_ver"] = _ver + 1
                _cached_excel_library.clear()
                sync_to_github(reflib.LIB_XLSX)
                st.success(f"Внесени {len(_new)} реда ({len(_ents)} валидни спектъра).")
                st.rerun()
            except Exception as e:
                st.error(f"Файлът не може да бъде внесен: {e}")

        st.divider()
        st.markdown("**📦 Публични спектрални библиотеки (.msp)** — MoNA, GNPS, MassBank, "
                    "MS-DIAL. Файловете се пазят в папка `library/`; използват се само за "
                    "спектрално сравнение (не разширяват базата на смокинята).")
        _msp_files = sorted(f for f in (os.listdir(reflib.LIB_DIR) if os.path.isdir(reflib.LIB_DIR)
                                        else []) if f.lower().endswith(".msp"))
        for f in _msp_files:
            c1, c2 = st.columns([5, 1])
            c1.caption(f"📄 {f} · {os.path.getsize(os.path.join(reflib.LIB_DIR, f)) / 1e6:.1f} MB")
            if c2.button("🗑️", key=f"del_msp_{f}"):
                os.remove(os.path.join(reflib.LIB_DIR, f))
                _cached_msp_library.clear()
                st.rerun()
        _msp_up = st.file_uploader("Добави .msp файл", type=["msp"], key="msp_upload")
        if _msp_up is not None and st.button("Добави в библиотеката", key="msp_add"):
            os.makedirs(reflib.LIB_DIR, exist_ok=True)
            with open(os.path.join(reflib.LIB_DIR, os.path.basename(_msp_up.name)), "wb") as fh:
                fh.write(_msp_up.getbuffer())
            _cached_msp_library.clear()
            st.rerun()

        if LIB_ALL:
            with st.expander(f"👁️ Всички активни референтни спектри ({len(LIB_ALL)})"):
                _all_df = reflib.entries_to_dataframe(LIB_ALL[:3000])
                _all_df.insert(0, "Произход", [e["origin"] for e in LIB_ALL[:3000]])
                st.dataframe(_all_df, **WIDE, hide_index=True, height=320)


# ==========================================================
# РАБОТНО МЯСТО: ИНСТРУМЕНТИ
# ==========================================================
if PAGE == "tools":
    tq, tc, tt, tf = st.tabs(["🔎 Идентификация по една маса", "🧮 Калкулатор",
                              "🧬 Теоретичен спектър от структура", "ℹ️ Формати на файловете"])
    with tq:
        st.caption(f"Въведи m/z или неутрална маса — програмата ще я съпостави с активната база "
                   f"({len(DB)} съединения) И ще изчисли възможна брутна формула директно от масата, "
                   f"дори ако съединението не е в базата.")
        qc1, qc2, qc3 = st.columns([2, 2, 1])
        with qc1:
            quick_mz = st.number_input("m/z или маса:", min_value=0.0, value=0.0,
                                       format="%.4f", key="quick_mz")
        with qc2:
            quick_mode = st.selectbox("Режим:", ALL_MODES, index=0, key="quick_mode")
        with qc3:
            quick_tol = st.number_input("Толеранс (ppm):", min_value=0.5, max_value=50.0,
                                        value=10.0, key="quick_tol")

        if st.button("🚀 Идентифицирай тази маса", key="quick_id_btn") and quick_mz > 0:
            if strict_id:
                # без спектър няма как да се потвърди хипотетична захар или друг адукт:
                # търси се само избраният адукт, без конюгати
                _q_add = ([quick_mode] if quick_mode in EXTENDED_ADDUCTS
                          else (["M+• (EI)"] if quick_mode.startswith("M (") else adduct_set_for(quick_mode)))
                _q_raw = identify_precursor(quick_mz, quick_mode, quick_tol, DB, 0, _q_add)
                quick_matches = [m for m in _q_raw if not plausibility_reason(
                    m, quick_mz, [], quick_tol, confirm_adducts=False)]
                st.caption("Строг режим: търси се само избраният адукт, без хипотетични конюгати "
                           "(без спектър те не могат да се потвърдят).")
            else:
                quick_matches = identify_precursor(quick_mz, quick_mode, quick_tol, DB,
                                                   max_conjugates, adduct_set_for(quick_mode))
            if quick_matches:
                st.success(f"Намерени {len(quick_matches)} съвпадения в базата данни:")
                qdf = pd.DataFrame([{
                    "Съединение": m.get("name_bg") or m["name"],
                    "Клас": m["class"],
                    "Част": ", ".join(m.get("parts", [])) or "—",
                    "Формула": m["formula"],
                    "Тип съвпадение": m["match_type"],
                    "Грешка (ppm)": m["error_ppm"],
                    "Цитати": "; ".join(m.get("refs", []))[:100] or "—",
                    "Източник": m["source"],
                } for m in quick_matches]).sort_values(by="Грешка (ppm)")
                st.dataframe(qdf, **WIDE)
            else:
                st.warning("Няма съвпадение в базата данни при този толеранс.")

            st.markdown("**Възможна брутна формула директно от масата (дори извън базата):**")
            quick_formulas = get_formulas(quick_mz, quick_tol, mode=quick_mode, strict_ratios=True,
                                          hc_range=(0.2, 3.0), oc_range=(0.0, 1.5),
                                          allow_n=allow_n, allow_s=allow_s)
            if quick_formulas:
                st.dataframe(pd.DataFrame(quick_formulas), **WIDE)
            else:
                st.info("Няма правдоподобна формула в зададения толеранс за тази маса/режим.")



    with tc:
        st.info("Бързи сметки за проверка на хипотези.")
        calc_formula = st.text_input("Въведи формула (напр. C15H24O5):", value="")
        if calc_formula:
            em = compute_mass(calc_formula)
            if em <= 0:
                st.error("Невалиден формат.")
            else:
                st.success(f"Точна маса: **{em:.5f} Da**")
                counts = parse_formula(calc_formula)
                d = rdbe(counts.get("C", 0), counts.get("H", 0),
                         counts.get("O", 0), counts.get("N", 0))
                hc, oc = formula_ratios(calc_formula)
                st.caption(f"DBE = {d:g}" + (f" | H/C = {hc:.2f} | O/C = {oc:.2f}"
                                             if hc is not None else ""))
                st.markdown(
                    f"**[M+H]⁺ = {em + IONIZATION_MODES['[M+H]+']:.5f}**  ·  "
                    f"**[M−H]⁻ = {em + IONIZATION_MODES['[M-H]-']:.5f}**")
                st.caption(
                    f"[M+Na]+ {em + IONIZATION_MODES['[M+Na]+']:.4f} · "
                    f"[M+K]+ {em + IONIZATION_MODES['[M+K]+']:.4f} · "
                    f"[M+NH4]+ {em + IONIZATION_MODES['[M+NH4]+']:.4f} · "
                    f"[M+HCOO]- {em + IONIZATION_MODES['[M+FA-H]-']:.4f}")

        st.divider()
        st.markdown("**Разлика между две маси:**")
        m1 = st.number_input("Маса 1 (m/z):", value=0.0, format="%.4f")
        m2 = st.number_input("Маса 2 (m/z):", value=0.0, format="%.4f")
        if m1 > 0 and m2 > 0:
            diff = abs(m1 - m2)
            st.info(f"Разлика (\u0394 m/z): **{diff:.4f} Da**")
            hi = max(m1, m2)
            f, e, comment = calculate_loss_formula(diff, hi * 10.0 / 1e6)
            if f != "Неизвестна":
                st.success(f"Вероятно отцепване: **{f}** {f'({comment})' if comment else ''} "
                           f"(грешка {e / hi * 1e6:.2f} ppm)")


    with tt:
        st.caption("Прогноза по публикувани фрагментационни правила за флавоноиди: (1) ретро-Дилс-Алдер "
                   "разпад на C-пръстена по номенклатурата на Domon & Costello (1988) / Ma et al. (1997); "
                   "(2) документирани загуби на функционални групи; (3) генерично разграждане по "
                   "ациклични връзки. ⚠️ Интензитетите остават ЕВРИСТИЧНИ — инструментът не замества "
                   "CFM-ID / MS-FINDER или реален MS/MS експеримент.")

        if not theoretical_ms.RDKIT_AVAILABLE:
            st.error("Модулът RDKit не е инсталиран. Стартирай отново `start.bat` (изисква интернет при "
                     "първо инсталиране) — той автоматично ще инсталира `rdkit` от requirements.txt.")
        else:
            smiles_input = ""
            if KETCHER_AVAILABLE:
                st.markdown("**Начертай структурата:**")
                smiles_input = st_ketcher("", key="ketcher_widget") or ""
            else:
                st.info("Визуалният редактор (streamlit-ketcher) не е инсталиран — въведи SMILES ръчно.")

            smiles_manual = st.text_input(
                "Или въведи/провери SMILES ръчно (напр. кверцетин: "
                "Oc1cc(O)c2c(c1)oc(-c1ccc(O)c(O)c1)c(O)c2=O):",
                value=smiles_input or "", key="smiles_manual_input")

            final_smiles = (smiles_manual or "").strip() or (smiles_input or "").strip()

            pred_mode = st.selectbox("Режим на йонизация за прогнозата:", ALL_MODES, index=0,
                                     key="pred_mode")
            min_frag_mass = st.number_input("Мин. маса на фрагмент за показване (Da):", min_value=10.0,
                                            max_value=200.0, value=25.0, step=5.0, key="min_frag_mass")

            if st.button("🔮 Предскажи теоретичен спектър", key="predict_spectrum_btn") and final_smiles:
                info_check = theoretical_ms.parse_smiles(final_smiles)
                if info_check is None:
                    st.error("Невалиден SMILES низ — провери структурата.")
                else:
                    adduct_mass_pred = IONIZATION_MODES.get(pred_mode, MASS_PROTON)
                    precursor_info, peaks = theoretical_ms.predict_spectrum(
                        final_smiles, pred_mode, adduct_mass_pred, min_fragment_mass=min_frag_mass)

                    st.success(f"Формула: **{precursor_info['formula']}** · "
                               f"Неутрална маса: **{precursor_info['neutral_mass']} Da** · "
                               f"Прекурсорен йон ({pred_mode}): **{precursor_info['precursor_mz']} m/z**")

                    if precursor_info["n_rda_peaks"] > 0:
                        st.info(f"🧬 Разпознат клас: **{precursor_info['flavonoid_class']}** — приложени "
                                f"са **{precursor_info['n_rda_peaks']} литературни RDA фрагмента**.")
                    if precursor_info["n_fg_losses"] > 0:
                        st.caption(f"Приложени са {precursor_info['n_fg_losses']} документирани загуби "
                                   f"на функционални групи.")

                    mol_for_scheme = info_check["mol"]
                    scheme_svg, bond_legend, scheme_class = \
                        theoretical_ms.generate_precursor_scheme_svg(mol_for_scheme)
                    if scheme_svg:
                        st.markdown("### 🖼️ Структурна схема на фрагментирането")
                        st.caption(f"Прекурсор ({scheme_class}) с маркирани C-пръстенни връзки, "
                                   f"разкъсвани при RDA фрагментация.")
                        st.markdown(" · ".join(
                            f"<span style='color:rgb({int(c[0]*255)},{int(c[1]*255)},{int(c[2]*255)})'>"
                            f"■ {lbl}</span>" for lbl, c in bond_legend), unsafe_allow_html=True)
                        st.markdown(scheme_svg, unsafe_allow_html=True)

                        frag_svgs = theoretical_ms.generate_fragment_svgs(mol_for_scheme)
                        if frag_svgs:
                            st.markdown("**Получени фрагменти:**")
                            n_cols = min(4, len(frag_svgs))
                            cols = st.columns(n_cols)
                            for idx, fsvg in enumerate(frag_svgs):
                                with cols[idx % n_cols]:
                                    st.markdown(fsvg["svg"], unsafe_allow_html=True)
                                    st.caption(f"**{fsvg['label']}** · {fsvg['formula']} · "
                                               f"{fsvg['mass']} Da")

                    spectrum_rows = [{"m/z": precursor_info["precursor_mz"],
                                      "Относителен интензитет (%) [евристика]": 100.0,
                                      "Неутрален фрагмент/загуба":
                                          precursor_info["formula"] + " (прекурсор)"}]
                    for p in peaks:
                        spectrum_rows.append({
                            "m/z": p["m/z"],
                            "Относителен интензитет (%) [евристика]":
                                p["Относителен интензитет (%) [евристика]"],
                            "Неутрален фрагмент/загуба": p["Неутрален фрагмент/загуба"],
                        })
                    spec_df = pd.DataFrame(spectrum_rows).sort_values(by="m/z")

                    fig_pred = px.bar(spec_df, x="m/z", y="Относителен интензитет (%) [евристика]",
                                      hover_data=["Неутрален фрагмент/загуба"],
                                      title="Симулиран теоретичен спектър")
                    fig_pred.update_traces(marker_color="#E45756", width=1.5)
                    fig_pred.update_layout(
                        template="plotly_dark" if st.session_state.dark_mode else "plotly_white")
                    st.plotly_chart(fig_pred, **WIDE)

                    if peaks:
                        st.dataframe(pd.DataFrame(peaks).sort_values(
                            by="Относителен интензитет (%) [евристика]", ascending=False),
                            **WIDE)
                    else:
                        st.info("Не са намерени ациклични единични връзки за разграждане.")



    with tf:
        st.markdown(FORMATS_MD)


# ==========================================================
# РАБОТНО МЯСТО: ПРОЕКТИ
# ==========================================================
if PAGE == "projects":
    st.subheader("📁 Проекти")
    st.caption("Проект = папка, в която трупаш анализирани спектри. Всичко се пази трайно "
               "в `projects.json` до app.py — остава между отваряния на програмата.")

    existing_projects = project_store.list_projects()
    with st.form("new_project_form", clear_on_submit=True):
        new_proj_name = st.text_input("Име на нов проект (напр. 'Смокиня Пловдив, юли 2026')")
        new_proj_desc = st.text_input("Кратко описание (незадължително)")
        if st.form_submit_button("➕ Създай проект"):
            if new_proj_name.strip():
                if project_store.create_project(new_proj_name.strip(), new_proj_desc):
                    st.success(f"Проект '{new_proj_name}' е създаден.")
                    st.session_state["current_project"] = new_proj_name.strip()
                    st.rerun()
                else:
                    st.warning("Вече има проект с това име.")
            else:
                st.warning("Въведи име на проекта.")

    if existing_projects:
        current = st.session_state.get("current_project", existing_projects[0])
        if current not in existing_projects:
            current = existing_projects[0]
        selected_project = st.selectbox("Активен проект:", existing_projects,
                                        index=existing_projects.index(current))
        st.session_state["current_project"] = selected_project

        stats = project_store.project_stats(selected_project)
        st.info(f"📊 Спектри в проекта: **{stats['n_spectra']}** · "
                f"с успешна идентификация: **{stats['n_identified']}**")

        proj_data = project_store.get_project(selected_project)
        if proj_data and proj_data.get("spectra"):
            for i, rec in enumerate(reversed(proj_data["spectra"])):
                real_idx = len(proj_data["spectra"]) - 1 - i
                with st.expander(f"🧪 {rec.get('filename','—')} — {rec.get('top_compound','—')} "
                                 f"({rec.get('saved_at','')[:16]})"):
                    st.write(f"**Прекурсор:** {rec.get('precursor_mz','—')} m/z, "
                             f"режим {rec.get('ionization_mode','—')}")
                    st.write(f"**Най-вероятно съединение:** {rec.get('top_compound','—')} "
                             f"({rec.get('top_formula','—')}) — доверие "
                             f"{rec.get('top_confidence','—')}%")
                    st.write(f"**Брой значими фрагменти:** {rec.get('n_fragments','—')}")
                    if rec.get("notes"):
                        st.caption(f"Бележка: {rec['notes']}")
                    if st.button("🗑️ Изтрий запис", key=f"del_spec_{real_idx}"):
                        project_store.delete_spectrum_record(selected_project, real_idx)
                        st.rerun()
        else:
            st.caption("Все още няма запазени спектри в този проект. "
                       "Анализирай спектър долу и използвай '💾 Запази в проект' в таб Износ.")

        if st.button("🗑️ Изтрий целия проект", key="del_whole_project"):
            project_store.delete_project(selected_project)
            st.session_state.pop("current_project", None)
            st.rerun()
    else:
        st.caption("Все още няма създадени проекти.")


