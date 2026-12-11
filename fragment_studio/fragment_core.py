# -*- coding: utf-8 -*-
"""
fragment_core.py
================
Химичното ядро на „Фрагментно студио“ — без интерфейс, за да може да се тества.

  * структура: SMILES -> молекула, формула, моноизотопна маса, m/z на адуктите;
  * спектър: четене на текстови списъци с пикове;
  * неутрални загуби: всяка загуба от прекурсора се приписва на подформула на
    прекурсора (не може да се загуби атом, който молекулата няма) + име;
  * фрагментиране: комбинаторно разкъсване на 1–3 връзки (като MetFrag), RDA на
    C-пръстена при флавоноидите, водородни премествания ±H, съпоставяне с пиковете;
  * ръчно рязане на избрани връзки и изчисляване на произволен начертан фрагмент;
  * рисуване: структура с номера на атомите/връзките и с оцветен фрагмент.
"""

import io
import itertools
import math
import re

import numpy as np
import pandas as pd

try:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors
    from rdkit.Chem.Draw import rdMolDraw2D
    RDKIT_AVAILABLE = True
except ImportError:  # pragma: no cover
    RDKIT_AVAILABLE = False

# ----------------------------------------------------------------- константи
MASS = {"C": 12.0, "H": 1.007825032, "O": 15.994914620, "N": 14.003074004,
        "S": 31.972071174, "P": 30.973761998, "Cl": 34.968852682, "Br": 78.918337601,
        "F": 18.998403163, "I": 126.904473, "Na": 22.989769282, "K": 38.963706487,
        "Si": 27.976926535}
E = 0.00054858
PROTON = MASS["H"] - E

# Адукти на прекурсора: (брой молекули, промяна на състава, заряд)
ADDUCTS = {
    "[M-H]-": (1, {"H": -1}, -1),
    "[M+FA-H]-": (1, {"C": 1, "H": 1, "O": 2}, -1),
    "[M+Cl]-": (1, {"Cl": 1}, -1),
    "[M]-•": (1, {}, -1),
    "[M+H]+": (1, {"H": 1}, +1),
    "[M+Na]+": (1, {"Na": 1}, +1),
    "[M+NH4]+": (1, {"N": 1, "H": 4}, +1),
    "[M+K]+": (1, {"K": 1}, +1),
    "[M]+•": (1, {}, +1),
    "M+ (катион)": (1, {}, +1),      # преформиран катион (антоцианини): формулата вече е йон
}
NEG_ADDUCTS = [a for a, v in ADDUCTS.items() if v[2] < 0]
POS_ADDUCTS = [a for a, v in ADDUCTS.items() if v[2] > 0]

# Известни неутрални загуби (формула -> име)
KNOWN_LOSSES = {
    "H2O": "вода", "CO": "въглероден оксид", "CO2": "въглероден диоксид",
    "CH3": "метилов радикал CH3• (метокси)", "CH4": "метан", "CH2O": "формалдехид",
    "CH4O": "метанол", "CH2O2": "мравчена киселина", "C2H2O": "кетен",
    "C2H4O2": "оцетна киселина", "C3H4O": "RDA фрагмент (C3H4O)", "C3H2O3": "малонил",
    "C3H6O3": "0,3-разкъсване на C-хексоза (90)", "C4H8O4": "0,2-разкъсване на C-хексоза (120)",
    "C4H6O3": "вътрешно разкъсване на захар (102)", "C5H8O4": "пентоза (Ara/Xyl)",
    "C6H10O4": "дезоксихексоза (рамноза)", "C6H10O5": "хексоза (Glc/Gal)",
    "C6H8O6": "глюкуронова киселина", "C6H12O6": "хексоза + H2O",
    "C12H20O9": "рутинозид (Rha-Glc)", "C11H18O8": "пентоза + дезоксихексоза",
    "C12H20O10": "две хексози (софорозид) − H2O", "C12H22O11": "дизахарид",
    "C7H4O4": "галоил", "C9H6O3": "кафеоил", "C10H8O3": "феруloил", "C9H6O2": "п-кумароил",
    "C7H10O5": "хинова киселина − H2O", "C7H12O6": "хинова киселина",
    "SO3": "сулфат", "HPO3": "фосфат", "C5H8": "изопрен (пренил)", "C4H8": "изобутен",
    "C2H4": "етилен", "NH3": "амоняк", "HCN": "циановодород", "OH": "хидроксилен радикал",
    "H": "водороден атом", "H2": "водород", "C3O2": "въглероден субоксид",
}

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(f):
    out = {}
    for el, n in _TOKEN.findall((f or "").replace("+", "").replace("-", "")):
        if el:
            out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def fmt_formula(c):
    order = ["C", "H"] + sorted(k for k in c if k not in ("C", "H"))
    return "".join(f"{e}{c[e]}" if c[e] != 1 else e for e in order if c.get(e, 0) > 0)


def mass_of(c):
    return sum(MASS[e] * n for e, n in c.items() if e in MASS)


def add_counts(a, b, k=1):
    o = dict(a)
    for e, n in b.items():
        o[e] = o.get(e, 0) + n * k
    return {e: n for e, n in o.items() if n != 0}


def ppm(theor, exp):
    return (exp - theor) / theor * 1e6


def rdbe(c):
    hal = sum(c.get(x, 0) for x in ("F", "Cl", "Br", "I"))
    return c.get("C", 0) - (c.get("H", 0) + hal) / 2 + c.get("N", 0) / 2 + 1


# ==========================================================
# СТРУКТУРА
# ==========================================================
def mol_from_smiles(smiles):
    if not RDKIT_AVAILABLE or not smiles:
        return None
    m = Chem.MolFromSmiles(smiles.strip())
    return m


def mol_info(mol):
    f = rdMolDescriptors.CalcMolFormula(mol)
    c = parse_formula(f)
    charge = Chem.GetFormalCharge(mol)
    return {"formula": f, "counts": c, "mass": Descriptors.ExactMolWt(mol), "charge": charge,
            "rdbe": rdbe(c), "heavy_atoms": mol.GetNumHeavyAtoms(),
            "smiles": Chem.MolToSmiles(mol)}


def precursor_ion(counts, adduct, formal_charge=0):
    """(състав на йона, m/z, заряд) за неутралната формула и адукта."""
    n, delta, z = ADDUCTS[adduct]
    ion = add_counts({e: k * n for e, k in counts.items()}, delta)
    if adduct == "M+ (катион)" or formal_charge:
        # формулата вече описва катиона (флавилиев йон)
        return dict(counts), mass_of(counts) - E * max(1, abs(formal_charge or 1)), +1
    mz = mass_of(ion) - z * E
    return ion, mz, z


def adduct_table(counts, polarity):
    rows = []
    for a in (NEG_ADDUCTS if polarity == "-" else POS_ADDUCTS):
        if a == "M+ (катион)":
            continue
        ion, mz, z = precursor_ion(counts, a)
        rows.append({"Йон": a, "Формула на йона": fmt_formula(ion) + ("−" if z < 0 else "+"),
                     "m/z (теор.)": round(mz, 5)})
    return pd.DataFrame(rows)


# ==========================================================
# СПЕКТЪР
# ==========================================================
def read_peak_text(text):
    """Списък с пикове от текст (CSV/TSV/интервали, със или без заглавен ред,
    десетична запетая). Връща DataFrame [m/z, Rel. Abundance] (0–100) или None."""
    rows = []
    for line in str(text).splitlines():
        line = line.strip()
        if not line or line[0] in "#;":
            continue
        if re.search(r"\d,\d", line) and ";" not in line and "\t" not in line \
                and line.count(",") >= 2:
            line = line.replace(",", " ", 1)      # "123,4567,100" -> рядко; оставяме
        toks = re.split(r"[\t;]+|\s+|,(?=\s)", line)
        nums = []
        for t in toks:
            t = t.strip().replace(",", ".")
            try:
                nums.append(float(t))
            except ValueError:
                pass
        if len(nums) >= 2:
            rows.append((nums[0], nums[1]))
        elif len(nums) == 1:
            rows.append((nums[0], 100.0))
    if not rows:
        return None
    df = pd.DataFrame(rows, columns=["m/z", "Rel. Abundance"])
    df = df[(df["m/z"] > 0) & (df["Rel. Abundance"] >= 0)]
    if df.empty:
        return None
    mx = df["Rel. Abundance"].max()
    if mx > 0:
        df["Rel. Abundance"] = df["Rel. Abundance"] / mx * 100.0
    return df.sort_values("m/z").reset_index(drop=True)


_MZ_EXCLUDE = ("теор", "загуба", "δ", "Δ".lower(), "грешка", "error", "loss", "calc", "diff")
_INT_WORDS = ("интензитет", "abundance", "intensity", "rel.", "height", "int")


def peaks_from_table(df):
    """Пикове от произволна таблица с колони m/z — вкл. изнесените от HRMS анализатора
    (карта на загубите: „От йон (m/z)“ + „Към фрагмент (m/z)“, разчитане на спектъра,
    Excel отчет). Връща (DataFrame [m/z, Rel. Abundance], подсказка за прекурсора, бележка)."""
    cols = [c for c in df.columns if not str(c).lower().startswith("unnamed")]
    low = {c: str(c).strip().lower() for c in cols}
    mz_cols = [c for c in cols if ("m/z" in low[c] or low[c] in ("mz", "mass", "m/z (da)"))
               and not any(w in low[c] for w in _MZ_EXCLUDE)]
    if not mz_cols:
        return None, None, ""
    int_col = next((c for c in cols if any(w == low[c] or w in low[c] for w in _INT_WORDS)
                    and c not in mz_cols), None)
    rows = []
    has_int = int_col is not None and len(mz_cols) == 1
    for c in mz_cols:
        vals = pd.to_numeric(df[c], errors="coerce")
        ints = pd.to_numeric(df[int_col], errors="coerce") if has_int else None
        for k, v in enumerate(vals):
            if pd.notna(v) and v > 0:
                it = float(ints.iloc[k]) if has_int and pd.notna(ints.iloc[k]) else 100.0
                rows.append((round(float(v), 4), it))
    if not rows:
        return None, None, ""
    d = pd.DataFrame(rows, columns=["m/z", "Rel. Abundance"])
    d = d.groupby("m/z", as_index=False)["Rel. Abundance"].max()
    mx = d["Rel. Abundance"].max()
    if mx > 0:
        d["Rel. Abundance"] = d["Rel. Abundance"] / mx * 100.0
    hint = None
    src_col = next((c for c in mz_cols if "от" in low[c] or "precursor" in low[c]
                    or "прекурсор" in low[c] or "from" in low[c]), None)
    if src_col is not None:
        hint = float(pd.to_numeric(df[src_col], errors="coerce").max())
    note = "" if has_int else ("В таблицата няма интензитети — всички пикове са показани с "
                               "еднаква височина (100 %).")
    return d.sort_values("m/z").reset_index(drop=True), hint, note


def read_peak_file(data, name=""):
    """Връща (DataFrame, подсказка за прекурсора, бележка). Приема TXT/CSV/TSV (със или
    без заглавен ред) и XLSX — вкл. таблиците, изнасяни от HRMS анализатора."""
    if name.lower().endswith((".xlsx", ".xls")):
        try:
            xl = pd.ExcelFile(io.BytesIO(data))
            order = sorted(xl.sheet_names, key=lambda n: 0 if n.lower() in
                           ("spectrum", "spektar", "спектър") else 1)
            for sh in order:
                d, hint, note = peaks_from_table(pd.read_excel(xl, sheet_name=sh))
                if d is not None:
                    return d, hint, f"лист „{sh}“. " + note
        except Exception:
            pass
        return None, None, ""
    text = data.decode("utf-8-sig", errors="ignore") if isinstance(data, bytes) else str(data)
    try:
        df = pd.read_csv(io.StringIO(text), sep=None, engine="python")
        d, hint, note = peaks_from_table(df)
        if d is not None:
            return d, hint, note
    except Exception:
        pass
    return read_peak_text(text), None, ""


# ==========================================================
# НЕУТРАЛНИ ЗАГУБИ
# ==========================================================
def loss_candidates(delta_mass, max_counts, tol_da, max_results=5):
    """Подформули на прекурсора (CHNOSP), чиято маса отговаря на загубата.
    Разрешават се и радикалови загуби (CH3•, OH•, H•) — при тях RDBE е полуцяло."""
    out = []
    if delta_mass <= 0.5:
        return out
    mC, mH, mO, mN, mS = (MASS[x] for x in "CHONS")
    maxC = max_counts.get("C", 0)
    maxO = max_counts.get("O", 0)
    maxN = max_counts.get("N", 0)
    maxS = max_counts.get("S", 0)
    maxH = max_counts.get("H", 0)
    for c in range(0, maxC + 1):
        rc = delta_mass - c * mC
        if rc < -tol_da:
            break
        for o in range(0, maxO + 1):
            ro = rc - o * mO
            if ro < -tol_da:
                break
            for n in range(0, maxN + 1):
                rn = ro - n * mN
                if rn < -tol_da:
                    break
                for s in range(0, maxS + 1):
                    r = rn - s * mS
                    if r < -tol_da:
                        break
                    h = int(round(r / mH))
                    if h < 0 or h > maxH:
                        continue
                    cnt = {k: v for k, v in (("C", c), ("H", h), ("O", o), ("N", n),
                                             ("S", s)) if v}
                    if not cnt:
                        continue
                    if c > 0 and h > 2 * c + 2 + n:
                        continue
                    m = mass_of(cnt)
                    err = m - delta_mass
                    if abs(err) <= tol_da:
                        f = fmt_formula(cnt)
                        out.append((f, m, err, loss_name(cnt)))
    # известните загуби първи, после по грешка
    out.sort(key=lambda t: (t[3] == "", abs(t[2])))
    return out[:max_results]


def loss_name(cnt):
    """Име на загубата; разпознава и радикаловите варианти (известна загуба ± H•),
    напр. рутинозид + H• при хомолитично отцепване на 3-O-гликозида."""
    f = fmt_formula(cnt)
    if f in KNOWN_LOSSES:
        return KNOWN_LOSSES[f]
    for dh, txt in ((1, "+ H• (хомолитично отцепване)"), (-1, "− H• (радикал)")):
        c2 = dict(cnt)
        c2["H"] = c2.get("H", 0) - dh
        f2 = fmt_formula({k: v for k, v in c2.items() if v > 0})
        if c2.get("H", 0) >= 0 and f2 in KNOWN_LOSSES and f2 not in ("H", "H2"):
            return f"{KNOWN_LOSSES[f2]} {txt}"
    return ""


def loss_table(peaks_df, precursor_mz, prec_counts, tol_ppm, min_rel=1.0):
    """За всеки пик: загуба спрямо прекурсора и най-вероятната ѝ формула."""
    rows = []
    for _, r in peaks_df.iterrows():
        mz, it = float(r["m/z"]), float(r["Rel. Abundance"])
        if it < min_rel or mz >= precursor_mz - 0.5:
            continue
        d = precursor_mz - mz
        tol = precursor_mz * tol_ppm / 1e6
        cands = loss_candidates(d, prec_counts, tol)
        best = cands[0] if cands else None
        ion_counts = add_counts(prec_counts, parse_formula(best[0]), -1) if best else None
        rows.append({
            "m/z (експ.)": round(mz, 4), "Интензитет (%)": round(it, 1),
            "Загуба Δm": round(d, 4),
            "Формула на загубата": best[0] if best else "—",
            "Име": (best[3] or "—") if best else "необяснена",
            "Теор. загуба": round(best[1], 4) if best else None,
            "Грешка (ppm)": round(-best[2] / precursor_mz * 1e6, 2) if best else None,
            "Формула на йона": fmt_formula(ion_counts) if ion_counts else "—",
            "Други варианти": "; ".join(f"{c[0]} ({c[2] / precursor_mz * -1e6:+.1f})"
                                        for c in cands[1:4]) if cands else "",
        })
    return pd.DataFrame(rows)


def pairwise_losses(peaks_df, prec_counts, tol_ppm, top_n=25, max_loss=200.0):
    """Загуби между всеки два пика (по-тежкият -> по-лекият)."""
    top = peaks_df.sort_values("Rel. Abundance", ascending=False).head(top_n)
    mzs = sorted(top["m/z"].astype(float), reverse=True)
    rows = []
    for a, b in itertools.combinations(mzs, 2):
        d = a - b
        if d <= 0.9 or d > max_loss:
            continue
        cands = loss_candidates(d, prec_counts, a * tol_ppm / 1e6, 3)
        if not cands:
            continue
        f, m, err, name = cands[0]
        rows.append({"От m/z": round(a, 4), "Към m/z": round(b, 4), "Δm": round(d, 4),
                     "Загуба": f, "Име": name or "—",
                     "Грешка (ppm)": round(-err / a * 1e6, 2)})
    return pd.DataFrame(rows).sort_values(["Име", "Δm"], ascending=[True, True]) if rows else \
        pd.DataFrame(rows)


# ==========================================================
# ФРАГМЕНТИРАНЕ
# ==========================================================
def eligible_bonds(mol, allow_hetero_aromatic=True):
    """Връзки, които могат да се разкъсат: единични (вкл. в наситени пръстени) и,
    по избор, ароматни връзки в пръстени с хетероатом (пиранон, фуран) — така се
    покриват RDA разпадите на C-пръстена. Бензеновите пръстени не се разкъсват."""
    ri = mol.GetRingInfo()
    hetero_rings = [set(r) for r in ri.AtomRings()
                    if any(mol.GetAtomWithIdx(a).GetSymbol() != "C" for a in r)]
    out = []
    for b in mol.GetBonds():
        if b.GetBondType() == Chem.BondType.SINGLE and not b.GetIsAromatic():
            out.append(b.GetIdx())
        elif allow_hetero_aromatic and b.GetIsAromatic():
            a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if any(a1 in r and a2 in r for r in hetero_rings):
                out.append(b.GetIdx())
    return out


def _components(n_atoms, edges):
    adj = [[] for _ in range(n_atoms)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    seen = [False] * n_atoms
    comps = []
    for s in range(n_atoms):
        if seen[s]:
            continue
        stack, comp = [s], []
        seen[s] = True
        while stack:
            x = stack.pop()
            comp.append(x)
            for y in adj[x]:
                if not seen[y]:
                    seen[y] = True
                    stack.append(y)
        comps.append(frozenset(comp))
    return comps


def piece_counts(mol, atoms, cut_bonds):
    """Състав на фрагмента, „затворен“ с H на всяка разкъсана връзка."""
    c = {}
    for i in atoms:
        a = mol.GetAtomWithIdx(i)
        c[a.GetSymbol()] = c.get(a.GetSymbol(), 0) + 1
        c["H"] = c.get("H", 0) + a.GetTotalNumHs()
    caps = 0
    for bi in cut_bonds:
        b = mol.GetBondWithIdx(bi)
        caps += (b.GetBeginAtomIdx() in atoms) + (b.GetEndAtomIdx() in atoms)
    c["H"] = c.get("H", 0) + caps
    return {k: v for k, v in c.items() if v}


ION_LABELS_NEG = {-3: "[F−3H]⁻", -2: "[F−2H]⁻•", -1: "[F−H]⁻", 0: "[F]⁻•", 1: "[F+H]⁻"}
ION_LABELS_POS = {-3: "[F−3H]⁺•", -2: "[F−2H]⁺", -1: "[F−H]⁺", 0: "[F]⁺•", 1: "[F+H]⁺",
                  2: "[F+2H]⁺•"}


def ion_variants(capped, polarity, h_range=(-3, 1)):
    """Йонни форми на един фрагмент: F е неутралният фрагмент, затворен с H на всяка
    разкъсана връзка; йонът е F ± k·H с отнет/добавен електрон.
    Четноелектронните (EE) йони са по-вероятни от радикаловите (OE)."""
    out = []
    z = -1 if polarity == "-" else 1
    for dh in range(h_range[0], h_range[1] + 1):
        c = dict(capped)
        c["H"] = c.get("H", 0) + dh
        if c["H"] < 0:
            continue
        mz = mass_of(c) - z * E
        # четноелектронен йон <=> RDBE на формулата му (смятана като неутрална) е полуцяло
        r = rdbe(c)
        even = abs(r - round(r)) > 0.25
        base = "[F]" if dh == 0 else f"[F{'+' if dh > 0 else '−'}{abs(dh) if abs(dh) > 1 else ''}H]"
        lbl = base + ("⁻" if z < 0 else "⁺") + ("" if even else "•")
        out.append({"dh": dh, "mz": mz, "ion_counts": c, "even": even, "label": lbl})
    return out


def enumerate_fragments(mol, max_cuts=2, min_mass=40.0, allow_hetero_aromatic=True,
                        max_bonds_for_triple=60):
    """Всички фрагменти от разкъсване на до `max_cuts` връзки.
    Връща списък от dict: atoms, cuts (tuple връзки), counts (затворен с H), mass."""
    n = mol.GetNumAtoms()
    bonds = eligible_bonds(mol, allow_hetero_aromatic)
    all_edges = {b.GetIdx(): (b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()}
    full = frozenset(range(n))
    seen = {}
    k_max = max_cuts if (max_cuts < 3 or len(bonds) <= max_bonds_for_triple) else 2
    for k in range(1, k_max + 1):
        for cut in itertools.combinations(bonds, k):
            cs = set(cut)
            comps = _components(n, [e for bi, e in all_edges.items() if bi not in cs])
            if len(comps) < 2:
                continue
            for comp in comps:
                if comp == full:
                    continue
                inner = tuple(sorted(bi for bi in cut
                                     if (all_edges[bi][0] in comp) != (all_edges[bi][1] in comp)
                                     or (all_edges[bi][0] in comp and all_edges[bi][1] in comp)))
                n_int = sum(1 for bi in inner if all_edges[bi][0] in comp
                            and all_edges[bi][1] in comp)
                key = (comp, n_int)
                if key in seen and len(seen[key]["cuts"]) <= len(inner):
                    continue
                cnt = piece_counts(mol, comp, inner)
                m = mass_of(cnt)
                if m < min_mass:
                    continue
                seen[key] = {"atoms": comp, "cuts": inner, "counts": cnt, "mass": m,
                             "source": f"{len(inner)} разкъсани връзки"}
    return label_rda(mol, list(seen.values()))


# Хроман/хромен ядро с обща връзка (покрива флавони, флавоноли, флаванони,
# изофлавони и флаван-3-оли, ароматен или алифатен запис). Ред на атомите:
# 0 O1, 1 C2, 2 C3, 3 C4, 4 C4a, 5–8 C5–C8, 9 C8a.
_CHROMANE = "[#8;R]1~[#6;R]~[#6;R]~[#6;R]~[c;R]2:[c;R]:[c;R]:[c;R]:[c;R]:[c;R]:2~1"
_RDA_BOND_ATOMS = {"0": (9, 0), "1": (0, 1), "2": (1, 2), "3": (2, 3), "4": (3, 4)}


def label_rda(mol, frags):
    """Маркира фрагментите, получени при разкъсване на две връзки на C-пръстена на
    флавоноид, с номенклатурата на Ma et al. (1997): напр. „RDA 1,3A“ —
    разкъсани връзки 1 (O1–C2) и 3 (C3–C4), фрагмент с A-пръстена."""
    if not RDKIT_AVAILABLE:
        return frags
    patt = Chem.MolFromSmarts(_CHROMANE)
    match = mol.GetSubstructMatch(patt)
    if not match:
        return frags
    bond_label = {}
    for lbl, (i, j) in _RDA_BOND_ATOMS.items():
        b = mol.GetBondBetweenAtoms(match[i], match[j])
        if b is not None:
            bond_label[b.GetIdx()] = lbl
    a_atom = match[9]
    for f in frags:
        if len(f["cuts"]) == 2 and all(c in bond_label for c in f["cuts"]):
            pair = ",".join(sorted(bond_label[c] for c in f["cuts"]))
            side = "A" if a_atom in f["atoms"] else "B"
            f["rda"] = f"{pair}{side}"
            f["source"] = f"RDA ^{pair}{side} (C-пръстен)"
    return frags


def rda_fragments(mol):
    """Съвместимост: RDA фрагментите вече идват от enumerate_fragments + label_rda."""
    return []


def match_fragments(frags, peaks_df, polarity, tol_ppm, h_range=(-3, 1), min_rel=0.5,
                    precursor_mz=None):
    """Съпоставя йонните форми на фрагментите с пиковете.
    За всеки пик се избира най-доброто обяснение: малка грешка, четноелектронен йон,
    малко H премествания, малко разкъсани връзки, RDA е за предпочитане."""
    pk = peaks_df[peaks_df["Rel. Abundance"] >= min_rel]
    pmz = pk["m/z"].to_numpy(float)
    pint = pk["Rel. Abundance"].to_numpy(float)
    order = np.argsort(pmz)
    pmz, pint = pmz[order], pint[order]
    best = {}
    alts = {}
    for fi, f in enumerate(frags):
        for v in ion_variants(f["counts"], polarity, h_range):
            tol = v["mz"] * tol_ppm / 1e6
            lo = np.searchsorted(pmz, v["mz"] - tol)
            hi = np.searchsorted(pmz, v["mz"] + tol, side="right")
            for k in range(lo, hi):
                e = ppm(v["mz"], pmz[k])
                penalty = abs(e) / max(tol_ppm, 1e-9) + (0 if v["even"] else 0.8) \
                    + 0.15 * abs(v["dh"] + (1 if polarity == "-" else -1)) \
                    + 0.25 * len(f["cuts"]) - (0.6 if f.get("rda") else 0)
                alts[k] = alts.get(k, 0) + 1
                if k not in best or penalty < best[k][0]:
                    best[k] = (penalty, fi, v, e)
    rows = []
    for k, (pen, fi, v, e) in best.items():
        f = frags[fi]
        rows.append({"m/z (експ.)": round(float(pmz[k]), 4),
                     "Интензитет (%)": round(float(pint[k]), 1),
                     "Йон": v["label"], "Формула на йона": fmt_formula(v["ion_counts"]),
                     "m/z (теор.)": round(v["mz"], 4), "Грешка (ppm)": round(e, 2),
                     "Електрони": "EE" if v["even"] else "OE (радикал)",
                     "Произход": f["source"], "Разкъсани връзки": ", ".join(map(str, f["cuts"])),
                     "Атоми във фрагмента": len(f["atoms"]),
                     "Алтернативи": alts.get(k, 1) - 1, "_frag": fi, "_dh": v["dh"]})
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values("m/z (експ.)", ascending=False).reset_index(drop=True)
    return df


def explained_fraction(match_df, peaks_df, min_rel=0.5, precursor_mz=None):
    pk = peaks_df[peaks_df["Rel. Abundance"] >= min_rel]
    if precursor_mz:
        pk = pk[(pk["m/z"] - precursor_mz).abs() > 0.02]
    tot = pk["Rel. Abundance"].sum()
    if tot <= 0 or match_df is None or match_df.empty:
        return 0.0
    m = match_df
    if precursor_mz:
        m = m[(m["m/z (експ.)"] - precursor_mz).abs() > 0.02]
    return float(min(1.0, m["Интензитет (%)"].sum() / tot))


# ---------- ръчно рязане и начертан фрагмент ----------
def cut_bonds(mol, bond_ids):
    """Разкъсва избраните връзки. Връща списък фрагменти (като enumerate_fragments)."""
    cs = set(bond_ids)
    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetIdx() not in cs]
    comps = _components(mol.GetNumAtoms(), edges)
    out = []
    for comp in comps:
        inner = tuple(sorted(bi for bi in cs if mol.GetBondWithIdx(bi).GetBeginAtomIdx() in comp
                             or mol.GetBondWithIdx(bi).GetEndAtomIdx() in comp))
        cnt = piece_counts(mol, comp, inner)
        out.append({"atoms": comp, "cuts": inner, "counts": cnt, "mass": mass_of(cnt),
                    "source": "ръчно рязане"})
    out.sort(key=lambda f: -f["mass"])
    return out


def _explicit_valence(atom):
    """Експлицитна валентност — с новия API на RDKit (старият пълни лога с предупреждения)."""
    try:
        return atom.GetValence(Chem.ValenceType.EXPLICIT)
    except Exception:
        return atom.GetExplicitValence()


def fragment_smiles(mol, frag):
    """SMILES на фрагмента F (затворен с H на всяка разкъсана връзка).

    Броят H на всеки атом се фиксира (оригиналните H + по един на всяка разкъсана
    връзка), за да съвпада структурата точно с формулата F — RDKit иначе би
    преизчислил водородите по валентността (напр. при разкъсан ароматен пръстен)."""
    keep = set(frag["atoms"])
    caps = {}
    for bi in frag.get("cuts", ()):
        b = mol.GetBondWithIdx(bi)
        for a in (b.GetBeginAtomIdx(), b.GetEndAtomIdx()):
            if a in keep:
                caps[a] = caps.get(a, 0) + 1
    rw = Chem.RWMol(mol)
    for a in rw.GetAtoms():
        idx = a.GetIdx()
        if idx in keep:
            nh = mol.GetAtomWithIdx(idx).GetTotalNumHs() + caps.get(idx, 0)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(nh)
    # разкъсаните връзки ВЪТРЕ във фрагмента (отворен пръстен) също се махат
    for bi in frag.get("cuts", ()):
        b = mol.GetBondWithIdx(bi)
        a1, a2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if a1 in keep and a2 in keep and rw.GetBondBetweenAtoms(a1, a2) is not None:
            rw.RemoveBond(a1, a2)
    for idx in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep),
                      reverse=True):
        rw.RemoveAtom(idx)
    m = rw.GetMol()
    try:
        m.UpdatePropertyCache(strict=False)
        ri = Chem.FastFindRings(m) if False else None
        Chem.GetSymmSSSR(m)
        for b in m.GetBonds():
            if b.GetIsAromatic() and not b.IsInRing():
                b.SetIsAromatic(False)
                b.SetBondType(Chem.BondType.SINGLE)
        for a in m.GetAtoms():
            if a.GetIsAromatic() and not a.IsInRing():
                a.SetIsAromatic(False)
        flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
        Chem.SanitizeMol(m, sanitizeOps=flags, catchErrors=True)
        for a in m.GetAtoms():
            # недоизпълнената валентност се показва като радикал
            a.SetNumRadicalElectrons(0)
        m.UpdatePropertyCache(strict=False)
        for a in m.GetAtoms():
            try:
                default = Chem.GetPeriodicTable().GetDefaultValence(a.GetAtomicNum())
                v = _explicit_valence(a)          # вече включва фиксираните H
                if default > 0 and v < default and not a.GetIsAromatic():
                    a.SetNumRadicalElectrons(default - v)
            except Exception:
                pass
        smi = Chem.MolToSmiles(m)
        return smi
    except Exception:
        return ""


def nearest_peak(mz, peaks_df, tol_ppm=None):
    if peaks_df is None or peaks_df.empty:
        return None
    arr = peaks_df["m/z"].to_numpy(float)
    k = int(np.argmin(np.abs(arr - mz)))
    e = ppm(mz, arr[k])
    if tol_ppm is not None and abs(e) > tol_ppm:
        return None
    return {"mz": float(arr[k]), "int": float(peaks_df["Rel. Abundance"].iloc[k]), "ppm": e}


# ==========================================================
# РИСУВАНЕ
# ==========================================================
def draw_svg(mol, width=520, height=380, atom_idx=False, bond_idx=False, highlight_atoms=None,
             highlight_bonds=None, cut_bonds=None, legend="", lost_atoms=None):
    """SVG на структурата; по избор номера на атомите/връзките, оцветен фрагмент
    (синьо) и разкъсани връзки (червено)."""
    from rdkit.Chem import rdDepictor
    m = Chem.Mol(mol)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    o = d.drawOptions()
    o.addAtomIndices = atom_idx
    o.addBondIndices = bond_idx
    o.annotationFontScale = 0.6
    o.legendFontSize = 16
    o.clearBackground = True
    ha = list(highlight_atoms or [])
    hb = list(highlight_bonds or [])
    acol = {a: (0.62, 0.77, 0.98) for a in ha}
    bcol = {b: (0.62, 0.77, 0.98) for b in hb}
    if lost_atoms:
        lost = set(lost_atoms)
        for a in lost:
            ha.append(a)
            acol[a] = (1.0, 0.78, 0.45)            # оранжево = отцепената неутрална част
        for b in m.GetBonds():
            if b.GetBeginAtomIdx() in lost and b.GetEndAtomIdx() in lost:
                hb.append(b.GetIdx())
                bcol[b.GetIdx()] = (1.0, 0.78, 0.45)
    for b in (cut_bonds or []):
        hb.append(b)
        bcol[b] = (0.95, 0.35, 0.3)
    rdMolDraw2D.PrepareAndDrawMolecule(d, m, legend=legend, highlightAtoms=ha,
                                       highlightAtomColors=acol, highlightBonds=hb,
                                       highlightBondColors=bcol)
    d.FinishDrawing()
    return d.GetDrawingText()


def fragment_bonds(mol, atoms):
    return [b.GetIdx() for b in mol.GetBonds()
            if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms]


def grid_svg(items, mols_per_row=4, size=(260, 220)):
    """Схема: решетка от структури с надписи под всяка. items: [(mol, legend)].

    Надписите са SVG текст (рисува ги браузърът / Inkscape / Word), а не RDKit —
    шрифтът на RDKit няма кирилица и символи като ⁻ и −."""
    from html import escape
    w, h = size
    text_h = 50
    n = len(items)
    rows = max(1, math.ceil(n / mols_per_row))
    W, H = mols_per_row * w, rows * (h + text_h)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
             f'viewBox="0 0 {W} {H}"><rect width="100%" height="100%" fill="white"/>']
    for i, (m, legend) in enumerate(items):
        r, c = divmod(i, mols_per_row)
        x, y = c * w, r * (h + text_h)
        sv = re.sub(r"<\?xml[^>]*\?>", "", draw_svg(m, w, h))
        sv = sv.replace("<svg ", f'<svg x="{x}" y="{y}" ', 1)
        parts.append(sv)
        for j, line in enumerate(str(legend).split("\n")[:3]):
            weight = "bold" if j == 0 else "normal"
            parts.append(f'<text x="{x + w / 2:.0f}" y="{y + h + 16 + j * 15}" '
                         f'font-family="Arial, Helvetica, sans-serif" font-size="13" '
                         f'font-weight="{weight}" text-anchor="middle">{escape(line)}</text>')
    parts.append("</svg>")
    return "".join(parts)


# ==========================================================
# БЪРЗ ИЗБОР: ЧЕСТИ СЪЕДИНЕНИЯ В FICUS CARICA
# ==========================================================
COMMON_COMPOUNDS = {
    "Rutin (кверцетин-3-O-рутинозид)": "C[C@@H]1O[C@@H](OC[C@H]2O[C@@H](Oc3c(-c4ccc(O)c(O)c4)oc4cc(O)cc(O)c4c3=O)[C@H](O)[C@@H](O)[C@@H]2O)[C@H](O)[C@H](O)[C@H]1O",
    "Isoquercitrin (кверцетин-3-O-глюкозид)": "OC[C@H]1O[C@@H](Oc2c(-c3ccc(O)c(O)c3)oc3cc(O)cc(O)c3c2=O)[C@H](O)[C@@H](O)[C@@H]1O",
    "Quercetin (кверцетин)": "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
    "Kaempferol (кемпферол)": "O=c1c(O)c(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
    "Luteolin (лутеолин)": "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
    "Luteolin-7-O-glucoside (цинарозид)": "OC[C@H]1O[C@@H](Oc2cc(O)c3c(=O)cc(-c4ccc(O)c(O)c4)oc3c2)[C@H](O)[C@@H](O)[C@@H]1O",
    "Apigenin (апигенин)": "O=c1cc(-c2ccc(O)cc2)oc2cc(O)cc(O)c12",
    "Vitexin (апигенин-8-C-глюкозид)": "OC[C@H]1O[C@H](c2c(O)cc(O)c3c(=O)cc(-c4ccc(O)cc4)oc23)[C@H](O)[C@@H](O)[C@@H]1O",
    "Catechin (катехин)": "O[C@H]1Cc2c(O)cc(O)cc2O[C@@H]1c1ccc(O)c(O)c1",
    "Chlorogenic acid (5-CQA)": "O=C(/C=C/c1ccc(O)c(O)c1)O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O",
    "Caffeic acid (кафеена к-на)": "O=C(O)/C=C/c1ccc(O)c(O)c1",
    "Ferulic acid (ферулова к-на)": "COc1cc(/C=C/C(=O)O)ccc1O",
    "Gallic acid (галова к-на)": "O=C(O)c1cc(O)c(O)c(O)c1",
    "Quinic acid (хинова к-на)": "O=C(O)[C@]1(O)C[C@@H](O)[C@@H](O)[C@H](O)C1",
    "Psoralen (псорален)": "O=c1ccc2cc3ccoc3cc2o1",
    "Bergapten (5-метоксипсорален)": "COc1c2ccc(=O)oc2cc2occc12",
    "Xanthotoxin (8-метоксипсорален)": "COc1c2occc2cc2ccc(=O)oc12",
    "Umbelliferone (умбелиферон)": "O=c1ccc2ccc(O)cc2o1",
    "Loliolide (лолиолид)": "CC1(C)C[C@@H](O)C[C@@]2(C)OC(=O)C=C12",
}


# ==========================================================
# PUBCHEM (име -> структура)
# ==========================================================
def _name_variants(name):
    name = (name or "").strip()
    out = [name]
    m = re.search(r"\(([^)]+)\)", name)
    if m:
        out += [m.group(1).strip(), re.sub(r"\s*\([^)]*\)", "", name).strip()]
    for v in list(out):
        w = re.sub(r"\s+(I{1,3}|IV|V|VI{0,3})[a-z]?$", "", v).strip()   # „... acid II“
        w = re.sub(r"^ПРИМЕР\s*[–-]\s*", "", w)
        out.append(w)
    seen, res = set(), []
    for v in out:
        if v and v.lower() not in seen:
            seen.add(v.lower())
            res.append(v)
    return res


def pubchem_lookup(name, timeout=15):
    """Структура по име от PubChem. Връща dict(smiles, formula, cid, name, query) или
    None. Изисква интернет (в облака има; локално — ако компютърът е онлайн)."""
    import urllib.parse
    import requests
    base = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}/property/{}/JSON"
    for q in _name_variants(name):
        for props in ("SMILES,MolecularFormula,Title", "IsomericSMILES,MolecularFormula,Title"):
            try:
                r = requests.get(base.format(urllib.parse.quote(q), props), timeout=timeout)
            except Exception as e:
                raise RuntimeError(f"Няма връзка с PubChem: {e}")
            if r.status_code == 200:
                p = r.json()["PropertyTable"]["Properties"][0]
                smi = (p.get("SMILES") or p.get("IsomericSMILES") or p.get("CanonicalSMILES")
                       or p.get("ConnectivitySMILES"))
                if smi:
                    return {"smiles": smi, "formula": p.get("MolecularFormula"),
                            "cid": p.get("CID"), "name": p.get("Title") or q, "query": q}
            elif r.status_code == 404:
                break             # това име го няма -> следващия вариант
    return None


# ==========================================================
# MS/MS СПЕКТРИ ОТ PUBCHEM (PUG-View, раздел Spectral Information)
# ==========================================================
# PubChem събира експериментални MS/MS спектри от MassBank, MoNA, GNPS, HMDB и др.
# (обикновено „Top 5 Peaks“ — петте най-интензивни йона, плюс прекурсор, адукт,
# йонизация, енергия на сблъсък и линк към оригиналния запис).
_PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
_PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{}/JSON"
MS_HEADINGS = ("MS-MS", "LC-MS", "Other MS")


def pubchem_cid(smiles=None, name=None, timeout=20):
    """CID по структура (InChIKey от RDKit, после SMILES) или по име."""
    import urllib.parse
    import requests
    tries = []
    if smiles and RDKIT_AVAILABLE:
        try:
            from rdkit.Chem import inchi
            key = inchi.MolToInchiKey(Chem.MolFromSmiles(smiles))
            if key:
                tries.append(("get", f"{_PUG}/compound/inchikey/{key}/cids/JSON", None))
        except Exception:
            pass
    if smiles:
        tries.append(("post", f"{_PUG}/compound/smiles/cids/JSON", {"smiles": smiles}))
    for q in _name_variants(name or "") if name else []:
        tries.append(("get", f"{_PUG}/compound/name/{urllib.parse.quote(q)}/cids/JSON", None))
    for how, url, data in tries:
        try:
            r = (requests.post(url, data=data, timeout=timeout) if how == "post"
                 else requests.get(url, timeout=timeout))
        except Exception as e:
            raise RuntimeError(f"Няма връзка с PubChem: {e}")
        if r.status_code == 200:
            try:
                cids = r.json()["IdentifierList"]["CID"]
                if cids and cids[0]:
                    return int(cids[0])
            except Exception:
                pass
    return None


def _strings(info):
    v = info.get("Value", {}) or {}
    out = [x.get("String", "") for x in v.get("StringWithMarkup", []) or []]
    if not out and v.get("Number") is not None:
        out = [str(n) for n in v["Number"]]
    return [o for o in out if o]


def _peaks_from_strings(strings):
    peaks = []
    for st_ in strings:
        for line in re.split(r"[\n;]+", st_):
            nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", line)]
            if len(nums) >= 2:
                peaks.append((nums[0], nums[1]))
            elif len(nums) == 1:
                peaks.append((nums[0], 100.0))
    return peaks


def parse_pugview_spectra(js):
    """Разчита PUG-View JSON до списък спектри: dict(heading, source, url, id, precursor,
    adduct, polarity, instrument, energy, peaks[(mz, int)])."""
    rec = js.get("Record", {})
    refs = {r.get("ReferenceNumber"): r for r in rec.get("Reference", []) or []}
    out = []

    def finish(cur):
        if cur and cur.get("peaks"):
            out.append(cur)

    def walk(sec):
        h = sec.get("TOCHeading", "")
        if h in MS_HEADINGS:
            cur, seen, last_ref = None, set(), object()
            for info in sec.get("Information", []) or []:
                nm = (info.get("Name") or "").strip()
                refn = info.get("ReferenceNumber")
                key = nm.lower()
                new_rec = (refn != last_ref or key in seen
                           or key in ("spectra id", "accession id", "mona id", "id"))
                if new_rec and cur is not None and (key in seen or refn != last_ref
                                                     or cur.get("peaks")):
                    finish(cur)
                    cur = None
                if cur is None:
                    ref = refs.get(refn, {})
                    cur = {"heading": h, "source": ref.get("SourceName", ""),
                           "url": ref.get("URL", ""), "id": "", "precursor": None,
                           "adduct": "", "polarity": "", "instrument": "", "energy": "",
                           "peaks": []}
                    seen = set()
                last_ref = refn
                seen.add(key)
                vals = _strings(info)
                if "peak" in key:
                    cur["peaks"] += _peaks_from_strings(vals)
                elif "precursor m/z" in key or key in ("precursor mz", "precursor_mz"):
                    m = re.search(r"\d+\.\d+|\d+", " ".join(vals))
                    cur["precursor"] = float(m.group()) if m else None
                elif "precursor type" in key or "adduct" in key:
                    cur["adduct"] = " ".join(vals)
                elif "ionization mode" in key or key in ("ion mode", "ionmode", "polarity"):
                    t = " ".join(vals).lower()
                    cur["polarity"] = "-" if "neg" in t else ("+" if "pos" in t else "")
                elif "instrument" in key:
                    cur["instrument"] = (cur["instrument"] + " " + " ".join(vals)).strip()
                elif "collision energy" in key or key == "energy":
                    cur["energy"] = " ".join(vals)
                elif key in ("spectra id", "accession id", "mona id", "id", "splash"):
                    cur["id"] = cur["id"] or " ".join(vals)
            finish(cur)
        for sub in sec.get("Section", []) or []:
            walk(sub)

    for sec in rec.get("Section", []) or []:
        walk(sec)
    for r in out:
        if not r["polarity"] and r["adduct"]:
            a = r["adduct"].strip()
            r["polarity"] = "-" if a.endswith("-") else ("+" if a.endswith("+") else "")
        r["peaks"] = sorted({(round(m, 4), i) for m, i in r["peaks"] if m > 0})
    return out


def pubchem_ms_spectra(cid, timeout=25):
    """Всички MS/MS (LC-MS) спектри, които PubChem показва за това съединение."""
    import requests
    out = []
    for h in MS_HEADINGS:
        try:
            r = requests.get(_PUG_VIEW.format(cid), params={"heading": h}, timeout=timeout)
        except Exception as e:
            raise RuntimeError(f"Няма връзка с PubChem: {e}")
        if r.status_code == 200:
            try:
                out += parse_pugview_spectra(r.json())
            except Exception:
                pass
    # без дубликати (един и същ запис под две заглавия)
    seen, uniq = set(), []
    for r in out:
        k = (r["source"], r["id"], tuple(r["peaks"]))
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    return uniq


# ==========================================================
# ИНТЕРАКТИВНО РЯЗАНЕ (данни за компонента bond_cutter)
# ==========================================================
def cutter_payload(mol, width=760, height=480):
    """SVG на молекулата (RDKit) + пикселни координати на всяка връзка, за да може
    компонентът да разпознава кои връзки „пресича“ мишката."""
    from rdkit.Chem import rdDepictor
    m = Chem.Mol(mol)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(m)
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    o = d.drawOptions()
    o.clearBackground = True
    o.bondLineWidth = 2
    rdMolDraw2D.PrepareAndDrawMolecule(d, m)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    bonds = []
    for b in m.GetBonds():
        p1 = d.GetDrawCoords(b.GetBeginAtomIdx())
        p2 = d.GetDrawCoords(b.GetEndAtomIdx())
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        bonds.append({"idx": b.GetIdx(), "x1": round(p1.x, 1), "y1": round(p1.y, 1),
                      "x2": round(p2.x, 1), "y2": round(p2.y, 1),
                      "label": f"{a1.GetSymbol()}{a1.GetIdx()}–{a2.GetSymbol()}{a2.GetIdx()} "
                               f"({bond_kind(b)})"})
    return svg, bonds


def bond_kind(b):
    if b.GetIsAromatic():
        return "ароматна"
    return {1.0: "единична", 2.0: "двойна", 3.0: "тройна"}.get(b.GetBondTypeAsDouble(), "")


def bond_warnings(mol, bond_ids):
    """Химически съмнителни разкъсвания (връзките могат да се режат свободно, но
    програмата казва кога това е необичайно)."""
    out = []
    ri = mol.GetRingInfo()
    for bi in bond_ids:
        b = mol.GetBondWithIdx(bi)
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        tag = f"връзка {bi} ({a1.GetSymbol()}{a1.GetIdx()}–{a2.GetSymbol()}{a2.GetIdx()})"
        if b.GetBondTypeAsDouble() >= 2 and not b.GetIsAromatic():
            out.append(f"{tag} е {bond_kind(b)} — двойни/тройни връзки рядко се разкъсват "
                       f"директно при CID (при RDA се разкъсват съседните единични).")
        elif b.GetIsAromatic():
            rings = [r for r in ri.AtomRings() if a1.GetIdx() in r and a2.GetIdx() in r]
            if rings and all(all(mol.GetAtomWithIdx(x).GetSymbol() == "C" for x in r) for r in rings):
                out.append(f"{tag} е в бензенов пръстен — ароматните пръстени почти не се "
                           f"разкъсват при ниска/средна енергия на сблъсък.")
    return out


def _ee(counts):
    r = rdbe(counts)
    return abs(r - round(r)) > 0.25


def ion_outcomes(piece, prec_ion, polarity, h_range=(-5, 3)):
    """Химически коректните продукти, когато този фрагмент носи заряда.

    Хетеролитично разкъсване (основният път при ESI-CID): четноелектронен (EE) йон +
    неутрална молекула със затворена обвивка (четен брой електрони). Водородът може да
    се премести към йона или към неутралната част (H-пренос) — затова има няколко
    варианта. Хомолитичните (радикалови) продукти се връщат отделно (kind="радикал").
    piece: F, затворен с H на всяка разкъсана връзка."""
    z = -1 if polarity == "-" else 1
    base = -1 if z < 0 else 1
    out = []
    for dh in range(h_range[0], h_range[1] + 1):
        ion = dict(piece)
        ion["H"] = ion.get("H", 0) + dh
        if ion["H"] < 0:
            continue
        neutral = add_counts(prec_ion, ion, -1)
        if not neutral or any(v < 0 for v in neutral.values()):
            continue
        rn = rdbe(neutral)
        if rn < -0.01:
            continue
        ion_ee, neu_ee = _ee(ion), abs(rn - round(rn)) < 0.25
        if ion_ee and neu_ee:
            kind = "хетеролитично"
        elif not ion_ee and not neu_ee:
            kind = "радикал"            # хомолитично: радикалов йон + неутрален радикал
        else:
            continue                    # невъзможна комбинация на електроните
        if z < 0:
            why = ("H остава при неутралната част (тя затваря двойна връзка/пръстен)"
                   if dh == base else "H преминава към неутралната молекула" if dh < base
                   else "йонът задържа допълнителен H")
        else:
            why = ("протонът остава при йона (неутралната част затваря двойна връзка)"
                   if dh == base else "карбокатион — неутралната молекула взема H" if dh < base
                   else "йонът задържа допълнителен H")
        out.append({"dh": dh, "ion": ion, "neutral": neutral, "mz": mass_of(ion) - z * E,
                    "kind": kind, "why": why if kind != "радикал" else
                    "хомолитично разкъсване — радикалов йон + неутрален радикал",
                    "neutral_name": loss_name(neutral)})
    het = sorted([o for o in out if o["kind"] == "хетеролитично"], key=lambda o: abs(o["dh"] - base))
    rad = sorted([o for o in out if o["kind"] == "радикал"], key=lambda o: abs(o["dh"] - base))
    return het[:3], rad[:2]


def charge_site_score(mol, atoms, polarity):
    """Колко вероятно е този фрагмент да задържи заряда (евристика):
    негативен режим — кисели групи (COOH > фенолен OH > алкохолен OH) и спрежение;
    позитивен — базични места (N > C=O > етерен O) и спрежение."""
    s = 0.0
    for i in atoms:
        a = mol.GetAtomWithIdx(i)
        sym = a.GetSymbol()
        if polarity == "-":
            if sym == "O" and a.GetTotalNumHs() > 0:
                nb = a.GetNeighbors()
                if any(n.GetSymbol() == "C" and any(bb.GetBondTypeAsDouble() == 2 and
                       bb.GetOtherAtom(n).GetSymbol() == "O" for bb in n.GetBonds()) for n in nb):
                    s += 3.0
                elif any(n.GetIsAromatic() for n in nb):
                    s += 2.0
                else:
                    s += 0.4
        else:
            if sym == "N":
                s += 3.0
            elif sym == "O":
                if any(bb.GetBondTypeAsDouble() == 2 for bb in a.GetBonds()):
                    s += 1.2
                elif a.GetIsAromatic() or any(n.GetIsAromatic() for n in a.GetNeighbors()):
                    s += 0.6
        if a.GetIsAromatic():
            s += 0.15
    return s


# ==========================================================
# ОТ НЕУТРАЛНИТЕ ЗАГУБИ КЪМ ФРАГМЕНТИТЕ
# ==========================================================
def complement_pieces(mol, frag):
    """Отцепената неутрална част (може да е повече от едно парче)."""
    keep = set(frag["atoms"])
    rest = [i for i in range(mol.GetNumAtoms()) if i not in keep]
    if not rest:
        return []
    cs = set(frag["cuts"])
    edges = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetIdx() not in cs and b.GetBeginAtomIdx() in rest and b.GetEndAtomIdx() in rest]
    idx = {a: k for k, a in enumerate(rest)}
    comps = _components(len(rest), [(idx[a], idx[b]) for a, b in edges])
    out = []
    for c in comps:
        atoms = frozenset(rest[k] for k in c)
        cuts = tuple(bi for bi in frag["cuts"]
                     if mol.GetBondWithIdx(bi).GetBeginAtomIdx() in atoms
                     or mol.GetBondWithIdx(bi).GetEndAtomIdx() in atoms)
        out.append({"atoms": atoms, "cuts": cuts, "counts": piece_counts(mol, atoms, cuts)})
    return out


def explain_losses(mol, frags, prec_ion, loss_df, polarity, h_range=(-5, 3)):
    """За всеки пик от таблицата със загубите: кои фрагменти на структурата дават точно
    тази формула на йона (а оттам и тази неутрална загуба). Четноелектронните
    обяснения (хетеролитично разкъсване) са първи; после по-малко разкъсани връзки."""
    index = {}
    for fi, f in enumerate(frags):
        for dh in range(h_range[0], h_range[1] + 1):
            ion = dict(f["counts"])
            ion["H"] = ion.get("H", 0) + dh
            if ion["H"] < 0:
                continue
            index.setdefault(fmt_formula(ion), []).append((fi, dh, _ee(ion)))
    res = {}
    for _, r in loss_df.iterrows():
        f_ion = r.get("Формула на йона")
        if not f_ion or f_ion == "—":
            continue
        cands = []
        for fi, dh, ee in index.get(f_ion, []):
            f = frags[fi]
            ionc = parse_formula(f_ion)
            neu = add_counts(prec_ion, ionc, -1)
            rn = rdbe(neu) if neu else 0
            neu_ee = abs(rn - round(rn)) < 0.25
            if ee != neu_ee:
                continue
            cands.append({"frag": fi, "dh": dh, "ee": ee, "cuts": len(f["cuts"]),
                          "rda": f.get("rda"), "lost_atoms": len(mol.GetAtoms()) - len(f["atoms"])})
        cands.sort(key=lambda c: (not c["ee"], c["cuts"], not c["rda"]))
        res[float(r["m/z (експ.)"])] = cands[:12]
    return res
