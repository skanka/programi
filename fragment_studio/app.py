# -*- coding: utf-8 -*-
"""
Фрагментно студио — анализ на фрагментните йони (MS/MS) върху структурата.

Работен ред (табове 1 → 5):
  1. Структура  — чертаеш (Ketcher), SMILES, .mol от ChemDraw, бърз избор, PubChem,
                  или я взимаш от HRMS анализатора.
  2. Спектър    — файл (TXT/CSV/mzML), поставен списък или от HRMS анализатора.
  3. Загуби     — какви неутрални молекули се губят от прекурсора и между пиковете.
  4. Фрагменти  — автоматично (in silico), ръчно рязане на връзки, начертан фрагмент;
                  точна маса, експериментална маса и грешка в ppm.
  5. Таблица    — събраните фрагменти, редакция на експерименталните маси, схема,
                  износ в Excel / SVG.
"""
import io
import os
import sys

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

APP_DIR = os.path.dirname(os.path.abspath(__file__))
HRMS_DIR = os.path.join(os.path.dirname(APP_DIR), "hrms_ficus")
for _p in (APP_DIR, HRMS_DIR):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)

import fragment_core as F   # noqa: E402
try:
    import fragment_engine as FE      # механистичен двигател за фрагментация
except Exception:                      # pragma: no cover
    FE = None
try:
    import handoff                    # от HRMS анализатора (предаване на спектъра)
except Exception:
    handoff = None
try:
    import reference_library as reflib   # спектрално сходство + референтната библиотека
except Exception:
    reflib = None

import streamlit.components.v1 as _components_v1   # noqa: E402
try:
    _bond_cutter = _components_v1.declare_component(
        "bond_cutter", path=os.path.join(APP_DIR, "bond_cutter"))
except Exception:
    _bond_cutter = None
try:
    from streamlit_ketcher import st_ketcher
    KETCHER = True
except ImportError:
    KETCHER = False

st.set_page_config(page_title="Фрагментно студио", layout="wide", page_icon="✂️")

try:
    _ST_VER = tuple(int(x) for x in st.__version__.split(".")[:2])
except Exception:
    _ST_VER = (1, 32)
WIDE = {"width": "stretch"} if _ST_VER >= (1, 49) else {"use_container_width": True}


def _no_browser_translate():
    """Страницата е на български и не се превежда (Google Translate чупи Streamlit)."""
    js = """<script>
try { const d = window.parent.document;
  d.documentElement.setAttribute("lang", "bg"); d.documentElement.setAttribute("translate", "no");
  d.documentElement.classList.add("notranslate");
  if (!d.querySelector('meta[name="google"]')) { const m = d.createElement("meta");
    m.name = "google"; m.content = "notranslate"; d.head.appendChild(m); } } catch (e) {}
</script>"""
    import inspect
    try:
        if "unsafe_allow_javascript" in inspect.signature(st.html).parameters:
            st.html(js, unsafe_allow_javascript=True)
            return
    except Exception:
        pass
    try:
        import streamlit.components.v1 as _c
        _c.html(js, height=0)
    except Exception:
        pass


_no_browser_translate()

st.markdown("""<style>
.block-container {padding-top: 2.2rem;}
div[data-testid="stMetricValue"] {font-size: 1.25rem;}
.fs-svg svg {max-width: 100%; height: auto;}
</style>""", unsafe_allow_html=True)

if not F.RDKIT_AVAILABLE:
    st.error("Нужен е пакетът RDKit (`pip install rdkit`).")
    st.stop()

# ----------------------------------------------------------------- състояние
# Данните се пазят в ключове, които не са на полета — те не се губят при смяна на
# страницата в портала. Полетата (fsw_*) се записват повторно, за да се запазят.
for _k, _v in {"_fs_smiles": "", "_fs_name": "", "_fs_peaks": None, "_fs_spec_label": "",
               "_fs_prec_hint": None, "_fs_table": [], "_fs_auto": None, "_fs_tree": None,
               "_fs_kver": 0, "_fs_pver": 0, "_fs_tver": 0}.items():
    st.session_state.setdefault(_k, _v)
for _k in list(st.session_state.keys()):
    if isinstance(_k, str) and _k.startswith("fsw_"):
        try:
            st.session_state[_k] = st.session_state[_k]
        except Exception:
            pass


def hrms_spectrum():
    """Спектърът, отворен в HRMS анализатора: от същата сесия или от файла за предаване
    (когато HRMS е в друг раздел на браузъра или пуснат като отделна програма)."""
    hr = st.session_state.get("active_spectrum")
    if hr:
        return {"label": hr["label"], "source": hr.get("source", ""),
                "precursor": hr.get("precursor"), "rt": hr.get("rt"),
                "df": hr["df"][["m/z", "Rel. Abundance"]].astype(float).copy(),
                "where": "същата сесия"}
    if handoff is not None:
        sp = (handoff.load() or {}).get("spectrum")
        if sp and sp.get("peaks"):
            return {"label": sp["label"], "source": sp.get("source", ""),
                    "precursor": sp.get("precursor"), "rt": sp.get("rt"),
                    "df": pd.DataFrame(sp["peaks"], columns=["m/z", "Rel. Abundance"]),
                    "where": f"записан от HRMS в {sp.get('saved', '')}"}
    return None


def hrms_candidate():
    df = st.session_state.get("last_id_df")
    if isinstance(df, pd.DataFrame) and not df.empty:
        return {"name": str(df.iloc[0]["Съединение"]), "formula": str(df.iloc[0]["Формула"]),
                "where": "същата сесия"}
    if handoff is not None:
        c = (handoff.load() or {}).get("candidate")
        if c:
            return {"name": c["name"], "formula": c["formula"],
                    "where": f"записан от HRMS в {c.get('saved', '')}"}
    return None


def set_structure(smiles, name="", bump=True):
    m = F.mol_from_smiles(smiles)
    if m is None:
        st.error("Невалидна структура / SMILES.")
        return False
    st.session_state["_fs_smiles"] = F.Chem.MolToSmiles(m)
    st.session_state["_fs_name"] = name
    st.session_state["fsw_name_edit"] = name
    st.session_state["_fs_auto"] = None
    if bump:
        st.session_state["_fs_kver"] += 1        # презарежда редактора с новата структура
    return True


def set_spectrum(df, label, prec_hint=None):
    st.session_state["_fs_peaks"] = df.reset_index(drop=True)
    st.session_state["_fs_spec_label"] = label
    st.session_state["_fs_prec_hint"] = prec_hint
    st.session_state["_fs_auto"] = None
    st.session_state["_fs_pver"] += 1
    st.session_state["_fs_spec_note"] = ""
    st.session_state.pop("fsw_prec_exp", None)


def safe_select(label, options, key, default=0, **kw):
    """selectbox с текстови опции; ако запазената стойност вече не е сред опциите
    (сменена структура/настройки), се връща към подразбиращата се."""
    if key in st.session_state and st.session_state[key] not in options:
        del st.session_state[key]
    return st.selectbox(label, options, index=min(default, max(0, len(options) - 1)),
                        key=key, **kw)


def svg_block(svg):
    st.markdown(f'<div class="fs-svg">{svg}</div>', unsafe_allow_html=True)


def nice_label(ion_counts, frag=None):
    """Етикет на йона: RDA -> ^1,3A⁻; иначе [M−H−загуба]⁻ (какво е загубено от прекурсора)."""
    r = F.rdbe(ion_counts)
    rad = "" if abs(r - round(r)) > 0.25 else "•"
    ch = "⁻" if Z < 0 else "⁺"
    if frag is not None and frag.get("rda"):
        return f"^{frag['rda']}{ch}{rad}"
    if PREC_ION:
        loss = F.add_counts(PREC_ION, ion_counts, -1)
        core = ADDUCT.split("]")[0].lstrip("[").replace("-", "−") if ADDUCT.startswith("[") else "M"
        if loss and all(v > 0 for v in loss.values()):
            return f"[{core}−{F.fmt_formula(loss)}]{ch}{rad}"
        if not loss:
            return f"[{core}]{ch}"
    return F.fmt_formula(ion_counts) + ch + rad


def add_to_table(label, ion_counts, z, exp_mz, source, smiles=""):
    theor = F.mass_of(ion_counts) - z * F.E
    st.session_state["_fs_table"].append({
        "Етикет": label, "Формула на йона": F.fmt_formula(ion_counts),
        "Заряд": "−" if z < 0 else "+", "m/z теор.": round(theor, 5),
        "m/z експ.": round(float(exp_mz), 5) if exp_mz else None,
        "Произход": source, "SMILES": smiles})
    st.session_state["_fs_tver"] += 1


# ----------------------------------------------------------------- двигател: показване
def stars(score):
    s = 5 if score >= 0.7 else 4 if score >= 0.5 else 3 if score >= 0.3 else 2 if score >= 0.15 else 1
    return "★" * s + "☆" * (5 - s)


def ion_formula(n):
    return (F.fmt_formula(n["counts"]) + ("⁻" if Z < 0 else "⁺")
            + ("•" if n.get("rad") else ""))


def ion_label(n):
    lab = n.get("label") or ""
    ch = ("⁻" if Z < 0 else "⁺") + ("•" if n.get("rad") else "")
    if lab.startswith("^"):
        return lab + ch
    base = nice_label(n["counts"])
    if lab in ("Y", "B", "[Y−H]•"):
        return f"{base} ({lab.replace('•', '')} йон)"
    return base


def _short_loss(n):
    nm = n.get("loss_name") or ""
    nm = nm.split("(")[0].strip() if len(nm) > 22 else nm
    return f"−{n['loss']}" + (f" ({nm})" if nm else "")


def path_text(nodes, key):
    steps = FE.path_to(nodes, key)[1:]
    return " → ".join(_short_loss(s) for s in steps) if steps else "прекурсор"


def _mol_svg(smiles, w=260, h=190, legend=""):
    m = F.Chem.MolFromSmiles(smiles) if smiles else None
    if m is None:
        return ""
    try:
        return F.draw_svg(m, w, h, legend=legend)
    except Exception:
        return ""


def _cut_bonds_for(kept):
    return [b.GetIdx() for b in MOL.GetBonds()
            if (b.GetBeginAtomIdx() in kept) != (b.GetEndAtomIdx() in kept)]


def path_view(nodes, key):
    """Стъпките на пътя: междинен йон → (механизъм, отцепена молекула) → …"""
    steps = FE.path_to(nodes, key)
    peaks = PEAKS["m/z"].to_numpy(float) if PEAKS is not None else np.array([])
    cols = st.columns(len(steps))
    for c, s in zip(cols, steps):
        with c:
            seen = bool(len(peaks)) and np.any(np.abs(peaks - s["mz"]) / s["mz"] * 1e6 <= TOL)
            head = ("прекурсор" if s["depth"] == 0 else f"стъпка {s['depth']}: {_short_loss(s)}")
            st.markdown(f"**{head}**  \n{ion_label(s) if s['depth'] else ADDUCT} · "
                        f"**{s['mz']:.4f}** {'✔' if seen and s['depth'] else ''}")
            svg_block(_mol_svg(s["smiles"], 240, 180))
            if s["depth"]:
                st.caption(s["desc"])
            else:
                st.caption(s.get("desc", ""))


def node_card(nodes, key, exp_mz, tag):
    n = nodes[key]
    kept = set(n["kept"])
    lost = set(range(MOL.GetNumAtoms())) - kept
    v1, v2 = st.columns([3, 2])
    with v1:
        svg_block(F.draw_svg(MOL, 600, 400, highlight_atoms=kept,
                             highlight_bonds=F.fragment_bonds(MOL, kept),
                             lost_atoms=lost, cut_bonds=_cut_bonds_for(kept)))
        st.caption("🔵 остава в йона · 🟠 отцепва се (сумарно от прекурсора) · 🔴 разкъсани връзки")
    with v2:
        svg_block(_mol_svg(key, 330, 230))
        tl = F.fmt_formula(n["total_loss"]) if n.get("total_loss") else ""
        st.markdown(f"**{ion_label(n)}** · {ion_formula(n)}  \n"
                    f"теор. **{n['mz']:.5f}** · {stars(n['score'])}  \n"
                    f"Последна стъпка: _{n['desc']}_  \n"
                    f"Отцепва се: **{', '.join(f for _, f in n['neutrals'])}**"
                    + (f" ({n['loss_name']})" if n.get("loss_name") else "")
                    + (f"  \nОбщо от прекурсора: **−{tl}**" if tl else ""))
        for nsmi, nf in n["neutrals"][:2]:
            s_ = _mol_svg(nsmi, 220, 140)
            if s_:
                st.caption(f"Неутрална молекула {nf}:")
                svg_block(s_)
        h1, h2, h3 = st.columns([2, 2, 1])
        exp = h1.number_input("Експериментално m/z", 0.0, 5000.0, float(exp_mz or 0.0),
                              format="%.4f", key=f"fsw_{tag}_exp_{abs(hash(key)) % 10**9}")
        if exp > 0:
            e_ = F.ppm(n["mz"], exp)
            (h2.success if abs(e_) <= TOL else h2.warning)(f"{e_:+.2f} ppm")
        if h3.button("➕", key=f"fsb_{tag}_add_{abs(hash(key)) % 10**9}", help="Добави в таблицата"):
            add_to_table(ion_label(n), n["counts"], Z, exp or None, path_text(nodes, key), key)
            st.rerun()


def product_card(p, tag, source):
    ee = p["rad"] == 0 and p["rule"] in FE.EE_RULES
    lab = p.get("label") or ""
    nl = {"counts": p["counts"], "rad": p["rad"], "label": lab}
    with st.container(border=True):
        g1, g2, g3 = st.columns([1.3, 1.0, 1.8])
        with g1:
            svg_block(_mol_svg(p["smiles"], 280, 200))
            st.caption("йон")
        with g2:
            for nsmi, nf in p["neutrals"][:2]:
                svg_block(_mol_svg(nsmi, 200, 140))
            st.caption("неутрална частица")
        with g3:
            st.markdown(
                f"{'🟢' if ee else '🟣 радикал ·'} **{ion_label(nl)}** · {ion_formula(nl)}  \n"
                f"теор. **{p['mz']:.5f}** · {stars(p['score'])}  \n"
                f"Отцепва се: **{p['loss']}**" + (f" — {p['loss_name']}" if p['loss_name'] else "")
                + f"  \nМеханизъм: _{p['desc']}_  \nЗаряд в прекурсора: {p['site']}")
            h1, h2, h3 = st.columns([2, 1.4, 0.8])
            nb = F.nearest_peak(p["mz"], PEAKS, 50) if PEAKS is not None else None
            exp = h1.number_input("Експ. m/z", 0.0, 5000.0, float(nb["mz"]) if nb else 0.0,
                                  format="%.4f", key=f"fsw_{tag}_{abs(hash(p['smiles'])) % 10**9}")
            if exp > 0:
                e_ = F.ppm(p["mz"], exp)
                (h2.success if abs(e_) <= TOL else h2.warning)(f"{e_:+.2f} ppm")
            elif PEAKS is not None:
                h2.caption("няма пик")
            if h3.button("➕", key=f"fsb_{tag}_{abs(hash(p['smiles'])) % 10**9}",
                         help="Добави в таблицата"):
                add_to_table(ion_label(nl), p["counts"], Z, exp or None, source, p["smiles"])
                st.rerun()


# ----------------------------------------------------------------- страничен панел
with st.sidebar:
    st.markdown("### ✂️ Фрагментно студио")
    with st.expander("⚡ Йонизация", expanded=True):
        pol_lbl = st.radio("Полярност", ["Негативна (−)", "Позитивна (+)"], key="fsw_pol",
                           horizontal=True)
        POL = "-" if pol_lbl.startswith("Негатив") else "+"
        _ad_opts = F.NEG_ADDUCTS if POL == "-" else F.POS_ADDUCTS
        if st.session_state.get("fsw_adduct") not in _ad_opts:
            st.session_state["fsw_adduct"] = _ad_opts[0]
        ADDUCT = st.selectbox("Прекурсорен йон", _ad_opts, key="fsw_adduct")
        Z = -1 if POL == "-" else 1
    with st.expander("🎯 Точност", expanded=True):
        TOL = st.number_input("Толеранс (ppm)", 0.5, 50.0, 5.0, 0.5, key="fsw_tol")
        MINREL = st.number_input("Мин. интензитет на пик (%)", 0.0, 50.0, 1.0, 0.5,
                                 key="fsw_minrel")
    with st.expander("✂️ Фрагментиране", expanded=False):
        DEPTH = st.slider("Брой последователни стъпки (MSⁿ дълбочина)", 1, 3, 2, key="fsw_depth",
                          help="1 = само първичните фрагменти; 2–3 = и вторичните (напр. "
                               "−рамноза → −глюкоза → RDA). По-голямата дълбочина е по-бавна.")
        BEAM = st.slider("Ширина на търсенето (йони на стъпка)", 10, 80, 40, 5, key="fsw_beam")
        ALLOWCC = st.checkbox("Разкъсвай и C–C връзки (с H-пренос)", value=False, key="fsw_cc",
                              help="C–C разкъсванията извън пръстени са по-редки при ESI-CID; "
                                   "включи за алкилови вериги, аминокиселини и др.")
        MINMASS = st.number_input("Мин. m/z на фрагментен йон", 10.0, 500.0, 40.0, 5.0,
                                  key="fsw_minmass")
    st.caption("Всеки фрагмент е реална структура: йон със заряд на конкретен атом + неутрална "
               "молекула. Четноелектронните (хетеролитични) пътища са основните; радикалови само "
               "при OCH3 (−CH3•) и арил-O-гликозиди ([Y0−H]⁻•).")

# ----------------------------------------------------------------- текущо състояние
MOL = F.mol_from_smiles(st.session_state["_fs_smiles"]) if st.session_state["_fs_smiles"] else None
INFO = F.mol_info(MOL) if MOL is not None else None
PEAKS = st.session_state["_fs_peaks"]
PREC_ION = PREC_MZ = None
if INFO:
    PREC_ION, PREC_MZ, _z = F.precursor_ion(INFO["counts"], ADDUCT, INFO["charge"])

st.markdown("### ✂️ Фрагментно студио — анализ на фрагментните йони")
m1, m2, m3, m4, m5 = st.columns([2.2, 1.4, 1.6, 1.2, 1])
m1.metric("Структура", (st.session_state["_fs_name"] or INFO["formula"])[:34] if INFO else "—",
          INFO["formula"] if INFO and st.session_state["_fs_name"] else None,
          delta_color="off")
m2.metric(f"Прекурсор {ADDUCT} (теор.)", f"{PREC_MZ:.4f}" if PREC_MZ else "—")
_pexp = st.session_state.get("fsw_prec_exp")
m3.metric("Прекурсор (експ.)", f"{_pexp:.4f}" if _pexp else "—",
          f"{F.ppm(PREC_MZ, _pexp):+.2f} ppm" if (_pexp and PREC_MZ) else None, delta_color="off")
m4.metric("Пикове", len(PEAKS) if PEAKS is not None else "—")
m5.metric("В таблицата", len(st.session_state["_fs_table"]))

T1, T2, TP, T3, T4, T5 = st.tabs(["✏️ 1 · Структура", "📈 2 · Спектър", "🌐 3 · PubChem спектри",
                                  "➖ 4 · Неутрални загуби", "✂️ 5 · Фрагментиране",
                                  "📋 6 · Таблица и схема"])

# ================================================================== 1. СТРУКТУРА
with T1:
    o1, o2, o3, o4 = st.columns(4)
    with o1:
        st.markdown("**Бърз избор** (смокиня)")
        quick = st.selectbox("Съединение", ["—"] + list(F.COMMON_COMPOUNDS), key="fsw_quick",
                             label_visibility="collapsed")
        if st.button("Зареди", key="fsb_quick", disabled=quick == "—", **WIDE):
            set_structure(F.COMMON_COMPOUNDS[quick], quick)
            st.rerun()
    with o2:
        st.markdown("**SMILES**")
        smi_in = st.text_input("SMILES", key="fsw_smiles_txt", label_visibility="collapsed",
                               placeholder="O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12")
        if st.button("Приложи SMILES", key="fsb_smiles", disabled=not smi_in, **WIDE):
            if set_structure(smi_in, ""):
                st.rerun()
    with o3:
        st.markdown("**PubChem** (по име)")
        pc_name = st.text_input("Име", key="fsw_pc_name", label_visibility="collapsed",
                                placeholder="rutin, bergapten, chlorogenic acid")
        if st.button("Търси в PubChem", key="fsb_pubchem", disabled=not pc_name, **WIDE):
            try:
                with st.spinner("PubChem…"):
                    res = F.pubchem_lookup(pc_name)
                if res and set_structure(res["smiles"], res["name"]):
                    st.toast(f"PubChem CID {res['cid']}: {res['formula']}")
                    st.rerun()
                elif not res:
                    st.warning("Няма намерено съединение с това име.")
            except Exception as e:
                st.error(str(e))
    with o4:
        st.markdown("**ChemDraw** (.mol / .sdf)")
        molf = st.file_uploader("mol/sdf", type=["mol", "sdf"], key="fsu_mol",
                                label_visibility="collapsed",
                                help="В ChemDraw: File → Save As → MDL Molfile (.mol)")
        if molf is not None and st.button("Зареди .mol", key="fsb_mol", **WIDE):
            txt = molf.getvalue().decode("utf-8", errors="ignore")
            mm = F.Chem.MolFromMolBlock(txt.split("$$$$")[0])
            if mm is None:
                st.error("Файлът не може да бъде прочетен.")
            elif set_structure(F.Chem.MolToSmiles(mm), os.path.splitext(molf.name)[0]):
                st.rerun()

    # --- от HRMS анализатора (същата сесия или файлът за предаване) ---
    _cand = hrms_candidate()
    if _cand:
        h1, h2 = st.columns([4, 1.4])
        h1.info(f"📥 HRMS анализаторът предлага: **{_cand['name']}** ({_cand['formula']}) · "
                f"{_cand['where']}")
        if h2.button("Вземи структурата (PubChem)", key="fsb_hr_pc", **WIDE):
            try:
                with st.spinner("PubChem…"):
                    res = F.pubchem_lookup(_cand["name"])
                if res:
                    if res["formula"] and res["formula"] != _cand["formula"]:
                        st.warning(f"PubChem върна {res['formula']}, а кандидатът е "
                                   f"{_cand['formula']} — провери структурата.")
                    set_structure(res["smiles"], _cand["name"])
                    st.rerun()
                else:
                    st.warning("PubChem не намери това име — начертай структурата.")
            except Exception as e:
                st.error(str(e))

    if KETCHER:
        with st.expander("✏️ Редактор — начертай или промени структурата (после натисни **Apply**)",
                         expanded=MOL is None):
            drawn = st_ketcher(st.session_state["_fs_smiles"], height=520,
                               key=f"fs_ketcher_{st.session_state['_fs_kver']}")
            if drawn and drawn != st.session_state["_fs_smiles"]:
                m_d = F.mol_from_smiles(drawn)
                if m_d is not None and F.Chem.MolToSmiles(m_d) != st.session_state["_fs_smiles"]:
                    set_structure(drawn, "начертана структура", bump=False)
                    st.rerun()
    else:
        st.info("Редакторът за рисуване (streamlit-ketcher) не е инсталиран — използвай "
                "SMILES, .mol файл или бързия избор.")
    st.session_state.setdefault("fsw_name_edit", st.session_state["_fs_name"])
    st.text_input("Име на съединението (за таблицата и схемата)", key="fsw_name_edit",
                  on_change=lambda: st.session_state.update(
                      _fs_name=st.session_state["fsw_name_edit"]))

    if MOL is not None:
        st.divider()
        d1, d2 = st.columns([3, 2])
        with d1:
            show_idx = st.checkbox("Номера на атомите", value=False, key="fsw_show_idx")
            svg_block(F.draw_svg(MOL, 620, 420, atom_idx=show_idx))
            st.caption(st.session_state["_fs_name"] or INFO["formula"])
        with d2:
            st.markdown(f"**Брутна формула:** {INFO['formula']}  \n"
                        f"**Моноизотопна маса:** {INFO['mass']:.5f} Da  \n"
                        f"**DBE:** {INFO['rdbe']:g} · **тежки атоми:** {INFO['heavy_atoms']}")
            st.markdown(f"**Прекурсор {ADDUCT}:** {F.fmt_formula(PREC_ION)} · "
                        f"**{PREC_MZ:.5f}**")
            st.dataframe(F.adduct_table(INFO["counts"], POL), hide_index=True, **WIDE)
            st.code(INFO["smiles"], language=None)

# ================================================================== 2. СПЕКТЪР
with T2:
    src = st.radio("Източник:", ["📄 Файл (TXT / CSV / mzML)", "📋 Постави списък",
                                 "📥 От HRMS анализатора"], horizontal=True, key="fsw_src")
    if src.startswith("📄"):
        up = st.file_uploader("Спектър: TXT/CSV (m/z + интензитет), таблица/Excel, изнесени от "
                              "HRMS анализатора (напр. картата на загубите), или .mzML",
                              type=["txt", "csv", "tsv", "xlsx", "mzml"], key="fsu_spec")
        if up is not None and up.name.lower().endswith(".mzml"):
            try:
                import lcms_reader as L
                tmp = os.path.join(L.DEFAULT_CACHE_DIR, "uploads")
                os.makedirs(tmp, exist_ok=True)
                pth = os.path.join(tmp, os.path.basename(up.name))
                with open(pth, "wb") as fh:
                    fh.write(up.getbuffer())
                run = L.open_run(pth)
                idx2 = run.scan_indices(2)
                if len(idx2) == 0:
                    st.warning("В този файл няма MS/MS сканове.")
                else:
                    near = PREC_MZ or 0
                    order = sorted(idx2, key=lambda i: (abs(run.prec[i] - near) if near else 0,
                                                        run.rt[i]))
                    sc = st.selectbox(f"MS/MS скан ({len(idx2)})", order[:500], key="fsw_scan",
                                      format_func=lambda i: f"прекурсор {run.prec[i]:.4f} · "
                                                            f"RT {run.rt[i]:.2f} мин · скан {i}")
                    if st.button("Зареди скана", key="fsb_scan"):
                        mz, it = run.peaks(sc)
                        df = pd.DataFrame({"m/z": mz, "Rel. Abundance": it / it.max() * 100})
                        set_spectrum(df, f"{up.name} · MS/MS {run.prec[sc]:.4f} @ "
                                         f"{run.rt[sc]:.2f} мин", float(run.prec[sc]))
                        st.rerun()
            except Exception as e:
                st.error(f"mzML не може да бъде прочетен: {e}")
        elif up is not None and st.button("Зареди спектъра", key="fsb_spec"):
            df, hint, note = F.read_peak_file(up.getvalue(), up.name)
            if df is None:
                st.error("Не са разчетени пикове — нужна е колона с m/z (и по желание "
                         "интензитет).")
            else:
                set_spectrum(df, up.name, hint)
                st.session_state["_fs_spec_note"] = note
                st.rerun()
    elif src.startswith("📋"):
        txt = st.text_area("По един пик на ред: m/z интензитет (или само m/z)", height=180,
                           key="fsw_paste", placeholder="609.1461 30\n301.0354 60\n300.0276 100")
        if st.button("Зареди списъка", key="fsb_paste", disabled=not txt.strip()):
            df = F.read_peak_text(txt)
            if df is None:
                st.error("Не са разчетени пикове.")
            else:
                set_spectrum(df, "поставен списък")
                st.rerun()
    else:
        hr = hrms_spectrum()
        if not hr:
            st.info("Не е намерен спектър от HRMS анализатора. Там отвори пик от LC-MS "
                    "таблицата („🔬 Отвори в пълния анализ“) или качи спектър в „🔬 Спектър и "
                    "идентификация“ — после натисни „🔄 Провери пак“. Работи и когато HRMS е "
                    "в друг раздел на браузъра или пуснат отделно на същия компютър.")
            st.button("🔄 Провери пак", key="fsb_hr_refresh")
        else:
            st.success(f"HRMS спектър: **{hr['label']}** · {hr['source']} · {len(hr['df'])} пика "
                       f"· {hr['where']}")
            if st.button("📥 Вземи този спектър", key="fsb_hr_spec"):
                set_spectrum(hr["df"], f"HRMS: {hr['label']}", hr.get("precursor"))
                st.rerun()

    PEAKS = st.session_state["_fs_peaks"]
    if PEAKS is not None:
        st.divider()
        st.markdown(f"**Спектър:** {st.session_state['_fs_spec_label']} · {len(PEAKS)} пика")
        if st.session_state.get("_fs_spec_note"):
            st.caption("ℹ️ " + st.session_state["_fs_spec_note"])
        # прекурсор: подсказка от източника -> най-близкия пик до теоретичния -> базовия
        hint = st.session_state["_fs_prec_hint"]
        if hint is None and PREC_MZ:
            nb = F.nearest_peak(PREC_MZ, PEAKS, 20)
            hint = nb["mz"] if nb else PREC_MZ
        if hint is None:
            hint = float(PEAKS["m/z"].max())
        e1, e2 = st.columns([1, 2])
        prec_exp = e1.number_input("Експериментален прекурсор m/z", 0.0, 5000.0, float(hint),
                                   format="%.4f", key="fsw_prec_exp")
        if PREC_MZ:
            err = F.ppm(PREC_MZ, prec_exp)
            (e2.success if abs(err) <= TOL else e2.error)(
                f"Теоретично {ADDUCT}: {PREC_MZ:.4f} · грешка **{err:+.2f} ppm**"
                + ("" if abs(err) <= TOL else " — провери структурата или адукта"))
        # графика
        auto = st.session_state["_fs_auto"]
        lbl_map = {}
        if auto is not None and not auto["match"].empty:
            for _, r in auto["match"].iterrows():
                lbl_map[round(r["m/z (експ.)"], 4)] = r["Формула на йона"]
        for row in st.session_state["_fs_table"]:
            if row.get("m/z експ."):
                lbl_map[round(row["m/z експ."], 4)] = row["Етикет"]
        fig = go.Figure()
        for mz, it in zip(PEAKS["m/z"], PEAKS["Rel. Abundance"]):
            lab = lbl_map.get(round(mz, 4))
            fig.add_trace(go.Scatter(x=[mz, mz], y=[0, it], mode="lines", showlegend=False,
                                     line=dict(color="#1c4fa1" if lab else "#adb5bd", width=1.8),
                                     hovertemplate=f"{mz:.4f} · {it:.1f}%"
                                                   + (f" · {lab}" if lab else "") + "<extra></extra>"))
        top = PEAKS.sort_values("Rel. Abundance", ascending=False).head(14)
        for mz, it in zip(top["m/z"], top["Rel. Abundance"]):
            lab = lbl_map.get(round(mz, 4))
            fig.add_annotation(x=mz, y=it, text=f"{mz:.4f}" + (f"<br>{lab}" if lab else ""),
                               showarrow=False, yshift=14, font=dict(size=10))
        fig.update_layout(height=360, margin=dict(t=20, b=40), xaxis_title="m/z",
                          yaxis_title="Отн. интензитет (%)", yaxis=dict(range=[0, 118]),
                          template="plotly_white")
        st.plotly_chart(fig, **WIDE)
        st.caption("Пиковете могат да се поправят или добавят ръчно в таблицата (например "
                   "експериментални маси от MestReNova).")
        edited = st.data_editor(PEAKS, num_rows="dynamic", hide_index=True, height=240, **WIDE,
                                key=f"fs_peaks_editor_{st.session_state['_fs_pver']}",
                                column_config={"m/z": st.column_config.NumberColumn(format="%.4f"),
                                               "Rel. Abundance": st.column_config.NumberColumn(
                                                   "Интензитет (%)", format="%.1f")})
        if st.button("💾 Запази промените в пиковете", key="fsb_peaks_save"):
            ed = edited.dropna().astype(float)
            ed = ed[ed["m/z"] > 0].sort_values("m/z")
            st.session_state["_fs_peaks"] = ed.reset_index(drop=True)
            st.session_state["_fs_auto"] = None
            st.session_state["_fs_pver"] += 1
            st.rerun()

PREC_EXP = st.session_state.get("fsw_prec_exp") or PREC_MZ

# ================================================================== 3. PUBCHEM СПЕКТРИ
with TP:
    st.caption("PubChem събира експериментални MS/MS спектри от MassBank, MoNA, GNPS, HMDB и др. "
               "(обикновено петте най-интензивни йона + прекурсор, адукт, енергия). Тук те се "
               "сравняват с твоя спектър — спектрално сходство (cosine) и огледална графика. "
               "Нужен е интернет.")
    q1, q2, q3 = st.columns([3, 2, 1.3])
    pc_q = q1.text_input("Съединение (празно = текущата структура)", key="fsw_pcs_name",
                         placeholder=st.session_state["_fs_name"] or "напр. rutin")
    same_pol = q2.checkbox(f"Само полярност {POL}", value=True, key="fsw_pcs_pol")
    if q3.button("🌐 Търси в PubChem", key="fsb_pcs", type="primary", **WIDE,
                 disabled=not (pc_q or st.session_state["_fs_smiles"])):
        try:
            with st.spinner("PubChem…"):
                cid = F.pubchem_cid(smiles=None if pc_q else st.session_state["_fs_smiles"],
                                    name=pc_q or st.session_state["_fs_name"] or None)
                recs = F.pubchem_ms_spectra(cid) if cid else []
            st.session_state["_fs_pc"] = {"cid": cid, "recs": recs,
                                          "query": pc_q or st.session_state["_fs_name"] or
                                          (INFO["formula"] if INFO else "")}
        except Exception as e:
            st.error(str(e))
    pcr = st.session_state.get("_fs_pc")
    if pcr:
        if not pcr["cid"]:
            st.warning("Съединението не е намерено в PubChem.")
        else:
            st.markdown(f"PubChem **CID {pcr['cid']}** · "
                        f"[отвори страницата](https://pubchem.ncbi.nlm.nih.gov/compound/"
                        f"{pcr['cid']}#section=Mass-Spectrometry)")
            recs = [r for r in pcr["recs"] if not same_pol or not r["polarity"] or r["polarity"] == POL]
            if not recs:
                st.info("PubChem няма MS/MS спектри за това съединение"
                        + (" при тази полярност." if pcr["recs"] else "."))
            else:
                PEAKS_ = st.session_state["_fs_peaks"]
                prec_ref = PREC_EXP or PREC_MZ
                rows, hits = [], []
                for r in recs:
                    sim = None
                    if PEAKS_ is not None and reflib is not None:
                        sim = reflib.spectral_similarity(
                            PEAKS_["m/z"].tolist(), PEAKS_["Rel. Abundance"].tolist(),
                            r["peaks"], r["precursor"] or prec_ref or 1e9, TOL)
                    hits.append(sim)
                    rows.append({
                        "Източник": r["source"], "ID": r["id"], "Тип": r["heading"],
                        "Адукт": r["adduct"] or "—", "Йонизация": r["polarity"] or "?",
                        "Прекурсор": r["precursor"],
                        "Δ прекурсор (ppm)": round(F.ppm(r["precursor"], prec_ref), 1)
                        if (r["precursor"] and prec_ref) else None,
                        "Енергия": r["energy"] or "—", "Инструмент": r["instrument"][:30] or "—",
                        "Пикове": len(r["peaks"]),
                        "Cosine": sim["cosine"] if sim else None,
                        "Съвпаднали": f"{sim['n_matched']}/{sim['n_ref']}" if sim else "—"})
                tbl_pc = pd.DataFrame(rows)
                order = tbl_pc.sort_values("Cosine", ascending=False, na_position="last").index
                tbl_pc = tbl_pc.loc[order].reset_index(drop=True)
                recs = [recs[i] for i in order]
                hits = [hits[i] for i in order]
                if PEAKS_ is None:
                    st.info("Зареди спектър (таб 2), за да се изчисли сходството.")
                elif hits and hits[0]:
                    b = hits[0]
                    msg = (f"Най-добро съвпадение: **{recs[0]['source']}** · cosine "
                           f"**{b['cosine']:.2f}** · {b['n_matched']}/{b['n_ref']} пика")
                    (st.success if b["cosine"] >= 0.7 else st.warning)(msg)
                st.dataframe(tbl_pc, hide_index=True, **WIDE,
                             height=min(420, 38 + 35 * len(tbl_pc)))
                opts = [f"{i + 1}. {r['source']} {r['id']} · {r['adduct'] or r['polarity']} · "
                        f"{len(r['peaks'])} пика" for i, r in enumerate(recs)]
                pick = opts.index(safe_select("Спектър за огледалната графика:", opts, "fsw_pcs_pick"))
                rec, sim = recs[pick], hits[pick]
                if PEAKS_ is not None and sim is not None and reflib is not None:
                    hit = {"entry": {"name": f"{rec['source']} {rec['id']}".strip(),
                                     "fragments": rec["peaks"]}, **sim}
                    fig = reflib.mirror_figure(PEAKS_["m/z"].tolist(),
                                               PEAKS_["Rel. Abundance"].tolist(), hit,
                                               title=f"Твоят спектър (горе) срещу PubChem / "
                                                     f"{rec['source']} (долу) · cosine "
                                                     f"{sim['cosine']:.2f}")
                    fig.update_layout(template="plotly_white")
                    st.plotly_chart(fig, **WIDE)
                st.caption("Референтни пикове: " + "; ".join(f"{m:.4f} ({i:g})" for m, i in rec["peaks"]))
                l1, l2 = st.columns(2)
                if rec.get("url"):
                    l1.link_button("🔗 Оригиналният запис", rec["url"])
                if reflib is not None and l2.button("💾 Запази като референтен спектър в HRMS "
                                                    "библиотеката", key="fsb_pcs_save"):
                    try:
                        reflib.ensure_template()
                        try:
                            cur = pd.read_excel(reflib.LIB_XLSX, sheet_name=0)
                        except Exception:
                            cur = pd.DataFrame(columns=reflib.COLUMNS)
                        add_ = rec["adduct"].replace(" ", "") if rec["adduct"] else ""
                        new = pd.DataFrame([[
                            st.session_state["_fs_name"] or pcr["query"] or f"CID {pcr['cid']}",
                            INFO["formula"] if INFO else "", "", rec["polarity"], add_,
                            rec["precursor"], None, reflib.fragments_to_text(rec["peaks"]), "не",
                            f"PubChem CID {pcr['cid']} · {rec['source']} {rec['id']}".strip(),
                            rec.get("url", "")]], columns=reflib.COLUMNS)
                        reflib.write_excel_library(pd.concat([reflib._map_columns(cur), new],
                                                             ignore_index=True))
                        st.success("Записан в library/reference_library.xlsx на HRMS анализатора.")
                    except Exception as e:
                        st.error(f"Не може да се запише: {e}")

# ================================================================== 4. ЗАГУБИ
with T3:
    PEAKS = st.session_state["_fs_peaks"]
    counts_for_loss = PREC_ION
    if counts_for_loss is None:
        mf = st.text_input("Няма структура — въведи брутната формула на прекурсорния ЙОН "
                           "(напр. C27H29O16 за [M−H]⁻ на рутин):", key="fsw_ionformula")
        counts_for_loss = F.parse_formula(mf) if mf else None
    if PEAKS is None or not counts_for_loss or not PREC_EXP:
        st.info("Нужни са спектър (таб 2) и структура (таб 1) или формула на прекурсора.")
    else:
        st.caption(f"Загуба = прекурсор ({PREC_EXP:.4f}) − пик. Формулата е подформула на "
                   f"прекурсора {F.fmt_formula(counts_for_loss)} (не може да се загуби атом, "
                   f"който молекулата няма); известните загуби са с име.")
        lt = F.loss_table(PEAKS, PREC_EXP, counts_for_loss, TOL, MINREL)
        if lt.empty:
            st.info("Няма пикове под прекурсора над прага на интензитет.")
        else:
            def _hl(row):
                c = "#e6f9ec" if row["Име"] not in ("—", "необяснена") else (
                    "#fce4e4" if row["Име"] == "необяснена" else "")
                return [f"background-color: {c}; color: #1e1e1e" if c else ""] * len(row)
            st.dataframe(lt.style.apply(_hl, axis=1).format(
                {"m/z (експ.)": "{:.4f}", "Загуба Δm": "{:.4f}", "Теор. загуба": "{:.4f}",
                 "Грешка (ppm)": "{:+.2f}", "Интензитет (%)": "{:.1f}"}, na_rep="—"),
                hide_index=True, **WIDE, height=min(480, 38 + 35 * len(lt)))
            pick = st.multiselect("Добави в таблицата (пик → йон):",
                                  [f"{r['m/z (експ.)']:.4f}  −{r['Формула на загубата']}"
                                   for _, r in lt.iterrows() if r["Формула на загубата"] != "—"],
                                  key="fsw_loss_pick")
            if st.button("➕ Добави избраните", key="fsb_loss_add", disabled=not pick):
                for p in pick:
                    mz_s, loss = p.split("  −")
                    ionc = F.add_counts(counts_for_loss, F.parse_formula(loss), -1)
                    add_to_table(nice_label(ionc), ionc, Z, float(mz_s), "неутрална загуба")
                st.rerun()
        with st.expander("🔗 Загуби между пиковете (по-тежък → по-лек)"):
            pw = F.pairwise_losses(PEAKS, counts_for_loss, TOL)
            if pw.empty:
                st.caption("Няма обясними разлики.")
            else:
                st.dataframe(pw, hide_index=True, **WIDE, height=min(420, 38 + 35 * len(pw)))

# ================================================================== 5. ФРАГМЕНТИРАНЕ
with T4:
    PEAKS = st.session_state["_fs_peaks"]
    if MOL is None:
        st.info("Първо зареди структура (таб 1).")
    elif FE is None:
        st.error("Двигателят за фрагментация не можа да се зареди.")
    else:
        B, L, A, C = st.tabs(["✂️ Режи с мишката", "🔁 От неутралните загуби",
                              "🌳 Автоматично (дърво MSⁿ)", "✏️ Начертай фрагмент"])
        with st.expander("ℹ️ Как работи двигателят (химична логика)", expanded=False):
            st.markdown(
                "- **Прекурсорът е истински йон.** При [M−H]⁻ се депротонира най-киселото място "
                "(COOH > фенол, спрегнат с C=O > фенол > енол > амид > алкохол); при [M+H]⁺ се "
                "протонира най-базичното (амин > пиридинов N > C=O > ацетален O > OH/етер). "
                "Разглеждат се няколко такива форми (протомери).\n"
                "- **Всяка стъпка е реакция с механизъм**, не просто „отрязан“ фрагмент:\n"
                "  - 1,2-елиминиране с H-пренос (захари → Y/Z йони, H2O, естери, амиди, NH3);\n"
                "  - индуктивно разкъсване към карбокатион / оксокарбениев йон (B йони) с "
                "1,2-хидриден преход към по-стабилен катион;\n"
                "  - ретро-Дилс–Алдер на всеки подходящ шестчленен пръстен;\n"
                "  - отделяне на CO (свиване на пръстена) и на CO2 (декарбоксилиране, лактони);\n"
                "  - разкъсване на захарния пръстен (^{i,j}X/A);\n"
                "  - радикалови пътища само там, където са известни: CH3• от OCH3/NCH3 и "
                "[Y0−H]⁻• при арил-O-гликозиди.\n"
                "- **Продуктите са реални структури**: йонът е със заряд на конкретен атом, "
                "неутралната частица е със затворена обвивка. Валентностите са проверени (RDKit). "
                "Алени, арини и други невъзможни структури се отхвърлят.\n"
                "- **Оценката ★** = априорна вероятност на реакцията × стабилност на заряда × "
                "дълбочина. Тя подрежда обясненията, но не е доказателство — потвърждава се със "
                "стандарт, MS³ или литература.")

        # ---------------------------------------------------------- дърво (общо за L и A)
        def _tree():
            pk = None
            if PEAKS is not None:
                pk = PEAKS[PEAKS["Rel. Abundance"] >= MINREL]["m/z"].to_numpy(float)
            key = (st.session_state["_fs_smiles"], ADDUCT, DEPTH, BEAM, ALLOWCC, TOL, MINREL,
                   MINMASS, st.session_state["_fs_pver"])
            if st.session_state.get("_fs_tree_key") != key:
                with st.spinner("Фрагментиране по механизми…"):
                    st.session_state["_fs_tree"] = FE.build_tree(
                        MOL, ADDUCT, pk, TOL, DEPTH, BEAM, ALLOWCC, MINMASS)
                st.session_state["_fs_tree_key"] = key
            return st.session_state["_fs_tree"]

        # ---------------------------------------------------------- автоматично
        with A:
            nodes, roots, note = _tree()
            if note:
                st.info(note)
            if not nodes:
                st.warning("Няма място за йонизация при този адукт.")
            else:
                n_ions = sum(1 for n in nodes.values() if n["depth"] > 0)
                if PEAKS is None:
                    st.info("Зареди спектър (таб 2), за да се съпоставят йоните с пиковете. "
                            "Долу е целият списък с теоретични фрагментни йони.")
                else:
                    pm = FE.match_peaks(nodes, PEAKS, TOL, MINREL, PREC_EXP)
                    tot = sum(v["int"] for v in pm.values()) or 1.0
                    expl = sum(v["int"] for v in pm.values() if v["cands"])
                    pk_n = len(pm)
                    ok_n = sum(1 for v in pm.values() if v["cands"])
                    c1, c2, c3, c4 = st.columns(4)
                    c1.metric("Протомери на прекурсора", len(roots))
                    c2.metric("Теоретични йони", n_ions)
                    c3.metric("Обяснени пикове", f"{ok_n} / {pk_n}")
                    c4.metric("Обяснен интензитет", f"{expl / tot * 100:.0f} %")
                    rows, auto_lbl = [], []
                    for mz, v in sorted(pm.items(), key=lambda t: -t[1]["int"]):
                        if v["cands"]:
                            n = nodes[v["cands"][0]]
                            rows.append({"m/z (експ.)": mz, "Интензитет (%)": v["int"],
                                         "Йон": ion_label(n), "Формула": ion_formula(n),
                                         "m/z (теор.)": n["mz"], "Грешка (ppm)": F.ppm(n["mz"], mz),
                                         "Път": path_text(nodes, n["smiles"]),
                                         "Механизъм (последна стъпка)": FE.RULE_NAME.get(n["rule"], n["rule"]),
                                         "★": stars(n["score"]), "Алтернативи": len(v["cands"]) - 1})
                            auto_lbl.append({"m/z (експ.)": mz, "Формула на йона": ion_label(n)})
                        else:
                            rows.append({"m/z (експ.)": mz, "Интензитет (%)": v["int"], "Йон": "необяснен",
                                         "Формула": "", "m/z (теор.)": None, "Грешка (ppm)": None,
                                         "Път": "", "Механизъм (последна стъпка)": "", "★": "",
                                         "Алтернативи": 0})
                    st.session_state["_fs_auto"] = {"match": pd.DataFrame(
                        auto_lbl, columns=["m/z (експ.)", "Формула на йона"])}
                    adf = pd.DataFrame(rows)
                    if adf.empty:
                        st.info("Няма пикове над прага (освен прекурсора).")
                    else:
                        def _hl(row):
                            c = "#fce4e4" if row["Йон"] == "необяснен" else ""
                            return [f"background-color: {c}; color: #1e1e1e" if c else ""] * len(row)
                        st.dataframe(adf.style.apply(_hl, axis=1).format(
                            {"m/z (експ.)": "{:.4f}", "m/z (теор.)": "{:.4f}", "Грешка (ppm)": "{:+.2f}",
                             "Интензитет (%)": "{:.1f}"}, na_rep="—"),
                            hide_index=True, **WIDE, height=min(440, 38 + 35 * len(adf)))
                        if ok_n < pk_n:
                            st.caption("🔴 Необяснените пикове не се получават с правилата до "
                                       f"дълбочина {DEPTH}: увеличи дълбочината, включи C–C "
                                       "разкъсванията, провери за примес/съвместно елуиране или "
                                       "начертай фрагмента ръчно (подтаб „Начертай фрагмент“).")
                        good = [(mz, v) for mz, v in sorted(pm.items(), key=lambda t: -t[1]["int"])
                                if v["cands"]]
                        if good:
                            po = [f"{mz:.4f} ({v['int']:.0f} %) · {ion_label(nodes[v['cands'][0]])}"
                                  for mz, v in good]
                            mz_sel, v_sel = good[po.index(safe_select("Пик:", po, "fsw_auto_pk"))]
                            co = [f"{ion_label(nodes[k])} · {ion_formula(nodes[k])} · {stars(nodes[k]['score'])}"
                                  f" · {path_text(nodes, k)}" for k in v_sel["cands"][:12]]
                            k_sel = v_sel["cands"][co.index(safe_select(
                                "Обяснение (подредени по вероятност):", co, f"fsw_auto_c_{mz_sel:.4f}"))]
                            node_card(nodes, k_sel, mz_sel, "auto")
                            if st.button("➕ Добави най-доброто обяснение за всеки пик в таблицата",
                                         key="fsb_auto_all"):
                                for mz, v in good:
                                    n = nodes[v["cands"][0]]
                                    add_to_table(ion_label(n), n["counts"], Z, mz,
                                                 path_text(nodes, n["smiles"]), n["smiles"])
                                st.rerun()
                with st.expander(f"🌳 Всички теоретични фрагментни йони ({n_ions})"):
                    allr = [{"m/z (теор.)": n["mz"], "Йон": ion_label(n), "Формула": ion_formula(n),
                             "Стъпка": n["depth"], "Път": path_text(nodes, k), "★": stars(n["score"]),
                             "SMILES": k}
                            for k, n in nodes.items() if n["depth"] > 0]
                    if allr:
                        st.dataframe(pd.DataFrame(allr).sort_values("m/z (теор.)", ascending=False)
                                     .style.format({"m/z (теор.)": "{:.4f}"}),
                                     hide_index=True, **WIDE, height=380)

        # ---------------------------------------------------------- от неутралните загуби
        with L:
            if PEAKS is None or PREC_ION is None or not PREC_EXP:
                st.info("Нужни са структура (таб 1) и спектър (таб 2).")
            else:
                nodes, roots, note = _tree()
                st.caption("За всеки пик: неутралната загуба от прекурсора и **по какъв път** се "
                           "получава — всяка стъпка е показана със структурата на междинния йон, "
                           "механизма и отцепената молекула. ✔ = междинният йон също е в спектъра "
                           "(подкрепя последователния път).")
                lt = F.loss_table(PEAKS, PREC_EXP, PREC_ION, TOL, MINREL)
                pm = FE.match_peaks(nodes, PEAKS, TOL, MINREL, PREC_EXP)
                rows = []
                for _, r in lt.iterrows():
                    mz = float(r["m/z (експ.)"])
                    v = pm.get(mz, {"cands": []})
                    n = nodes[v["cands"][0]] if v["cands"] else None
                    rows.append({"m/z (експ.)": mz, "Интензитет (%)": r["Интензитет (%)"],
                                 "Загуба": r["Формула на загубата"], "Име": r["Име"],
                                 "Път": path_text(nodes, n["smiles"]) if n else "—",
                                 "Йон": ion_label(n) if n else "—",
                                 "★": stars(n["score"]) if n else "",
                                 "Структурни обяснения": len(v["cands"])})
                sdf = pd.DataFrame(rows)
                if sdf.empty:
                    st.info("Няма пикове под прекурсора над прага на интензитет.")
                else:
                    st.dataframe(sdf.style.format({"m/z (експ.)": "{:.4f}", "Интензитет (%)": "{:.1f}"},
                                                  na_rep="—"),
                                 hide_index=True, **WIDE, height=min(380, 38 + 35 * len(sdf)))
                    with_ex = [r for r in rows if r["Структурни обяснения"]]
                    if not with_ex:
                        st.warning("Нито една загуба не се обяснява с механизмите до дълбочина "
                                   f"{DEPTH}. Увеличи дълбочината или включи C–C разкъсванията.")
                    else:
                        po = [f"{r['m/z (експ.)']:.4f}  −{r['Загуба']}"
                              + (f" ({r['Име']})" if r["Име"] not in ("—", "необяснена") else "")
                              for r in with_ex]
                        psel = with_ex[po.index(safe_select("Пик:", po, "fsw_loss_peak"))]
                        cands = pm[float(psel["m/z (експ.)"])]["cands"][:12]
                        co = [f"{ion_label(nodes[k])} · {stars(nodes[k]['score'])} · {path_text(nodes, k)}"
                              for k in cands]
                        k_sel = cands[co.index(safe_select("Път (подредени по вероятност):", co,
                                                           f"fsw_loss_c_{psel['m/z (експ.)']:.4f}"))]
                        path_view(nodes, k_sel)
                        node_card(nodes, k_sel, float(psel["m/z (експ.)"]), "loss")

        # ---------------------------------------------------------- рязане с мишката
        with B:
            _sig = f"{st.session_state['_fs_smiles']}|{st.session_state.get('_fs_cut_reset', 0)}"
            _hv = MOL.GetNumHeavyAtoms()
            cw, ch = 820, int(min(600, 300 + 7 * _hv))
            if st.session_state.get("_fs_cut_payload_sig") != (_sig, cw, ch):
                st.session_state["_fs_cut_payload"] = F.cutter_payload(MOL, cw, ch)
                st.session_state["_fs_cut_payload_sig"] = (_sig, cw, ch)
            _svg, _bdata = st.session_state["_fs_cut_payload"]
            cuts = []
            if _bond_cutter is not None:
                val = _bond_cutter(svg=_svg, bonds=_bdata, cut=[], width=cw, height=ch, sig=_sig,
                                   key="fs_cutter", default=None)
                if isinstance(val, dict) and val.get("sig") == _sig:
                    cuts = [int(c) for c in val.get("cuts", [])]
            with st.expander("…или избери връзките от списък (номерата са индексите на връзките)"):
                svg_block(F.draw_svg(MOL, 700, 440, bond_idx=True))
                cut_key = f"fsw_cut_{abs(hash(st.session_state['_fs_smiles'])) % 10**8}"
                cuts_list = st.multiselect(
                    "Връзки", list(range(MOL.GetNumBonds())), key=cut_key,
                    format_func=lambda b: f"{b}: " + _bdata[b]["label"] if b < len(_bdata) else str(b))
            cuts = sorted(set(cuts) | set(cuts_list))
            if not cuts:
                st.info("Прекарай мишката през една връзка (заместител, гликозидна, естерна връзка) "
                        "или през две връзки на пръстен (RDA, отделяне на CO, разкъсване на захар).")
            elif len(cuts) > 3:
                st.warning("Избери най-много 3 връзки наведнъж — по-сложното е последователност от "
                           "стъпки (виж подтаб „Автоматично“).")
            else:
                for w in F.bond_warnings(MOL, cuts):
                    st.warning("⚠️ " + w)
                ck = (st.session_state["_fs_smiles"], ADDUCT, tuple(cuts))
                if st.session_state.get("_fs_cutres_key") != ck:
                    st.session_state["_fs_cutres"] = FE.cut_selected(MOL, ADDUCT, cuts)
                    st.session_state["_fs_cutres_key"] = ck
                prods = st.session_state["_fs_cutres"]
                if FE.ADDUCT_NOTES.get(ADDUCT):
                    st.caption("ℹ️ " + FE.ADDUCT_NOTES[ADDUCT])
                if not prods:
                    st.warning(
                        "Това разкъсване не дава химически допустими продукти при CID: "
                        + ("връзката е в пръстен — разкъсай и втора връзка в същия пръстен."
                           if len(F.cut_bonds(MOL, cuts)) < 2 else
                           "няма H на съседен атом за H-пренос, няма място за заряда или "
                           "получените частици не могат да съществуват (алени, арини, "
                           "некомпенсирани валентности)."))
                else:
                    st.caption(f"{len(prods)} химически допустими продукта. 🟢 четноелектронни "
                               "(хетеролитични, основният път при ESI-CID) · 🟣 радикалови. "
                               "Във всеки продукт зарядът е на конкретен атом; неутралната частица е "
                               "със затворена обвивка.")
                    if any(p["rule"] == "E1_aryl" for p in prods[:3]):
                        st.info("💡 Разкъса се връзката арил–O. При гликозиди и арилови етери "
                                "по-лесно се къса съседната връзка O–C (откъм захарта/алкила) — "
                                "прекарай мишката през нея за типичните Y йони.")
                    for i, p in enumerate(prods[:10]):
                        product_card(p, f"cut{i}", f"рязане: връзки {', '.join(map(str, cuts))}")
                if st.button("↺ Изчисти рязането", key="fsb_cut_reset"):
                    st.session_state["_fs_cut_reset"] = st.session_state.get("_fs_cut_reset", 0) + 1
                    st.session_state.pop(cut_key, None)
                    st.rerun()

        # ---------------------------------------------------------- начертан фрагмент
        with C:
            st.caption("Начертай фрагмента такъв, какъвто си го представяш (или въведи SMILES / "
                       "формула) — програмата дава точната маса на йонните форми и грешката "
                       "спрямо експерименталното m/z. Ако SMILES вече е йон (със заряд), се "
                       "пресмята директно.")
            fsmi = ""
            if KETCHER:
                fsmi = st_ketcher("", height=380, key="fs_ketcher_frag") or ""
            c1, c2 = st.columns(2)
            fs_txt = c1.text_input("…или SMILES на фрагмента", key="fsw_frag_smiles")
            ff_txt = c2.text_input("…или брутна формула на неутралния фрагмент (напр. C7H4O4)",
                                   key="fsw_frag_formula")
            fcounts, fsrc, fq = None, "", 0
            if fs_txt or fsmi:
                fm = F.mol_from_smiles(fs_txt or fsmi)
                if fm is None:
                    st.error("Невалиден SMILES.")
                else:
                    fcounts = F.mol_info(fm)["counts"]
                    fq = F.Chem.GetFormalCharge(fm)
                    fsrc = F.Chem.MolToSmiles(fm)
                    svg_block(F.draw_svg(fm, 320, 220, legend=F.fmt_formula(fcounts)))
            elif ff_txt:
                fcounts = F.parse_formula(ff_txt)
            if fcounts and fq:
                mz = (F.mass_of(fcounts) - fq * F.E) / abs(fq)
                nb = F.nearest_peak(mz, PEAKS, 50) if PEAKS is not None else None
                k2, k3 = st.columns([3, 1])
                exp = k2.number_input("Експериментално m/z", 0.0, 5000.0,
                                      float(nb["mz"]) if nb else 0.0, format="%.4f",
                                      key=f"fsw_de_ion_{fsrc}")
                st.markdown(f"Йон **{F.fmt_formula(fcounts)}{'⁻' if fq < 0 else '⁺'}** · "
                            f"теор. **{mz:.5f}**"
                            + (f" · грешка **{F.ppm(mz, exp):+.2f} ppm**" if exp > 0 else ""))
                if k3.button("➕", key="fsb_dadd_ion", help="Добави в таблицата"):
                    add_to_table(nice_label(fcounts), fcounts, Z, exp or None, "начертан йон", fsrc)
                    st.rerun()
            elif fcounts:
                if PREC_ION and any(fcounts.get(e, 0) > PREC_ION.get(e, 0) for e in fcounts if e != "H"):
                    st.warning("Фрагментът съдържа атоми, които прекурсорът няма.")
                st.markdown(f"F = **{F.fmt_formula(fcounts)}** · неутрална маса "
                            f"**{F.mass_of(fcounts):.5f} Da**")
                vrs = F.ion_variants(fcounts, POL, (-2, 1))
                rows = []
                for v in vrs:
                    nb = F.nearest_peak(v["mz"], PEAKS, TOL) if PEAKS is not None else None
                    rows.append({"Йон": v["label"], "Формула": F.fmt_formula(v["ion_counts"]),
                                 "m/z теор.": round(v["mz"], 5), "EE/OE": "EE" if v["even"] else "OE",
                                 "Пик в спектъра": round(nb["mz"], 4) if nb else None,
                                 "Грешка (ppm)": round(nb["ppm"], 2) if nb else None})
                st.dataframe(pd.DataFrame(rows), hide_index=True, **WIDE)
                k1, k2, k3 = st.columns([2, 2, 1])
                _vo = [f"{v['label']} {v['mz']:.4f}" for v in vrs]
                with k1:
                    vi = _vo.index(safe_select(
                        "Йон", _vo, "fsw_dv",
                        next((i for i, v in enumerate(vrs) if v["dh"] == (-1 if POL == "-" else 1)), 0)))
                nb = F.nearest_peak(vrs[vi]["mz"], PEAKS, 50) if PEAKS is not None else None
                exp = k2.number_input("Експериментално m/z", 0.0, 5000.0,
                                      float(nb["mz"]) if nb else 0.0, format="%.4f",
                                      key=f"fsw_de_{vi}_{F.fmt_formula(fcounts)}")
                if exp > 0:
                    st.success(f"Теоретично {vrs[vi]['mz']:.5f} · експериментално {exp:.5f} · "
                               f"грешка **{F.ppm(vrs[vi]['mz'], exp):+.2f} ppm**")
                if k3.button("➕", key="fsb_dadd", help="Добави в таблицата"):
                    add_to_table(nice_label(vrs[vi]["ion_counts"]),
                                 vrs[vi]["ion_counts"], Z, exp or None, "начертан фрагмент", fsrc)
                    st.rerun()

# ================================================================== 5. ТАБЛИЦА И СХЕМА
with T5:
    tbl = st.session_state["_fs_table"]
    if not tbl:
        st.info("Таблицата е празна. Добавяй фрагменти от табове 4 и 5 (бутоните ➕).")
    else:
        df = pd.DataFrame(tbl)
        df["Грешка (ppm)"] = [round(F.ppm(t, e), 2) if (e and t) else None
                              for t, e in zip(df["m/z теор."], df["m/z експ."])]
        df["Загуба от прекурсора"] = [
            (lambda d: F.fmt_formula(d) if d and all(v > 0 for v in d.values()) else "—")(
                F.add_counts(PREC_ION, F.parse_formula(f), -1)) if PREC_ION else "—"
            for f in df["Формула на йона"]]
        st.caption("Експерименталните m/z и етикетите се редактират направо в таблицата; "
                   "грешката се преизчислява. Ред се трие с отметката отляво и Delete.")
        ed = st.data_editor(
            df.sort_values("m/z теор.", ascending=False).reset_index(drop=True), hide_index=True,
            num_rows="dynamic",
            **WIDE, key=f"fs_table_editor_{st.session_state['_fs_tver']}",
            disabled=["Формула на йона", "Заряд", "m/z теор.", "Грешка (ppm)",
                      "Загуба от прекурсора"],
            column_config={"m/z теор.": st.column_config.NumberColumn(format="%.5f"),
                           "m/z експ.": st.column_config.NumberColumn(format="%.5f"),
                           "Грешка (ppm)": st.column_config.NumberColumn(format="%+.2f"),
                           "SMILES": st.column_config.TextColumn(width="small")})
        b1, b2, b3 = st.columns(3)
        if b1.button("💾 Запази промените", key="fsb_tbl_save", type="primary"):
            keep = ["Етикет", "Формула на йона", "Заряд", "m/z теор.", "m/z експ.",
                    "Произход", "SMILES"]
            st.session_state["_fs_table"] = ed[keep].dropna(subset=["Формула на йона"]).to_dict("records")
            st.session_state["_fs_tver"] += 1
            st.rerun()
        if b2.button("🗑️ Изчисти таблицата", key="fsb_tbl_clear"):
            st.session_state["_fs_table"] = []
            st.session_state["_fs_tver"] += 1
            st.rerun()
        # износ
        sheets = {"Fragmenti": ed}
        if st.session_state["_fs_peaks"] is not None:
            sheets["Spektar"] = st.session_state["_fs_peaks"]
            if PREC_ION and PREC_EXP:
                sheets["Zagubi"] = F.loss_table(st.session_state["_fs_peaks"], PREC_EXP, PREC_ION,
                                                TOL, MINREL)
        meta = pd.DataFrame({"Параметър": ["Съединение", "SMILES", "Формула", "Прекурсор",
                                           "m/z теор.", "m/z експ.", "Толеранс (ppm)", "Спектър"],
                             "Стойност": [st.session_state["_fs_name"], st.session_state["_fs_smiles"],
                                          INFO["formula"] if INFO else "", ADDUCT,
                                          round(PREC_MZ, 5) if PREC_MZ else "",
                                          round(PREC_EXP, 5) if PREC_EXP else "", TOL,
                                          st.session_state["_fs_spec_label"]]})
        sheets["Parametri"] = meta
        buf = io.BytesIO()
        with pd.ExcelWriter(buf, engine="openpyxl") as w:
            for n, d in sheets.items():
                if d is not None and not d.empty:
                    d.to_excel(w, sheet_name=n, index=False)
        b3.download_button("⬇️ Excel (фрагменти, загуби, спектър)", buf.getvalue(),
                           file_name=f"fragmenti_{(st.session_state['_fs_name'] or 'struktura')[:30]}.xlsx",
                           mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")

        st.markdown("#### 🧬 Фрагментационна схема")
        items = []
        if MOL is not None:
            items.append((MOL, f"{st.session_state['_fs_name'] or INFO['formula']}\n"
                               f"{ADDUCT} {PREC_EXP or PREC_MZ:.4f}"))
        for _, r in ed.sort_values("m/z теор.", ascending=False).iterrows():
            m_r = F.mol_from_smiles(r["SMILES"]) if isinstance(r["SMILES"], str) and r["SMILES"] else None
            if m_r is None:
                continue
            e_ = f"{r['m/z експ.']:.4f} ({r['Грешка (ppm)']:+.1f} ppm)" if pd.notna(r["m/z експ."]) \
                and pd.notna(r["Грешка (ppm)"]) else f"{r['m/z теор.']:.4f}"
            lossf = r["Загуба от прекурсора"]
            items.append((m_r, f"{r['Етикет']}\n{e_}"
                               + (f"\nзагуба −{lossf}" if lossf != "—" and lossf not in str(r["Етикет"]) else "")))
        if len(items) > 1:
            per_row = st.slider("Структури на ред", 2, 6, 4, key="fsw_grid_n")
            svg = F.grid_svg(items, per_row, (280, 230))
            svg_block(svg)
            st.download_button("⬇️ Схемата като SVG (отваря се в ChemDraw / Inkscape / Word)",
                               svg.encode("utf-8"), file_name="fragmentacionna_shema.svg",
                               mime="image/svg+xml")
        else:
            st.caption("Схемата показва фрагментите, за които има структура (добавени от "
                       "автоматичното или ръчното фрагментиране, или начертани).")
