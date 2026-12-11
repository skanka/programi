# -*- coding: utf-8 -*-
"""
theoretical_ms.py
==================
Прогноза на ОПРОСТЕН теоретичен масспектър от химична структура (SMILES).

Принцип (евристичен, не ML-базиран):
1. Разчита структурата чрез RDKit.
2. Разгражда молекулата по всяка АЦИКЛИЧНА единична връзка (връзки в пръстени
   НЕ се чупят, защото ароматни/захарни пръстени рядко се разпадат директно
   в MS/MS при ниска до средна енергия на сблъсък). Всеки "отворен" край се
   капва с водороден атом.
3. За всеки получен фрагмент се изчислява точна (моноизотопна) маса и се
   генерира съответният йон (m/z) за избрания режим на йонизация.
4. Относителният интензитет е ГРУБА евристика (по-голям фрагмент = по-близо
   до прекурсора = условно по-интензивен), НЕ реална физична симулация.

Това НЕ замества истински софтуер за in-silico фрагментация
(CFM-ID, MS-FINDER, Mass Frontier) или реален MS/MS експеримент — служи
единствено като ориентировъчен инструмент за планиране/сверка.
"""

try:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors, Descriptors
    RDKIT_AVAILABLE = True
except ImportError:
    RDKIT_AVAILABLE = False

from polyphenol_db import MASS_ELECTRON, MASS_PROTON  # единствен източник на тези константи

# ==========================================================
# ЛИТЕРАТУРНО ДОКУМЕНТИРАНА RDA (RETRO-DIELS-ALDER) ФРАГМЕНТАЦИЯ
# на C-пръстена на флавоноиди — номенклатура на Domon & Costello (1988),
# адаптирана за флавоноиди от Ma Y.L. et al. (Rapid Commun. Mass Spectrom.
# 1997). КЛАС-СПЕЦИФИЧНИТЕ бонд-двойки за всеки подклас флавоноиди са
# систематизирани от ТРИ отделни литературни източника:
#   [1] "Mass Spectrometry for the Structural Elucidation of Flavonoids",
#       Current Bioactive Compounds, 2012, Vol. 8, No. 3 (RDA на флавони/
#       флавоноли в позитивен И негативен режим, вкл. 6-хидроксилутеолин).
#   [2] Hagazy K., Mulata H.N. "Structural Characterization of Flavonoids",
#       Research & Reviews: A J. of Pharmacology, 2016, 6(3) — систематична
#       таблица на C-пръстенните бонд-двойки ПО ПОДКЛАС (виж по-долу).
#   [3] Preprints.org, doi:10.20944/preprints202410.1367.v1 (2024) —
#       детайлни схеми за рамнетин/изорамнетин/кемпферол/физетин/хризин/
#       даидзеин, вкл. загуба на CH3•/CH4 и необичайна загуба на C3O2.
#
# КЛЮЧОВА КОРЕКЦИЯ (юли 2026): предишната версия прилагаше ЕДНИ И СЪЩИ
# бонд-двойки (0,2 / 1,3 / 0,4) към всички флавоноидни ядра, включително
# флаван-3-оли (катехин/епикатехин). Според [2], флаванолите имат СЪВСЕМ
# различен и специфичен набор от бонд-двойки (1,2 / 1,3 / 1,4), а
# флаванoните — също различен (1,3 / 1,4), различен от флавоните/
# флавонолите (0,2 / 1,3 / 0,4). Изофлавоните допълнително имат
# характерни ПОСЛЕДОВАТЕЛНИ загуби на CO/CO2 (до 3×CO), нетипични за
# другите класове. Сега всеки клас се разпознава structурно (SMARTS) и
# получава своя коректен набор от правила.
#
# Номериране на C-пръстена (хромон-4-он ядро или негов флаван-3-ол аналог):
#   O1–C2–C3–C4–C4a=...=C8a–O1  (връзки означени 0,1,2,3,4)
#   бонд 0 = C8a–O1, бонд 1 = O1–C2, бонд 2 = C2–C3,
#   бонд 3 = C3–C4,  бонд 4 = C4–C4a
# ==========================================================

_BOND_ROLE_PAIRS = {
    "0": ("C8a", "O1"),
    "1": ("O1", "C2"),
    "2": ("C2", "C3"),
    "3": ("C3", "C4"),
    "4": ("C4", "C4a"),
}

# Ред на проверка: от най-специфични към най-общи ядра (важно за
# правилно разграничаване на дихидрофлавонол от флаванон и т.н.)
_FLAVONOID_CORE_PATTERNS = [
    # (клас, SMARTS, atom_roles по индекс в match, RDA бонд-двойки, литературен източник)
    ("Флаван-3-ол (катехин-тип)", "C1C(O)C(-c2ccccc2)Oc3ccccc31",
     {"C4": 0, "C3": 1, "C2": 2, "O1": 3, "C8a": 4, "C4a": 9},
     ["1,2", "1,3", "1,4"], "Hagazy & Mulata 2016"),

    ("Дихидрофлавонол (флаванонол)", "O=C1C(O)C(-c2ccccc2)Oc3ccccc31",
     {"C4": 1, "C3": 2, "C2": 3, "O1": 4, "C8a": 5, "C4a": 10},
     ["0,2", "1,4"], "Hagazy & Mulata 2016"),

    ("Флаванон", "O=C1CC(-c2ccccc2)Oc3ccccc31",
     {"C4": 1, "C3": 2, "C2": 3, "O1": 4, "C8a": 5, "C4a": 10},
     ["1,3", "1,4"], "Hagazy & Mulata 2016"),

    ("Изофлавон", "O=C1C(-c2ccccc2)=COc3ccccc31",
     {"C4": 1, "C3": 2, "C2": 3, "O1": 4, "C8a": 5, "C4a": 10},
     ["0,3", "0,4", "1,3"], "Hagazy & Mulata 2016 / Current Bioactive Compounds 2012"),

    ("Флавон/Флавонол", "O=C1C=C(-c2ccccc2)Oc3ccccc31",
     {"C4": 1, "C3": 2, "C2": 3, "O1": 4, "C8a": 5, "C4a": 10},
     ["1,3", "0,2", "0,4"], "Current Bioactive Compounds 2012 / Hagazy & Mulata 2016"),
]

# Допълнителни последователни загуби, специфични за изофлавони
# (документирано: CO, CO2, 2×CO, CO+CO2, 3×CO — Hagazy & Mulata 2016)
_ISOFLAVONE_SEQUENTIAL_LOSSES = [
    (27.9949, "-CO"), (43.9898, "-CO2"), (55.9898, "-2CO"),
    (71.9847, "-CO-CO2"), (83.9847, "-3CO"),
]
# Последователни загуби за флавоноли: дехидратация + 2×CO (Hagazy & Mulata 2016)
_FLAVONOL_SEQUENTIAL_LOSSES = [
    (18.0106, "-H2O"), (46.0055, "-H2O-CO"), (74.0004, "-H2O-2CO"),
]
_FLAVONOL_3OH_SMARTS = "O=C1C(O)=C(-c2ccccc2)Oc3ccccc31"

# Литературно документирани загуби, специфични за функционални групи
# (виж коментарите за източник до всяко правило)
FUNCTIONAL_GROUP_LOSSES = [
    # (SMARTS за детекция, [(маса на загубата, етикет, коментар)])
    ("[c][OX2H0][CH3]", [
        (15.0235, "-CH3•", "радикална загуба на метил от метоксилна група (документирано за рамнетин/изорамнетин)"),
        (16.0313, "-CH4", "загуба на метан от метоксилна група (специфично за някои флаванoли, конкурентен път на -CH3•)"),
    ]),
    ("[CX3](=O)[OX2H1]", [
        (43.9898, "-CO2", "декарбоксилиране на карбоксилна група"),
        (46.0055, "-HCOOH", "загуба на мравчена киселина (карбоксилна група)"),
    ]),
    ("[c;R]([OX2H1])[c;R]([OX2H1])", [
        (27.9949, "-CO", "загуба на CO от орто-дихидроксилирана (катехолна) B/A-пръстенна структура"),
    ]),
]
_GENERIC_WATER_LOSS = (18.0106, "-H2O", "дехидратация (общо за хидроксилирани флавоноиди)")
_RING_CONTRACTION_LOSS = (67.9898, "-C3O2", "необичайна загуба на въглероден субоксид чрез свиване на пръстена (докум. за флавони, напр. хризин)")


def parse_smiles(smiles):
    """Връща {formula, exact_mass, n_atoms} или None ако SMILES е невалиден/RDKit липсва."""
    if not RDKIT_AVAILABLE:
        return None
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    formula = rdMolDescriptors.CalcMolFormula(mol)
    exact_mass = Descriptors.ExactMolWt(mol)
    return {"formula": formula, "exact_mass": exact_mass, "n_atoms": mol.GetNumAtoms(), "mol": mol}


def _cap_dummies_with_h(frag_mol):
    """Заменя дъми-атомите (от FragmentOnBonds) с водород и санитизира фрагмента."""
    rw = Chem.RWMol(frag_mol)
    for atom in rw.GetAtoms():
        if atom.GetAtomicNum() == 0:
            atom.SetAtomicNum(1)
    try:
        m = rw.GetMol()
        Chem.SanitizeMol(m)
        return m
    except Exception:
        return None


def _mol_mass_formula(mol):
    try:
        return rdMolDescriptors.CalcMolFormula(mol), Descriptors.ExactMolWt(mol)
    except Exception:
        return None, None


def classify_flavonoid_core(mol):
    """Разпознава подкласа флавоноид (ако има такъв) чрез SMARTS съпоставяне,
    по ред от най-специфично към най-общо ядро. Връща
    (клас_име, match_tuple, atom_roles, bond_pairs, източник) или None."""
    if not RDKIT_AVAILABLE:
        return None
    # Шаблоните са записани с алифатен C-пръстен; RDKit обаче възприема пиранона на
    # флавоните/флавонолите като ароматен (обичайният SMILES, напр. от PubChem) и тогава
    # SMARTS не съвпада. Втори проход: същото ядро, прочетено като SMILES — RDKit го
    # ароматизира по същия начин като молекулата, а редът на атомите е същият, така че
    # atom_roles важат. Типовете връзки остават строги (катехинът не съвпада с флавон).
    for use_smiles in (False, True):
        for cls_name, smarts, atom_roles, bond_pairs, source in _FLAVONOID_CORE_PATTERNS:
            patt = Chem.MolFromSmiles(smarts) if use_smiles else Chem.MolFromSmarts(smarts)
            if patt is None:
                continue
            match = mol.GetSubstructMatch(patt)
            if match:
                return cls_name, match, atom_roles, bond_pairs, source
    return None


def rda_fragments(mol):
    """Прилага КЛАС-СПЕЦИФИЧНИ RDA разпади на C-пръстена, според подкласа
    флавоноид, разпознат от classify_flavonoid_core(). Връща списък от:
    {label, side, formula, mass, flavonoid_class, source}."""
    if not RDKIT_AVAILABLE:
        return []

    classification = classify_flavonoid_core(mol)
    if classification is None:
        return []
    cls_name, match, atom_roles, bond_pairs, source = classification

    results = []
    for pair_label in bond_pairs:
        i, j = pair_label.split(",")
        role_i1, role_i2 = _BOND_ROLE_PAIRS[i]
        role_j1, role_j2 = _BOND_ROLE_PAIRS[j]
        try:
            real_i1, real_i2 = match[atom_roles[role_i1]], match[atom_roles[role_i2]]
            real_j1, real_j2 = match[atom_roles[role_j1]], match[atom_roles[role_j2]]
        except (KeyError, IndexError):
            continue
        bond_i = mol.GetBondBetweenAtoms(real_i1, real_i2)
        bond_j = mol.GetBondBetweenAtoms(real_j1, real_j2)
        if bond_i is None or bond_j is None:
            continue
        try:
            frag_combined = Chem.FragmentOnBonds(
                mol, [bond_i.GetIdx(), bond_j.GetIdx()], addDummies=True)
            atom_groups = Chem.GetMolFrags(frag_combined, asMols=False, sanitizeFrags=False)
            pieces = Chem.GetMolFrags(frag_combined, asMols=True, sanitizeFrags=False)
        except Exception:
            continue
        if len(pieces) != 2 or len(atom_groups) != 2:
            continue

        a_ring_atom = match[atom_roles["C8a"]]  # маркер за фрагмента, съдържащ A-пръстена
        for atom_group, piece in zip(atom_groups, pieces):
            side = "A" if a_ring_atom in atom_group else "B"
            capped = _cap_dummies_with_h(piece)
            if capped is None:
                continue
            formula, mass = _mol_mass_formula(capped)
            if formula is None:
                continue
            results.append({
                "label": f"{pair_label}{side}", "side": side, "formula": formula,
                "mass": mass, "flavonoid_class": cls_name, "source": source,
            })
    return results


def enumerate_fragments(smiles, max_fragments=60):
    """Разгражда по всяка ациклична единична връзка (напр. гликозидни връзки);
    връща уникален списък {formula, mass, n_atoms} на получените (капнати с H)
    фрагменти. Допълва RDA модела за части извън C-пръстена (напр. захари)."""
    if not RDKIT_AVAILABLE:
        return []
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return []

    candidates = []
    for bond in mol.GetBonds():
        if bond.IsInRing():
            continue
        if bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        idx = bond.GetIdx()
        try:
            frag_combined = Chem.FragmentOnBonds(mol, [idx], addDummies=True)
            pieces = Chem.GetMolFrags(frag_combined, asMols=True, sanitizeFrags=False)
        except Exception:
            continue
        if len(pieces) != 2:
            continue
        for piece in pieces:
            capped = _cap_dummies_with_h(piece)
            if capped is None:
                continue
            formula, mass = _mol_mass_formula(capped)
            if formula is None:
                continue
            candidates.append({"formula": formula, "mass": mass, "n_atoms": capped.GetNumAtoms()})

    seen = set()
    deduped = []
    for c in candidates:
        key = (c["formula"], round(c["mass"], 3))
        if key not in seen:
            seen.add(key)
            deduped.append(c)
    deduped.sort(key=lambda c: c["mass"], reverse=True)
    return deduped[:max_fragments]


def detect_functional_group_losses(mol):
    """Прилага литературно документирани загуби: (1) общи за функционални
    групи (метокси, карбоксил, орто-дихидрокси/катехол, дехидратация,
    свиване на пръстена при флавони), И (2) клас-специфични последователни
    загуби (изофлавони: до 3×CO; флавоноли: -H2O последвано от 2×CO)."""
    losses = []
    for smarts, loss_defs in FUNCTIONAL_GROUP_LOSSES:
        patt = Chem.MolFromSmarts(smarts)
        if patt is not None and mol.HasSubstructMatch(patt):
            losses.extend(loss_defs)
    # H2O винаги е приложима загуба за хидроксилирани полифеноли
    oh_patt = Chem.MolFromSmarts("[OX2H1]")
    if oh_patt is not None and mol.HasSubstructMatch(oh_patt):
        losses.append(_GENERIC_WATER_LOSS)

    classification = classify_flavonoid_core(mol)
    cls_name = classification[0] if classification else None

    # свиване на пръстена (-C3O2) — приложимо само за флавони без 3-OH (напр. хризин)
    if cls_name == "Флавон/Флавонол":
        flavonol_3oh_patt = Chem.MolFromSmarts(_FLAVONOL_3OH_SMARTS)
        is_flavonol = flavonol_3oh_patt is not None and mol.HasSubstructMatch(flavonol_3oh_patt)
        if not is_flavonol:
            losses.append(_RING_CONTRACTION_LOSS)
        else:
            # флавонол-специфични последователни загуби: -H2O, -H2O-CO, -H2O-2CO
            for loss_mass, loss_label in _FLAVONOL_SEQUENTIAL_LOSSES:
                losses.append((loss_mass, loss_label,
                               "последователна дехидратация+CO загуба, характерна за флавоноли "
                               "(Hagazy & Mulata 2016)"))

    # изофлавон-специфични последователни CO/CO2 загуби
    if cls_name == "Изофлавон":
        for loss_mass, loss_label in _ISOFLAVONE_SEQUENTIAL_LOSSES:
            losses.append((loss_mass, loss_label,
                           "последователна CO/CO2 загуба, характерна за изофлавони "
                           "(Hagazy & Mulata 2016)"))
    return losses


def generate_precursor_scheme_svg(mol, width=500, height=420):
    """Генерира SVG на прекурсорната структура с маркирани (цветно) RDA
    разпадащи връзки — по една двойка цветове за всяка бонд-двойка (1,3 / 0,2
    / 0,4 / 1,2 / 1,4 / 0,3, според разпознатия клас). Връща
    (svg_текст, [(bond_pair_label, (r,g,b))], клас_име) или (None, [], None)."""
    if not RDKIT_AVAILABLE:
        return None, [], None
    from rdkit.Chem.Draw import rdMolDraw2D
    from rdkit.Chem import AllChem

    classification = classify_flavonoid_core(mol)
    if classification is None:
        return None, [], None
    cls_name, match, atom_roles, bond_pairs, source = classification

    palette = [(0.82, 0.10, 0.10), (0.10, 0.35, 0.82), (0.10, 0.55, 0.20)]
    highlight_bonds = []
    highlight_colors = {}
    bond_pair_legend = []

    for idx, pair_label in enumerate(bond_pairs):
        i, j = pair_label.split(",")
        role_i1, role_i2 = _BOND_ROLE_PAIRS[i]
        role_j1, role_j2 = _BOND_ROLE_PAIRS[j]
        try:
            real_i1, real_i2 = match[atom_roles[role_i1]], match[atom_roles[role_i2]]
            real_j1, real_j2 = match[atom_roles[role_j1]], match[atom_roles[role_j2]]
        except (KeyError, IndexError):
            continue
        bond_i = mol.GetBondBetweenAtoms(real_i1, real_i2)
        bond_j = mol.GetBondBetweenAtoms(real_j1, real_j2)
        color = palette[idx % len(palette)]
        changed = False
        if bond_i is not None:
            highlight_bonds.append(bond_i.GetIdx())
            highlight_colors[bond_i.GetIdx()] = color
            changed = True
        if bond_j is not None:
            highlight_bonds.append(bond_j.GetIdx())
            highlight_colors[bond_j.GetIdx()] = color
            changed = True
        if changed:
            bond_pair_legend.append((pair_label, color))

    try:
        mol_copy = Chem.Mol(mol)
        AllChem.Compute2DCoords(mol_copy)
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        rdMolDraw2D.PrepareAndDrawMolecule(
            drawer, mol_copy, highlightBonds=highlight_bonds, highlightBondColors=highlight_colors)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
    except Exception:
        return None, [], cls_name
    return svg, bond_pair_legend, cls_name


def generate_fragment_svgs(mol, width=230, height=190):
    """Генерира малки SVG изображения на всеки получен RDA фрагмент (A/B
    страна на всяка бонд-двойка), за визуалната фрагментационна схема."""
    if not RDKIT_AVAILABLE:
        return []
    from rdkit.Chem.Draw import rdMolDraw2D
    from rdkit.Chem import AllChem

    classification = classify_flavonoid_core(mol)
    if classification is None:
        return []
    cls_name, match, atom_roles, bond_pairs, source = classification

    svgs = []
    for pair_label in bond_pairs:
        i, j = pair_label.split(",")
        role_i1, role_i2 = _BOND_ROLE_PAIRS[i]
        role_j1, role_j2 = _BOND_ROLE_PAIRS[j]
        try:
            real_i1, real_i2 = match[atom_roles[role_i1]], match[atom_roles[role_i2]]
            real_j1, real_j2 = match[atom_roles[role_j1]], match[atom_roles[role_j2]]
        except (KeyError, IndexError):
            continue
        bond_i = mol.GetBondBetweenAtoms(real_i1, real_i2)
        bond_j = mol.GetBondBetweenAtoms(real_j1, real_j2)
        if bond_i is None or bond_j is None:
            continue
        try:
            frag_combined = Chem.FragmentOnBonds(
                mol, [bond_i.GetIdx(), bond_j.GetIdx()], addDummies=True)
            atom_groups = Chem.GetMolFrags(frag_combined, asMols=False, sanitizeFrags=False)
            pieces = Chem.GetMolFrags(frag_combined, asMols=True, sanitizeFrags=False)
        except Exception:
            continue
        if len(pieces) != 2 or len(atom_groups) != 2:
            continue
        a_ring_atom = match[atom_roles["C8a"]]
        for atom_group, piece in zip(atom_groups, pieces):
            side = "A" if a_ring_atom in atom_group else "B"
            capped = _cap_dummies_with_h(piece)
            if capped is None:
                continue
            try:
                AllChem.Compute2DCoords(capped)
                drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
                rdMolDraw2D.PrepareAndDrawMolecule(drawer, capped)
                drawer.FinishDrawing()
                svg = drawer.GetDrawingText()
            except Exception:
                continue
            formula, mass = _mol_mass_formula(capped)
            if formula is None:
                continue
            svgs.append({"label": f"{pair_label}{side}⁺", "svg": svg,
                        "formula": formula, "mass": round(mass, 4)})
    return svgs


def predict_spectrum(smiles, ionization_mode, adduct_mass, min_fragment_mass=25.0):
    """Връща (precursor_info, fragment_ion_list). Приоритет на пиковете:
    1) литературни RDA фрагменти на C-пръстена (номенклатура Domon-Costello/Ma et al.) —
       най-висок, документиран приоритет за флавоноиди;
    2) загуби, специфични за функционални групи (metокси, катехол, карбоксил, дехидратация) —
       също литературно документирани;
    3) генерично разграждане по ациклични връзки (напр. гликозидни връзки) — допълващо.
    Интензитетите остават ЕВРИСТИЧНИ, но приоритетът/подредбата на пиковете вече отразява
    реални, публикувани фрагментационни пътища, а не произволно разграждане."""
    info = parse_smiles(smiles)
    if info is None:
        return None, []

    mol = info["mol"]
    precursor_neutral = info["exact_mass"]
    precursor_mz = precursor_neutral + adduct_mass

    peaks = []
    seen_mz_keys = set()

    def _add_peak(mass, source_label, comment, intensity):
        if mass < min_fragment_mass:
            return
        if abs(mass - precursor_neutral) < 0.01:
            return
        mz = mass + adduct_mass
        if mz <= 0:
            return
        key = round(mz, 1)
        if key in seen_mz_keys:
            return
        seen_mz_keys.add(key)
        peaks.append({
            "m/z": round(mz, 4),
            "Неутрален фрагмент/загуба": source_label,
            "Маса на фрагмента (Da)": round(mass, 4),
            "Относителен интензитет (%) [евристика]": round(min(intensity, 99.0), 1),
            "Коментар (литературна основа)": comment,
        })

    # 1) RDA фрагменти на C-пръстена (клас-специфични бонд-двойки) — най-висок приоритет
    rda_peaks = rda_fragments(mol)
    for r in rda_peaks:
        _add_peak(r["mass"], f"{r['formula']} ({r['label']}⁺)",
                  f"RDA разпад на C-пръстена — {r['flavonoid_class']} (Domon-Costello/Ma et al. "
                  f"номенклатура; бонд-двойка по {r['source']})",
                  intensity=70 + 20 * (r["mass"] / precursor_neutral if precursor_neutral else 0))

    # 2) Специфични за функционални групи загуби (литературно документирани)
    fg_losses = detect_functional_group_losses(mol)
    for loss_mass, loss_label, comment in fg_losses:
        frag_mass = precursor_neutral - loss_mass
        _add_peak(frag_mass, f"[M{loss_label}]", comment, intensity=55)

    # 3) Генерично разграждане по ациклични връзки (напр. гликозидни връзки),
    #    допълва RDA модела за части извън C-пръстена (захари, естерни конюгати)
    fragments = enumerate_fragments(smiles)
    for f in fragments:
        mass_fraction = f["mass"] / precursor_neutral if precursor_neutral else 0
        _add_peak(f["mass"], f["formula"],
                  "Разграждане по ациклична връзка (напр. гликозидна — Y/Z йони)",
                  intensity=15 + 35 * mass_fraction)

    unique_peaks = sorted(peaks, key=lambda x: x["m/z"], reverse=True)

    classification = classify_flavonoid_core(mol)
    precursor_info = {
        "formula": info["formula"],
        "neutral_mass": round(precursor_neutral, 4),
        "precursor_mz": round(precursor_mz, 4),
        "n_rda_peaks": len(rda_peaks),
        "n_fg_losses": len(fg_losses),
        "flavonoid_class": classification[0] if classification else None,
    }
    return precursor_info, unique_peaks
