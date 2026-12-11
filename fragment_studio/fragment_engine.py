# -*- coding: utf-8 -*-
"""
fragment_engine.py
==================
Механистичен двигател за фрагментация при ESI-CID (MS/MS) — за произволни органични
съединения, не само за флавоноиди.

Принцип: работи се с ИСТИНСКИЯ прекурсорен йон (конкретно място на заряда) и към него
се прилагат документирани реакции на фрагментация. Всеки продукт е реална структура —
йон със заряд и неутрална молекула(и) — с правилни валентности, проверена от RDKit.
Нищо не се „затваря с H“ и няма произволни водородни премествания.

Йонизация
  [M−H]⁻ : депротониране на най-киселите места (COOH > фенол, спрегнат с C=O > фенол >
           енол/тиол > амид > алкохол)
  [M+H]⁺ : протониране на най-базичните места (амин > пиридинов N > C=O > ацетален O >
           хидроксилен/етерен O)

Реакции (Levsen; McLafferty & Tureček; Demarque et al., Nat. Prod. Rep. 2016)
  E1  1,2-елиминиране с H-пренос (ретро-ен / Ei): разкъсване на σ-връзка към хетероатом,
      H от β-атома преминава към другата страна, образува се двойна връзка. Загуба на
      захари (Y/Z йони), вода, алкохоли, киселини от естери, амоняк, амини.
  E2  индуктивно (заряд-насочено) разкъсване: протониран хетероатом напуска като неутрална
      молекула, остава карбокатион / оксокарбениев йон (B йони на захарите).
  DC  декарбоксилиране: R–COO⁻ → R⁻ + CO2; заряд-отдалечено R–COOH → R–H + CO2.
  CO  отделяне на CO със свиване на пръстена (лактони, пирони, феноли/феноксиди,
      циклични кетони) и от алдехиди.
  RDA ретро-Дилс–Алдер на всеки шестчленен пръстен с двойна връзка (не само флавоноиди;
      бензеновите пръстени се изключват); номенклатура на Ma et al. (1997) при хроманите.
  XR  разкъсване на наситен O-хетеропръстен (захари) по две връзки — ^{i,j}X / ^{i,j}A
      (Domon & Costello 1988), с H-пренос, образуващ C=O/C=C.
  RAD радикалови пътища, само където са добре известни: CH3• от метокси/N-метил група и
      хомолитично отцепване на арил-O-гликозид ([Y0−H]⁻•).
"""

import itertools

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

import fragment_core as F

RDLogger.DisableLog("rdApp.*")

ORIG = "o"         # индекс на атома в изходната (неутрална) молекула
AROM = "ar"        # атомът е бил ароматен в изходната молекула

RULE_PRIOR = {
    "E1_glyc": 0.95, "E1_ester": 0.85, "E1_amide": 0.55, "E1_hetero": 0.60, "E1_water": 0.55,
    "E1_amine": 0.60, "E1_cc": 0.22, "E1_aryl": 0.18, "E2": 0.75, "DC_anion": 0.85, "DC_remote": 0.55,
    "DC_lactone": 0.45, "CO_ring": 0.55, "CO_phenol": 0.45, "CO_ald": 0.5, "CO_ketone": 0.25, "RDA": 0.75,
    "XR": 0.38, "RAD_me": 0.70, "RAD_glyc": 0.50, "HOMO": 0.15,
}
RULE_NAME = {
    "E1_glyc": "разкъсване на гликозидна връзка с H-пренос",
    "E1_ester": "разкъсване на естерна връзка с H-пренос",
    "E1_amide": "разкъсване на амидна връзка с H-пренос",
    "E1_hetero": "1,2-елиминиране (C–хетероатом) с H-пренос",
    "E1_water": "дехидратация (1,2-елиминиране на H2O)",
    "E1_amine": "1,2-елиминиране на амин / NH3",
    "E1_cc": "разкъсване на C–C връзка с H-пренос",
    "E1_aryl": "разкъсване на арил–хетероатом връзка (рядко; обикновено се къса съседната O–C/N–C)",
    "E2": "индуктивно (заряд-насочено) разкъсване",
    "DC_anion": "декарбоксилиране на карбоксилат",
    "DC_remote": "заряд-отдалечено декарбоксилиране",
    "DC_lactone": "отделяне на CO2 от лактон/естер (с H-пренос)",
    "CO_ring": "отделяне на CO със свиване на пръстена",
    "CO_phenol": "отделяне на CO от фенол/феноксид (свиване на пръстена)",
    "CO_ald": "отделяне на CO от алдехид",
    "CO_ketone": "отделяне на CO от кетон",
    "RDA": "ретро-Дилс–Алдер (RDA)",
    "XR": "разкъсване на захарния пръстен (cross-ring)",
    "RAD_me": "радикалова загуба на CH3• (метокси/N-метил)",
    "RAD_glyc": "хомолитично отцепване на арил-O-гликозид",
    "HOMO": "хомолитично разкъсване (радикали)",
}
EE_RULES = {"E1_aryl", "E1_glyc", "E1_ester", "E1_amide", "E1_hetero", "E1_water", "E1_amine", "E1_cc",
            "E2", "DC_anion", "DC_remote", "DC_lactone", "CO_ring", "CO_phenol", "CO_ald", "CO_ketone",
            "RDA", "XR"}


# ==========================================================
# ПОДГОТОВКА И ПРОВЕРКА НА СТРУКТУРИ
# ==========================================================
def prepare(mol):
    """Кекуле форма, „замразени“ брой H на всеки атом и оригинални индекси."""
    m = Chem.RWMol(Chem.Mol(mol))
    for a in m.GetAtoms():
        a.SetIntProp(ORIG, a.GetIdx())
        a.SetIntProp(AROM, int(a.GetIsAromatic()))
        n = a.GetTotalNumHs()
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(n)
    Chem.Kekulize(m, clearAromaticFlags=True)
    return m.GetMol()


def finalize(m):
    """Санитизиране (валентности!) + радикали. None, ако структурата е невъзможна."""
    m = Chem.Mol(m)
    try:
        for a in m.GetAtoms():
            a.SetNoImplicit(True)
            a.SetNumRadicalElectrons(0)
        Chem.SanitizeMol(m)
        Chem.AssignRadicals(m)
    except Exception:
        return None
    return m


_EN = {"O": 3.4, "N": 3.0, "S": 2.6, "Cl": 3.2, "C": 2.5}


def _ring_sane(m):
    """Без кумулени/алени и тройни връзки в малки пръстени (напр. „арини“ от дехидратация на фенол)."""
    ri = m.GetRingInfo()
    for a in m.GetAtoms():
        dbl = [b.GetOtherAtom(a).GetSymbol() for b in a.GetBonds()
               if b.GetBondType() == Chem.BondType.DOUBLE]
        if a.GetSymbol() == "C" and dbl.count("C") >= 2:
            # алени C=C=C не се образуват при CID; допуска се само C=C=C=O (винилиден-кетен)
            ket = [b.GetOtherAtom(a) for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
                   and any(bb.GetBondType() == Chem.BondType.DOUBLE and bb.GetOtherAtom(b.GetOtherAtom(a)).GetSymbol() == "O"
                           for bb in b.GetOtherAtom(a).GetBonds())]
            if not ket or a.IsInRing():
                return False
        if not a.IsInRing():
            continue
        dbl = [b for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
        if len(dbl) >= 2 and ri.MinAtomRingSize(a.GetIdx()) <= 8:
            return False
        for b in a.GetBonds():
            if b.GetBondType() == Chem.BondType.TRIPLE and b.IsInRing():
                return False
    return True


_RES_CACHE = {}


def best_resonance(m):
    """Най-добрата резонансна (Кекуле) форма: зарядът върху най-електроотрицателния атом,
    максимален брой ароматни атоми. Така ⁻ стои на O, а не на C."""
    if m is None or Chem.GetFormalCharge(m) == 0 or nrad(m):
        return m
    qa = [a for a in m.GetAtoms() if a.GetFormalCharge() != 0]
    if len(qa) == 1 and qa[0].GetSymbol() in ("O", "N", "S"):
        a = qa[0]
        if a.GetFormalCharge() < 0 and a.GetSymbol() == "O":
            return m                           # ⁻ вече е на кислород
        if a.GetFormalCharge() > 0 and (a.GetTotalNumHs() > 0 or a.GetDegree() >= 2):
            return m                           # ониев йон с пълен октет
    orig_site = {a.GetIdx() for a in m.GetAtoms() if a.GetFormalCharge() != 0}
    ck = smi(m) + "|" + ",".join(str(m.GetAtomWithIdx(i).GetIntProp(ORIG))
                                 for i in sorted(orig_site) if m.GetAtomWithIdx(i).HasProp(ORIG))
    if ck in _RES_CACHE:
        idx_map = _RES_CACHE[ck]
        if idx_map is None:
            return m
    try:
        sup = Chem.ResonanceMolSupplier(m)          # без KEKULE_ALL: само преместване на заряда
        n = min(len(sup), 24)
    except Exception:
        return m
    best, bkey = m, None
    for i in range(n):
        f = sup[i]
        if f is None:
            continue
        f = finalize(f)
        if f is None or not _ring_sane(kek(f) or f):
            continue
        q = [a for a in f.GetAtoms() if a.GetFormalCharge() != 0]
        sign = 1 if Chem.GetFormalCharge(f) < 0 else 0
        en = sum(_EN.get(a.GetSymbol(), 2.5) for a in q)
        # катиони: предпочитаме „ониев“ хетероатом с пълен октет (C=O⁺, C=N⁺)
        onium = sum(1 for a in q if a.GetFormalCharge() > 0 and a.GetSymbol() in "NOS")
        nar = sum(1 for b in f.GetBonds() if b.GetIsAromatic())
        sep = len(q)
        same = int({a.GetIdx() for a in q} == orig_site)
        key = (-sep, round(en, 2) if sign else onium, nar, same)
        if bkey is None or key > bkey:
            best, bkey = f, key
    _RES_CACHE[ck] = 1
    if len(_RES_CACHE) > 20000:
        _RES_CACHE.clear()
    return best


def kek(m):
    k = Chem.RWMol(m)
    try:
        Chem.Kekulize(k, clearAromaticFlags=True)
    except Exception:
        return None
    return k.GetMol()


def nrad(m):
    return sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())


def info(m):
    f = rdMolDescriptors.CalcMolFormula(m)
    counts = F.parse_formula(f)
    q = Chem.GetFormalCharge(m)
    mz = (F.mass_of(counts) - q * F.E) / abs(q) if q else F.mass_of(counts)
    return counts, q, mz


def smi(m):
    try:
        return Chem.MolToSmiles(m)
    except Exception:
        return ""


def origs(m):
    return {a.GetIntProp(ORIG) for a in m.GetAtoms() if a.HasProp(ORIG)}


_CO = None


def co_molecule():
    global _CO
    if _CO is None:
        _CO = Chem.MolFromSmiles("[C-]#[O+]")
    return Chem.Mol(_CO)


def _set_bond_order(rw, i, j, delta):
    b = rw.GetBondBetweenAtoms(i, j)
    order = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.TRIPLE: 3}.get(
        b.GetBondType(), 0) + delta
    if order <= 0:
        rw.RemoveBond(i, j)
        return True
    if order > 3:
        return False
    b.SetBondType({1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE,
                   3: Chem.BondType.TRIPLE}[order])
    return True


def _addH(rw, i, k):
    a = rw.GetAtomWithIdx(i)
    n = a.GetNumExplicitHs() + k
    if n < 0:
        return False
    a.SetNumExplicitHs(n)
    return True


# ==========================================================
# ЙОНИЗАЦИЯ
# ==========================================================
def _has_carbonyl(atom):
    return any(b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetSymbol() in "OS"
               for b in atom.GetBonds())


def acidic_sites(mol):
    """[(атом, ранг, описание)] — по-нисък ранг = по-кисело."""
    out = []
    ar = [a.GetIsAromatic() for a in mol.GetAtoms()]
    # ароматни атоми, спрегнати с екзоциклична C=O (напр. 7-OH на флавоноидите)
    conj_c = set()
    for a in mol.GetAtoms():
        if a.GetSymbol() == "C" and _has_carbonyl(a) and (a.GetIsAromatic() or
                                                          any(n.GetIsAromatic() for n in a.GetNeighbors())):
            ri = mol.GetRingInfo()
            for r in ri.AtomRings():
                if a.GetIdx() in r or any(n.GetIdx() in r for n in a.GetNeighbors()):
                    conj_c.update(r)
    for a in mol.GetAtoms():
        if a.GetTotalNumHs() == 0:
            continue
        s = a.GetSymbol()
        nb = [n for n in a.GetNeighbors()]
        if s == "O":
            if any(n.GetSymbol() == "C" and _has_carbonyl(n) for n in nb):
                out.append((a.GetIdx(), 0.0, "карбоксилна група"))
            elif any(ar[n.GetIdx()] for n in nb):
                r = 0.8 if any(n.GetIdx() in conj_c for n in nb) else 1.0
                out.append((a.GetIdx(), r, "фенолен OH"))
            elif any(any(b.GetBondType() == Chem.BondType.DOUBLE for b in n.GetBonds()) for n in nb):
                out.append((a.GetIdx(), 1.6, "енолен OH"))
            else:
                out.append((a.GetIdx(), 3.0, "алкохолен OH"))
        elif s == "S":
            out.append((a.GetIdx(), 1.3, "тиол"))
        elif s == "N" and any(n.GetSymbol() in "CS" and _has_carbonyl(n) for n in nb):
            out.append((a.GetIdx(), 2.4, "амиден/сулфонамиден NH"))
    out.sort(key=lambda t: t[1])
    res, n_alc = [], 0
    for t in out:
        if t[2] == "алкохолен OH":
            if n_alc >= 2:
                continue
            n_alc += 1
        res.append(t)
    return res[:6]


def basic_sites(mol):
    out = []
    for a in mol.GetAtoms():
        s = a.GetSymbol()
        if a.GetFormalCharge() != 0:
            continue
        if s == "N":
            nb = a.GetNeighbors()
            if a.GetIsAromatic():
                if a.GetTotalNumHs() == 0 and a.GetDegree() == 2:
                    out.append((a.GetIdx(), 0.5, "пиридинов N"))
            elif any(n.GetSymbol() == "C" and _has_carbonyl(n) for n in nb):
                continue                                  # амиден N — протонира се на O
            elif any(n.GetIsAromatic() for n in nb):
                out.append((a.GetIdx(), 0.9, "анилинов N"))
            else:
                out.append((a.GetIdx(), 0.0, "аминен N"))
        elif s == "O":
            if any(b.GetBondType() == Chem.BondType.DOUBLE for b in a.GetBonds()):
                c = a.GetNeighbors()[0]
                conj = c.GetIsAromatic() or any(n.GetIsAromatic() for n in c.GetNeighbors())
                out.append((a.GetIdx(), 0.8 if conj else 1.0, "карбонилен O"))
            elif a.GetIsAromatic():
                continue
            elif a.GetTotalNumHs() == 0:
                acetal = any(sum(1 for x in n.GetNeighbors() if x.GetSymbol() == "O") >= 2
                             for n in a.GetNeighbors())
                out.append((a.GetIdx(), 1.5 if acetal else 2.5,
                            "гликозиден (ацетален) O" if acetal else "етерен O"))
            else:
                out.append((a.GetIdx(), 2.5, "хидроксилен O"))
    out.sort(key=lambda t: t[1])
    res, n_oh = [], 0
    for t in out:
        if t[2] in ("хидроксилен O", "етерен O"):
            if n_oh >= 2:
                continue
            n_oh += 1
        res.append(t)
    return res[:7]


ADDUCT_NOTES = {
    "[M+FA-H]-": "Формиатният адукт първо губи HCOOH → [M−H]⁻; фрагментите са от [M−H]⁻.",
    "[M+Cl]-": "Хлоридният адукт първо губи HCl → [M−H]⁻; фрагментите са от [M−H]⁻.",
    "[M+NH4]+": "Амониевият адукт първо губи NH3 → [M+H]⁺; фрагментите са от [M+H]⁺.",
    "[M+Na]+": "Натриевите адукти се фрагментират слабо и по други пътища; моделът е за "
               "[M+H]⁺ и е само ориентировъчен.",
    "[M+K]+": "Калиевите адукти се фрагментират слабо; моделът е за [M+H]⁺ и е ориентировъчен.",
}


def precursor_ions(mol, adduct):
    """Протомери/депротомери: [(йон-молекула, описание на мястото, тегло)]."""
    if Chem.GetFormalCharge(mol) != 0 or adduct == "M+ (катион)":
        m = finalize(prepare(mol))
        return [(m, "преформиран йон", 1.0)] if m is not None else []
    neg = adduct.endswith("-")
    if adduct in ("[M]-•", "[M]+•"):
        return []
    base = prepare(mol)
    sites = acidic_sites(mol) if neg else basic_sites(mol)
    out = []
    for idx, rank, label in sites:
        rw = Chem.RWMol(base)
        a = rw.GetAtomWithIdx(idx)
        if neg:
            if a.GetNumExplicitHs() < 1:
                continue
            a.SetNumExplicitHs(a.GetNumExplicitHs() - 1)
            a.SetFormalCharge(-1)
        else:
            a.SetNumExplicitHs(a.GetNumExplicitHs() + 1)
            a.SetFormalCharge(+1)
        m = finalize(rw)
        if m is not None and nrad(m) == 0:
            out.append((m, f"{label} (атом {idx})", max(0.35, 1.0 - 0.18 * rank)))
    return out


# ==========================================================
# ПРОДУКТИ: разделяне и проверка
# ==========================================================
def _products(rw, node_q, node_rad, rule, desc, prior, extra_neutrals=(), lost_extra=(),
              radical_rule=False, meta=None):
    """Разделя редактираната молекула на парчета и проверява химията."""
    try:
        pieces = Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False)
    except Exception:
        return None
    ion, neutrals = None, []
    for p in pieces:
        q = sum(a.GetFormalCharge() for a in p.GetAtoms())
        fp = finalize(p)
        if fp is None or not _ring_sane(kek(fp) or fp):
            return None
        if q == 0:
            if any(a.GetFormalCharge() != 0 for a in fp.GetAtoms()):
                return None                    # без цвитериони като неутрални частици
            neutrals.append(fp)
        else:
            if ion is not None or q != node_q:
                return None
            ion = fp
    if ion is None:
        return None
    ion = best_resonance(ion)
    ion, shift = _hydride_shift(ion)
    if not shift:
        ion, shift = _anion_proton_transfer(ion)
    if shift:
        desc = desc + " → " + shift
    neutrals += [Chem.Mol(x) for x in extra_neutrals]
    if not neutrals:
        return None
    ion_rad = nrad(ion)
    neu_rad = sum(nrad(n) for n in neutrals)
    if radical_rule:
        if neu_rad != 1 or ion_rad != (node_rad + 1) % 2 + (0 if node_rad == 0 else 0):
            if not (neu_rad == 1 and abs(ion_rad - node_rad) == 1):
                return None
    else:
        if neu_rad != 0 or ion_rad != node_rad:
            return None
    counts, q, mz = info(ion)
    loss = {}
    for n in neutrals:
        c, _, _ = info(n)
        loss = F.add_counts(loss, c)
    return {"ion": ion, "smiles": smi(ion), "counts": counts, "mz": mz, "charge": q,
            "rad": ion_rad, "neutrals": [(smi(n), F.fmt_formula(info(n)[0])) for n in neutrals],
            "neutral_mols": neutrals, "loss": F.fmt_formula(loss), "loss_counts": loss,
            "loss_name": F.loss_name(loss) if loss else "", "rule": rule,
            "desc": desc, "prior": prior, "kept": origs(ion),
            "lost": set().union(*[origs(n) for n in neutrals]) | set(lost_extra),
            "meta": meta or {}}


def _cation_sites(m):
    return [a.GetIdx() for a in m.GetAtoms() if a.GetFormalCharge() > 0 and a.GetSymbol() == "C"]


def _hydride_shift(ion, max_steps=2):
    """Нестабилизиран карбокатион (първичен/вторичен) → 1,2-H⁻ (хидриден) преход към по-
    стабилен катион (третичен, бензилов, α-хетероатомен). Механизъм на Wagner–Meerwein."""
    if Chem.GetFormalCharge(ion) <= 0 or nrad(ion):
        return ion, ""
    cur, steps = ion, 0
    while steps < max_steps:
        cs = _cation_sites(cur)
        if len(cs) != 1:
            break
        s0 = ion_stability(cur)
        if s0 >= 0.9:
            break
        k = kek(cur)
        if k is None:
            break
        c = cs[0]
        best, bs = None, s0
        for n in k.GetAtomWithIdx(c).GetNeighbors():
            if n.GetSymbol() != "C" or n.GetTotalNumHs() < 1:
                continue
            rw = Chem.RWMol(k)
            for a, a0 in zip(rw.GetAtoms(), cur.GetAtoms()):
                a.SetNoImplicit(True)
                a.SetNumExplicitHs(a0.GetTotalNumHs())
            _addH(rw, c, 1)
            _addH(rw, n.GetIdx(), -1)
            rw.GetAtomWithIdx(c).SetFormalCharge(0)
            rw.GetAtomWithIdx(n.GetIdx()).SetFormalCharge(1)
            f = finalize(rw)
            if f is None:
                continue
            f = best_resonance(f)
            st = ion_stability(f)
            if st > bs + 0.05:
                best, bs = f, st
        if best is None:
            break
        cur, steps = best, steps + 1
    return cur, ("1,2-хидриден преход към по-стабилен катион" if steps else "")


def _anion_proton_transfer(ion):
    """Нестабилизиран карбанион (винилов/алкилов, напр. след декарбоксилиране) приема
    протон от най-киселото място в същия йон (вътрешномолекулен протонен пренос)."""
    if Chem.GetFormalCharge(ion) >= 0 or nrad(ion):
        return ion, ""
    ch = [a for a in ion.GetAtoms() if a.GetFormalCharge() < 0]
    if len(ch) != 1 or ch[0].GetSymbol() != "C" or ion_stability(ion) >= 0.7:
        return ion, ""
    k = kek(ion)
    if k is None:
        return ion, ""
    rw = Chem.RWMol(k)
    for a, a0 in zip(rw.GetAtoms(), ion.GetAtoms()):
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(a0.GetTotalNumHs())
    c = ch[0].GetIdx()
    rw.GetAtomWithIdx(c).SetFormalCharge(0)
    _addH(rw, c, 1)
    neu = finalize(rw)
    if neu is None:
        return ion, ""
    sites = acidic_sites(neu)
    if not sites:
        return ion, ""
    k2 = kek(neu)
    rw2 = Chem.RWMol(k2)
    for a, a0 in zip(rw2.GetAtoms(), neu.GetAtoms()):
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(a0.GetTotalNumHs())
    i = sites[0][0]
    _addH(rw2, i, -1)
    rw2.GetAtomWithIdx(i).SetFormalCharge(-1)
    f = finalize(rw2)
    if f is None or ion_stability(f) <= ion_stability(ion):
        return ion, ""
    return best_resonance(f), "протонен пренос към по-кисело място (" + sites[0][2] + ")"


def _reprotonate(rw):
    """Протонът на отделената група се връща върху най-базичното място на продукта."""
    fm = finalize(rw.GetMol())
    if fm is None:
        return None
    sites = [t for t in basic_sites(fm) if t[1] <= 1.0]
    k = kek(fm)
    if k is None:
        return None

    def base():
        out = Chem.RWMol(k)
        for a, a0 in zip(out.GetAtoms(), fm.GetAtoms()):
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(a0.GetTotalNumHs())
        return out
    if sites:
        out = base()
        idx = sites[0][0]
        _addH(out, idx, 1)
        out.GetAtomWithIdx(idx).SetFormalCharge(1)
        return out
    # C-протониране на C=C (σ-комплекс / карбокатион) — най-стабилният вариант
    best, bs = None, -1
    for b in k.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE or b.GetBeginAtom().GetSymbol() != "C" \
                or b.GetEndAtom().GetSymbol() != "C":
            continue
        for x, y in ((b.GetBeginAtomIdx(), b.GetEndAtomIdx()), (b.GetEndAtomIdx(), b.GetBeginAtomIdx())):
            out = base()
            _addH(out, x, 1)
            _set_bond_order(out, x, y, -1)
            out.GetAtomWithIdx(y).SetFormalCharge(1)
            f = finalize(out)
            if f is None:
                continue
            fr = best_resonance(f)
            st = (ion_stability(fr), sum(1 for bb in fr.GetBonds() if bb.GetIsAromatic()))
            if best is None or st > bs:
                best, bs = out, st
    return best


# ==========================================================
# РЕАКЦИИ
# ==========================================================
def _sym(m, i):
    return m.GetAtomWithIdx(i).GetSymbol()


def _classify_e1(m, a, b):
    """Вид на разкъсването a–b (за името и априорната вероятност)."""
    A, B = m.GetAtomWithIdx(a), m.GetAtomWithIdx(b)
    het = [x for x in (A, B) if x.GetSymbol() != "C"]
    if not het:
        return "E1_cc"
    x = het[0]
    c = B if x is A else A
    if x.GetSymbol() in ("O", "N") and c.GetIntProp(AROM):
        return "E1_aryl"
    if x.GetSymbol() == "O":
        n_o_on_c = sum(1 for n in c.GetNeighbors() if n.GetSymbol() == "O")
        ring_o = any(n.GetSymbol() == "O" and n.IsInRing() and c.IsInRing() for n in c.GetNeighbors()
                     if n.GetIdx() != x.GetIdx())
        if n_o_on_c >= 2 and ring_o:
            return "E1_glyc"
        if any(_has_carbonyl(n) for n in x.GetNeighbors() if n.GetIdx() != c.GetIdx()) or _has_carbonyl(c):
            return "E1_ester"
        if x.GetTotalNumHs() > 0 and x.GetDegree() == 1:
            return "E1_water"
        return "E1_hetero"
    if x.GetSymbol() == "N":
        if _has_carbonyl(c) or any(_has_carbonyl(n) for n in x.GetNeighbors() if n.GetIdx() != c.GetIdx()):
            return "E1_amide"
        return "E1_amine"
    return "E1_hetero"


def _donors(m, b, exclude):
    """β-атоми (съседи на b) с H, които могат да дадат H и да образуват двойна връзка с b."""
    out = []
    for n in m.GetAtomWithIdx(b).GetNeighbors():
        j = n.GetIdx()
        if j == exclude or n.GetNumExplicitHs() < 1:
            continue
        bd = m.GetBondBetweenAtoms(b, j)
        if bd.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE):
            continue
        out.append(j)
    # предпочитание: OH донор (дава C=O), после C с хетероатом, после останалите
    out.sort(key=lambda j: (_sym(m, j) != "O", not any(x.GetSymbol() == "O"
                                                       for x in m.GetAtomWithIdx(j).GetNeighbors())))
    return out


def e1(m, a, b, donor, node_q, node_rad, rule=None, meta=None):
    """1,2-елиминиране: разкъсване a–b, H от donor (съсед на b) към a, двойна връзка b=donor."""
    rw = Chem.RWMol(m)
    if rw.GetBondBetweenAtoms(a, b) is None:
        return None
    rw.RemoveBond(a, b)
    if not (_addH(rw, a, 1) and _addH(rw, donor, -1) and _set_bond_order(rw, b, donor, +1)):
        return None
    r = rule or _classify_e1(m, a, b)
    desc = (f"{RULE_NAME[r]}: {_sym(m, a)}{m.GetAtomWithIdx(a).GetIntProp(ORIG)}–"
            f"{_sym(m, b)}{m.GetAtomWithIdx(b).GetIntProp(ORIG)}, H от "
            f"{_sym(m, donor)}{m.GetAtomWithIdx(donor).GetIntProp(ORIG)} → "
            f"{_sym(m, a)}{m.GetAtomWithIdx(a).GetIntProp(ORIG)}")
    return _products(rw, node_q, node_rad, r, desc, RULE_PRIOR[r], meta=meta)


def e2(m, a, b, node_q, node_rad, meta=None):
    """Индуктивно разкъсване: електронната двойка на a–b отива при a (зареден хетероатом)."""
    A = m.GetAtomWithIdx(a)
    if A.GetFormalCharge() != 1 or A.GetSymbol() not in ("O", "N", "S"):
        return None
    rw = Chem.RWMol(m)
    rw.RemoveBond(a, b)
    rw.GetAtomWithIdx(a).SetFormalCharge(0)
    rw.GetAtomWithIdx(b).SetFormalCharge(rw.GetAtomWithIdx(b).GetFormalCharge() + 1)
    desc = (f"{RULE_NAME['E2']}: {_sym(m, a)}⁺{A.GetIntProp(ORIG)}–{_sym(m, b)}"
            f"{m.GetAtomWithIdx(b).GetIntProp(ORIG)} → катион при "
            f"{_sym(m, b)}{m.GetAtomWithIdx(b).GetIntProp(ORIG)}")
    return _products(rw, node_q, node_rad, "E2", desc, RULE_PRIOR["E2"], meta=meta)


def homolytic(m, a, b, node_q, node_rad, rule="HOMO", meta=None):
    rw = Chem.RWMol(m)
    rw.RemoveBond(a, b)
    desc = (f"{RULE_NAME[rule]}: {_sym(m, a)}{m.GetAtomWithIdx(a).GetIntProp(ORIG)}–"
            f"{_sym(m, b)}{m.GetAtomWithIdx(b).GetIntProp(ORIG)}")
    return _products(rw, node_q, node_rad, rule, desc, RULE_PRIOR[rule], radical_rule=True,
                     meta=meta)


def decarboxylation(m, node_q, node_rad):
    out = []
    for c in m.GetAtoms():
        if c.GetSymbol() != "C" or c.IsInRing():
            continue
        os_ = [n for n in c.GetNeighbors() if n.GetSymbol() == "O"]
        rs = [n for n in c.GetNeighbors() if n.GetSymbol() != "O"]
        if len(os_) != 2 or len(rs) != 1:
            continue
        dbl = [o for o in os_ if m.GetBondBetweenAtoms(c.GetIdx(), o.GetIdx()).GetBondType()
               == Chem.BondType.DOUBLE]
        sng = [o for o in os_ if o not in dbl]
        if len(dbl) != 1 or len(sng) != 1:
            continue
        o2, r = sng[0], rs[0]
        rw = Chem.RWMol(m)
        rw.RemoveBond(c.GetIdx(), r.GetIdx())
        if o2.GetFormalCharge() == -1:
            rw.GetAtomWithIdx(o2.GetIdx()).SetFormalCharge(0)
            rw.GetAtomWithIdx(r.GetIdx()).SetFormalCharge(r.GetFormalCharge() - 1)
            rule = "DC_anion"
        elif o2.GetNumExplicitHs() == 1:
            _addH(rw, o2.GetIdx(), -1)
            _addH(rw, r.GetIdx(), 1)
            rule = "DC_remote"
        else:
            continue
        _set_bond_order(rw, c.GetIdx(), o2.GetIdx(), +1)
        p = _products(rw, node_q, node_rad, rule, RULE_NAME[rule], RULE_PRIOR[rule])
        if p:
            out.append(p)
    return out


def co2_lactone(m, node_q, node_rad):
    """Отделяне на CO2 от лактон/естер: R–C(=O)–O–R' → R–H + CO2 + алкен (H от β-атома на R')."""
    out = []
    for c in m.GetAtoms():
        if c.GetSymbol() != "C" or c.GetDegree() != 3:
            continue
        ci = c.GetIdx()
        od = [n for n in c.GetNeighbors() if n.GetSymbol() == "O" and
              m.GetBondBetweenAtoms(ci, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE]
        oe = [n for n in c.GetNeighbors() if n.GetSymbol() == "O" and n.GetDegree() == 2]
        rr = [n for n in c.GetNeighbors() if n.GetSymbol() == "C"]
        if len(od) != 1 or len(oe) != 1 or len(rr) != 1:
            continue
        o, ox, r = od[0], oe[0], rr[0]
        rp = [n for n in ox.GetNeighbors() if n.GetIdx() != ci][0]
        if rp.GetSymbol() != "C" or rp.GetIntProp(AROM):
            continue
        for d in _donors(m, rp.GetIdx(), ox.GetIdx()):
            if d == r.GetIdx():
                continue
            rw = Chem.RWMol(m)
            bo = m.GetBondBetweenAtoms(ci, r.GetIdx()).GetBondTypeAsDouble()
            if bo != 1:
                continue
            _addH(rw, r.GetIdx(), 1)
            _addH(rw, d, -1)
            _set_bond_order(rw, rp.GetIdx(), d, +1)
            lost = {c.GetIntProp(ORIG), o.GetIntProp(ORIG), ox.GetIntProp(ORIG)}
            charged_o = o.GetFormalCharge() == 1
            for idx in sorted([ci, o.GetIdx(), ox.GetIdx()], reverse=True):
                rw.RemoveAtom(idx)
            if charged_o:
                if len(Chem.GetMolFrags(rw.GetMol())) != 1:
                    continue
                rw = _reprotonate(rw)
                if rw is None:
                    continue
            co2 = Chem.MolFromSmiles("O=C=O")
            pr = _products(rw, node_q, node_rad, "DC_lactone", RULE_NAME["DC_lactone"],
                           RULE_PRIOR["DC_lactone"], extra_neutrals=[co2], lost_extra=lost)
            if pr:
                out.append(pr)
                break
    return out


def co_loss(m, node_q, node_rad):
    """Отделяне на CO: (1) циклична C=O между два пръстенни атома -> свиване на пръстена;
    (2) фенол/феноксид в ароматен пръстен -> свиване (C6H5O⁻ -> C5H5⁻ + CO);
    (3) алдехид R–CHO -> R–H + CO; (4) ацикличен кетон R–CO–R' -> R–R' + CO."""
    out = []
    for c in m.GetAtoms():
        if c.GetSymbol() != "C":
            continue
        ci = c.GetIdx()
        nbs = list(c.GetNeighbors())
        o_dbl = [n for n in nbs if n.GetSymbol() == "O" and
                 m.GetBondBetweenAtoms(ci, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE]
        o_sng = [n for n in nbs if n.GetSymbol() == "O" and n.GetDegree() == 1 and
                 m.GetBondBetweenAtoms(ci, n.GetIdx()).GetBondType() == Chem.BondType.SINGLE]
        ring_nb = [n for n in nbs if n.IsInRing() and m.GetBondBetweenAtoms(ci, n.GetIdx()).IsInRing()]
        rule, o = None, None
        if o_dbl and c.IsInRing() and len(ring_nb) == 2 and len(nbs) == 3:
            rule, o = "CO_ring", o_dbl[0]
        elif o_sng and c.IsInRing() and c.GetIntProp(AROM) and len(ring_nb) == 2 and len(nbs) == 3:
            rule, o = "CO_phenol", o_sng[0]
        elif o_dbl and not c.IsInRing() and c.GetNumExplicitHs() == 1 and len(nbs) == 2:
            rule, o = "CO_ald", o_dbl[0]
        elif o_dbl and not c.IsInRing() and len(nbs) == 3 and all(n.GetSymbol() == "C" for n in nbs
                                                                   if n.GetIdx() != o_dbl[0].GetIdx()):
            rule, o = "CO_ketone", o_dbl[0]
        if not rule:
            continue
        rw = Chem.RWMol(m)
        others = [n.GetIdx() for n in nbs if n.GetIdx() != o.GetIdx()]
        # валентност преди: сума от поредностите на връзките с C
        before = {j: m.GetBondBetweenAtoms(ci, j).GetBondTypeAsDouble() for j in others}
        h_c = c.GetNumExplicitHs()
        for j in others:
            rw.RemoveBond(ci, j)
        rw.RemoveBond(ci, o.GetIdx())
        if rule == "CO_ald":
            _addH(rw, others[0], 1)
        else:
            p, q = others
            rw.AddBond(p, q, Chem.BondType.SINGLE)
            deficit = {j: before[j] - 1 for j in others}
            for j, d in deficit.items():
                d = int(round(d))
                if d <= 0:
                    continue
                if rule == "CO_phenol":
                    # недостигът се покрива от H на OH или от заряда на O⁻
                    if o.GetFormalCharge() == -1:
                        rw.GetAtomWithIdx(j).SetFormalCharge(rw.GetAtomWithIdx(j).GetFormalCharge() - 1)
                    elif o.GetNumExplicitHs() >= 1:
                        _addH(rw, j, 1)
                    else:
                        break
                else:
                    break
            else:
                pass
        # махаме C и O (по низходящ индекс)
        lost = {c.GetIntProp(ORIG), o.GetIntProp(ORIG)}
        for idx in sorted([ci, o.GetIdx()], reverse=True):
            rw.RemoveAtom(idx)
        if rule == "CO_phenol" and o.GetFormalCharge() == 0 and o.GetNumExplicitHs() == 0:
            continue
        if o.GetFormalCharge() == 1:
            if rw.GetNumAtoms() == 0:
                continue
            frags = Chem.GetMolFrags(rw.GetMol())
            if len(frags) != 1:
                continue
            rw = _reprotonate(rw)
            if rw is None:
                continue
        pr = _products(rw, node_q, node_rad, rule, RULE_NAME[rule], RULE_PRIOR[rule],
                       extra_neutrals=[co_molecule()], lost_extra=lost)
        if pr:
            out.append(pr)
    return out


def rda(node_mol_aromatic, node_q, node_rad, chrom_labels=None, max_forms=12):
    """Ретро-Дилс–Алдер на шестчленни пръстени с двойна връзка, във всички Кекуле
    (резонансни) форми. Бензенови пръстени (6 ароматни C в изходната молекула) — изключени."""
    out = []
    try:
        sup = Chem.ResonanceMolSupplier(node_mol_aromatic, Chem.KEKULE_ALL)
        forms = [sup[i] for i in range(min(len(sup), max_forms))]
    except Exception:
        forms = []
    base = node_mol_aromatic
    if not forms:
        forms = [base]
    seen = set()
    for fm in forms:
        if fm is None:
            continue
        m = Chem.RWMol(fm)
        for a, a0 in zip(m.GetAtoms(), base.GetAtoms()):
            for pname in (ORIG, AROM):
                if a0.HasProp(pname):
                    a.SetIntProp(pname, a0.GetIntProp(pname))
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(a0.GetTotalNumHs())
            a.SetFormalCharge(a.GetFormalCharge())
        try:
            Chem.Kekulize(m, clearAromaticFlags=True)
        except Exception:
            continue
        m = m.GetMol()
        rings = [r for r in m.GetRingInfo().AtomRings() if len(r) == 6]
        for ring in rings:
            if all(m.GetAtomWithIdx(i).GetIntProp(AROM) and _sym(m, i) == "C" for i in ring):
                continue
            n = 6
            for k in range(n):
                r = [ring[(k + t) % n] for t in range(n)]          # r1=r2 двойна
                bt = lambda i, j: m.GetBondBetweenAtoms(r[i], r[j]).GetBondType()
                try:
                    if bt(1, 2) != Chem.BondType.DOUBLE or bt(0, 1) != Chem.BondType.SINGLE \
                            or bt(2, 3) != Chem.BondType.SINGLE or bt(3, 4) != Chem.BondType.SINGLE \
                            or bt(5, 0) != Chem.BondType.SINGLE:
                        continue
                except AttributeError:
                    continue
                if bt(4, 5) == Chem.BondType.TRIPLE:
                    continue
                key = (frozenset({r[3], r[4]}), frozenset({r[5], r[0]}))
                rw = Chem.RWMol(m)
                rw.RemoveBond(r[3], r[4])
                rw.RemoveBond(r[5], r[0])
                ok = (_set_bond_order(rw, r[0], r[1], +1) and _set_bond_order(rw, r[1], r[2], -1)
                      and _set_bond_order(rw, r[2], r[3], +1) and _set_bond_order(rw, r[4], r[5], +1))
                if not ok:
                    continue
                o34 = (m.GetAtomWithIdx(r[3]).GetIntProp(ORIG), m.GetAtomWithIdx(r[4]).GetIntProp(ORIG))
                o50 = (m.GetAtomWithIdx(r[5]).GetIntProp(ORIG), m.GetAtomWithIdx(r[0]).GetIntProp(ORIG))
                pr = _products(rw, node_q, node_rad, "RDA", RULE_NAME["RDA"], RULE_PRIOR["RDA"],
                               meta={"bonds": (o34, o50)})
                if not pr:
                    continue
                k2 = (pr["smiles"], key)
                if k2 in seen:
                    continue
                seen.add(k2)
                lab = None
                if chrom_labels:
                    l1 = chrom_labels["bonds"].get(frozenset(o34))
                    l2 = chrom_labels["bonds"].get(frozenset(o50))
                    if l1 is not None and l2 is not None:
                        side = "A" if chrom_labels["C8a"] in pr["kept"] else "B"
                        lab = f"^{{{min(l1, l2)},{max(l1, l2)}}}{side}"
                pr["label"] = lab or "RDA"
                pr["desc"] = RULE_NAME["RDA"] + (f" — {lab}" if lab else "")
                out.append(pr)
    return out


def cross_ring(m, node_q, node_rad, sugar_labels=None):
    """Разкъсване на наситен O-хетеропръстен (захар) по две несъседни връзки."""
    out = []
    for ring in m.GetRingInfo().AtomRings():
        if len(ring) not in (5, 6):
            continue
        syms = [_sym(m, i) for i in ring]
        if syms.count("O") != 1 or syms.count("C") != len(ring) - 1:
            continue
        bonds = []
        for k in range(len(ring)):
            i, j = ring[k], ring[(k + 1) % len(ring)]
            bd = m.GetBondBetweenAtoms(i, j)
            if bd.GetBondType() != Chem.BondType.SINGLE:
                bonds = []
                break
            bonds.append((i, j))
        if not bonds:
            continue
        for (b1, b2) in itertools.combinations(range(len(bonds)), 2):
            if abs(b1 - b2) in (1, len(bonds) - 1):
                continue                         # съседни връзки -> отделя се само 1 атом
            (a1, c1), (a2, c2) = bonds[b1], bonds[b2]
            variants = []
            for (x1, y1) in ((a1, c1), (c1, a1)):
                for (x2, y2) in ((a2, c2), (c2, a2)):
                    variants.append((x1, y1, x2, y2))
            for x1, y1, x2, y2 in variants:
                rw = Chem.RWMol(m)
                rw.RemoveBond(a1, c1)
                rw.RemoveBond(a2, c2)
                ok = True
                for x, y in ((x1, y1), (x2, y2)):
                    don = [d for d in _donors(rw.GetMol(), y, x) if d not in (x1, x2)]
                    if not don or not (_addH(rw, x, 1) and _addH(rw, don[0], -1)
                                       and _set_bond_order(rw, y, don[0], +1)):
                        ok = False
                        break
                if not ok:
                    continue
                pr = _products(rw, node_q, node_rad, "XR", RULE_NAME["XR"], RULE_PRIOR["XR"])
                if not pr:
                    continue
                lab = None
                if sugar_labels:
                    o1 = frozenset({m.GetAtomWithIdx(a1).GetIntProp(ORIG), m.GetAtomWithIdx(c1).GetIntProp(ORIG)})
                    o2 = frozenset({m.GetAtomWithIdx(a2).GetIntProp(ORIG), m.GetAtomWithIdx(c2).GetIntProp(ORIG)})
                    for sl in sugar_labels:
                        if o1 in sl["bonds"] and o2 in sl["bonds"]:
                            n1, n2 = sorted((sl["bonds"][o1], sl["bonds"][o2]))
                            side = "X" if sl["aglycone"] in pr["kept"] else "A"
                            lab = f"^{{{n1},{n2}}}{side}"
                pr["meta"]["bonds"] = (
                    (m.GetAtomWithIdx(a1).GetIntProp(ORIG), m.GetAtomWithIdx(c1).GetIntProp(ORIG)),
                    (m.GetAtomWithIdx(a2).GetIntProp(ORIG), m.GetAtomWithIdx(c2).GetIntProp(ORIG)))
                pr["label"] = lab or "cross-ring"
                pr["desc"] = RULE_NAME["XR"] + (f" — {lab}" if lab else "")
                out.append(pr)
                break                            # една H-ориентация на двойка е достатъчна
    return out


def radical_rules(m, node_q, node_rad):
    out = []
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        A, B = b.GetBeginAtom(), b.GetEndAtom()
        for x, c in ((A, B), (B, A)):
            # метокси / N-метил: X–CH3, X свързан с ароматен или спрегнат атом
            if c.GetSymbol() == "C" and c.GetDegree() == 1 and c.GetNumExplicitHs() == 3 \
                    and x.GetSymbol() in ("O", "N") and any(n.GetIntProp(AROM) for n in x.GetNeighbors()
                                                            if n.GetIdx() != c.GetIdx()):
                p = homolytic(m, x.GetIdx(), c.GetIdx(), node_q, node_rad, "RAD_me")
                if p:
                    out.append(p)
            # арил-O-гликозид: Ar–O–C(аномерен)
            if x.GetSymbol() == "O" and c.GetSymbol() == "C" and x.GetDegree() == 2 and \
                    any(n.GetIntProp(AROM) for n in x.GetNeighbors() if n.GetIdx() != c.GetIdx()) and \
                    sum(1 for n in c.GetNeighbors() if n.GetSymbol() == "O") >= 2 and c.IsInRing():
                p = homolytic(m, x.GetIdx(), c.GetIdx(), node_q, node_rad, "RAD_glyc")
                if p:
                    out.append(p)
    return out


def fragment_once(node_mol, allow_cc=False, labels=None):
    """Всички продукти от една стъпка на фрагментация на йона node_mol."""
    labels = labels or {}
    q = Chem.GetFormalCharge(node_mol)
    rad = nrad(node_mol)
    m = kek(node_mol)
    if m is None:
        return []
    for a, a0 in zip(m.GetAtoms(), node_mol.GetAtoms()):
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(a0.GetTotalNumHs())
        a.SetNumRadicalElectrons(a0.GetNumRadicalElectrons())
    out = []
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        hetero = _sym(m, i) != "C" or _sym(m, j) != "C"
        if not hetero and not allow_cc:
            continue
        for a, bb in ((i, j), (j, i)):
            for d in _donors(m, bb, a)[:2]:
                p = e1(m, a, bb, d, q, rad)
                if p:
                    out.append(p)
            if q > 0:
                p = e2(m, a, bb, q, rad)
                if p:
                    out.append(p)
    out += decarboxylation(m, q, rad)
    out += co_loss(m, q, rad)
    out += co2_lactone(m, q, rad)
    out += rda(node_mol, q, rad, labels.get("chrom"))
    out += cross_ring(m, q, rad, labels.get("sugars"))
    out += radical_rules(m, q, rad)
    # Y/B/Z/C етикети за гликозидните разкъсвания
    for p in out:
        if p["rule"] in ("E1_glyc", "E2", "RAD_glyc") and labels.get("sugars"):
            ag = [s["aglycone"] for s in labels["sugars"]]
            if any(a in p["kept"] for a in ag):
                p.setdefault("label", "Y" if p["rule"] != "RAD_glyc" else "[Y−H]•")
            else:
                p.setdefault("label", "B")
    return out


# ==========================================================
# ЕТИКЕТИ: хроман (Ma et al.) и захари (Domon & Costello)
# ==========================================================
_CHROMANE = Chem.MolFromSmarts("[#8;R]1~[#6;R]~[#6;R]~[#6;R]~[c;R]2:[c;R]:[c;R]:[c;R]:[c;R]:[c;R]:2~1")


def structure_labels(mol):
    lab = {}
    mt = mol.GetSubstructMatch(_CHROMANE)
    if mt:
        pairs = {0: (9, 0), 1: (0, 1), 2: (1, 2), 3: (2, 3), 4: (3, 4)}
        lab["chrom"] = {"bonds": {frozenset({mt[i], mt[j]}): k for k, (i, j) in pairs.items()},
                        "C8a": mt[9]}
    sugars = []
    for ring in mol.GetRingInfo().AtomRings():
        syms = [mol.GetAtomWithIdx(i).GetSymbol() for i in ring]
        if len(ring) not in (5, 6) or syms.count("O") != 1:
            continue
        if any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        o = [i for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == "O"][0]
        k = ring.index(o)
        nbs = [ring[(k + 1) % len(ring)], ring[(k - 1) % len(ring)]]
        c1, agl = None, None
        for c in nbs:
            for n in mol.GetAtomWithIdx(c).GetNeighbors():
                if n.GetIdx() in ring:
                    continue
                if n.GetSymbol() == "O" and n.GetDegree() == 2 or n.GetIsAromatic():
                    c1, agl = c, n.GetIdx()
        if c1 is None:
            continue
        # подредба: O5(0) C1 C2 ... ; връзка t = (атом t, атом t+1)
        seq = [o]
        step = 1 if ring[(k + 1) % len(ring)] == c1 else -1
        for t in range(1, len(ring)):
            seq.append(ring[(k + step * t) % len(ring)])
        bonds = {frozenset({seq[t], seq[(t + 1) % len(seq)]}): t for t in range(len(seq))}
        sugars.append({"bonds": bonds, "aglycone": agl, "C1": c1})
    if sugars:
        lab["sugars"] = sugars
    return lab


# ==========================================================
# ДЪРВО НА ФРАГМЕНТАЦИЯТА (MSⁿ)
# ==========================================================
def ion_stability(ion):
    """Колко добре е стабилизиран зарядът/радикалът (евристика 0.2–1)."""
    s = 1.0
    for a in ion.GetAtoms():
        q = a.GetFormalCharge()
        if q == 0:
            continue
        sym = a.GetSymbol()
        conj = a.GetIsAromatic() or any(n.GetIsAromatic() or any(b.GetBondType() != Chem.BondType.SINGLE
                                                                  for b in n.GetBonds())
                                        for n in a.GetNeighbors())
        if q < 0:
            if sym in ("O", "S"):
                s = 1.0 if conj else 0.75
            elif sym == "N":
                s = 0.8 if conj else 0.5
            elif sym == "C":
                s = 0.6 if conj else 0.25
        else:
            if sym in ("N", "O", "S") and a.GetTotalNumHs() > 0:
                s = 1.0
            elif sym == "C":
                lone = any(n.GetSymbol() in ("O", "N", "S") for n in a.GetNeighbors())
                deg = sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "C")
                s = 0.95 if (lone or a.GetIsAromatic()) else 0.8 if conj else \
                    {3: 0.65, 2: 0.4}.get(deg, 0.2)
            else:
                s = 0.9
    if nrad(ion):
        s *= 0.75
    return s


def build_tree(mol, adduct, peaks=None, tol_ppm=5.0, depth=2, beam=40, allow_cc=False,
               min_mz=40.0):
    """Дърво на фрагментацията. Връща (възли, корени, бележка).
    Възел: dict с ion, smiles, mz, counts, score, depth, parent (smiles), rule, desc, label,
    loss (от родителя), total_loss (от прекурсора), kept/lost (оригинални атоми)."""
    import numpy as np
    note = ADDUCT_NOTES.get(adduct, "")
    eff = adduct
    if adduct in ("[M+FA-H]-", "[M+Cl]-"):
        eff = "[M-H]-"
    elif adduct in ("[M+NH4]+", "[M+Na]+", "[M+K]+"):
        eff = "[M+H]+"
    roots = precursor_ions(mol, eff)
    if not roots:
        return {}, [], note or "Няма подходящо място за йонизация при този адукт."
    labels = structure_labels(mol)
    pk = None
    if peaks is not None and len(peaks):
        pk = np.sort(np.asarray(peaks, float))

    def matches(mz):
        if pk is None:
            return False
        t = mz * tol_ppm / 1e6
        k = np.searchsorted(pk, mz - t)
        return k < len(pk) and pk[k] <= mz + t

    nodes = {}
    all_atoms = set(range(mol.GetNumAtoms()))
    level = []
    root_keys = []
    for rm, site, w in roots:
        key = smi(rm)
        c, q, mz = info(rm)
        nodes[key] = {"ion": rm, "smiles": key, "mz": mz, "counts": c, "score": w, "depth": 0,
                      "parent": None, "rule": "precursor", "desc": f"прекурсор: заряд на {site}",
                      "label": "прекурсор", "loss": "", "total_loss": {}, "kept": all_atoms,
                      "lost": set(), "neutrals": [], "site": site}
        root_keys.append(key)
        level.append(key)
    for d in range(1, depth + 1):
        new = []
        for pkey in level:
            par = nodes[pkey]
            for p in fragment_once(par["ion"], allow_cc, labels):
                if p["mz"] < min_mz:
                    continue
                stab = ion_stability(p["ion"])
                nb = 1.12 if p["loss_name"] else 1.0
                sc = par["score"] * p["prior"] * stab * nb * (0.92 if d > 1 else 1.0)
                key = p["smiles"]
                if key in nodes and nodes[key]["score"] >= sc:
                    continue
                total = F.add_counts(par["total_loss"], p["loss_counts"])
                nodes[key] = {"ion": p["ion"], "smiles": key, "mz": p["mz"], "counts": p["counts"],
                              "score": sc, "depth": d, "parent": pkey, "rule": p["rule"],
                              "desc": p["desc"], "label": p.get("label"), "loss": p["loss"],
                              "loss_name": p["loss_name"], "neutrals": p["neutrals"],
                              "total_loss": total, "kept": p["kept"],
                              "lost": par["lost"] | p["lost"], "rad": p["rad"]}
                new.append(key)
        if d == depth:
            break
        new = list(dict.fromkeys(new))
        new.sort(key=lambda k: (not matches(nodes[k]["mz"]), -nodes[k]["score"]))
        level = new[:beam]
    return nodes, root_keys, note


def path_to(nodes, key):
    out = []
    while key is not None:
        out.append(nodes[key])
        key = nodes[key]["parent"]
    return list(reversed(out))


def match_peaks(nodes, peaks_df, tol_ppm, min_rel=0.5, precursor_mz=None):
    """За всеки пик — подредени кандидати (възли) в рамките на толеранса."""
    import numpy as np
    res = {}
    keys = [k for k, n in nodes.items() if n["depth"] > 0]
    mzs = np.array([nodes[k]["mz"] for k in keys]) if keys else np.array([])
    for _, r in peaks_df.iterrows():
        mz, it = float(r["m/z"]), float(r["Rel. Abundance"])
        if it < min_rel:
            continue
        if precursor_mz and abs(mz - precursor_mz) < 0.01:
            continue
        if not len(mzs):
            continue
        sel = np.nonzero(np.abs((mzs - mz) / mzs * 1e6) <= tol_ppm)[0]
        cands = sorted((keys[i] for i in sel), key=lambda k: -nodes[k]["score"])
        res[mz] = {"int": it, "cands": cands}
    return res


# ==========================================================
# РЪЧНО РЯЗАНЕ (избрани връзки)
# ==========================================================
def cut_selected(mol, adduct, bond_ids, allow_radicals=True):
    """Продуктите от разкъсване на точно избраните връзки, за всеки протомер.
    Връща (списък продукти, бележка). Продукт: като от fragment_once + 'site', 'score'."""
    eff = "[M-H]-" if adduct in ("[M+FA-H]-", "[M+Cl]-") else (
        "[M+H]+" if adduct in ("[M+NH4]+", "[M+Na]+", "[M+K]+") else adduct)
    roots = precursor_ions(mol, eff)
    labels = structure_labels(mol)
    seen = {}
    bond_ids = list(bond_ids)
    pairs = [(mol.GetBondWithIdx(b).GetBeginAtomIdx(), mol.GetBondWithIdx(b).GetEndAtomIdx())
             for b in bond_ids]
    ri = mol.GetRingInfo()
    for rm, site, w in roots:
        q, rad = Chem.GetFormalCharge(rm), nrad(rm)
        m = kek(rm)
        if m is None:
            continue
        for a, a0 in zip(m.GetAtoms(), rm.GetAtoms()):
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(a0.GetTotalNumHs())
        prods = []
        if len(pairs) == 1:
            i, j = pairs[0]
            for a, b in ((i, j), (j, i)):
                for d in _donors(m, b, a):
                    p = e1(m, a, b, d, q, rad)
                    if p:
                        prods.append(p)
                if q > 0:
                    p = e2(m, a, b, q, rad)
                    if p:
                        prods.append(p)
            if allow_radicals:
                p = homolytic(m, i, j, q, rad)
                if p:
                    prods.append(p)
                for p in radical_rules(m, q, rad):
                    if {i, j} <= set(range(m.GetNumAtoms())) and _same_bond(p, rm, i, j):
                        prods.append(p)
        else:
            want = {frozenset(pp) for pp in pairs}
            if len(pairs) == 2:
                for p in rda(rm, q, rad, labels.get("chrom")):
                    if {frozenset(x) for x in p["meta"].get("bonds", ())} == want:
                        prods.append(p)
                for p in co_loss(m, q, rad):
                    prods.append(p) if _co_matches(rm, p, pairs) else None
            # последователни 1,2-елиминирания по всяка връзка
            prods += _multi_e1(m, pairs, q, rad)
            for p in cross_ring(m, q, rad, labels.get("sugars")):
                if {frozenset(x) for x in p["meta"].get("bonds", ())} == want:
                    prods.append(p)
        for p in prods:
            p["site"] = site
            p["score"] = w * p["prior"] * ion_stability(p["ion"]) * (1.12 if p["loss_name"] else 1.0)
            key = (F.fmt_formula(p["counts"]), p["loss"])
            if key in seen and seen[key]["score"] >= p["score"]:
                continue
            seen[key] = p
    res = sorted(seen.values(), key=lambda p: (p["rad"] > 0, -p["score"]))
    return res


def _same_bond(p, rm, i, j):
    oi, oj = rm.GetAtomWithIdx(i).GetIntProp(ORIG), rm.GetAtomWithIdx(j).GetIntProp(ORIG)
    return (oi in p["kept"]) != (oj in p["kept"])


def _co_matches(rm, p, pairs):
    lost = p["lost"]
    return all((rm.GetAtomWithIdx(i).GetIntProp(ORIG) in lost) != (rm.GetAtomWithIdx(j).GetIntProp(ORIG) in lost)
               for i, j in pairs)


def _multi_e1(m, pairs, q, rad):
    """Няколко връзки наведнъж: всяка с 1,2-елиминиране (H към хетероатома, ако има)."""
    out = []
    orients = []
    for i, j in pairs:
        o = [(i, j), (j, i)]
        o.sort(key=lambda t: _sym(m, t[0]) == "C")      # H предимно към хетероатома
        orients.append(o)
    for combo in itertools.product(*orients):
        rw = Chem.RWMol(m)
        ok = True
        for a, b in combo:
            if rw.GetBondBetweenAtoms(a, b) is None:
                ok = False
                break
            rw.RemoveBond(a, b)
        if not ok:
            continue
        for a, b in combo:
            cur = rw.GetMol()
            don = [d for d in _donors(cur, b, a) if all(d not in (x, y) for x, y in combo)]
            if not don or not (_addH(rw, a, 1) and _addH(rw, don[0], -1)
                               and _set_bond_order(rw, b, don[0], +1)):
                ok = False
                break
        if not ok:
            continue
        p = _products(rw, q, rad, "E1_hetero",
                      "последователни разкъсвания с H-пренос (" + ", ".join(
                          f"{_sym(m, a)}{a}–{_sym(m, b)}{b}" for a, b in combo) + ")",
                      RULE_PRIOR["E1_hetero"] ** len(combo))
        if p:
            out.append(p)
    return out
