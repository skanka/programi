# -*- coding: utf-8 -*-
"""
fragmentation.py
================
Фрагментационен модел за идентификация — това, което превръща "масата съвпада"
в "спектърът се обяснява".

Три независими механизма, всеки с различна доказателствена стойност:

1. ДИАГНОСТИЧНИ ЙОНИ ОТ ЛИТЕРАТУРАТА (`AGLYCONE_IONS`)
   Конкретни фрагментни йони, докладвани за конкретни аглукони — RDA (ретро-
   Дилс-Алдер) разпад на C-пръстена по номенклатурата на Ma et al. (1997) и
   Domon & Costello (1988), плюс характерни загуби. Съвпадението тук е най-
   силното доказателство: то различава изомери с еднаква брутна формула
   (лутеолин срещу кемпферол — и двата C15H10O6).

2. КЛАСОВИ ПРАВИЛА (`CLASS_LOSSES`, `CONJUGATE_FORMULAS`)
   Отцепвания, характерни за целия клас: стъпаловидно сваляне на захарите,
   декарбоксилиране при фенолните киселини, загуба на CH3• при метоксилираните.
   Отделно се пазят диагностиките, които различават C- от O-гликозидите
   (загуби 120 и 90 Da от самата захар — те НЕ се срещат при O-гликозидите).

3. ОБЯСНЕНИЕ ЧРЕЗ ПОДФОРМУЛА
   Всеки наблюдаван пик трябва да е съставен от атоми, които прекурсорът
   действително притежава. Дял от интензитета на спектъра, който НЕ може да се
   изрази като подформула на кандидата, е аргумент срещу този кандидат.
   Работи без структура и без RDKit.
"""

import re

# ==========================================================
# АТОМНИ МАСИ (локално копие, за да е модулът самостоятелен)
# ==========================================================
_A = {"C": 12.0, "H": 1.007825032, "O": 15.994914620, "N": 14.003074004,
      "S": 31.972071174, "Na": 22.989769282, "K": 38.963706487,
      "Cl": 34.968852682, "P": 30.973761998}
_E = 0.00054858
_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse(formula):
    out = {}
    for el, num in _TOKEN.findall((formula or "").replace("+", "").replace("-", "")):
        if el and el in _A:
            out[el] = out.get(el, 0) + (int(num) if num else 1)
    return out


def mass_of(counts):
    return sum(_A[el] * n for el, n in counts.items() if el in _A)


def fmt(counts):
    order = ["C", "H"] + sorted(k for k in counts if k not in ("C", "H"))
    return "".join(f"{el}{counts[el]}" if counts[el] > 1 else el
                   for el in order if counts.get(el, 0) > 0)


def add(a, b, times=1):
    out = dict(a)
    for el, n in b.items():
        out[el] = out.get(el, 0) + n * times
    return out


def sub(a, b, times=1):
    out = dict(a)
    for el, n in b.items():
        out[el] = out.get(el, 0) - n * times
    return out


def is_nonneg(counts):
    return all(v >= 0 for v in counts.values())


# ==========================================================
# 1. ФОРМУЛИ НА КОНЮГАТИТЕ
# ==========================================================
# Досега конюгатите бяха само маси. Формулите позволяват да се сглоби реалната
# брутна формула на прекурсора (аглукон + захари) и оттам всичко останало.
CONJUGATE_FORMULAS = {
    "Hexose (Глюкоза/Галактоза)": "C6H10O5",
    "Deoxyhexose (Рамноза)": "C6H10O4",
    "Pentose (Арабиноза/Ксилоза)": "C5H8O4",
    "Rutinoside (Хексоза+Дезоксихексоза)": "C12H20O9",
    "Glucuronide": "C6H8O6",
    "Sulfate": "SO3",
    "Malonyl": "C3H2O3",
    "Acetyl": "C2H2O",
    "Galloyl": "C7H4O4",
    "Feruloyl": "C10H8O3",
}

# Захарни остатъци в реда, в който реално се свалят
_SUGAR_STEPS = {
    "Rutinoside (Хексоза+Дезоксихексоза)": [
        ("C6H10O4", "загуба на рамноза (146.058) от рутинозид"),
        ("C12H20O9", "загуба на целия рутинозид (308.111)"),
    ],
    "Hexose (Глюкоза/Галактоза)": [("C6H10O5", "загуба на хексоза (162.053)")],
    "Deoxyhexose (Рамноза)": [("C6H10O4", "загуба на дезоксихексоза (146.058)")],
    "Pentose (Арабиноза/Ксилоза)": [("C5H8O4", "загуба на пентоза (132.042)")],
    "Glucuronide": [("C6H8O6", "загуба на глюкуронова киселина (176.032)")],
    "Sulfate": [("SO3", "загуба на сулфат (79.957)")],
    "Malonyl": [("C3H2O3", "загуба на малонил (86.000)"),
                ("CO2", "декарбоксилиране на малонила")],
    "Acetyl": [("C2H2O", "загуба на ацетил (42.011)")],
    "Galloyl": [("C7H4O4", "загуба на галоил (152.011)")],
    "Feruloyl": [("C10H8O3", "загуба на феруloил (176.047)")],
}

# C-гликозидите НЕ свалят захарта цялата — те я разкъсват вътрешно.
# Загубите 120 и 90 Da са диагностични и отсъстват при O-гликозидите.
C_GLYCOSIDE_LOSSES = [
    ("C4H8O4", "0,2X⁻ разкъсване на C-хексозата (−120.042) — типично за C-гликозид"),
    ("C3H6O3", "0,3X⁻ разкъсване на C-хексозата (−90.032) — типично за C-гликозид"),
    ("C4H6O3", "вътрешно разкъсване на C-захарта (−102.032)"),
]

# ==========================================================
# 2. ЗАГУБИ ПО КЛАС
# ==========================================================
# (формула на неутралната загуба, описание, тегло) — теглото отразява колко
# информативно е съвпадението: общите загуби като H2O се срещат навсякъде и
# доказват малко, докато загубата на CH3• насочва към метоксилна група.
GENERIC_LOSSES = [
    ("H2O", "дехидратация", 0.4),
    ("CO", "декарбонилиране", 0.6),
    ("CO2", "декарбоксилиране", 0.8),
    ("C2H2O", "загуба на кетен", 0.7),
    ("CH2O2", "загуба на мравчена киселина", 0.6),
]

CLASS_LOSSES = {
    "Флавоноид / флавоноиден гликозид": [
        ("CH3", "загуба на метилов радикал (метоксилна група)", 1.0),
        ("C2H2O", "RDA-съпътстваща загуба на кетен", 0.8),
        ("C3H4O", "RDA разпад на C-пръстена", 1.0),
    ],
    "Изофлавон / пренилиран флавоноид": [
        ("CH3", "загуба на метилов радикал (метоксилна група)", 1.0),
        ("C4H8", "разпад на пренилова верига", 1.0),
        ("C3H4O", "RDA разпад на C-пръстена", 0.9),
    ],
    "Фенолна киселина / прост фенол": [
        ("CO2", "декарбоксилиране — характерно за фенолните киселини", 1.0),
        ("CH3", "загуба на метилов радикал (метокси)", 0.9),
        ("H2O", "дехидратация", 0.4),
    ],
    "Кумарин / фуранокумарин": [
        ("CO", "загуба на CO от лактонния пръстен", 1.0),
        ("CH3", "загуба на метилов радикал (метокси)", 1.0),
        ("C4H8", "разпад на пренилова/изопентенилова верига", 0.9),
        ("C5H8", "загуба на изопренова единица", 0.9),
    ],
    "Антоцианин": [
        ("H2O", "дехидратация на флавилиевия катион", 0.4),
    ],
    "Терпен / терпеноид": [
        ("H2O", "дехидратация", 0.5),
        ("C5H8", "загуба на изопренова единица", 1.0),
        ("CH3", "загуба на метилов радикал", 0.6),
    ],
    "Стерол": [
        ("H2O", "дехидратация", 0.6),
        ("C2H4O2", "загуба на оцетна киселина (ацетат)", 0.9),
    ],
    "Мастна киселина / естер": [
        ("H2O", "дехидратация", 0.5),
        ("CO2", "декарбоксилиране", 0.8),
        ("CH4O", "загуба на метанол (метилов естер)", 0.9),
    ],
}

# ==========================================================
# 3. ДИАГНОСТИЧНИ ЙОНИ ОТ ЛИТЕРАТУРАТА
# ==========================================================
# Ключът е нормализирано име на аглукона. Стойността е списък от
# (елементен състав НА ЙОНА, етикет, полярност). Полярност: "-" или "+".
# Тези йони са това, което различава изомерите: лутеолин и кемпферол имат една
# и съща формула C15H10O6, но напълно различни RDA фрагменти.
AGLYCONE_IONS = {
    "quercetin": [
        # Y0 йони на 3-O-гликозидите (Hvattum & Ekeberg 2003; Ablajan et al. 2006):
        # радикалният аглукон [Y0−H]⁻• е характерен за флавонол-3-O-гликозидите
        ("C15H8O7", "[Y0−H]⁻• радикален аглукон m/z 300.0276 (3-O-гликозид)", "-"),
        ("C15H9O7", "Y0⁻ аглукон кверцетин m/z 301.0354", "-"),
        ("C7H3O4", "¹,³A⁻ (RDA, A-пръстен) m/z 151.0037", "-"),
        ("C8H3O5", "¹,²A⁻ (RDA) m/z 178.9986", "-"),
        ("C7H5O2", "¹,³B⁻ (B-пръстен) m/z 121.0295", "-"),
        ("C7H5O4", "¹,³A⁺ (RDA) m/z 153.0182", "+"),
    ],
    "kaempferol": [
        ("C15H8O6", "[Y0−H]⁻• радикален аглукон m/z 284.0326 (3-O-гликозид)", "-"),
        ("C15H9O6", "Y0⁻ аглукон кемпферол m/z 285.0405", "-"),
        ("C7H3O4", "¹,³A⁻ (RDA, A-пръстен) m/z 151.0037", "-"),
        ("C6H5O", "¹,³B⁻ (B-пръстен) m/z 93.0346", "-"),
        ("C11H7O3", "характерен фрагмент m/z 187.0401", "-"),
    ],
    "luteolin": [
        ("C7H3O4", "¹,³A⁻ (RDA, A-пръстен) m/z 151.0037", "-"),
        ("C8H5O2", "¹,³B⁻ (B-пръстен) m/z 133.0295", "-"),
        ("C10H7O3", "характерен фрагмент m/z 175.0401", "-"),
    ],
    "apigenin": [
        ("C7H3O4", "¹,³A⁻ (RDA, A-пръстен) m/z 151.0037", "-"),
        ("C8H5O", "¹,³B⁻ (B-пръстен) m/z 117.0346", "-"),
        ("C8H5O3", "⁰,⁴B⁻ m/z 149.0244", "-"),
    ],
    "myricetin": [
        ("C7H3O4", "¹,³A⁻ (RDA, A-пръстен) m/z 151.0037", "-"),
        ("C8H3O5", "¹,²A⁻ m/z 178.9986", "-"),
        ("C7H5O3", "¹,³B⁻ m/z 137.0244", "-"),
    ],
    "isorhamnetin": [
        ("C15H8O7", "[M−H−CH3•]⁻• радикаланион m/z 300.0276 — метоксилна група", "-"),
        ("C7H3O4", "¹,³A⁻ m/z 151.0037", "-"),
    ],
    "naringenin": [
        ("C7H3O4", "¹,³A⁻ (RDA) m/z 151.0037", "-"),
        ("C8H7O", "¹,³B⁻ m/z 119.0503", "-"),
        ("C6H3O2", "⁰,⁴A⁻ m/z 107.0139", "-"),
    ],
    "hesperetin": [
        ("C15H10O6", "[M−H−CH3•]⁻• m/z 286.0483 — метоксилна група", "-"),
        ("C8H4O4", "¹,³A⁻-серия m/z 164.0115", "-"),
        ("C7H4O3", "фрагмент m/z 136.0166", "-"),
    ],
    "eriodictyol": [
        ("C7H3O4", "¹,³A⁻ m/z 151.0037", "-"),
        ("C8H7O2", "¹,³B⁻ m/z 135.0452", "-"),
    ],
    "catechin": [
        ("C15H11O5", "[M−H−H2O]⁻ m/z 271.0612", "-"),
        ("C14H13O4", "[M−H−CO2]⁻ m/z 245.0819", "-"),
        ("C8H7O3", "¹,³A⁻ m/z 151.0401", "-"),
        ("C7H5O3", "¹,³B⁻ m/z 137.0244", "-"),
        ("C6H5O3", "флороглуцинолов A-пръстен m/z 125.0244", "-"),
        ("C6H5O2", "фрагмент m/z 109.0295", "-"),
    ],
    "epicatechin": [
        ("C14H13O4", "[M−H−CO2]⁻ m/z 245.0819", "-"),
        ("C7H5O4", "¹,³A⁻ m/z 153.0193", "-"),
        ("C6H5O3", "флороглуцинолов A-пръстен m/z 125.0244", "-"),
    ],
    "taxifolin": [
        ("C15H9O6", "[M−H−H2O]⁻ m/z 285.0405", "-"),
        ("C7H3O4", "¹,³A⁻ m/z 151.0037", "-"),
        ("C6H5O3", "фрагмент m/z 125.0244", "-"),
    ],
    "genistein": [
        ("C8H5O2", "¹,³B⁻ m/z 133.0295", "-"),
        ("C8H7O4", "фрагмент m/z 167.0350", "-"),
        ("C14H9O4", "[M−H−CO]⁻ m/z 241.0506", "-"),
    ],
    "daidzein": [
        ("C14H9O3", "[M−H−CO]⁻ m/z 225.0557", "-"),
        ("C13H9O2", "[M−H−2CO]⁻ m/z 197.0608", "-"),
        ("C8H5O", "B-пръстенен фрагмент m/z 117.0346", "-"),
    ],
    "caffeic acid": [
        ("C8H7O2", "[M−H−CO2]⁻ m/z 135.0452", "-"),
        ("C7H7O", "фрагмент m/z 107.0503", "-"),
    ],
    "ferulic acid": [
        ("C9H6O4", "[M−H−CH3•]⁻• m/z 178.0271 — метоксилна група", "-"),
        ("C9H9O2", "[M−H−CO2]⁻ m/z 149.0608", "-"),
        ("C8H6O2", "фрагмент m/z 134.0373", "-"),
    ],
    "coumaric acid": [
        ("C8H7O", "[M−H−CO2]⁻ m/z 119.0503", "-"),
        ("C6H5O", "фрагмент m/z 93.0346", "-"),
    ],
    "gallic acid": [
        ("C6H5O3", "[M−H−CO2]⁻ m/z 125.0244", "-"),
        ("C5H5O2", "фрагмент m/z 97.0295", "-"),
    ],
    "protocatechuic acid": [
        ("C6H5O2", "[M−H−CO2]⁻ m/z 109.0295", "-"),
        ("C6H3O", "фрагмент m/z 91.0189", "-"),
    ],
    "vanillic acid": [
        ("C7H4O4", "[M−H−CH3•]⁻• m/z 152.0115", "-"),
        ("C7H7O2", "[M−H−CO2]⁻ m/z 123.0452", "-"),
    ],
    "syringic acid": [
        ("C8H7O4", "[M−H−CH3•]⁻• m/z 167.0350", "-"),
        ("C8H9O3", "[M−H−CO2]⁻ m/z 153.0557", "-"),
    ],
    "sinapic acid": [
        ("C10H9O5", "[M−H−CH3•]⁻• m/z 209.0455", "-"),
        ("C9H9O3", "фрагмент m/z 165.0557", "-"),
    ],
    "quinic acid": [
        ("C7H11O6", "хинат [хининова к-на −H]⁻ m/z 191.0561", "-"),
        ("C7H9O5", "фрагмент m/z 173.0455", "-"),
        ("C6H7O4", "фрагмент m/z 143.0350", "-"),
        ("C6H7O3", "фрагмент m/z 127.0401", "-"),
    ],
    "ellagic acid": [
        ("C14H4O7", "[M−H−OH•]⁻• m/z 283.9962", "-"),
        ("C13H5O6", "[M−H−CO2]⁻ m/z 257.0091", "-"),
        ("C12H5O5", "[M−H−2CO2]⁻ m/z 229.0142", "-"),
    ],
    "psoralen": [
        ("C10H7O", "[M+H−CO]⁺ m/z 143.0491", "+"),
        ("C9H7", "фрагмент m/z 115.0542", "+"),
    ],
    "bergapten": [
        ("C11H6O4", "[M+H−CH3•]⁺• m/z 202.0261 — метоксилна група", "+"),
        ("C10H6O3", "[M+H−CH3−CO]⁺ m/z 174.0311", "+"),
        ("C9H6O2", "фрагмент m/z 146.0362", "+"),
    ],
    "xanthotoxin": [
        ("C11H6O4", "[M+H−CH3•]⁺• m/z 202.0261", "+"),
        ("C10H6O3", "[M+H−CH3−CO]⁺ m/z 174.0311", "+"),
    ],
    "scopoletin": [
        ("C9H4O4", "[M−H−CH3•]⁻• m/z 176.0115", "-"),
        ("C8H4O3", "[M−H−CH3−CO]⁻• m/z 148.0166", "-"),
        ("C7H4O2", "фрагмент m/z 120.0217", "-"),
    ],
    "umbelliferone": [
        ("C8H5O2", "[M−H−CO]⁻ m/z 133.0295", "-"),
        ("C7H5O", "фрагмент m/z 105.0346", "-"),
    ],
    "esculetin": [
        ("C8H5O3", "[M−H−CO]⁻ m/z 149.0244", "-"),
        ("C7H5O2", "фрагмент m/z 121.0295", "-"),
    ],
    "loliolide": [
        ("C11H15O2", "[M−H−H2O]⁻ m/z 179.1078", "-"),
        ("C9H11O", "фрагмент m/z 135.0815", "-"),
    ],
    "cyanidin": [
        ("C15H11O6", "аглукон-катион цианидин m/z 287.0550", "+"),
    ],
    "pelargonidin": [
        ("C15H11O5", "аглукон-катион пеларгонидин m/z 271.0601", "+"),
    ],
    "peonidin": [
        ("C16H13O6", "аглукон-катион пеонидин m/z 301.0707", "+"),
    ],
    "mangiferin": [
        ("C15H9O7", "[M−H−120]⁻ m/z 301.0354 — C-гликозид", "-"),
        ("C16H11O8", "[M−H−90]⁻ m/z 331.0459 — C-гликозид", "-"),
    ],
    "vitexin": [
        ("C17H11O6", "[M−H−120]⁻ m/z 311.0561 — C-гликозид", "-"),
        ("C18H13O7", "[M−H−90]⁻ m/z 341.0667 — C-гликозид", "-"),
    ],
    "isovitexin": [
        ("C17H11O6", "[M−H−120]⁻ m/z 311.0561 — C-гликозид", "-"),
        ("C18H13O7", "[M−H−90]⁻ m/z 341.0667 — C-гликозид", "-"),
    ],
    "orientin": [
        ("C17H11O7", "[M−H−120]⁻ m/z 327.0510 — C-гликозид", "-"),
    ],
    "isoorientin": [
        ("C17H11O7", "[M−H−120]⁻ m/z 327.0510 — C-гликозид", "-"),
    ],
}

# Синоними на аглукони, за да се хване ядрото от името на гликозида
_AGLYCONE_ALIASES = {
    "rutin": "quercetin", "isoquercetin": "quercetin", "isoquercitrin": "quercetin",
    "hyperoside": "quercetin", "quercitrin": "quercetin", "quercitin": "quercetin",
    "astragalin": "kaempferol", "nicotiflorin": "kaempferol", "keampferol": "kaempferol",
    "cynaroside": "luteolin", "cynarosid": "luteolin",
    "naringin": "naringenin", "hesperidin": "hesperetin", "diosmin": "diosmetin",
    "genistin": "genistein", "daidzin": "daidzein",
    "chlorogenic acid": "quinic acid", "caffeoylquinic acid": "quinic acid",
    "coumaroylquinic acid": "quinic acid", "feruloylquinic acid": "quinic acid",
    "epigallocatechin": "catechin", "gallocatechin": "catechin",
    "ficusin": "psoralen", "methoxsalen": "xanthotoxin",
    "5-methoxypsoralen": "bergapten", "8-methoxypsoralen": "xanthotoxin",
    "dihydroquercetin": "taxifolin",
    "protocatechuic": "protocatechuic acid", "p-coumaric acid": "coumaric acid",
    "m-coumaric acid": "coumaric acid", "chlorgenic acid": "quinic acid",
}


def detect_aglycone(name, aliases=()):
    """Разпознава ядрото на съединението по името му (и по синонимите му)."""
    text = " ".join([name or ""] + list(aliases)).lower()
    text = text.replace("′", "'").replace("-", " ")
    best = None
    for key in list(AGLYCONE_IONS) + list(_AGLYCONE_ALIASES):
        if re.search(r"\b" + re.escape(key) + r"", text):
            canon = _AGLYCONE_ALIASES.get(key, key)
            if canon in AGLYCONE_IONS and (best is None or len(key) > len(best[0])):
                best = (key, canon)
    return best[1] if best else None


def _is_c_glycoside(name, aliases=()):
    text = " ".join([name or ""] + list(aliases)).lower()
    if re.search(r"\bc\s*-\s*(hexosid|glucosid|pentosid|glycosid)", text):
        return True
    return any(k in text for k in ("vitexin", "orientin", "schaftoside", "mangiferin",
                                   "vicenin", "isoschaftoside"))


# ==========================================================
# ПРЕДСКАЗВАНЕ НА ЙОНИ ЗА ЕДИН КАНДИДАТ
# ==========================================================
def predict_ions(candidate, precursor_mz, polarity, conjugates=()):
    """Списък с очаквани фрагментни йони за конкретния кандидат.

    Всеки запис: {mz, label, weight, kind}. `kind` е "диагностичен" (литературен
    йон за точно това ядро — най-силното доказателство), "захарен" (отцепване на
    конюгата) или "класов" (обща за класа загуба).
    """
    name = candidate.get("name", "")
    aliases = candidate.get("aliases", []) or []
    cls = candidate.get("class", "")
    sign = -1.0 if polarity == "-" else 1.0
    out = []
    seen_mz = set()

    def push(mz, label, weight, kind):
        if mz <= 20:
            return
        key = round(mz, 3)
        if key in seen_mz:
            return
        seen_mz.add(key)
        out.append({"mz": mz, "label": label, "weight": weight, "kind": kind})

    # --- 0. референтни фрагменти от собствената библиотека (най-силно) ---
    # Важат само за същата полярност и адукт и само за цялото съединение (без
    # хипотетични конюгати) — спектърът е измерен точно за този йон.
    if not conjugates:
        cand_adduct = candidate.get("adduct", "")
        for rs in candidate.get("ref_spectra", []) or []:
            if rs.get("polarity") and rs["polarity"] != polarity:
                continue
            if rs.get("adduct") and cand_adduct and rs["adduct"] != cand_adduct:
                continue
            for fm, _fi in rs.get("fragments", []):
                push(float(fm), f"референтен фрагмент {float(fm):.4f} (библиотека)", 2.0,
                     "диагностичен")

    # --- 1. диагностични литературни йони на ядрото ---
    core = detect_aglycone(name, aliases)
    if core:
        for ion_formula, label, pol in AGLYCONE_IONS[core]:
            if pol != polarity:
                continue
            counts = parse(ion_formula)
            # съхранената формула е съставът НА ЙОНА: анионът носи допълнителен
            # електрон, катионът е с един по-малко
            mz = mass_of(counts) + (_E if polarity == "-" else -_E)
            push(mz, f"{label} [{core}]", 2.0, "диагностичен")

    # --- 2. отцепване на конюгатите (стъпаловидно) ---
    cumulative = {}
    for conj in conjugates:
        for loss_f, label in _SUGAR_STEPS.get(conj, []):
            cumulative = parse(loss_f)
            push(precursor_mz - mass_of(cumulative), label, 1.5, "захарен")

    # името също може да издава гликозид, дори без конюгатно съвпадение
    text = " ".join([name] + list(aliases)).lower()
    if _is_c_glycoside(name, aliases):
        for loss_f, label in C_GLYCOSIDE_LOSSES:
            push(precursor_mz - mass_of(parse(loss_f)), label, 1.8, "захарен")
    else:
        for marker, conj in (("rutinos", "Rutinoside (Хексоза+Дезоксихексоза)"),
                             ("hexosid", "Hexose (Глюкоза/Галактоза)"),
                             ("glucosid", "Hexose (Глюкоза/Галактоза)"),
                             ("galactosid", "Hexose (Глюкоза/Галактоза)"),
                             ("rhamnosid", "Deoxyhexose (Рамноза)"),
                             ("pentosid", "Pentose (Арабиноза/Ксилоза)"),
                             ("arabinos", "Pentose (Арабиноза/Ксилоза)"),
                             ("xylosid", "Pentose (Арабиноза/Ксилоза)"),
                             ("rutin", "Rutinoside (Хексоза+Дезоксихексоза)"),
                             ("naringin", "Rutinoside (Хексоза+Дезоксихексоза)"),
                             ("hesperidin", "Rutinoside (Хексоза+Дезоксихексоза)"),
                             ("isoquercetin", "Hexose (Глюкоза/Галактоза)"),
                             ("astragalin", "Hexose (Глюкоза/Галактоза)"),
                             ("quercitrin", "Deoxyhexose (Рамноза)")):
            if marker in text:
                for loss_f, label in _SUGAR_STEPS.get(conj, []):
                    push(precursor_mz - mass_of(parse(loss_f)), label, 1.5, "захарен")

    # --- 3. класови и общи загуби ---
    for loss_f, label, w in CLASS_LOSSES.get(cls, []) + GENERIC_LOSSES:
        push(precursor_mz - mass_of(parse(loss_f)), f"−{loss_f}: {label}", w, "класов")

    out.sort(key=lambda d: -d["weight"])
    return out


# ==========================================================
# ОБЯСНЕНИЕ НА ПИК КАТО ПОДФОРМУЛА НА ПРЕКУРСОРА
# ==========================================================
def precursor_counts(candidate, conjugates=(), adduct_delta=None):
    """Елементен състав на прекурсорната НЕУТРАЛНА молекула според кандидата:
    ядро + всички конюгати, с които е направено съвпадението."""
    counts = parse(candidate.get("formula", ""))
    for conj in conjugates:
        f = CONJUGATE_FORMULAS.get(conj)
        if f:
            counts = add(counts, parse(f))
    if adduct_delta:
        counts = add(counts, adduct_delta)
    return counts


def explain_peak(peak_mz, prec_counts, polarity, tol_ppm, allow_radical=True):
    """Търси подформула на прекурсора, отговаряща на този пик.

    Ограничението е реално химично: фрагментът не може да съдържа атом, който
    молекулата няма. Затова броят кандидат-формули е малък и проверката е
    строга — далеч по-строга от общата CHO таблица.
    Връща (формула_на_загубата, формула_на_йона, грешка_ppm) или None.
    """
    sign_e = _E if polarity == "-" else -_E
    h_shift = -1 if polarity == "-" else 1     # [M−H]⁻ / [M+H]⁺ логика за фрагмента
    tol = peak_mz * tol_ppm / 1e6

    best = None
    maxC = prec_counts.get("C", 0)
    maxO = prec_counts.get("O", 0)
    maxN = prec_counts.get("N", 0)
    maxS = prec_counts.get("S", 0)
    maxH = prec_counts.get("H", 0)

    for c in range(1, maxC + 1):
        rest_c = peak_mz - sign_e - c * _A["C"]
        if rest_c < -tol:
            break
        for o in range(0, maxO + 1):
            rest_o = rest_c - o * _A["O"]
            if rest_o < -tol:
                break
            for n in range(0, maxN + 1):
                rest_n = rest_o - n * _A["N"]
                if rest_n < -tol:
                    break
                for s_at in range(0, maxS + 1):
                    rest = rest_n - s_at * _A["S"]
                    if rest < -tol:
                        break
                    h = int(round(rest / _A["H"]))
                    if h < 0 or h > maxH:
                        continue
                    ion = {"C": c, "H": h, "O": o, "N": n, "S": s_at}
                    calc = mass_of(ion) + sign_e
                    err = abs(calc - peak_mz)
                    if err > tol:
                        continue
                    # фрагментът трябва да се "събира" в прекурсора
                    neutral_ion = dict(ion)
                    neutral_ion["H"] = neutral_ion["H"] - h_shift
                    loss = sub(prec_counts, neutral_ion)
                    if not is_nonneg(loss):
                        continue
                    rdbe = c - (h + 0) / 2.0 + n / 2.0 + 1
                    if rdbe < -0.5:
                        continue
                    if not allow_radical and abs(rdbe - round(rdbe)) > 1e-6:
                        continue
                    ppm = (calc - peak_mz) / peak_mz * 1e6
                    if best is None or abs(ppm) < abs(best[2]):
                        best = (fmt({k: v for k, v in loss.items() if v > 0}) or "—",
                                fmt({k: v for k, v in ion.items() if v > 0}), ppm)
    return best


# Разлика между ¹³C и ¹²C — разстоянието между изотопните пикове
ISOTOPE_SPACING = 1.0033548


def detect_isotope_peaks(peaks, intensities, tol_ppm=15.0):
    """Пикове, които са изотопни спътници (M+1, M+2) на по-интензивен пик.

    Изотопните пикове не са фрагменти — те не бива нито да се тълкуват като
    отцепвания, нито да се броят срещу кандидата като "необяснени".
    """
    iso = set()
    peaks = list(peaks)
    for mz in peaks:
        # Таванът 2.5 mDa е задължителен: ¹³C (1.00335) и +H (1.00783) се различават
        # само с 4.5 mDa, т.е. 15 ppm при m/z 300. С чист ppm толеранс реални
        # фрагменти като Y0⁻ 301.0354 до радикалния аглукон 300.0276 се
        # „изхвърляха" като изотопи.
        tol = min(mz * tol_ppm / 1e6, 0.0025)
        for k in (1, 2):
            parent = mz - k * ISOTOPE_SPACING
            for other in peaks:
                if abs(other - parent) <= tol:
                    i_self = intensities.get(round(mz, 4), 0.0)
                    i_parent = intensities.get(round(other, 4), 0.0)
                    if i_parent > i_self:
                        iso.add(round(mz, 4))
    return iso


def annotate_spectrum(candidate, precursor_mz, peaks, polarity, tol_ppm,
                      conjugates=(), intensities=None):
    """Пълно обяснение на спектъра за един кандидат.

    Връща (списък анотации, обобщение). Обобщението съдържа дела на обяснения
    интензитет и броя съвпаднали диагностични йони — двете числа, на които
    после стъпва оценката.
    """
    conjugates = list(conjugates or [])
    prec = precursor_counts(candidate, conjugates)
    predicted = predict_ions(candidate, precursor_mz, polarity, conjugates)

    intensities = intensities or {}

    # Прекурсорът се включва при търсенето на изотопи: неговият M+1 спътник е
    # сред фрагментните пикове, но родителят му не е — без това M+1 пикът на
    # прекурсора остава "необяснен" и наказва всеки кандидат.
    isotopes = detect_isotope_peaks(list(peaks) + [precursor_mz], intensities)

    # Знаменателят е интензитетът на ФРАГМЕНТИТЕ (без прекурсора и без изотопните
    # спътници): прекурсорът не може да бъде „обяснен" като фрагмент, затова
    # включването му занижаваше дела при всеки кандидат — силно при MS1 спектри,
    # където прекурсорът е базовият пик.
    total_int = sum(intensities.get(round(m, 4), 0.0) for m in peaks
                    if round(m, 4) not in isotopes) or 1.0

    annotations = []
    matched_diag = 0
    matched_weight = 0.0
    explained_int = 0.0
    n_considered = 0

    for mz in peaks:
        if round(mz, 4) in isotopes:
            annotations.append({
                "m/z": round(mz, 4),
                "Интензитет (%)": round(intensities.get(round(mz, 4), 0.0), 2),
                "Тълкуване": "изотопен пик (¹³C спътник) — не е фрагмент",
                "Вид": "изотоп",
                "Формула на йона": "—",
                "Неутрална загуба": "—",
                "Грешка (ppm)": None,
            })
            continue
        n_considered += 1
        tol = mz * tol_ppm / 1e6
        hit = None
        for p in predicted:
            if abs(p["mz"] - mz) <= tol:
                hit = p
                break
        sub_expl = explain_peak(mz, prec, polarity, tol_ppm)
        inten = intensities.get(round(mz, 4), 0.0)

        if hit:
            matched_weight += hit["weight"]
            if hit["kind"] == "диагностичен":
                matched_diag += 1
            explained_int += inten
            annotations.append({
                "m/z": round(mz, 4),
                "Интензитет (%)": round(inten, 2),
                "Тълкуване": hit["label"],
                "Вид": hit["kind"],
                "Формула на йона": sub_expl[1] if sub_expl else "—",
                "Неутрална загуба": sub_expl[0] if sub_expl else "—",
                "Грешка (ppm)": round(sub_expl[2], 2) if sub_expl else
                                round((hit["mz"] - mz) / mz * 1e6, 2),
            })
        elif sub_expl:
            explained_int += inten * 0.5      # обяснен състав, но без известно правило
            annotations.append({
                "m/z": round(mz, 4),
                "Интензитет (%)": round(inten, 2),
                "Тълкуване": f"съвместим с кандидата (загуба на {sub_expl[0]})",
                "Вид": "подформула",
                "Формула на йона": sub_expl[1],
                "Неутрална загуба": sub_expl[0],
                "Грешка (ppm)": round(sub_expl[2], 2),
            })
        else:
            annotations.append({
                "m/z": round(mz, 4),
                "Интензитет (%)": round(inten, 2),
                "Тълкуване": "НЕ се обяснява с този кандидат",
                "Вид": "необяснен",
                "Формула на йона": "—",
                "Неутрална загуба": "—",
                "Грешка (ppm)": None,
            })

    summary = {
        "n_peaks": n_considered,
        "n_isotope": len(isotopes),
        "n_diagnostic": matched_diag,
        "n_rule_matched": sum(1 for a in annotations if a["Вид"] in
                              ("диагностичен", "захарен", "класов")),
        "n_unexplained": sum(1 for a in annotations if a["Вид"] == "необяснен"),
        "explained_intensity_frac": min(1.0, explained_int / total_int),
        "matched_weight": matched_weight,
        "aglycone": detect_aglycone(candidate.get("name", ""),
                                    candidate.get("aliases", []) or []),
        "has_reference_ions": bool(detect_aglycone(candidate.get("name", ""),
                                                   candidate.get("aliases", []) or []))
                              or any("(библиотека)" in p["label"] for p in predicted),
    }
    return annotations, summary
