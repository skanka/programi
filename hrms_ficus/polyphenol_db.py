# -*- coding: utf-8 -*-
"""
polyphenol_db.py
=================
Модул с база данни от полифеноли, парсер на молекулни формули,
изчисляване на точна (моноизотопна) маса и функции за запазване/
зареждане на потребителски добавени съединения (персистентност в JSON).
"""

import json
import os
import re

# ==========================================================
# ТОЧНИ (МОНОИЗОТОПНИ) АТОМНИ МАСИ
# Стойности на най-разпространения изотоп на всеки елемент, съгласно
# NIST Atomic Weights and Isotopic Compositions (CODATA/AME2020 basis).
# ==========================================================
ATOMIC_MASSES = {
    "C": 12.000000,       # 12C, дефиниращ изотоп на атомната маса
    "H": 1.007825032,     # 1H
    "O": 15.994914620,    # 16O
    "N": 14.003074004,    # 14N
    "S": 31.972071174,    # 32S
    "Cl": 34.968852682,   # 35Cl
    "Na": 22.989769282,   # 23Na
    "K": 38.963706487,    # 39K
    "I": 126.904473,      # 127I — добавен: липсваше в предишна версия и водеше
                           # до тихо занижена маса за йод-съдържащи съединения
    "P": 30.973761998,    # 31P
    "F": 18.998403163,    # 19F
    "Br": 78.918337601,   # 79Br
    # Елементи, които се срещат в дериватизирани проби и микроелементи.
    # ВАЖНО: липсата на елемент тук НЕ трябва да се игнорира — по-рано
    # `parse_formula` тихо изхвърляше непознатите елементи, заради което
    # силилираните производни получаваха занижена маса (C18H40O6Si4 се
    # смяташе като 352.28 вместо 464.19 — с цели 112 Da по-малко).
    "Si": 27.976926535,   # 28Si — триметилсилилни производни (GC-MS дериватизация)
    "Se": 79.916521800,   # 80Se
    "B": 11.009305360,    # 11B
    "Li": 7.016003437,    # 7Li
    "Mg": 23.985041697,   # 24Mg
    "Ca": 39.962590863,   # 40Ca
    "Mn": 54.938043900,   # 55Mn
    "Fe": 55.934936300,   # 56Fe
    "Cu": 62.929597200,   # 63Cu
    "Zn": 63.929142200,   # 64Zn
}
MASS_ELECTRON = 0.00054858  # маса на електрон (CODATA)
MASS_PROTON = 1.007276467   # маса на протон = maca(1H) - маса(e-) (CODATA)

# ==========================================================
# АДУКТИ / ЙОНИЗАЦИОННИ РЕЖИМИ
# ==========================================================
# Всяка стойност е "маса на адукта", която се прибавя към неутралната
# маса, за да се получи m/z на йона (или се изважда за анализ в обратна посока).
IONIZATION_MODES = {
    "[M+H]+":    MASS_PROTON,
    "[M+Na]+":   ATOMIC_MASSES["Na"] - MASS_ELECTRON,
    "[M+K]+":    ATOMIC_MASSES["K"] - MASS_ELECTRON,
    "[M+NH4]+":  14.003074004 + 4 * 1.007825032 - MASS_ELECTRON,   # NH4+
    "[M-H]-":   -MASS_PROTON,
    "[M+Cl]-":   ATOMIC_MASSES["Cl"] + MASS_ELECTRON,
    "[M+FA-H]-": (ATOMIC_MASSES["C"] + 2 * ATOMIC_MASSES["H"] + 2 * ATOMIC_MASSES["O"]) - MASS_PROTON,  # + HCOOH - H
    "Fragment+": -MASS_ELECTRON,
    "Fragment-":  MASS_ELECTRON,
    "M (неутрална, без адукт)": 0.0,                          # директно сравнение на маса (напр. GC-MS/EI молекулен йон)
}

POSITIVE_MODES = ["[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "Fragment+"]
NEGATIVE_MODES = ["[M-H]-", "[M+Cl]-", "[M+FA-H]-", "Fragment-"]
ALL_MODES = POSITIVE_MODES + NEGATIVE_MODES + ["M (неутрална, без адукт)"]

# ==========================================================
# РАЗШИРЕН НАБОР АДУКТИ ЗА ТЪРСЕНЕ
# ==========================================================
# Едно съединение рядко се вижда само като [M+H]+ или [M-H]-. Неутралните
# лактони и терпеноиди (лолиолид, локсиран, марместин) нямат киселинен протон и
# в негативен ESI често излизат главно като формиатен адукт [M+HCOO]- или като
# димер [2M-H]-, а не като [M-H]-. Затова търсенето може да обходи целия набор
# на избраната полярност наведнъж.
#
# Всеки запис е (брой молекули в йона, добавка към масата):
#   m/z = (n * неутрална маса + добавка)
MASS_H2O = 2 * ATOMIC_MASSES["H"] + ATOMIC_MASSES["O"]

EXTENDED_ADDUCTS = {
    # --- позитивни ---
    "[M+H]+":       (1, MASS_PROTON),
    "[M+NH4]+":     (1, ATOMIC_MASSES["N"] + 4 * ATOMIC_MASSES["H"] - MASS_ELECTRON),
    "[M+Na]+":      (1, ATOMIC_MASSES["Na"] - MASS_ELECTRON),
    "[M+K]+":       (1, ATOMIC_MASSES["K"] - MASS_ELECTRON),
    "[M+H-H2O]+":   (1, MASS_PROTON - MASS_H2O),
    "[2M+H]+":      (2, MASS_PROTON),
    "[2M+Na]+":     (2, ATOMIC_MASSES["Na"] - MASS_ELECTRON),
    # --- негативни ---
    "[M-H]-":       (1, -MASS_PROTON),
    "[M+Cl]-":      (1, ATOMIC_MASSES["Cl"] + MASS_ELECTRON),
    "[M+FA-H]-":    (1, ATOMIC_MASSES["C"] + 2 * ATOMIC_MASSES["H"]
                        + 2 * ATOMIC_MASSES["O"] - MASS_PROTON),
    "[M-H-H2O]-":   (1, -MASS_PROTON - MASS_H2O),
    "[2M-H]-":      (2, -MASS_PROTON),
    # --- без адукт (GC-MS/EI молекулен йон) ---
    "M+• (EI)":     (1, -MASS_ELECTRON),
}

POSITIVE_ADDUCT_SET = ["[M+H]+", "[M+NH4]+", "[M+Na]+", "[M+K]+",
                       "[M+H-H2O]+", "[2M+H]+", "[2M+Na]+"]
NEGATIVE_ADDUCT_SET = ["[M-H]-", "[M+FA-H]-", "[M+Cl]-", "[M-H-H2O]-", "[2M-H]-"]
NEUTRAL_ADDUCT_SET = ["M+• (EI)"]


def adduct_set_for(mode):
    """Всички адукти със същата полярност като избрания режим."""
    if mode == "M (неутрална, без адукт)":
        return NEUTRAL_ADDUCT_SET
    if mode in POSITIVE_MODES or mode in POSITIVE_ADDUCT_SET:
        return POSITIVE_ADDUCT_SET
    return NEGATIVE_ADDUCT_SET


def opposite_polarity_set(mode):
    """Наборът адукти с ОБРАТНАТА полярност — за диагностика, когато в
    избраната полярност няма съвпадение."""
    if mode == "M (неутрална, без адукт)":
        return POSITIVE_ADDUCT_SET + NEGATIVE_ADDUCT_SET
    if mode in POSITIVE_MODES or mode in POSITIVE_ADDUCT_SET:
        return NEGATIVE_ADDUCT_SET
    return POSITIVE_ADDUCT_SET

# Елементен състав, който адуктът добавя/отнема спрямо неутралната формула
# (използва се за коректно генериране на пълната йонна брутна формула, а не
# само текстов етикет). Знакът "-1" за H означава загуба на един водороден атом.
ADDUCT_ELEMENT_DELTA = {
    "[M+H]+":    ({"H": 1}, "+"),
    "[M+Na]+":   ({"Na": 1}, "+"),
    "[M+K]+":    ({"K": 1}, "+"),
    "[M+NH4]+":  ({"N": 1, "H": 4}, "+"),
    "[M-H]-":    ({"H": -1}, "-"),
    "[M+Cl]-":   ({"Cl": 1}, "-"),
    "[M+FA-H]-": ({"C": 1, "H": 1, "O": 2}, "-"),   # нетно: + CH2O2 (мравчена к-на) - H
    "Fragment+": ({}, "+"),
    "Fragment-": ({}, "-"),
    "M (неутрална, без адукт)": ({}, ""),
}

# Ред на елементите в изведените брутни формули: система на Hill
# (C първи, H втори, после останалите елементи в стриктен азбучен ред).
_ELEMENT_DISPLAY_ORDER = ["C", "H", "Br", "Cl", "F", "I", "K", "N", "Na", "O", "P", "S"]


def format_ion_formula(c, h, o=0, mode="[M+H]+", counts=None):
    """Строи ПЪЛНАТА елементна брутна формула на йона (вкл. реалните атоми на
    адукта — Na, K, NH4, Cl и т.н.), а не само текстов етикет.

    Може да се извика по два начина:
      format_ion_formula(15, 10, 7, "[M+H]+")        -> само C/H/O (стар начин)
      format_ion_formula(0, 0, 0, mode, counts={...}) -> произволни елементи,
        напр. азот- и сяросъдържащи съединения (аминокиселини, алкалоиди).
    Връща низ като 'C15H11O7+' или 'C16H21NO9+' (за [M+NH4]+).
    """
    delta, charge = ADDUCT_ELEMENT_DELTA.get(mode, ({}, ""))
    if counts is None:
        counts = {"C": c, "H": h, "O": o}
    else:
        counts = dict(counts)
    for el, n in delta.items():
        counts[el] = counts.get(el, 0) + n
    parts = []
    for el in _ELEMENT_DISPLAY_ORDER:
        n = counts.get(el, 0)
        if n > 0:
            parts.append(f"{el}{n}" if n > 1 else el)
    # елементи извън подредбата по Хил (за всеки случай) — по азбучен ред
    for el in sorted(counts):
        if el not in _ELEMENT_DISPLAY_ORDER and counts[el] > 0:
            parts.append(f"{el}{counts[el]}" if counts[el] > 1 else el)
    return "".join(parts) + charge


# ==========================================================
# ИМЕНА НА ЧЕСТО СРЕЩАНИ ОТЦЕПВАНИЯ (NEUTRAL LOSSES)
# ==========================================================
KNOWN_LOSS_NAMES = {
    "H2O": ("Вода", "Дехидратация"),
    "CO": ("Въглероден оксид", "Декарбонилиране"),
    "CO2": ("Въглероден диоксид", "Декарбоксилиране"),
    "CH3": ("Метилов радикал", "Деметилиране (радикал)"),
    "CH4": ("Метан", ""),
    "OH": ("Хидроксилна група", ""),
    "C2H4": ("Етилен", ""),
    "C2H2O": ("Кетен (Ацетат)", "Деацетилиране"),
    "CH4O": ("Метанол", "Деметилиране"),
    "CH2O2": ("Мравчена киселина", ""),
    "C3H4O": ("Акролеин / Пръстен", "RDA фрагментация"),
    "C3H6": ("Пропилен", ""),
    "C2H4O2": ("Оцетна киселина", "Деацетилиране"),
}

# Конюгати / гликозилни и фаза-II загуби — маса + коментар за интерпретация
CONJUGATE_LOSSES = {
    "Hexose (Глюкоза/Галактоза)":        (162.0528, "гликозилиране (хексоза)"),
    "Deoxyhexose (Рамноза)":             (146.0579, "гликозилиране (дезоксихексоза)"),
    "Pentose (Арабиноза/Ксилоза)":       (132.0423, "гликозилиране (пентоза)"),
    "Rutinoside (Хексоза+Дезоксихексоза)": (308.1107, "рутинозид"),
    "Glucuronide":                       (176.0321, "фаза-II метаболит (глюкурониране)"),
    "Sulfate":                           (79.9568, "фаза-II метаболит (сулфатиране)"),
    "Malonyl":                           (86.0004, "малонилиране"),
    "Acetyl":                            (42.0106, "ацетилиране"),
    "Galloyl":                           (152.0110, "галоилиране"),
    "Feruloyl":                          (176.0473, "феруloилиране"),
}

# ==========================================================
# ПАРСЕР НА ФОРМУЛИ И ИЗЧИСЛЕНИЕ НА МАСА
# ==========================================================
_FORMULA_TOKEN_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(formula_str):
    """Връща dict {елемент: брой} от низ като 'C15H10O7'."""
    formula_str = (formula_str or "").strip().replace("+", "").replace("-", "")
    counts = {}
    for el, num in _FORMULA_TOKEN_RE.findall(formula_str):
        if not el:
            continue
        if el not in ATOMIC_MASSES:
            continue
        counts[el] = counts.get(el, 0) + (int(num) if num else 1)
    return counts


def unknown_elements(formula_str):
    """Елементите във формулата, за които няма таблична атомна маса.

    Съществува, защото `parse_formula` пропуска непознатите елементи — ако
    никой не проверява това, масата излиза тихо занижена, а сгрешена маса в
    база за идентификация е по-опасна от липсваща.
    """
    formula_str = (formula_str or "").strip().replace("+", "").replace("-", "")
    found = set()
    for el, _ in _FORMULA_TOKEN_RE.findall(formula_str):
        if el and el not in ATOMIC_MASSES:
            found.add(el)
    return sorted(found)


def compute_mass(formula_str):
    """Точна (моноизотопна) маса на неутрална формула.

    Връща 0.0, ако формулата е празна, неразбираема ИЛИ съдържа елемент без
    таблична маса — така извикващият код (валидацията при добавяне на
    съединение, изграждането на базата) вижда проблема, вместо да получи
    правдоподобно изглеждащо, но грешно число.
    """
    if unknown_elements(formula_str):
        return 0.0
    counts = parse_formula(formula_str)
    return sum(ATOMIC_MASSES[el] * n for el, n in counts.items())


def formula_ratios(formula_str):
    """H/C и O/C съотношения — за химична правдоподобност."""
    counts = parse_formula(formula_str)
    c = counts.get("C", 0)
    h = counts.get("H", 0)
    o = counts.get("O", 0)
    if c == 0:
        return None, None
    return h / c, o / c


def rdbe(c, h, o=0, n=0, halogens=0):
    """Пръстени + двойни връзки (RDBE / DBE). Кислородът и сярата не влияят;
    азотът добавя +0.5, халогените -0.5 (както при класическата формула)."""
    return c - (h + halogens) / 2.0 + n / 2.0 + 1


def is_chemically_plausible(c, h, o, hc_range=(0.3, 2.5), oc_range=(0.0, 1.2),
                            n=0, s_atoms=0, halogens=0, allow_radical=False):
    """Валентни/RDBE проверки + типични H/C и O/C граници за полифеноли.

    `allow_radical=True` разрешава полуцяло RDBE — това е нормално за
    нечетноелектронни (радикалкатионни) фрагменти, напр. след загуба на CH3•,
    и за халоген-съдържащи съединения.
    """
    if c <= 0:
        return False
    d = rdbe(c, h, o, n, halogens)
    if d < 0:
        return False
    if not allow_radical and abs(d - round(d)) > 1e-6:
        return False
    hc = h / c
    oc = (o / c) if c else 0
    if not (hc_range[0] <= hc <= hc_range[1]):
        return False
    if not (oc_range[0] <= oc <= oc_range[1]):
        return False
    return True


# ==========================================================
# ВГРАДЕНА БАЗА ДАННИ С ПОЛИФЕНОЛИ (~90 СЪЕДИНЕНИЯ)
# ==========================================================
# adduct_included=True   -> формулата описва самия йон (напр. антоцианидинови
#                            катиони, които съществуват като флавилиеви катиони)
BUILTIN_DB = [
    # --- Флавоноли ---
    {"name": "Quercetin", "name_bg": "Кверцетин", "formula": "C15H10O7", "class": "Флавонол"},
    {"name": "Kaempferol", "name_bg": "Кемпферол", "formula": "C15H10O6", "class": "Флавонол"},
    {"name": "Myricetin", "name_bg": "Мирицетин", "formula": "C15H10O8", "class": "Флавонол"},
    {"name": "Isorhamnetin", "name_bg": "Изорамнетин", "formula": "C16H12O7", "class": "Флавонол"},
    {"name": "Fisetin", "name_bg": "Физетин", "formula": "C15H10O6", "class": "Флавонол"},
    {"name": "Galangin", "name_bg": "Галангин", "formula": "C15H10O5", "class": "Флавонол"},
    {"name": "Morin", "name_bg": "Морин", "formula": "C15H10O7", "class": "Флавонол"},
    {"name": "Rhamnetin", "name_bg": "Рамнетин", "formula": "C16H12O6", "class": "Флавонол"},
    {"name": "Quercetin-3-O-glucoside", "name_bg": "Кверцетин-3-глюкозид (изокверцитрин)", "formula": "C21H20O12", "class": "Флавонол гликозид"},
    {"name": "Quercetin-3-O-galactoside", "name_bg": "Хиперозид", "formula": "C21H20O12", "class": "Флавонол гликозид"},
    {"name": "Quercetin-3-O-rhamnoside", "name_bg": "Кверцитрин", "formula": "C21H20O11", "class": "Флавонол гликозид"},
    {"name": "Rutin", "name_bg": "Рутин (кверцетин-3-рутинозид)", "formula": "C27H30O16", "class": "Флавонол гликозид"},
    {"name": "Kaempferol-3-O-glucoside", "name_bg": "Астрагалин", "formula": "C21H20O11", "class": "Флавонол гликозид"},
    {"name": "Kaempferol-3-O-rutinoside", "name_bg": "Никотифлорин", "formula": "C27H30O15", "class": "Флавонол гликозид"},
    {"name": "Myricetin-3-O-glucoside", "name_bg": "Мирицетин-3-глюкозид", "formula": "C21H20O13", "class": "Флавонол гликозид"},
    {"name": "Isorhamnetin-3-O-glucoside", "name_bg": "Изорамнетин-3-глюкозид", "formula": "C22H22O12", "class": "Флавонол гликозид"},

    # --- Флавони ---
    {"name": "Apigenin", "name_bg": "Апигенин", "formula": "C15H10O5", "class": "Флавон"},
    {"name": "Luteolin", "name_bg": "Лутеолин", "formula": "C15H10O6", "class": "Флавон"},
    {"name": "Chrysin", "name_bg": "Хризин", "formula": "C15H10O4", "class": "Флавон"},
    {"name": "Diosmetin", "name_bg": "Диосметин", "formula": "C16H12O6", "class": "Флавон"},
    {"name": "Baicalein", "name_bg": "Байкалеин", "formula": "C15H10O5", "class": "Флавон"},
    {"name": "Wogonin", "name_bg": "Вогонин", "formula": "C16H12O5", "class": "Флавон"},
    {"name": "Tangeretin", "name_bg": "Тангеретин", "formula": "C20H20O7", "class": "Флавон"},
    {"name": "Nobiletin", "name_bg": "Нобилетин", "formula": "C21H22O8", "class": "Флавон"},
    {"name": "Apigenin-7-O-glucoside", "name_bg": "Апигенин-7-глюкозид", "formula": "C21H20O10", "class": "Флавон гликозид"},
    {"name": "Luteolin-7-O-glucoside", "name_bg": "Лутеолин-7-глюкозид", "formula": "C21H20O11", "class": "Флавон гликозид"},
    {"name": "Vitexin", "name_bg": "Витексин (C-гликозид)", "formula": "C21H20O10", "class": "Флавон C-гликозид"},
    {"name": "Orientin", "name_bg": "Ориентин (C-гликозид)", "formula": "C21H20O11", "class": "Флавон C-гликозид"},
    {"name": "Diosmin", "name_bg": "Диосмин", "formula": "C28H32O15", "class": "Флавон гликозид"},

    # --- Флавонони ---
    {"name": "Naringenin", "name_bg": "Нарингенин", "formula": "C15H12O5", "class": "Флавонон"},
    {"name": "Hesperetin", "name_bg": "Хесперетин", "formula": "C16H14O6", "class": "Флавонон"},
    {"name": "Eriodictyol", "name_bg": "Ериодиктиол", "formula": "C15H12O6", "class": "Флавонон"},
    {"name": "Pinocembrin", "name_bg": "Пиноцембрин", "formula": "C15H12O4", "class": "Флавонон"},
    {"name": "Naringin", "name_bg": "Нарингин", "formula": "C27H32O14", "class": "Флавонон гликозид"},
    {"name": "Hesperidin", "name_bg": "Хесперидин", "formula": "C28H34O15", "class": "Флавонон гликозид"},
    {"name": "Neohesperidin", "name_bg": "Неохесперидин", "formula": "C28H34O15", "class": "Флавонон гликозид"},

    # --- Флаван-3-оли ---
    {"name": "Catechin", "name_bg": "Катехин", "formula": "C15H14O6", "class": "Флаван-3-ол"},
    {"name": "Epicatechin", "name_bg": "Епикатехин", "formula": "C15H14O6", "class": "Флаван-3-ол"},
    {"name": "Epigallocatechin", "name_bg": "Епигалокатехин", "formula": "C15H14O7", "class": "Флаван-3-ол"},
    {"name": "Gallocatechin", "name_bg": "Галокатехин", "formula": "C15H14O7", "class": "Флаван-3-ол"},
    {"name": "Epicatechin gallate", "name_bg": "Епикатехин галат (ECG)", "formula": "C22H18O10", "class": "Флаван-3-ол галат"},
    {"name": "Epigallocatechin gallate", "name_bg": "Епигалокатехин галат (EGCG)", "formula": "C22H18O11", "class": "Флаван-3-ол галат"},
    {"name": "Catechin gallate", "name_bg": "Катехин галат", "formula": "C22H18O10", "class": "Флаван-3-ол галат"},
    {"name": "Procyanidin B1", "name_bg": "Прокианидин B1", "formula": "C30H26O12", "class": "Проантоцианидин"},
    {"name": "Procyanidin B2", "name_bg": "Прокианидин B2", "formula": "C30H26O12", "class": "Проантоцианидин"},
    {"name": "Procyanidin C1", "name_bg": "Прокианидин C1 (тример)", "formula": "C45H38O18", "class": "Проантоцианидин"},

    # --- Фенолни киселини ---
    {"name": "Gallic acid", "name_bg": "Галова киселина", "formula": "C7H6O5", "class": "Фенолна киселина"},
    {"name": "Protocatechuic acid", "name_bg": "Протокатехова киселина", "formula": "C7H6O4", "class": "Фенолна киселина"},
    {"name": "Vanillic acid", "name_bg": "Ванилинова киселина", "formula": "C8H8O4", "class": "Фенолна киселина"},
    {"name": "Syringic acid", "name_bg": "Сирингова киселина", "formula": "C9H10O5", "class": "Фенолна киселина"},
    {"name": "p-Hydroxybenzoic acid", "name_bg": "п-Хидроксибензоена киселина", "formula": "C7H6O3", "class": "Фенолна киселина"},
    {"name": "Salicylic acid", "name_bg": "Салицилова киселина", "formula": "C7H6O3", "class": "Фенолна киселина"},
    {"name": "Ellagic acid", "name_bg": "Елагова киселина", "formula": "C14H6O8", "class": "Фенолна киселина"},
    {"name": "Caffeic acid", "name_bg": "Кафеена киселина", "formula": "C9H8O4", "class": "Хидроксициннамова к-на"},
    {"name": "Ferulic acid", "name_bg": "Ферулова киселина", "formula": "C10H10O4", "class": "Хидроксициннамова к-на"},
    {"name": "Sinapic acid", "name_bg": "Синапинова киселина", "formula": "C11H12O5", "class": "Хидроксициннамова к-на"},
    {"name": "p-Coumaric acid", "name_bg": "п-Кумарова киселина", "formula": "C9H8O3", "class": "Хидроксициннамова к-на"},
    {"name": "o-Coumaric acid", "name_bg": "о-Кумарова киселина", "formula": "C9H8O3", "class": "Хидроксициннамова к-на"},
    {"name": "Chlorogenic acid (5-CQA)", "name_bg": "Хлорогенова киселина (5-CQA)", "formula": "C16H18O9", "class": "Хидроксициннамова к-на"},
    {"name": "Neochlorogenic acid (3-CQA)", "name_bg": "Неохлорогенова киселина", "formula": "C16H18O9", "class": "Хидроксициннамова к-на"},
    {"name": "Cryptochlorogenic acid (4-CQA)", "name_bg": "Криптохлорогенова киселина", "formula": "C16H18O9", "class": "Хидроксициннамова к-на"},
    {"name": "3,5-Dicaffeoylquinic acid", "name_bg": "3,5-Дикафеоилхинова киселина", "formula": "C25H24O12", "class": "Хидроксициннамова к-на"},
    {"name": "Rosmarinic acid", "name_bg": "Розмаринова киселина", "formula": "C18H16O8", "class": "Хидроксициннамова к-на"},
    {"name": "Cichoric acid", "name_bg": "Цикорова киселина", "formula": "C22H18O12", "class": "Хидроксициннамова к-на"},

    # --- Стилбени ---
    {"name": "Resveratrol", "name_bg": "Ресвератрол", "formula": "C14H12O3", "class": "Стилбен"},
    {"name": "Piceid", "name_bg": "Пицеид (ресвератрол-3-глюкозид)", "formula": "C20H22O8", "class": "Стилбен гликозид"},
    {"name": "Pterostilbene", "name_bg": "Птеростилбен", "formula": "C16H16O3", "class": "Стилбен"},
    {"name": "Viniferin", "name_bg": "Виниферин (димер)", "formula": "C28H22O6", "class": "Стилбен димер"},

    # --- Лигнани ---
    {"name": "Secoisolariciresinol", "name_bg": "Секоизоларицирезинол", "formula": "C20H26O6", "class": "Лигнан"},
    {"name": "Pinoresinol", "name_bg": "Пинорезинол", "formula": "C20H22O6", "class": "Лигнан"},
    {"name": "Matairesinol", "name_bg": "Матаирезинол", "formula": "C20H22O6", "class": "Лигнан"},
    {"name": "Syringaresinol", "name_bg": "Сирингарезинол", "formula": "C22H26O8", "class": "Лигнан"},

    # --- Изофлавони ---
    {"name": "Genistein", "name_bg": "Генистеин", "formula": "C15H10O5", "class": "Изофлавон"},
    {"name": "Daidzein", "name_bg": "Даидзеин", "formula": "C15H10O4", "class": "Изофлавон"},
    {"name": "Glycitein", "name_bg": "Глицитеин", "formula": "C16H12O5", "class": "Изофлавон"},
    {"name": "Formononetin", "name_bg": "Формононетин", "formula": "C16H12O4", "class": "Изофлавон"},
    {"name": "Biochanin A", "name_bg": "Биоханин A", "formula": "C16H12O5", "class": "Изофлавон"},
    {"name": "Genistin", "name_bg": "Генистин", "formula": "C21H20O10", "class": "Изофлавон гликозид"},
    {"name": "Daidzin", "name_bg": "Даидзин", "formula": "C21H20O9", "class": "Изофлавон гликозид"},

    # --- Халкони / дихидрохалкони ---
    {"name": "Phloretin", "name_bg": "Флоретин", "formula": "C15H14O5", "class": "Дихидрохалкон"},
    {"name": "Phloridzin", "name_bg": "Флоридзин", "formula": "C21H24O10", "class": "Дихидрохалкон гликозид"},
    {"name": "Curcumin", "name_bg": "Куркумин", "formula": "C21H20O6", "class": "Дикетон / полифенол"},

    # --- Прости феноли ---
    {"name": "Tyrosol", "name_bg": "Тирозол", "formula": "C8H10O2", "class": "Прост фенол"},
    {"name": "Hydroxytyrosol", "name_bg": "Хидрокситирозол", "formula": "C8H10O3", "class": "Прост фенол"},
    {"name": "Oleuropein", "name_bg": "Олеуропеин", "formula": "C25H32O13", "class": "Секоиридоид"},
    {"name": "Arbutin", "name_bg": "Арбутин", "formula": "C12H16O7", "class": "Фенолен гликозид"},

    # --- Кумарини ---
    {"name": "Esculetin", "name_bg": "Ескулетин", "formula": "C9H6O4", "class": "Кумарин"},
    {"name": "Scopoletin", "name_bg": "Скополетин", "formula": "C10H8O4", "class": "Кумарин"},
    {"name": "Umbelliferone", "name_bg": "Умбелиферон", "formula": "C9H6O3", "class": "Кумарин"},
    {"name": "Coumarin", "name_bg": "Кумарин", "formula": "C9H6O2", "class": "Кумарин"},

    # --- Антоцианидини (катиони! adduct_included=True) ---
    {"name": "Cyanidin", "name_bg": "Цианидин (катион)", "formula": "C15H11O6", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Delphinidin", "name_bg": "Делфинидин (катион)", "formula": "C15H11O7", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Pelargonidin", "name_bg": "Пеларгонидин (катион)", "formula": "C15H11O5", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Peonidin", "name_bg": "Пеонидин (катион)", "formula": "C16H13O6", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Petunidin", "name_bg": "Петунидин (катион)", "formula": "C16H13O7", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Malvidin", "name_bg": "Малвидин (катион)", "formula": "C17H15O7", "class": "Антоцианидин", "adduct_included": True},
    {"name": "Cyanidin-3-glucoside", "name_bg": "Цианидин-3-глюкозид (катион)", "formula": "C21H21O11", "class": "Антоцианин", "adduct_included": True},
    {"name": "Malvidin-3-glucoside", "name_bg": "Малвидин-3-глюкозид (катион)", "formula": "C23H25O12", "class": "Антоцианин", "adduct_included": True},
]

# Изчисляваме и кешираме неутралната/йонна маса за всяко вградено съединение
for _c in BUILTIN_DB:
    _c["mass"] = compute_mass(_c["formula"])
    _c["source"] = "вградено"


# ==========================================================
# СЪЕДИНЕНИЯ, ИДЕНТИФИЦИРАНИ В FICUS CARICA
# Ammar S., Contreras M.M., Belguith-Hadrich O., Bouaziz M. et al. (2015)
# "RP-UHPLC-DAD-QTOF-MS profiling of phenolics from leaf and fruit extracts
# of Ficus carica cultivars 'Tounsi' and 'Temri'", RSC Advances.
# Table 2 = негативна йонизация [M-H]-, Table 3 = позитивна йонизация [M+H]+
# (Formula = НЕУТРАЛНА формула, освен антоцианините, отбелязани adduct_included=True
#  защото се детектират директно като преформиран флавилиев катион.)
# ==========================================================
_FICUS_SOURCE = "Ammar et al. 2015 (Ficus carica, RSC Adv.)"

# (name, formula, клас (bg), типична йонизация, adduct_included)
_FICUS_RAW = [
    # --- Хидроксибензоени киселини и производни (Table 2, [M-H]-) ---
    ("Syringic acid hexoside I", "C15H20O10", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid hexoside I", "C13H16O9", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Syringic acid malate I", "C13H14O9", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Syringic acid hexoside II", "C15H20O10", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Vanillic acid glucoside", "C14H18O9", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Syringic acid malate II", "C13H14O9", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Vanillic acid hexoside deoxyhexoside", "C20H28O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Gallic acid di-pentoside I", "C17H22O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid hexoside II", "C13H16O9", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Gallic acid di-pentoside II", "C17H22O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid hexoside pentoside I", "C18H24O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid hexoside pentoside II", "C18H24O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid (protocatechuic acid)", "C7H6O4", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid pentoside I", "C12H14O8", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid hexoside pentoside III", "C18H24O13", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid pentoside II", "C12H14O8", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Dihydroxybenzoic acid di-pentoside", "C17H22O12", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Hydroxybenzoic acid I", "C7H6O3", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Hydroxybenzoic acid II", "C7H6O3", "Хидроксибензоена киселина", "[M-H]-", False),
    ("Vanillic acid", "C8H8O4", "Хидроксибензоена киселина", "[M-H]-", False),

    # --- Хидроксициннамови киселини и производни (Table 2, [M-H]-) ---
    ("Caffeoylquinic acid hexoside I", "C22H28O14", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid hexoside II", "C22H28O14", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid I", "C16H18O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Dihydrocaffeic acid hexose", "C15H20O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid hexoside III", "C22H28O14", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Ferulic acid hexoside I", "C16H20O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Coumaroylquinic acid I", "C16H18O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid II (chlorogenic acid)", "C16H18O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Comaroyl hexoside", "C15H18O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid III", "C16H18O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Ferulic acid hexoside II", "C16H20O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylquinic acid IV", "C16H18O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Coumaroylquinic acid II", "C16H18O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeic acid", "C9H8O4", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Caffeoylmalic acid", "C13H12O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Coumaroylquinic acid III", "C16H18O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Sinapic acid hexoside", "C17H22O10", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Coumaroylmalic acid I", "C13H12O7", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Sinapic acid malate", "C15H16O9", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Coumaroylmalic acid II", "C13H12O7", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Ferulic acid malate I", "C14H14O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Ferulic acid malate II", "C14H14O8", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Trans-ferulic acid", "C10H10O4", "Хидроксициннамова киселина", "[M-H]-", False),
    ("Ferulic acid isomer", "C10H10O4", "Хидроксициннамова киселина", "[M-H]-", False),

    # --- Флавоноли (Table 2, [M-H]-) ---
    ("Quercetin O-deoxyhexoside di-hexoside", "C33H40O21", "Флавонол", "[M-H]-", False),
    ("Quercetin O-di-hexoside", "C27H30O17", "Флавонол", "[M-H]-", False),
    ("Quercetin di-deoxyhexoside hexoside", "C33H40O20", "Флавонол", "[M-H]-", False),
    ("Quercetin 3-O-(6''-malonyl)glucoside", "C24H22O15", "Флавонол", "[M-H]-", False),

    # --- Флавони (Table 2, [M-H]-) ---
    ("Luteolin C-hexoside C-pentoside I", "C26H28O15", "Флавон", "[M-H]-", False),
    ("Luteolin C-hexoside C-pentoside II", "C26H28O15", "Флавон", "[M-H]-", False),
    ("Apigenin C-hexoside C-pentoside Ib", "C26H28O14", "Флавон", "[M-H]-", False),
    ("Apigenin C-hexoside C-pentoside IIb", "C26H28O14", "Флавон", "[M-H]-", False),
    ("Apigenin 6-C-hexose-8-C-pentose IIIb", "C26H28O14", "Флавон", "[M-H]-", False),
    ("Apigenin C-hexoside C-deoxyhexoside", "C27H30O14", "Флавон", "[M-H]-", False),

    # --- Флавонони (Table 2, [M-H]-) ---
    ("Eriodictyol di-hexoside", "C27H32O16", "Флавонон", "[M-H]-", False),
    ("Eriodictyol hexoside I", "C21H22O11", "Флавонон", "[M-H]-", False),
    ("Eriodictyol hexoside II", "C21H22O11", "Флавонон", "[M-H]-", False),

    # --- Флаванонол (Table 2, [M-H]-) ---
    ("Dihydroquercetin (taxifolin)", "C15H12O7", "Флаванонол", "[M-H]-", False),

    # --- Изофлавони (Table 2, [M-H]-) ---
    ("Hydroxygenistein methyl ether malonylhexoside", "C25H24O14", "Изофлавон", "[M-H]-", False),
    ("7-methoxy 2'-hydroxy genistein (cajanin)", "C16H12O6", "Изофлавон", "[M-H]-", False),
    ("Prenylhydroxygenistein I", "C20H18O6", "Изофлавон", "[M-H]-", False),
    ("Prenylhydroxygenistein II", "C20H18O6", "Изофлавон", "[M-H]-", False),
    ("Prenylhydroxygenistein III", "C20H18O6", "Изофлавон", "[M-H]-", False),
    ("Prenylgenistein I", "C20H18O5", "Изофлавон", "[M-H]-", False),
    ("Prenylgenistein II", "C20H18O5", "Изофлавон", "[M-H]-", False),
    ("Prenylgenistein III", "C20H18O5", "Изофлавон", "[M-H]-", False),

    # --- Хидроксикумарини (Table 2, [M-H]-) ---
    ("Esculetin hexoside I", "C15H16O9", "Хидроксикумарин", "[M-H]-", False),
    ("Esculetin hexoside II", "C15H16O9", "Хидроксикумарин", "[M-H]-", False),
    ("Dihydroxycoumarin I", "C9H6O4", "Хидроксикумарин", "[M-H]-", False),
    ("6-carboxyl-umbelliferone", "C10H6O5", "Хидроксикумарин", "[M-H]-", False),
    ("Dihydroxycoumarin II", "C9H6O4", "Хидроксикумарин", "[M-H]-", False),
    ("Phellodenol A / хидратна форма на 4',5'-dihydropsoralen", "C11H10O4", "Хидроксикумарин", "[M-H]-", False),
    ("Murrayacarpin B / дихидратна форма на бергаптен", "C12H12O5", "Хидроксикумарин", "[M-H]-", False),
    ("Prenyl-7-hydroxycoumarin", "C14H14O3", "Хидроксикумарин", "[M-H]-", False),

    # --- Други (Table 2, [M-H]-) ---
    ("Psoralic acid glucoside (psoralic acid glucoside)", "C17H18O9", "Друго (фенилпропаноид)", "[M-H]-", False),

    # --- Антоцианини (Table 3, [M+H]+, преформирани катиони) ---
    ("Cyanidin 3,5-diglucoside", "C27H31O16", "Антоцианин", "[M+H]+", True),
    ("Cyanidin 3-rutinoside", "C27H31O15", "Антоцианин", "[M+H]+", True),

    # --- Фуранокумарини (Table 3, [M+H]+) ---
    ("Hydroxypsoralen hexoside I", "C17H16O9", "Фуранокумарин", "[M+H]+", False),
    ("Hydroxypsoralen hexoside II", "C17H16O9", "Фуранокумарин", "[M+H]+", False),
    ("Marmesin isomer I", "C14H14O4", "Фуранокумарин", "[M+H]+", False),
    ("Marmesinin", "C20H24O9", "Фуранокумарин", "[M+H]+", False),
    ("Methoxypsoralen derivative (hydrate)", "C12H10O5", "Фуранокумарин", "[M+H]+", False),
    ("4',5'-Dihydropsoralen", "C11H8O3", "Фуранокумарин", "[M+H]+", False),
    ("Marmesin isomer II", "C14H14O4", "Фуранокумарин", "[M+H]+", False),
    ("Oxypeucedanin hydrate", "C16H16O6", "Фуранокумарин", "[M+H]+", False),
    ("Hydroxypsoralen", "C11H6O4", "Фуранокумарин", "[M+H]+", False),
    ("Psoralen", "C11H6O3", "Фуранокумарин", "[M+H]+", False),
    ("Methoxypsoralen", "C12H8O4", "Фуранокумарин", "[M+H]+", False),
    ("Oxypeucedanin", "C16H14O5", "Фуранокумарин", "[M+H]+", False),
    ("Isopentenoxypsoralen", "C16H14O4", "Фуранокумарин", "[M+H]+", False),
    ("Prenyl methoxypsoralen", "C17H16O4", "Фуранокумарин", "[M+H]+", False),

    # --- Изофлавони (Table 3, [M+H]+) ---
    ("Hydroxy-dimethoxyisoflavone", "C17H14O5", "Изофлавон", "[M+H]+", False),

    # --- Други (Table 3, [M+H]+) ---
    ("Psoralic acid / dihydro-hydroxypsoralen", "C11H8O4", "Друго (фенилпропаноид)", "[M+H]+", False),
]

FICUS_CARICA_DB = []
for _name, _formula, _cls, _typ_adduct, _adduct_incl in _FICUS_RAW:
    FICUS_CARICA_DB.append({
        "name": _name,
        "name_bg": _name,
        "formula": _formula,
        "class": _cls,
        "adduct_included": _adduct_incl,
        "typical_adduct": _typ_adduct,
        "mass": compute_mass(_formula),
        "source": _FICUS_SOURCE,
    })


# ==========================================================
# ДОПЪЛНИТЕЛНИ СЪЕДИНЕНИЯ ОТ ОСТАНАЛИТЕ СТАТИИ ЗА FICUS CARICA
# В обединения PDF файл (потребителски качен) освен Ammar et al. 2015 бяха
# намерени още 5 отделни статии за Ficus carica. Извлечени са всички
# съединения, за които е даден m/z/маса и/или молекулна формула.
# (Не са включени: статия за метаболити на дихидроартемизинин (DHA) в
#  мишки — тя не касае Ficus carica/полифеноли; и обемни GC-MS списъци
#  от чисто алифатни/терпенови съединения без съобщена формула и без
#  фенолна значимост — те не могат да се идентифицират чрез ESI-HRMS
#  съвпадение по маса, тъй като GC-MS/EI работи на съвсем друг принцип.)
# ==========================================================
_EXTRA_RAW = [
    # --- Kawamura et al., J. Agric. Food Chem. 2014, 62, 10076-10083
    #     "LC-MS Data of Phenylpropanoids from Fig Leaf" ---
    ("Isoschaftoside", "C26H28O14", "Флавон", "[M-H]-", False,
     "Kawamura et al. 2014 (Fig leaf, J. Agric. Food Chem.)"),

    # --- Lackner et al. 2025, J. Agriculture and Food Research 19, 101687
    #     Table 1 (HPLC-DAD phenolics) & Table 2 (HPLC-DAD flavonoids) ---
    ("Catechol", "C6H6O2", "Прост фенол", "не е посочено (само HPLC-DAD)", False,
     "Lackner et al. 2025 (F. carica leaf ACE, J. Agric. Food Res.)"),
    ("Cinnamic acid", "C9H8O2", "Хидроксициннамова киселина", "не е посочено (само HPLC-DAD)", False,
     "Lackner et al. 2025 (F. carica leaf ACE, J. Agric. Food Res.)"),
    ("Pyrogallol", "C6H6O3", "Прост фенол", "не е посочено (само HPLC-DAD)", False,
     "Lackner et al. 2025 (F. carica leaf ACE, J. Agric. Food Res.)"),

    # --- Li et al. 2021, Plants 10, 2532 — Table 1, HPLC-QTOF-MS/MS, негативен режим ---
    ("3-O-(rhamnopyranosyl-glucopyranosyl)-7-O-(glucopyranosyl)-quercetin", "C33H40O21",
     "Флавонол", "[M-H]-", False, "Li et al. 2021 (Fig waste leaves, Plants MDPI)"),
    ("2-carboxyl-1,4-naphthohydroquinone-4-O-glucopyranoside", "C17H18O9",
     "Друго (фенилпропаноид)", "[M-H]-", False, "Li et al. 2021 (Fig waste leaves, Plants MDPI)"),
    ("Schaftoside", "C26H28O14", "Флавон", "[M-H]-", False,
     "Li et al. 2021 (Fig waste leaves, Plants MDPI)"),
    ("Isovitexin", "C21H20O10", "Флавон", "[M-H]-", False,
     "Li et al. 2021 (Fig waste leaves, Plants MDPI)"),

    # --- Ergül et al. 2018, Turkish J. Pharm. Sci. — Table 1, GC-MS ---
    ("Angelicin (2H-furo[2,3-h]chromen-2-one)", "C11H6O3", "Фуранокумарин",
     "GC-MS (EI) — сравнение по неутрална маса", False,
     "Ergül et al. 2018 (F. carica leaf, Turkish J. Pharm. Sci.)"),
    ("Ferruginol", "C20H30O", "Дитерпенов фенол", "GC-MS (EI) — сравнение по неутрална маса", False,
     "Ergül et al. 2018 (F. carica leaf, Turkish J. Pharm. Sci.)"),

    # --- Sweidan et al. 2026, Kuwait J. Science 53, 100555 — Table 2, GC-MS ---
    ("alpha-Tocopherol (vitamin E)", "C29H50O2", "Токоферол (фенолен антиоксидант)",
     "GC-MS (EI) — сравнение по неутрална маса", False,
     "Sweidan et al. 2026 (F. carica leaf chloroform extract, Kuwait J. Sci.)"),
    ("beta-Tocopherol", "C28H48O2", "Токоферол (фенолен антиоксидант)",
     "GC-MS (EI) — сравнение по неутрална маса", False,
     "Sweidan et al. 2026 (F. carica leaf chloroform extract, Kuwait J. Sci.)"),
    ("beta-Sitosterol", "C29H50O", "Фитостерол", "GC-MS (EI) — сравнение по неутрална маса", False,
     "Sweidan et al. 2026 (F. carica leaf chloroform extract, Kuwait J. Sci.)"),
]

for _name, _formula, _cls, _typ_adduct, _adduct_incl, _src in _EXTRA_RAW:
    FICUS_CARICA_DB.append({
        "name": _name, "name_bg": _name, "formula": _formula, "class": _cls,
        "adduct_included": _adduct_incl, "typical_adduct": _typ_adduct,
        "mass": compute_mass(_formula), "source": _src,
    })


# --- Lackner et al. 2025 — Table 3 (GC-MS, ацетонов екстракт) & Table 4 (GC-MS, етерично масло) ---
# Предимно нефенолни съединения (мастни киселини, терпени, въглеводороди, естери), но се
# включват по изрично желание — GC-MS даде точна брутна формула за всяко от тях.
_LACKNER_GCMS_RAW = [
    # (name, formula, table)
    ("3-Methylenebicyclo[3.3.1]nonan-7-one", "C10H14O", "T3"),
    ("Methyl 4-(2-methyl-3-oxocyclohexyl)butanoate", "C12H20O3", "T3"),
    ("Spathulenol", "C15H24O", "T3"),
    ("Atrazine-desisopropyl", "C5H8ClN5", "T3"),
    ("Myristic acid", "C14H28O2", "T3"),
    ("Ficusin (psoralen isomer)", "C11H6O3", "T3"),
    ("Hexahydrofarnesyl acetone", "C18H36O", "T3"),
    ("2-cis-9-Octadecenyloxyethanol", "C20H40O2", "T3"),
    ("2,4,7,14-Tetramethyl-4-vinyl-tricyclo[5.4.3.0(1,8)]tetradecan-6-ol", "C20H34O", "T3"),
    ("Palmitic acid", "C16H32O2", "T3"),
    ("Methoxsalen (8-methoxypsoralen, xanthotoxin)", "C12H8O4", "T3"),
    ("Terephthalic acid, diisobutyl ester", "C16H22O4", "T3"),
    ("2,3-Dihydroxypropyl palmitate", "C19H38O4", "T3"),
    ("Phytol", "C20H40O", "T3"),
    ("Linolenic acid", "C18H30O2", "T3"),
    ("Stearic acid", "C18H36O2", "T3"),
    ("6,9,12-Octadecatrienoic acid methyl ester", "C19H32O2", "T3"),
    ("Arachidonic acid methyl ester", "C21H34O2", "T3"),
    ("cis-8,11,14-Eicosatrienoic acid", "C20H34O2", "T3"),
    ("Tributyl acetylcitrate", "C20H34O8", "T3"),
    ("cis-5,8,11,14,17-Eicosapentaenoic acid", "C20H30O2", "T3"),
    ("2,3-Bis(acetyloxy)propyl (9E,12E,15E)-9,12,15-octadecatrienoate", "C25H40O6", "T3"),
    ("5-Methyl-5-(4,8,12-trimethyltridecyl)dihydro-2(3H)-furanone", "C21H40O2", "T3"),
    ("2-Methylene-5α-cholestan-3β-ol", "C28H48O", "T3"),
    ("Isophthalic acid, butyl 2-ethylhexyl ester", "C20H30O4", "T3"),
    ("2-(Acetyloxy)-1-[(acetyloxy)methyl]ethyl (9E,12E,15E)-9,12,15-octadecatrienoate", "C25H40O6", "T3"),
    ("Bergapten (5-methoxypsoralen)", "C12H8O4", "T3"),
    ("1,2-Cyclohexanedicarboxylic acid, di-(2-ethylhexyl) ester", "C24H44O4", "T3"),
    ("Hexa-hydro-farnesol", "C15H32O", "T3"),
    ("Oleic acid", "C18H34O2", "T3"),
    ("2-Hydroxy-1-(hydroxymethyl)ethyl (9e,12e,15e)-9,12,15-octadecatrienoate", "C21H36O4", "T3"),
    ("1-Heptatriacotanol", "C37H76O", "T3"),
    ("Squalene", "C30H50", "T3"),
    ("2,8-Diiododibenzofuran", "C12H6I2O", "T3"),
    ("Tricyclo[20.8.0.0(7,16)]triacontane, 1(22),7(16)-diepoxy-", "C30H52O2", "T3"),
    ("2,3-Dimethoxy-5-methyl-6-dekaisoprenyl-chinon", "C59H90O4", "T3"),
    ("Betulin", "C30H50O2", "T3"),
    ("Ethyl iso-allocholate", "C26H44O5", "T3"),
    ("Methyl eicosa-7,10,13-trienoate", "C21H36O2", "T3"),
    ("E,E,Z-1,3,12-Nonadecatriene-5,14-diol", "C19H34O2", "T3"),
    ("1,1,4,6-Tetramethyldecahydro-1H-cyclopropa[e]azulene-4,5,6-triol", "C15H26O3", "T3"),
    ("Linoleic acid ethyl ester", "C20H36O2", "T3"),   # поправено: C27H30O3 беше грешно
    # Table 4 — essential oil
    ("1-Bicyclo[3.3.1]non-6-en-3-ylethanone", "C11H16O", "T4"),
    ("Tetradecane", "C14H30", "T4"),
    ("Lauraldehyde", "C12H24O", "T4"),
    ("2,3,5,8-Tetramethyl-decane", "C14H30", "T4"),
    ("3-Ethyl-5-(2-ethylbutyl)octadecane", "C26H54", "T4"),
    ("6-Dodecanone", "C12H24O", "T4"),                 # поправено: C12H18O беше грешно (DBE 4 при ацикличен кетон)
    ("2,4-Di-tert-butylphenol", "C14H22O", "T4"),
    ("Lilial", "C14H20O", "T4"),
    ("2,6,10-Trimethyl tetradecane", "C17H36", "T4"),
    ("Tetradecyl-oxirane", "C16H32O", "T4"),
    ("Methyl dihydrojasmonate", "C13H22O3", "T4"),
    ("Dotriacontane", "C32H66", "T4"),
    ("2-Methylhexadecan-1-ol", "C17H36O", "T4"),
    ("Eicosane", "C20H42", "T4"),
    ("1-Ethyldodecyl methoxyacetate", "C17H34O3", "T4"),
    ("11-Decyl-docosane", "C32H66", "T4"),
    ("alpha-Hexyl cinnamaldehyde", "C15H20O", "T4"),
    ("Nonadecane", "C19H40", "T4"),
    ("2-Nitrodibenzothiophene", "C12H7NO2S", "T4"),    # поправено: нитрогрупата замества H
    ("6,7-Diethyl-1,1,4,4-tetramethyltetraline", "C18H28", "T4"),
    ("Isopropyl myristate", "C17H34O2", "T4"),
    ("Versalide", "C18H26O", "T4"),
    ("11-Benzyl henicosane", "C28H50", "T4"),
    ("n-Docosane", "C22H46", "T4"),
    ("Pentacosane", "C25H52", "T4"),
    ("Methyl 14-Methylpentadecanoate", "C17H34O2", "T4"),
    ("2-Octadecoxyethanol", "C20H42O2", "T4"),
    ("Ethylene brassylate", "C15H26O4", "T4"),
    ("Methyl oleate", "C19H36O2", "T4"),
    ("cis-Vaccenic acid", "C18H34O2", "T4"),
    ("trans-13-Octadecenoic acid", "C18H34O2", "T4"),
    ("Linoleoyl chloride", "C18H31ClO", "T4"),
    ("Glycidyl oleate", "C21H38O3", "T4"),
]

_LACKNER_SOURCE = "Lackner et al. 2025 (F. carica leaf ACE/EO, GC-MS, J. Agric. Food Res.)"
for _name, _formula, _table in _LACKNER_GCMS_RAW:
    FICUS_CARICA_DB.append({
        "name": _name, "name_bg": _name, "formula": _formula,
        "class": "GC-MS съединение (мастна к-на/терпен/въглеводород/естер)",
        "adduct_included": False,
        "typical_adduct": "GC-MS (EI) — сравнение по неутрална маса",
        "mass": compute_mass(_formula), "source": _LACKNER_SOURCE,
    })


# ==========================================================
# ПЕРСИСТЕНТНОСТ НА ПОТРЕБИТЕЛСКА БАЗА ДАННИ
# ==========================================================
USER_DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "user_compounds.json")
# Извиква се след всеки запис (напр. синхронизация с GitHub); задава се от app.py
ON_SAVE = None


def load_user_compounds():
    if not os.path.exists(USER_DB_PATH):
        return []
    try:
        with open(USER_DB_PATH, "r", encoding="utf-8") as f:
            data = json.load(f)
        for c in data:
            c["mass"] = compute_mass(c["formula"])
            c["source"] = "потребителско"
            c.setdefault("ref_spectra", [])
        return data
    except Exception:
        return []


def save_user_compounds(compounds):
    clean = []
    for c in compounds:
        clean.append({
            "name": c.get("name", ""),
            "name_bg": c.get("name_bg", ""),
            "formula": c.get("formula", ""),
            "class": c.get("class", ""),
            "adduct_included": c.get("adduct_included", False),
            "notes": c.get("notes", ""),
            "ref_spectra": c.get("ref_spectra", []) or [],
        })
    with open(USER_DB_PATH, "w", encoding="utf-8") as f:
        json.dump(clean, f, ensure_ascii=False, indent=2)
    if ON_SAVE:
        try:
            ON_SAVE(USER_DB_PATH)
        except Exception:
            pass


def add_user_compound(name, name_bg, formula, cls, adduct_included=False, notes="",
                      ref_spectra=None):
    """ref_spectra: [{polarity, adduct, precursor_mz, rt, fragments: [(mz, int)],
    is_standard, source}] — референтни MS/MS спектри на съединението."""
    compounds = load_user_compounds()
    compounds.append({
        "name": name, "name_bg": name_bg, "formula": formula,
        "class": cls, "adduct_included": adduct_included, "notes": notes,
        "ref_spectra": ref_spectra or [],
    })
    save_user_compounds(compounds)


def add_ref_spectrum(index, ref_spectrum):
    """Добавя още един референтен спектър към вече въведено съединение."""
    compounds = load_user_compounds()
    if 0 <= index < len(compounds):
        compounds[index].setdefault("ref_spectra", []).append(ref_spectrum)
        save_user_compounds(compounds)


def delete_user_compound(index):
    compounds = load_user_compounds()
    if 0 <= index < len(compounds):
        compounds.pop(index)
        save_user_compounds(compounds)


# ==========================================================
# ПЪЛЕН ФИТОХИМИЧЕН ПРОФИЛ НА FICUS CARICA (обединена таблица, 21 публикации)
# ==========================================================
# Модулът ficus_carica_db.py е генериран от обединения преглед на литературата
# за листа, плод и латекс. За всяко съединение е определена брутна формула;
# съединенията, за които формула НЕ може да се определи еднозначно (имена на
# класове/смеси, "производно на X" без структура, или непотвърдени тривиални
# имена), са отделени в FICUS_UNRESOLVED и НЕ участват в търсенето.
try:
    from ficus_carica_db import FICUS_COMPOUNDS as _FICUS_REVIEW_RAW
    from ficus_carica_db import FICUS_UNRESOLVED as FICUS_UNRESOLVED
except ImportError:          # модулът липсва -> програмата работи и без него
    _FICUS_REVIEW_RAW, FICUS_UNRESOLVED = [], []

_REVIEW_SOURCE = "Обединен литературен преглед Ficus carica (21 публикации)"

# Класове, които идват от GC-MS/EI анализ и по подразбиране НЕ участват в
# идентификацията по ESI-HRMS — там те дават само фалшиви съвпадения по маса.
GC_MS_CLASSES = {
    "Летливо съединение (GC-MS)",
    "Мастна киселина / естер",
}

FICUS_REVIEW_DB = []
for _c in _FICUS_REVIEW_RAW:
    _cls = _c["classes"][0]
    FICUS_REVIEW_DB.append({
        "name": _c["name"],
        "name_bg": _c["name"],
        "aliases": _c.get("aliases", []),
        "formula": _c["formula"],
        "class": _cls,
        "classes": _c["classes"],
        "parts": _c.get("parts", []),
        "adduct_included": _c.get("adduct_included", False),
        "typical_adduct": "[M+H]+ (флавилиев катион)" if _c.get("adduct_included")
                          else ("GC-MS (EI)" if _cls in GC_MS_CLASSES else "[M-H]- / [M+H]+"),
        "mass": compute_mass(_c["formula"]),
        "refs": _c.get("refs", []),
        "method": _c.get("method", ""),
        "source": _REVIEW_SOURCE,
        "is_gcms": _cls in GC_MS_CLASSES,
    })


# ==========================================================
# ИЗЧИСЛЕНИЕ НА m/z ЗА ЕДИН ЗАПИС
# ==========================================================
def compute_mz(entry_or_formula, mode="[M+H]+", adduct_included=False):
    """m/z на йона за дадено съединение и режим на йонизация.

    Ако `adduct_included` е True (антоцианинов флавилиев катион), формулата
    вече описва самия катион — тогава m/z = маса на формулата минус масата на
    един електрон, независимо от избрания режим, и НЕ се добавя адукт.
    Връща None, ако режимът е физически неприложим (напр. преформиран катион
    в негативен режим).
    """
    if isinstance(entry_or_formula, dict):
        formula = entry_or_formula["formula"]
        adduct_included = entry_or_formula.get("adduct_included", False)
        mass = entry_or_formula.get("mass") or compute_mass(formula)
    else:
        mass = compute_mass(entry_or_formula)

    if adduct_included:
        if mode in NEGATIVE_MODES:
            return None
        return mass - MASS_ELECTRON
    if mode not in IONIZATION_MODES:
        return None
    return mass + IONIZATION_MODES[mode]


def mz_positive(entry):
    """[M+H]+ (или самият катион при антоцианините)."""
    return compute_mz(entry, "[M+H]+")


def mz_negative(entry):
    """[M-H]- (None за преформираните катиони)."""
    return compute_mz(entry, "[M-H]-")


# ==========================================================
# ОБЕДИНЯВАНЕ НА ВСИЧКИ ИЗТОЧНИЦИ
# ==========================================================
def _identity_key(cmpd):
    """Ключ за разпознаване на един и същи запис в различните вградени списъци.
    ВАЖНО: ключът е (име, формула), а НЕ само формулата — иначе кверцетин
    (C15H10O7) би изчезнал само защото друго съединение има същата формула.
    """
    name = (cmpd.get("name") or "").strip().lower()
    return (name, cmpd.get("formula", ""))


_FULL_DB_CACHE = None


def get_full_database(include_gcms=True, parts=None, classes=None):
    """Вградена база + Ficus carica база (Ammar et al. + литературен преглед)
    + потребителските добавки.

    include_gcms : ако е False, съединенията от GC-MS таблиците (летливи,
                   мастни киселини) се изключват — те не се йонизират по
                   същия начин при ESI и дават само фалшиви съвпадения.
    parts        : списък от части на растението ("листа", "плод", "латекс").
                   Записи без информация за част винаги се включват.
    classes      : списък от химични класове за филтриране.
    """
    global _FULL_DB_CACHE
    if _FULL_DB_CACHE is None:
        seen = set()
        merged = []
        for group in (FICUS_CARICA_DB, FICUS_REVIEW_DB, BUILTIN_DB):
            for c in group:
                k = _identity_key(c)
                if k in seen:
                    continue
                seen.add(k)
                merged.append(c)
        _FULL_DB_CACHE = merged

    db = list(_FULL_DB_CACHE) + load_user_compounds()

    # Запис с маса 0 (формула с непознат елемент или неразбираема) би седял в
    # индекса до нулата и би "съвпадал" с всеки много лек йон. По-добре да
    # отпадне от търсенето, отколкото да дава безсмислени попадения.
    db = [c for c in db if c.get("mass", 0.0) > 0]

    if not include_gcms:
        db = [c for c in db if not c.get("is_gcms")]
    if parts:
        wanted = set(parts)
        db = [c for c in db if not c.get("parts") or (set(c["parts"]) & wanted)]
    if classes:
        wanted_c = set(classes)
        db = [c for c in db if c.get("class") in wanted_c]
    return db


def get_all_classes():
    classes = set(c["class"] for c in BUILTIN_DB + FICUS_CARICA_DB + FICUS_REVIEW_DB)
    return sorted(classes)


def get_all_parts():
    parts = set()
    for c in FICUS_REVIEW_DB:
        parts.update(c.get("parts", []))
    return sorted(parts)


def database_table(db=None):
    """Таблица с всички съединения и пресметнати m/z — за разглеждане и износ.

    Колоните са разделени според това КОЙ ЙОН реално се наблюдава, защото едно
    общо поле "[M+H]+" за всички е подвеждащо:
      * неутралните съединения дават [M+H]⁺ и [M−H]⁻;
      * антоцианините са преформирани флавилиеви катиони — те не присъединяват
        протон, наблюдава се самият катион M⁺, и [M−H]⁻ изобщо не съществува;
      * при GC-MS/EI се наблюдава молекулният радикалкатион M⁺• = M − e⁻.
    """
    db = db if db is not None else get_full_database()
    rows = []
    for c in db:
        is_cation = bool(c.get("adduct_included"))
        mass = c.get("mass", 0.0)
        if is_cation:
            ion_kind = "M⁺ (флавилиев катион)"
        elif c.get("is_gcms"):
            ion_kind = "M⁺• (GC-MS/EI); при ESI и [M±H]"
        else:
            ion_kind = "[M+H]⁺ / [M−H]⁻ (ESI)"
        rows.append({
            "Съединение": c.get("name_bg") or c.get("name"),
            "Клас": c.get("class", ""),
            "Част от растението": ", ".join(c.get("parts", [])) or "—",
            "Формула": c.get("formula", ""),
            "Моноизотопна маса на формулата (Da)": round(mass, 4),
            "Наблюдаван йон": ion_kind,
            "[M+H]+ (m/z)": None if is_cation else round(mass + IONIZATION_MODES["[M+H]+"], 4),
            "[M-H]- (m/z)": None if is_cation else round(mass + IONIZATION_MODES["[M-H]-"], 4),
            "M+ / M+• (m/z)": round(mass - MASS_ELECTRON, 4) if (is_cation or c.get("is_gcms")) else None,
            "Преформиран катион": "да" if is_cation else "не",
            "Други изписвания": "; ".join(c.get("aliases", [])) or "—",
            "Цитати": "; ".join(c.get("refs", [])) or "—",
            "Източник": c.get("source", ""),
            "Как е определена формулата": c.get("method", ""),
        })
    return rows


# ==========================================================
# БЪРЗО ТЪРСЕНЕ ПО МАСА (сортиран индекс + двоично търсене)
# ==========================================================
import bisect as _bisect

_MASS_INDEX_CACHE = {}
_MASS_INDEX_MAX = 8


def build_mass_index(db):
    """Сортиран индекс (неутрална маса -> записи) за търсене с bisect вместо
    линейно обхождане. При база от ~1000 съединения и batch анализ това е
    разликата между секунди и милисекунди на спектър.

    Кешът пази и СИЛНА референция към самия списък. Ако пазехме само id(),
    Python може да освободи стария списък и да даде същото id на нов — тогава
    щяхме тихо да върнем индекса на друга база. Референцията гарантира, че
    докато записът е в кеша, id-то не може да бъде преизползвано; проверката
    `cached_db is db` е допълнителна застраховка.
    """
    key = id(db)
    cached = _MASS_INDEX_CACHE.get(key)
    if cached is not None:
        cached_db, masses, entries = cached
        if cached_db is db:
            return masses, entries
    items = sorted(((c["mass"], c) for c in db), key=lambda t: t[0])
    masses = [m for m, _ in items]
    entries = [c for _, c in items]
    if len(_MASS_INDEX_CACHE) >= _MASS_INDEX_MAX:
        _MASS_INDEX_CACHE.clear()
    _MASS_INDEX_CACHE[key] = (db, masses, entries)
    return masses, entries


def search_by_mass(db, target_mass, tolerance_da):
    """Всички записи с неутрална маса в [target-tol, target+tol]."""
    masses, entries = build_mass_index(db)
    lo = _bisect.bisect_left(masses, target_mass - tolerance_da)
    hi = _bisect.bisect_right(masses, target_mass + tolerance_da)
    return entries[lo:hi]
