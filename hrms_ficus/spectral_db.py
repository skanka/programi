# -*- coding: utf-8 -*-
"""
spectral_db.py — търсене в отворени спектрални бази (MassBank, MoNA, GNPS) без ИИ.

Масспектърът е набор от числа (m/z и интензитети), затова сравнението е чиста математика:

1. Идентично търсене (cosine). Сравняват се спектрите със същия прекурсор (± ppm).
   Интензитетите се вземат на корен квадратен и се нормират, фрагментите се сдвояват
   еднозначно в рамките на толеранса. Резултатът е „Съвпадение 87 % със спектъра на X“.
2. Търсене на структурни аналози (modified cosine; Watrous et al. 2012, GNPS). Вместо
   100 % съвпадение се търсят спектри със сходна фрагментация, но с прекурсор, изместен
   с Δ = m/z(проба) − m/z(библиотека). Фрагментът може да съвпадне директно (частта без
   модификацията) или изместен с Δ (частта с модификацията). Δ се тълкува като позната
   химична промяна: +14.0157 = CH2 (метилиране), +162.0528 = хексоза и т.н.

Базите се зареждат от файлове (.msp NIST/RIKEN, .mgf GNPS, .json MoNA/GNPS) и се пазят в
компактен вид (.npz), така че MassBank (~100 000 спектъра) се зарежда за секунди и заема
десетки MB в паметта.
"""
import array
import gzip
import io
import json
import os
import re
import urllib.request

import numpy as np

APP_DIR = os.path.dirname(os.path.abspath(__file__))
DB_DIR = os.path.join(APP_DIR, "spectral_db")
MASSBANK_URL = ("https://github.com/MassBank/MassBank-data/releases/latest/download/"
                "MassBank_NISTformat.msp")
MAX_PEAKS = 60          # най-интензивните фрагменти на спектър
MIN_REL = 0.01          # пикове под 1 % от максималния се изхвърлят

# ----------------------------------------------------------------- модификации (Δ, Da)
MODIFICATIONS = [
    ("CH2", 14.01565, "метилиране (−OH → −OCH3 / −H → −CH3)"),
    ("O", 15.99491, "хидроксилиране (+O)"),
    ("H2", 2.01565, "хидрогениране (−C=C− → −CH−CH−)"),
    ("H2O", 18.01056, "хидратация"),
    ("CO", 27.99491, "карбонил (+CO)"),
    ("C2H4", 28.03130, "етил / две метилови групи"),
    ("CH2O", 30.01056, "метокси група (−H → −OCH3)"),
    ("C2H2O", 42.01056, "ацетилиране"),
    ("CO2", 43.98983, "карбоксилиране"),
    ("C5H8", 68.06260, "пренилиране (C5)"),
    ("SO3", 79.95682, "сулфатиране"),
    ("C3H2O3", 86.00039, "малонилиране"),
    ("C4H4O4", 116.01096, "малоил (ябълчена к-на)"),
    ("C5H8O4", 132.04226, "пентоза (ксилоза/арабиноза)"),
    ("C10H16", 136.12520, "геранилиране (C10)"),
    ("C6H10O4", 146.05791, "дезоксихексоза (рамноза)"),
    ("C9H6O2", 146.03678, "p-кумароил"),
    ("C7H4O4", 152.01096, "галоил"),
    ("C6H10O5", 162.05282, "хексоза (глюкоза/галактоза)"),
    ("C9H6O3", 162.03169, "кафеоил"),
    ("C7H10O5", 174.05282, "хиноил (хинна к-на)"),
    ("C6H8O6", 176.03209, "глюкуронова к-на"),
    ("C10H8O3", 176.04734, "фeрулоил"),
    ("C11H10O4", 206.05791, "синапоил"),
    ("C6H10O5+C3H2O3", 248.05322, "малонилхексоза"),
    ("C11H18O8", 278.10017, "пентоза + дезоксихексоза"),
    ("C11H18O9", 294.09508, "пентоза + хексоза"),
    ("C12H20O9", 308.11113, "рутинозид (рамноза + глюкоза)"),
    ("C12H20O10", 324.10565, "две хексози (софорозид)"),
]

_EL = {"C": 12.0, "H": 1.00782503207, "O": 15.99491461956, "N": 14.0030740048,
       "S": 31.97207100, "P": 30.97376163, "Cl": 34.96885268, "Br": 78.9183371,
       "F": 18.99840322, "Na": 22.9897692809, "K": 38.96370668}


def parse_formula(f):
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", str(f or "")):
        if el:
            out[el] = out.get(el, 0) + int(n or 1)
    return out


def fmt_formula(c):
    keys = (["C", "H"] if "C" in c else []) + sorted(k for k in c if k not in ("C", "H") or "C" not in c)
    return "".join(f"{k}{c[k] if c[k] != 1 else ''}" for k in keys if c.get(k, 0) > 0)


def _mod_formula(m):
    c = {}
    for part in m.split("+"):
        for k, v in parse_formula(part).items():
            c[k] = c.get(k, 0) + v
    return c


def explain_delta(delta, tol=0.005, ref_formula=""):
    """Тълкува Δ (проба − библиотека) като една или две познати модификации.
    Връща списък от dict: text, formula (предложена брутна формула), err."""
    out = []
    singles = [(f, m, d) for f, m, d in MODIFICATIONS]
    for f, m, d in singles:
        for sign in (1, -1):
            e = delta - sign * m
            if abs(e) <= tol:
                out.append({"mods": [(sign, f, d)], "err": e})
    if not out:
        tol = tol * 0.7
        base = [x for x in singles if x[1] < 200 and "+" not in x[0]]   # само прости групи
        for (f1, m1, d1), (f2, m2, d2) in [(a, b) for i, a in enumerate(base) for b in base[i:]]:
            for s1 in (1, -1):
                for s2 in (s1,):                     # и двете добавени или и двете отнети
                    e = delta - s1 * m1 - s2 * m2
                    if abs(e) <= tol:
                        out.append({"mods": [(s1, f1, d1), (s2, f2, d2)], "err": e})
    res = []
    rc = parse_formula(ref_formula)
    for o in sorted(out, key=lambda o: (len(o["mods"]), abs(o["err"])))[:3]:
        parts, newc = [], dict(rc)
        for s, f, d in o["mods"]:
            parts.append(f"{'+' if s > 0 else '−'} {f.replace('+', ' + ')} ({d})")
            for k, v in _mod_formula(f).items():
                newc[k] = newc.get(k, 0) + s * v
        ok = rc and all(v >= 0 for v in newc.values())
        res.append({"text": " ".join(parts), "formula": fmt_formula(newc) if ok else "",
                    "err": round(o["err"], 4)})
    return res


# ----------------------------------------------------------------- компактна база
class SpecDB:
    """Спектрите в плоски масиви: meta (списъци) + peaks (mz/int) с отместване."""

    def __init__(self, name, meta, prec, pol, offs, mz, it):
        self.name = name
        self.meta = meta                 # dict от списъци: name, formula, adduct, inchikey, id, instr
        self.prec = np.asarray(prec, float)
        self.pol = np.asarray(pol, np.int8)
        self.offs = np.asarray(offs, np.int64)
        self.mz = np.asarray(mz, float)
        self.it = np.asarray(it, np.float32)
        self._order = np.argsort(self.prec)
        self._prec_sorted = self.prec[self._order]
        self._binned = {}

    def __len__(self):
        return len(self.prec)

    def peaks(self, i):
        a, b = self.offs[i], self.offs[i + 1]
        return self.mz[a:b], self.it[a:b]

    def save(self, path):
        np.savez_compressed(path, prec=self.prec, pol=self.pol, offs=self.offs, mz=self.mz,
                            it=self.it, meta=np.array(json.dumps(self.meta, ensure_ascii=False)),
                            name=np.array(self.name))

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=False)
        return cls(str(z["name"]), json.loads(str(z["meta"])), z["prec"], z["pol"], z["offs"],
                   z["mz"], z["it"])

    def by_precursor(self, mz, tol_da, pol):
        lo = np.searchsorted(self._prec_sorted, mz - tol_da)
        hi = np.searchsorted(self._prec_sorted, mz + tol_da, side="right")
        idx = self._order[lo:hi]
        return idx[(self.pol[idx] == pol) | (self.pol[idx] == 0)]

    def binned(self, pol, kind, width):
        """Разредена матрица (спектри × бинове) на sqrt-интензитетите — за бърз предварителен
        подбор при търсенето на аналози. kind: 'frag' (m/z) или 'loss' (прекурсор − m/z)."""
        key = (pol, kind, width)
        if key in self._binned:
            return self._binned[key]
        from scipy import sparse
        rows = np.repeat(np.arange(len(self.prec)), np.diff(self.offs))
        vals = self.mz if kind == "frag" else (self.prec[rows] - self.mz)
        keep = (self.pol[rows] == pol) | (self.pol[rows] == 0)
        keep &= vals > 0
        cols = np.floor(vals[keep] / width).astype(np.int64)
        m = sparse.csr_matrix((self.it[keep].astype(np.float32), (rows[keep], cols)),
                              shape=(len(self.prec), int(cols.max()) + 3 if len(cols) else 1))
        self._binned[key] = m
        return m


def _clean(mz, it, prec=None):
    mz = np.asarray(mz, float)
    it = np.asarray(it, float)
    ok = np.isfinite(mz) & np.isfinite(it) & (it > 0) & (mz > 0)
    if prec:
        ok &= mz < prec - 0.5           # без прекурсора и над него
    mz, it = mz[ok], it[ok]
    if not len(mz):
        return mz, it
    keep = it >= MIN_REL * it.max()
    mz, it = mz[keep], it[keep]
    if len(mz) > MAX_PEAKS:
        top = np.argsort(it)[-MAX_PEAKS:]
        mz, it = mz[top], it[top]
    o = np.argsort(mz)
    mz, it = mz[o], np.sqrt(it[o])
    it = it / np.linalg.norm(it)
    return mz, it


def _polarity(s, adduct=""):
    s = str(s or "").strip().lower()
    if s.startswith("n") or s == "-":
        return -1
    if s.startswith("p") or s == "+":
        return 1
    a = str(adduct or "").strip()
    if a.endswith("-"):
        return -1
    if a.endswith("+"):
        return 1
    return 0


class _Builder:
    def __init__(self):
        self.meta = {k: [] for k in ("name", "formula", "adduct", "inchikey", "id", "instr")}
        self.prec, self.pol, self.offs = array.array("d"), array.array("b"), array.array("q", [0])
        self.mz, self.it = array.array("d"), array.array("f")

    def add(self, rec, peaks):
        try:
            prec = float(str(rec.get("prec") or "").split()[0])
        except (ValueError, IndexError):
            return
        if prec <= 0 or not peaks:
            return
        lvl = str(rec.get("level") or "")
        if lvl and "1" in lvl and "2" not in lvl and "n" not in lvl.lower():
            return                       # MS1 спектри — не
        mz, it = _clean([p[0] for p in peaks], [p[1] for p in peaks], prec)
        if len(mz) < 2:
            return
        pol = _polarity(rec.get("pol"), rec.get("adduct"))
        for k in self.meta:
            self.meta[k].append(str(rec.get(k) or "")[:200])
        self.prec.append(prec)
        self.pol.append(pol)
        self.mz.extend(mz)
        self.it.extend(it.astype(np.float32))
        self.offs.append(len(self.mz))

    def build(self, name):
        return SpecDB(name, self.meta, np.frombuffer(self.prec, float),
                      np.frombuffer(self.pol, np.int8), np.frombuffer(self.offs, np.int64),
                      np.frombuffer(self.mz, float), np.frombuffer(self.it, np.float32))


_MSP_KEYS = {"name": "name", "precursormz": "prec", "precursor_mz": "prec", "pepmass": "prec",
             "precursor m/z": "prec", "ion_mode": "pol", "ionmode": "pol", "ion mode": "pol",
             "precursor_type": "adduct", "precursortype": "adduct", "adduct": "adduct",
             "formula": "formula", "inchikey": "inchikey", "db#": "id", "spectrumid": "id",
             "accession": "id", "instrument_type": "instr", "instrumenttype": "instr",
             "spectrum_type": "level", "spectrumtype": "level", "mslevel": "level",
             "compound_name": "name", "title": "_title"}
_NUM_LINE = re.compile(r"^\s*([0-9.eE+-]+)[\s,;:]+([0-9.eE+-]+)")


def _open_text(path_or_bytes):
    if isinstance(path_or_bytes, (bytes, bytearray)):
        data = bytes(path_or_bytes)
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        return io.StringIO(data.decode("utf-8", errors="replace"))
    if str(path_or_bytes).endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path_or_bytes), encoding="utf-8", errors="replace")
    return open(path_or_bytes, encoding="utf-8", errors="replace")


def parse_msp(src, b=None, progress=None):
    """NIST/RIKEN .msp (MassBank, MoNA, MS-DIAL)."""
    b = b or _Builder()
    rec, peaks, in_peaks, n = {}, [], False, 0
    with _open_text(src) as f:
        for line in f:
            s = line.strip()
            if not s:
                if rec or peaks:
                    b.add(rec, peaks)
                    n += 1
                    if progress and n % 5000 == 0:
                        progress(n)
                rec, peaks, in_peaks = {}, [], False
                continue
            if in_peaks:
                for m in re.finditer(r"([0-9.]+)[\s:]+([0-9.eE+-]+)", s):
                    peaks.append((float(m.group(1)), float(m.group(2))))
                continue
            if ":" in s and not _NUM_LINE.match(s):
                k, v = s.split(":", 1)
                kl = k.strip().lower()
                if kl in ("num peaks", "num_peaks", "numpeaks"):
                    in_peaks = True
                    continue
                if kl in _MSP_KEYS and _MSP_KEYS[kl] not in rec:
                    rec[_MSP_KEYS[kl]] = v.strip()
            else:
                m = _NUM_LINE.match(s)
                if m:
                    peaks.append((float(m.group(1)), float(m.group(2))))
    if rec or peaks:
        b.add(rec, peaks)
    return b


def parse_mgf(src, b=None, progress=None):
    """GNPS / MS-DIAL .mgf."""
    b = b or _Builder()
    rec, peaks, inside, n = {}, [], False, 0
    with _open_text(src) as f:
        for line in f:
            s = line.strip()
            if s.upper() == "BEGIN IONS":
                rec, peaks, inside = {}, [], True
            elif s.upper() == "END IONS":
                if "name" not in rec and "_title" in rec:
                    rec["name"] = rec["_title"]
                b.add(rec, peaks)
                inside = False
                n += 1
                if progress and n % 5000 == 0:
                    progress(n)
            elif inside and "=" in s and not _NUM_LINE.match(s):
                k, v = s.split("=", 1)
                kl = k.strip().lower()
                if kl in _MSP_KEYS and _MSP_KEYS[kl] not in rec:
                    rec[_MSP_KEYS[kl]] = v.strip()
            elif inside:
                m = _NUM_LINE.match(s)
                if m:
                    peaks.append((float(m.group(1)), float(m.group(2))))
    return b


def _md(lst):
    return {str(d.get("name", "")).lower(): d.get("value") for d in (lst or []) if isinstance(d, dict)}


def parse_json(src, b=None, progress=None):
    """MoNA JSON export или GNPS JSON (ALL_GNPS.json)."""
    b = b or _Builder()
    with _open_text(src) as f:
        data = json.load(f)
    if isinstance(data, dict):
        data = data.get("spectra") or data.get("data") or [data]
    for n, d in enumerate(data):
        if not isinstance(d, dict):
            continue
        if "spectrum" in d and isinstance(d["spectrum"], str):          # MoNA
            md = _md(d.get("metaData"))
            comp = (d.get("compound") or [{}])[0]
            cmd = _md(comp.get("metaData"))
            names = comp.get("names") or [{}]
            rec = {"name": names[0].get("name", ""), "prec": md.get("precursor m/z"),
                   "pol": md.get("ionization mode"), "adduct": md.get("precursor type"),
                   "formula": cmd.get("molecular formula"), "inchikey": comp.get("inchiKey") or cmd.get("inchikey"),
                   "id": d.get("id"), "instr": md.get("instrument type"), "level": md.get("ms level")}
            peaks = [tuple(map(float, p.split(":")[:2])) for p in d["spectrum"].split() if ":" in p]
        else:                                                            # GNPS
            rec = {"name": d.get("Compound_Name") or d.get("compound_name"),
                   "prec": d.get("Precursor_MZ") or d.get("precursor_mz"),
                   "pol": d.get("Ion_Mode") or d.get("ionmode"), "adduct": d.get("Adduct"),
                   "formula": d.get("Formula") or d.get("formula"), "inchikey": d.get("InChIKey_smiles") or d.get("inchikey"),
                   "id": d.get("spectrum_id") or d.get("SpectrumID"), "instr": d.get("Instrument")}
            pk = d.get("peaks_json") or d.get("peaks") or "[]"
            try:
                pk = json.loads(pk) if isinstance(pk, str) else pk
                peaks = [(float(p[0]), float(p[1])) for p in pk]
            except Exception:
                peaks = []
        b.add(rec, peaks)
        if progress and n % 5000 == 0:
            progress(n)
    return b


def import_file(path_or_bytes, filename, name=None, progress=None):
    """Чете .msp/.mgf/.json (може и .gz) и записва компактна база в spectral_db/."""
    low = filename.lower().replace(".gz", "")
    if low.endswith(".mgf"):
        b = parse_mgf(path_or_bytes, progress=progress)
    elif low.endswith(".json"):
        b = parse_json(path_or_bytes, progress=progress)
    else:
        b = parse_msp(path_or_bytes, progress=progress)
    name = name or os.path.splitext(os.path.basename(filename.replace(".gz", "")))[0]
    db = b.build(name)
    os.makedirs(DB_DIR, exist_ok=True)
    path = os.path.join(DB_DIR, re.sub(r"[^\w.-]+", "_", name) + ".npz")
    db.save(path)
    return db, path


def download_massbank(progress=None, url=MASSBANK_URL):
    """Изтегля MassBank (NIST .msp, ~140 MB) от GitHub и я превръща в компактна база."""
    os.makedirs(DB_DIR, exist_ok=True)
    tmp = os.path.join(DB_DIR, "_massbank_download.msp")
    req = urllib.request.Request(url, headers={"User-Agent": "HRMS-Ficus/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        got = 0
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            got += len(chunk)
            if progress:
                progress("download", got, total)
    try:
        db, path = import_file(tmp, "MassBank.msp", "MassBank",
                               progress=(lambda n: progress("parse", n, 0)) if progress else None)
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass
    return db, path


def list_dbs():
    if not os.path.isdir(DB_DIR):
        return []
    return sorted(os.path.join(DB_DIR, f) for f in os.listdir(DB_DIR) if f.endswith(".npz"))


# ----------------------------------------------------------------- сравнение
def _match(q_mz, q_it, r_mz, r_it, tol, shift=None):
    """Еднозначно сдвояване на пиковете (най-големите произведения първо).
    shift: допуска и съвпадение r + shift (modified cosine). Връща (score, pairs)."""
    if not len(q_mz) or not len(r_mz):
        return 0.0, []
    d = np.abs(q_mz[:, None] - r_mz[None, :]) <= tol
    if shift is not None and abs(shift) > tol:
        d = d | (np.abs(q_mz[:, None] - (r_mz[None, :] + shift)) <= tol)
    qi, ri = np.nonzero(d)
    if not len(qi):
        return 0.0, []
    prod = q_it[qi] * r_it[ri]
    order = np.argsort(-prod)
    used_q, used_r, pairs, score = set(), set(), [], 0.0
    for k in order:
        a, b = int(qi[k]), int(ri[k])
        if a in used_q or b in used_r:
            continue
        used_q.add(a)
        used_r.add(b)
        pairs.append((a, b))
        score += float(prod[k])
    return min(score, 1.0), pairs


def prepare_query(mz, it, prec):
    return _clean(mz, it, prec)


def identity_search(dbs, q_mz, q_it, prec, pol, prec_ppm=10.0, frag_tol=0.01,
                    min_score=0.7, min_matched=3, top=10):
    """Спектри със същия прекурсор (± prec_ppm), подредени по cosine."""
    qm, qi = prepare_query(q_mz, q_it, prec)
    out = []
    tol_da = prec * prec_ppm / 1e6
    for db in dbs:
        for i in db.by_precursor(prec, tol_da, pol):
            rm, ri = db.peaks(i)
            sc, pairs = _match(qm, qi, rm, ri, frag_tol)
            need = min(min_matched, len(rm), len(qm))
            out.append(_hit(db, i, sc, pairs, qm, qi, rm, ri, prec, "identity",
                            passed=sc >= min_score and len(pairs) >= max(1, need)))
    out.sort(key=lambda h: (-h["passed"], -h["score"]))
    return _dedupe(out)[:top]


def analog_search(dbs, q_mz, q_it, prec, pol, frag_tol=0.01, max_delta=400.0,
                  min_score=0.7, min_matched=4, prefilter=400, top=10, prec_ppm=10.0):
    """Структурни аналози (modified cosine): прекурсорът се различава с Δ ≠ 0."""
    qm, qi = prepare_query(q_mz, q_it, prec)
    if len(qm) < 2:
        return []
    width = max(frag_tol * 2, 0.01)
    out = []
    for db in dbs:
        if not len(db):
            continue
        # предварителен подбор: общи фрагменти ИЛИ общи неутрални загуби (матрично умножение)
        pre = np.zeros(len(db), np.float32)
        for kind, vals in (("frag", qm), ("loss", prec - qm)):
            M = db.binned(pol, kind, width)
            v = np.zeros(M.shape[1], np.float32)
            cols = np.floor(vals[vals > 0] / width).astype(np.int64)
            w = qi[vals > 0].astype(np.float32)
            for dc in (-1, 0, 1):
                cc = cols + dc
                ok = (cc >= 0) & (cc < len(v))
                np.maximum.at(v, cc[ok], w[ok])
            pre += M.dot(v)
        delta_all = prec - db.prec
        cand = np.nonzero((np.abs(delta_all) > max(prec * prec_ppm / 1e6, 0.02))
                          & (np.abs(delta_all) <= max_delta)
                          & ((db.pol == pol) | (db.pol == 0)) & (pre > 0.2))[0]
        if not len(cand):
            continue
        cand = cand[np.argsort(-pre[cand])[:prefilter]]
        for i in cand:
            rm, ri = db.peaks(i)
            delta = float(prec - db.prec[i])
            sc, pairs = _match(qm, qi, rm, ri, frag_tol, shift=delta)
            if sc < min_score * 0.8:
                continue
            h = _hit(db, i, sc, pairs, qm, qi, rm, ri, prec, "analog",
                     passed=sc >= min_score and len(pairs) >= min(min_matched, len(qm)))
            h["delta"] = round(delta, 4)
            h["explain"] = explain_delta(delta, max(0.003, prec * 5e-6), h["formula"])
            n_shift = sum(1 for a, b in pairs if abs(qm[a] - rm[b]) > frag_tol)
            h["n_shifted"] = n_shift
            out.append(h)
    out.sort(key=lambda h: (-h["passed"], -(h["score"] + (0.05 if h.get("explain") else 0.0))))
    return _dedupe(out)[:top]


def _hit(db, i, sc, pairs, qm, qi, rm, ri, prec, kind, passed):
    frac_q = float(sum(qi[a] ** 2 for a, _ in pairs))         # дял от „енергията“ на пробата
    return {"db": db.name, "idx": int(i), "name": db.meta["name"][i] or "(без име)",
            "formula": db.meta["formula"][i], "adduct": db.meta["adduct"][i],
            "inchikey": db.meta["inchikey"][i], "id": db.meta["id"][i],
            "instr": db.meta["instr"][i], "ref_prec": float(db.prec[i]),
            "ppm": round((prec - float(db.prec[i])) / float(db.prec[i]) * 1e6, 2),
            "score": round(sc, 4), "n_matched": len(pairs), "n_query": int(len(qm)),
            "n_ref": int(len(rm)), "frac_query": round(frac_q, 3), "kind": kind,
            "passed": bool(passed), "pairs": pairs}


def _dedupe(hits):
    """Едно съединение (InChIKey/име) — един ред, с най-добрия спектър."""
    seen, out = set(), []
    for h in hits:
        key = (h["inchikey"][:14] if h["inchikey"] else h["name"].lower(), h.get("delta"))
        if key in seen:
            continue
        seen.add(key)
        out.append(h)
    return out


def ref_spectrum(dbs, hit):
    for db in dbs:
        if db.name == hit["db"]:
            return db.peaks(hit["idx"])
    return np.array([]), np.array([])


def describe(hit):
    """Изречението за потребителя."""
    pct = f"{hit['score'] * 100:.0f} %"
    if hit["kind"] == "identity":
        return (f"Молекулният йон съвпада ({hit['ppm']:+.2f} ppm) и масспектърът съвпада "
                f"{pct} със спектъра на {hit['name']}"
                + (f" ({hit['formula']})" if hit["formula"] else "")
                + f" — {hit['n_matched']}/{hit['n_query']} фрагмента, {hit['db']} {hit['id']}")
    ex = hit.get("explain") or []
    mod = ex[0]["text"] if ex else f"неизвестна промяна Δ = {hit['delta']:+.4f} Da"
    s = (f"Това съединение го няма в базата, но фрагментацията съвпада {pct} "
         f"({hit['n_matched']}/{hit['n_query']} фрагмента, {hit.get('n_shifted', 0)} от тях изместени "
         f"с Δ) с {hit['name']} {mod} (Δ = {hit['delta']:+.4f} Da)")
    if ex and ex[0]["formula"]:
        s += f" → предполагаема формула {ex[0]['formula']}"
    return s
