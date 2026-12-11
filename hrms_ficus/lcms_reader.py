# -*- coding: utf-8 -*-
"""
lcms_reader.py
==============
Директно четене на LC-MS файлове (хроматограма + масспектри) — без ръчно
изваждане на пикове един по един в MestReNova.

Поддържани формати:
  * Thermo .raw  — директно, чрез официалната Thermo RawFileReader библиотека
                   (пакет `fisher_py`, работи на Windows с вградения .NET Framework);
                   ако това не е възможно: съседен .mzML със същото име, или
                   автоматично конвертиране с ThermoRawFileParser / ProteoWizard msconvert.
  * .mzML / .mzXML — отворени формати (pyteomics).

Какво прави:
  1. Чете всички сканове (MS1 и MS2), времето на задържане и полярността им.
  2. Центроидира профилните спектри.
  3. Строи TIC / BPC / XIC хроматограми.
  4. Открива хроматографските пикове (характеристики m/z × RT) автоматично.
  5. За всеки пик дава спектър за идентификация:
       - MS2 (ако има DDA сканове за този прекурсор) — най-доброто;
       - иначе „псевдо-MS/MS" от MS1: йоните, които елуират ЗАЕДНО с прекурсора
         (корелация на XIC профилите) — in-source фрагменти, адукти, изотопи.
  6. Сравнение с празна проба (blank) и подравняване на пиковете между пробите.
"""

import glob
import hashlib
import os
import shutil
import subprocess
import tempfile

import numpy as np

try:
    from scipy.signal import find_peaks, peak_widths
    SCIPY_AVAILABLE = True
except ImportError:  # pragma: no cover
    SCIPY_AVAILABLE = False

SUPPORTED_EXT = (".raw", ".mzml", ".mzxml")
ISOTOPE_SPACING = 1.0033548
_CACHE_VERSION = 3
APP_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CACHE_DIR = os.path.join(APP_DIR, "lcms_cache")


# ==========================================================
# МОДЕЛ НА ДАННИТЕ
# ==========================================================
class LCMSRun:
    """Един LC-MS файл в паметта. Всички сканове са центроидирани.

    Масивите са „плоски": mz/inten на всички сканове един след друг, а
    `offsets[i]:offsets[i+1]` дава пиковете на скан i. Така файл с 10 000
    скана се пази компактно и се записва в кеша наведнъж.
    """

    def __init__(self, path, rt, level, pol, prec, offsets, mz, inten,
                 backend="", notes=None):
        self.path = path
        self.rt = np.asarray(rt, dtype=float)              # минути
        self.level = np.asarray(level, dtype=np.int8)
        self.pol = np.asarray(pol, dtype="<U1")             # "+", "-", "?"
        self.prec = np.asarray(prec, dtype=float)           # NaN за MS1
        self.offsets = np.asarray(offsets, dtype=np.int64)
        self.mz = np.asarray(mz, dtype=float)
        self.inten = np.asarray(inten, dtype=np.float32)
        self.backend = backend
        self.notes = list(notes or [])

    # ---------- общо ----------
    @property
    def name(self):
        return os.path.basename(self.path)

    @property
    def n_scans(self):
        return len(self.rt)

    def peaks(self, i):
        a, b = self.offsets[i], self.offsets[i + 1]
        return self.mz[a:b], self.inten[a:b]

    def polarities(self, ms_level=1):
        sel = self.pol[self.level == ms_level]
        return sorted(set(sel.tolist()) - {"?"}) or sorted(set(sel.tolist()))

    def scan_indices(self, ms_level=1, polarity=None, rt_range=None):
        mask = self.level == ms_level
        if polarity in ("+", "-") and (self.pol == polarity).any():
            mask &= (self.pol == polarity) | (self.pol == "?")
        if rt_range:
            mask &= (self.rt >= rt_range[0]) & (self.rt <= rt_range[1])
        return np.nonzero(mask)[0]

    def summary(self):
        out = {"Файл": self.name, "Четец": self.backend,
               "Сканове общо": self.n_scans,
               "MS1": int((self.level == 1).sum()),
               "MS2 (MS/MS)": int((self.level >= 2).sum()),
               "Полярност": ", ".join(self.polarities()) or "?"}
        if self.n_scans:
            out["RT (мин)"] = f"{self.rt.min():.2f} – {self.rt.max():.2f}"
        return out

    # ---------- хроматограми ----------
    def tic(self, ms_level=1, polarity=None):
        idx = self.scan_indices(ms_level, polarity)
        vals = np.array([self.inten[self.offsets[i]:self.offsets[i + 1]].sum()
                         for i in idx], dtype=float)
        return self.rt[idx], vals

    def bpc(self, ms_level=1, polarity=None):
        idx = self.scan_indices(ms_level, polarity)
        vals = np.array([(self.inten[self.offsets[i]:self.offsets[i + 1]].max()
                          if self.offsets[i + 1] > self.offsets[i] else 0.0)
                         for i in idx], dtype=float)
        return self.rt[idx], vals

    def xic(self, target_mz, ppm=10.0, polarity=None, ms_level=1, idx=None):
        """Хроматограма на извлечен йон: максимален интензитет в ±ppm за всеки скан."""
        if idx is None:
            idx = self.scan_indices(ms_level, polarity)
        tol = target_mz * ppm / 1e6
        vals = np.zeros(len(idx))
        for k, i in enumerate(idx):
            mz, it = self.peaks(i)
            a = np.searchsorted(mz, target_mz - tol)
            b = np.searchsorted(mz, target_mz + tol, side="right")
            if b > a:
                vals[k] = it[a:b].max()
        return self.rt[idx], vals

    # ---------- спектри ----------
    def averaged_spectrum(self, rt_lo, rt_hi, polarity=None, ms_level=1, ppm=10.0,
                          idx=None):
        """Осреднен центроиден спектър в интервал от време на задържане."""
        if idx is None:
            idx = self.scan_indices(ms_level, polarity, (rt_lo, rt_hi))
            if len(idx) == 0:  # твърде тесен прозорец -> най-близкият скан
                all_idx = self.scan_indices(ms_level, polarity)
                if len(all_idx) == 0:
                    return np.array([]), np.array([])
                mid = 0.5 * (rt_lo + rt_hi)
                idx = all_idx[[np.argmin(np.abs(self.rt[all_idx] - mid))]]
        mzs, its = [], []
        for i in idx:
            m, it = self.peaks(i)
            mzs.append(m)
            its.append(it)
        if not mzs:
            return np.array([]), np.array([])
        return merge_peaks(np.concatenate(mzs), np.concatenate(its).astype(float),
                           ppm, n_scans=len(idx))

    def ms2_scans_for(self, precursor_mz, rt_lo, rt_hi, polarity=None, tol_da=0.01):
        idx = self.scan_indices(2, polarity, (rt_lo, rt_hi))
        if len(idx) == 0:
            return idx
        return idx[np.abs(self.prec[idx] - precursor_mz) <= tol_da]

    # ---------- кеш ----------
    def save_npz(self, fn):
        np.savez_compressed(
            fn, rt=self.rt, level=self.level, pol=self.pol, prec=self.prec,
            offsets=self.offsets, mz=self.mz, inten=self.inten,
            meta=np.array([self.path, self.backend, "\n".join(self.notes),
                           str(_CACHE_VERSION)]))

    @classmethod
    def load_npz(cls, fn):
        d = np.load(fn, allow_pickle=False)
        path, backend, notes, ver = [str(x) for x in d["meta"]]
        if int(ver) != _CACHE_VERSION:
            raise ValueError("стар формат на кеша")
        return cls(path, d["rt"], d["level"], d["pol"], d["prec"], d["offsets"],
                   d["mz"], d["inten"], backend + " (от кеша)",
                   [n for n in notes.split("\n") if n])


# ==========================================================
# ОБРАБОТКА НА ЕДИН СПЕКТЪР
# ==========================================================
def centroid_profile(mz, inten):
    """Профилен спектър -> центроиди (локални максимуми, 3-точково претегляне)."""
    mz = np.asarray(mz, dtype=float)
    it = np.asarray(inten, dtype=float)
    if len(mz) < 3:
        return mz, it
    left = it[1:-1] > it[:-2]
    right = it[1:-1] >= it[2:]
    k = np.nonzero(left & right & (it[1:-1] > 0))[0] + 1
    if len(k) == 0:
        return np.array([]), np.array([])
    w = it[k - 1] + it[k] + it[k + 1]
    cmz = (mz[k - 1] * it[k - 1] + mz[k] * it[k] + mz[k + 1] * it[k + 1]) / np.where(w > 0, w, 1)
    return cmz, it[k]


def merge_peaks(mz, inten, ppm=10.0, n_scans=1):
    """Слива пикове от няколко скана в един спектър (кластер по ppm)."""
    if len(mz) == 0:
        return np.array([]), np.array([])
    order = np.argsort(mz)
    mz, inten = mz[order], inten[order]
    gaps = np.diff(mz) / mz[:-1] * 1e6 > ppm
    groups = np.concatenate([[0], np.cumsum(gaps)])
    n = groups[-1] + 1
    s_int = np.bincount(groups, weights=inten, minlength=n)
    s_mzw = np.bincount(groups, weights=mz * inten, minlength=n)
    out_mz = s_mzw / np.where(s_int > 0, s_int, 1)
    return out_mz, s_int / max(1, n_scans)


def _clean_scan(mz, inten, profile, max_peaks):
    mz = np.asarray(mz, dtype=float)
    it = np.asarray(inten, dtype=float)
    if profile:
        mz, it = centroid_profile(mz, it)
    keep = it > 0
    mz, it = mz[keep], it[keep]
    if max_peaks and len(mz) > max_peaks:
        top = np.argpartition(it, -max_peaks)[-max_peaks:]
        mz, it = mz[top], it[top]
    o = np.argsort(mz)
    return mz[o], it[o]


class _Builder:
    def __init__(self, max_peaks):
        self.max_peaks = max_peaks
        self.rt, self.level, self.pol, self.prec = [], [], [], []
        self.mz, self.it, self.offsets = [], [], [0]

    def add(self, rt, level, pol, prec, mz, inten, profile):
        mz, it = _clean_scan(mz, inten, profile, self.max_peaks)
        self.rt.append(float(rt))
        self.level.append(int(level))
        self.pol.append(pol if pol in ("+", "-") else "?")
        self.prec.append(float(prec) if prec is not None else np.nan)
        self.mz.append(mz)
        self.it.append(it)
        self.offsets.append(self.offsets[-1] + len(mz))

    def build(self, path, backend, notes=None):
        if not self.rt:
            raise ValueError("Файлът не съдържа масспектри.")
        order = np.argsort(self.rt, kind="stable")
        if np.any(np.diff(order) != 1):   # подреждане по време, ако е нужно
            mzs = [self.mz[i] for i in order]
            its = [self.it[i] for i in order]
            offs = np.concatenate([[0], np.cumsum([len(m) for m in mzs])])
            return LCMSRun(path, np.array(self.rt)[order], np.array(self.level)[order],
                           np.array(self.pol)[order], np.array(self.prec)[order], offs,
                           np.concatenate(mzs), np.concatenate(its), backend, notes)
        return LCMSRun(path, self.rt, self.level, self.pol, self.prec, self.offsets,
                       np.concatenate(self.mz) if self.mz else [],
                       np.concatenate(self.it) if self.it else [], backend, notes)


# ==========================================================
# ЧЕТЦИ
# ==========================================================
def _polarity_from_filter(text):
    t = f" {text or ''} "
    if " - " in t or "neg" in t.lower():
        return "-"
    if " + " in t or "pos" in t.lower():
        return "+"
    return "?"


def read_mzml(path, max_peaks=600, progress=None):
    from pyteomics import mzml
    b = _Builder(max_peaks)
    with mzml.MzML(path, decode_binary=True) as reader:
        try:
            total = len(reader)
        except Exception:
            total = 0
        for k, sp in enumerate(reader):
            mz = sp.get("m/z array")
            it = sp.get("intensity array")
            if mz is None or it is None:
                continue
            lvl = int(sp.get("ms level", 1) or 1)
            scan = (sp.get("scanList", {}).get("scan") or [{}])[0]
            if "negative scan" in sp:
                pol = "-"
            elif "positive scan" in sp:
                pol = "+"
            else:
                pol = _polarity_from_filter(scan.get("filter string", ""))
            rt = scan.get("scan start time", 0.0)
            unit = str(getattr(rt, "unit_info", "minute") or "minute").lower()
            rt = float(rt) / (60.0 if unit.startswith("s") else 1.0)
            prec = None
            if lvl > 1:
                try:
                    p0 = sp["precursorList"]["precursor"][0]
                    try:
                        prec = p0["selectedIonList"]["selectedIon"][0]["selected ion m/z"]
                    except (KeyError, IndexError):
                        prec = p0["isolationWindow"]["isolation window target m/z"]
                except (KeyError, IndexError, TypeError):
                    prec = None
            b.add(rt, lvl, pol, prec, mz, it, "profile spectrum" in sp)
            if progress and total and k % 200 == 0:
                progress(k / total)
    return b.build(path, "mzML (pyteomics)")


def read_mzxml(path, max_peaks=600, progress=None):
    from pyteomics import mzxml
    b = _Builder(max_peaks)
    with mzxml.MzXML(path, decode_binary=True) as reader:
        for sp in reader:
            mz, it = sp.get("m/z array"), sp.get("intensity array")
            if mz is None:
                continue
            lvl = int(sp.get("msLevel", 1))
            prec = None
            if lvl > 1 and sp.get("precursorMz"):
                prec = sp["precursorMz"][0].get("precursorMz")
            b.add(float(sp.get("retentionTime", 0.0)), lvl, sp.get("polarity", "?"),
                  prec, mz, it, not bool(int(sp.get("centroided", 1) or 0)))
    return b.build(path, "mzXML (pyteomics)")


def _enum_name(v):
    return getattr(v, "name", None) or str(v).split(".")[-1]


_THERMO_STATUS = None


def thermo_reader_status(force=False):
    """(налично?, съобщение) за директното четене на Thermo .raw.

    Проверката се прави в ОТДЕЛЕН процес: ако .NET/Mono средата е непълна, тя може
    да срине целия процес (SIGABRT), а не просто да хвърли грешка — така сривът
    остава в пробния процес, а програмата продължава.
    """
    global _THERMO_STATUS
    if _THERMO_STATUS is not None and not force:
        return _THERMO_STATUS
    import sys
    import importlib.util
    if importlib.util.find_spec("fisher_py") is None:
        _THERMO_STATUS = (False, "Пакетът fisher-py не е инсталиран.")
        return _THERMO_STATUS
    try:
        r = subprocess.run([sys.executable, "-W", "ignore", "-c",
                            "import fisher_py.raw_file_reader; print('OK')"],
                           capture_output=True, text=True, timeout=180)
        if r.returncode == 0 and "OK" in r.stdout:
            _THERMO_STATUS = (True, "Thermo RawFileReader (fisher_py) е наличен.")
        else:
            err = (r.stderr or r.stdout).strip().splitlines()
            hint = ("липсва .NET среда — на Linux е нужен пакетът mono-complete"
                    if os.name != "nt" else "проблем с .NET Framework / pythonnet")
            _THERMO_STATUS = (False, f"fisher-py е инсталиран, но не може да зареди Thermo "
                                     f"библиотеката ({hint}). {err[-1] if err else ''}")
    except Exception as e:
        _THERMO_STATUS = (False, f"Проверката на .NET средата не успя: {e}")
    return _THERMO_STATUS


def install_thermo_reader():
    """pip install fisher-py в текущата Python среда. Връща (успех, изход)."""
    import sys
    r = subprocess.run([sys.executable, "-m", "pip", "install", "fisher-py"],
                       capture_output=True, text=True, timeout=900)
    global _THERMO_STATUS
    _THERMO_STATUS = None
    return r.returncode == 0, (r.stdout + r.stderr)[-1500:]


def read_thermo_raw(path, max_peaks=600, progress=None):
    """Директно четене на Thermo .raw с официалния Thermo RawFileReader."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # предупреждението на Mono < 6.12 е безобидно
        from fisher_py.raw_file_reader import RawFileReaderAdapter
        from fisher_py.data import Device

    raw = RawFileReaderAdapter.file_factory(path)
    try:
        if getattr(raw, "is_error", False):
            raise IOError(f"Thermo RawFileReader не може да отвори файла: {path}")
        raw.select_instrument(Device.MS, 1)
        first = int(raw.run_header.first_spectrum)
        last = int(raw.run_header.last_spectrum)
        b = _Builder(max_peaks)
        total = max(1, last - first + 1)
        for n in range(first, last + 1):
            ev = raw.get_scan_event_for_scan_number(n)
            order = _enum_name(ev.ms_order)
            if order == "Ms":
                lvl = 1
            elif order.startswith("Ms") and order[2:].isdigit():
                lvl = int(order[2:])
            else:
                lvl = 2
            pol = {"Negative": "-", "Positive": "+"}.get(_enum_name(ev.polarity), "?")
            rt = float(raw.retention_time_from_scan_number(n))
            prec = None
            if lvl > 1:
                try:
                    prec = float(ev.get_reaction(0).precursor_mass)
                except Exception:
                    prec = None
            mz = it = None
            profile = False
            try:
                cs = raw.get_centroid_stream(n, False)
                cm = np.array(cs.masses, dtype=float) if cs is not None else np.array([])
                if len(cm):
                    mz, it = cm, np.array(cs.intensities, dtype=float)
            except Exception:
                pass
            if mz is None:  # не-Orbitrap анализатор -> сегментиран скан
                stats = raw.get_scan_stats_for_scan_number(n)
                seg = raw.get_segmented_scan_from_scan_number(n, stats)
                mz = np.array(seg.positions, dtype=float)
                it = np.array(seg.intensities, dtype=float)
                profile = not bool(stats.is_centroid_scan)
            b.add(rt, lvl, pol, prec, mz, it, profile)
            if progress and (n - first) % 200 == 0:
                progress((n - first) / total)
    finally:
        try:
            raw.dispose()
        except Exception:
            pass
    return b.build(path, "Thermo RawFileReader (директно .raw)")


def read_thermo_raw_isolated(path, max_peaks=600, progress=None):
    """Чете .raw в ОТДЕЛЕН процес и зарежда резултата от компактен .npz файл.

    .NET/Mono средата живее само в този кратък процес: ако тя се срине (на Linux
    Mono понякога пада при затваряне), това не засяга програмата и сървъра.
    """
    import sys
    fd, tmp = tempfile.mkstemp(suffix=".npz")
    os.close(fd)
    try:
        if progress:
            progress(0.05)
        r = subprocess.run([sys.executable, "-W", "ignore", os.path.abspath(__file__),
                            "--read-raw", path, tmp, str(int(max_peaks))],
                           capture_output=True, text=True, timeout=3600)
        if not os.path.exists(tmp) or os.path.getsize(tmp) == 0 or "RAW_OK" not in r.stdout:
            tail = (r.stderr or r.stdout).strip().splitlines()
            raise RuntimeError(tail[-1] if tail else f"код {r.returncode}")
        run = LCMSRun.load_npz(tmp)
        run.path = path
        run.backend = "Thermo RawFileReader (директно .raw)"
        if progress:
            progress(1.0)
        return run
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass


# ---------- външни конвертори (резервен път за .raw) ----------
def find_converters():
    """Намира ThermoRawFileParser и/или ProteoWizard msconvert на компютъра."""
    found = {}
    cands_trfp = [shutil.which("ThermoRawFileParser"), shutil.which("ThermoRawFileParser.exe")]
    cands_trfp += glob.glob(os.path.join(APP_DIR, "tools", "ThermoRawFileParser*",
                                         "ThermoRawFileParser.exe"))
    cands_msc = [shutil.which("msconvert"), shutil.which("msconvert.exe")]
    for base in (os.environ.get("ProgramFiles", r"C:\Program Files"),
                 os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)"),
                 os.path.join(os.environ.get("LOCALAPPDATA", ""), "Apps")):
        if base:
            cands_msc += glob.glob(os.path.join(base, "ProteoWizard*", "msconvert.exe"))
            cands_msc += glob.glob(os.path.join(base, "ProteoWizard", "*", "msconvert.exe"))
    for c in cands_trfp:
        if c and os.path.exists(c):
            found["ThermoRawFileParser"] = c
            break
    for c in cands_msc:
        if c and os.path.exists(c):
            found["msconvert"] = c
            break
    return found


def convert_raw_to_mzml(path, out_dir):
    conv = find_converters()
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(path))[0]
    if "ThermoRawFileParser" in conv:
        cmd = [conv["ThermoRawFileParser"], "-i", path, "-o", out_dir, "-f", "1"]
    elif "msconvert" in conv:
        cmd = [conv["msconvert"], path, "--mzML", "--zlib", "--filter",
               "peakPicking vendor msLevel=1-", "-o", out_dir]
    else:
        raise RuntimeError("Не е намерен конвертор (ThermoRawFileParser или msconvert).")
    subprocess.run(cmd, check=True, capture_output=True, timeout=3600)
    out = os.path.join(out_dir, stem + ".mzML")
    if not os.path.exists(out):
        hits = glob.glob(os.path.join(out_dir, stem + "*.mzML"))
        if not hits:
            raise RuntimeError("Конверторът не създаде mzML файл.")
        out = hits[0]
    return out


# ---------- входна точка ----------
def _cache_file(path, max_peaks, cache_dir):
    st = os.stat(path)
    key = f"{os.path.abspath(path)}|{st.st_size}|{int(st.st_mtime)}|{max_peaks}|{_CACHE_VERSION}"
    h = hashlib.sha1(key.encode("utf-8")).hexdigest()[:16]
    return os.path.join(cache_dir, f"{os.path.splitext(os.path.basename(path))[0]}_{h}.npz")


def open_run(path, max_peaks=600, use_cache=True, cache_dir=DEFAULT_CACHE_DIR, progress=None):
    """Отваря LC-MS файл (.raw / .mzML / .mzXML) и връща LCMSRun."""
    path = os.path.abspath(path.strip().strip('"').strip("'"))
    if not os.path.exists(path):
        raise FileNotFoundError(f"Няма такъв файл: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext not in SUPPORTED_EXT:
        raise ValueError(f"Неподдържан формат '{ext}'. Поддържат се: .raw, .mzML, .mzXML")

    cfile = None
    if use_cache:
        try:
            os.makedirs(cache_dir, exist_ok=True)
            cfile = _cache_file(path, max_peaks, cache_dir)
            if os.path.exists(cfile):
                return LCMSRun.load_npz(cfile)
        except Exception:
            cfile = None

    notes = []
    if ext == ".mzml":
        run = read_mzml(path, max_peaks, progress)
    elif ext == ".mzxml":
        run = read_mzxml(path, max_peaks, progress)
    else:
        run, errors = None, []
        ok, msg = thermo_reader_status()
        if ok:
            try:
                run = read_thermo_raw_isolated(path, max_peaks, progress)
            except Exception as e:
                errors.append(f"директно четене: {type(e).__name__}: {e}")
        else:
            errors.append(msg)
        if run is None:  # съседен mzML със същото име
            stem = os.path.splitext(path)[0]
            for sib in (stem + ".mzML", stem + ".mzml", stem + ".mzXML"):
                if os.path.exists(sib):
                    run = (read_mzxml if sib.lower().endswith("mzxml") else read_mzml)(
                        sib, max_peaks, progress)
                    run.path = path
                    notes.append(f"Прочетен е съседният файл {os.path.basename(sib)}.")
                    break
        if run is None:
            try:
                out_dir = os.path.join(cache_dir if use_cache else tempfile.gettempdir(),
                                       "converted")
                mz_path = convert_raw_to_mzml(path, out_dir)
                run = read_mzml(mz_path, max_peaks, progress)
                run.path = path
                notes.append("Файлът е конвертиран автоматично до mzML.")
            except Exception as e:
                errors.append(f"конвертиране: {e}")
        if run is None:
            raise RuntimeError(
                "Thermo .raw файлът не може да бъде прочетен.\n- " + "\n- ".join(errors))
        run.notes = notes
    if cfile:
        try:
            run.save_npz(cfile)
        except Exception:
            pass
    return run


def list_lcms_files(folder):
    folder = (folder or "").strip().strip('"').strip("'")
    if not folder or not os.path.isdir(folder):
        return []
    out = [os.path.join(folder, f) for f in sorted(os.listdir(folder))
           if os.path.splitext(f)[1].lower() in SUPPORTED_EXT]
    # ако има и .raw, и .mzML със същото име -> показваме само .raw (той е оригиналът)
    stems_raw = {os.path.splitext(p)[0].lower() for p in out if p.lower().endswith(".raw")}
    return [p for p in out if p.lower().endswith(".raw")
            or os.path.splitext(p)[0].lower() not in stems_raw]


# ==========================================================
# ОТКРИВАНЕ НА ХРОМАТОГРАФСКИ ПИКОВЕ (ХАРАКТЕРИСТИКИ)
# ==========================================================
def _smooth(y, w=3):
    if w <= 1 or len(y) < w:
        return y
    k = np.ones(w) / w
    return np.convolve(y, k, mode="same")


def _simple_find_peaks(y, height, min_width):
    """Резервен вариант, ако scipy липсва."""
    peaks = []
    for i in range(1, len(y) - 1):
        if y[i] >= height and y[i] > y[i - 1] and y[i] >= y[i + 1]:
            l = i
            while l > 0 and y[l - 1] < y[l] and y[l - 1] > 0.05 * y[i]:
                l -= 1
            r = i
            while r < len(y) - 1 and y[r + 1] < y[r] and y[r + 1] > 0.05 * y[i]:
                r += 1
            if r - l + 1 >= min_width:
                peaks.append((i, l, r))
    return peaks


def _peaks_in_trace(y, height, min_width):
    """Връща [(апекс, ляв край, десен край)] в индекси."""
    if not SCIPY_AVAILABLE:
        return _simple_find_peaks(y, height, min_width)
    p, _ = find_peaks(y, height=height, prominence=height * 0.5)
    if len(p) == 0:
        return []
    _, _, li, ri = peak_widths(y, p, rel_height=0.95)
    out = []
    for apex, l, r in zip(p, li, ri):
        l, r = int(np.floor(l)), int(np.ceil(r))
        if r - l + 1 >= min_width:
            out.append((int(apex), max(0, l), min(len(y) - 1, r)))
    return out


def find_chrom_peaks(rt, y, min_rel_height=0.05, min_width=3, smooth=3):
    """Пикове в TIC/BPC — за бърз избор на участък от хроматограмата."""
    if len(y) == 0:
        return []
    ys = _smooth(np.asarray(y, dtype=float), smooth)
    pk = _peaks_in_trace(ys, max(ys.max() * min_rel_height, 1e-12), min_width)
    res = [{"RT апекс (мин)": round(float(rt[a]), 3), "RT от": round(float(rt[l]), 3),
            "RT до": round(float(rt[r]), 3), "Интензитет": float(y[a])} for a, l, r in pk]
    return sorted(res, key=lambda d: d["RT апекс (мин)"])


def find_features(run, polarity=None, ppm=10.0, min_rel_height=0.002, min_abs_height=0.0,
                  min_scans=4, max_features=150, top_per_scan=200, rt_range=None,
                  smooth=3):
    """Автоматично откриване на характеристики (m/z, RT) в MS1 данните.

    Масови следи: всички центроиди от всички MS1 сканове се групират по m/z (ppm);
    за всяка група се строи XIC и в нея се търсят хроматографски пикове.
    Изотопните пикове (+1.00335) на по-интензивен съелуиращ йон се маркират и
    не се показват като отделни съединения.
    """
    idx = run.scan_indices(1, polarity, rt_range)
    if len(idx) < max(3, min_scans):
        return []
    rts = run.rt[idx]

    pm, pi, ps = [], [], []
    for k, i in enumerate(idx):
        mz, it = run.peaks(i)
        if top_per_scan and len(mz) > top_per_scan:
            top = np.argpartition(it, -top_per_scan)[-top_per_scan:]
            mz, it = mz[top], it[top]
        pm.append(mz)
        pi.append(it)
        ps.append(np.full(len(mz), k, dtype=np.int32))
    pm = np.concatenate(pm)
    pi = np.concatenate(pi).astype(float)
    ps = np.concatenate(ps)
    if len(pm) == 0:
        return []
    thr = max(min_abs_height, min_rel_height * pi.max())
    keep = pi >= thr * 0.3          # шумът под прага не участва в следите
    pm, pi, ps = pm[keep], pi[keep], ps[keep]

    order = np.argsort(pm)
    pm, pi, ps = pm[order], pi[order], ps[order]
    gaps = np.diff(pm) / pm[:-1] * 1e6 > ppm
    bounds = np.concatenate([[0], np.nonzero(gaps)[0] + 1, [len(pm)]])

    feats = []
    nsc = len(idx)
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a < min_scans:
            continue
        s = ps[a:b]
        if len(np.unique(s)) < min_scans:
            continue
        trace = np.zeros(nsc)
        np.maximum.at(trace, s, pi[a:b])
        if trace.max() < thr:
            continue
        ys = _smooth(trace, smooth)
        for apex, l, r in _peaks_in_trace(ys, thr * (0.6 if smooth > 1 else 1.0), min_scans):
            w = (s >= l) & (s <= r)
            if not w.any():
                continue
            mzs, its = pm[a:b][w], pi[a:b][w]
            lo_a, hi_a = max(0, apex - 1), min(nsc - 1, apex + 1)
            height = float(trace[lo_a:hi_a + 1].max())
            if height < thr:
                continue
            seg_rt = rts[l:r + 1] * 60.0
            area = float(np.trapezoid(trace[l:r + 1], seg_rt)) if hasattr(np, "trapezoid") \
                else float(np.trapz(trace[l:r + 1], seg_rt))
            feats.append({
                "mz": float(np.sum(mzs * its) / np.sum(its)),
                "rt": float(rts[apex]), "rt_start": float(rts[l]), "rt_end": float(rts[r]),
                "height": height, "area": area, "n_scans": int(r - l + 1),
                "apex_index": int(idx[apex]), "isotope_of": None,
            })

    # дублиращи се (съседни следи от един и същ йон)
    feats.sort(key=lambda f: -f["height"])
    kept = []
    for f in feats:
        dup = False
        for g in kept:
            if abs(f["mz"] - g["mz"]) / g["mz"] * 1e6 <= ppm * 1.5 and abs(f["rt"] - g["rt"]) <= 0.05:
                dup = True
                break
        if not dup:
            kept.append(f)

    # изотопи
    for f in kept:
        for g in kept:
            if g is f or g["height"] <= f["height"] or g["isotope_of"] is not None:
                continue
            for n_iso in (1, 2):
                d = f["mz"] - g["mz"] - n_iso * ISOTOPE_SPACING
                if abs(d) / f["mz"] * 1e6 <= ppm * 1.5 and abs(f["rt"] - g["rt"]) <= max(
                        0.05, 0.5 * (g["rt_end"] - g["rt_start"])):
                    f["isotope_of"] = round(g["mz"], 4)
                    break
            if f["isotope_of"] is not None:
                break

    mono = [f for f in kept if f["isotope_of"] is None]
    mono.sort(key=lambda f: -f["height"])
    return mono[:max_features]


# ==========================================================
# СПЕКТЪР ЗА ИДЕНТИФИКАЦИЯ НА ЕДИН ПИК
# ==========================================================
def feature_spectrum(run, feat, polarity=None, ppm=10.0, prefer_ms2=True, corr_min=0.75,
                     min_rel=0.5):
    """Връща (mz_array, rel_intensity_array (0-100), info).

    1) MS2: ако в рамките на пика има MS/MS сканове с този прекурсор.
    2) Иначе псевдо-MS/MS от MS1: йоните, чиито XIC профили корелират с този
       на прекурсора в рамките на пика (in-source фрагменти, адукти, изотопи).
    Прекурсорът винаги присъства в спектъра със своето m/z от хроматограмата.
    """
    pmz = feat["mz"]
    rt_lo, rt_hi = feat["rt_start"], feat["rt_end"]
    info = {"source": "", "n_scans": 0}
    # всички MS1 йони в апекса — за потвърждаване на адукти (напр. [M−H]⁻ до [M+HCOO]⁻)
    apex_idx = run.scan_indices(1, polarity, (feat["rt"] - 0.03, feat["rt"] + 0.03))
    if len(apex_idx) == 0:
        apex_idx = np.array([feat["apex_index"]])
    a_mz, a_it = run.averaged_spectrum(0, 0, ppm=ppm, idx=apex_idx)
    info["ms1_pool"] = a_mz[a_it >= a_it.max() * 0.01] if len(a_it) else np.array([])

    if prefer_ms2:
        tol_da = max(0.01, pmz * ppm * 2 / 1e6)
        ms2_idx = run.ms2_scans_for(pmz, rt_lo - 0.05, rt_hi + 0.05, polarity, tol_da)
        if len(ms2_idx):
            mz, it = run.averaged_spectrum(0, 0, ppm=ppm, idx=ms2_idx)
            if len(mz):
                it = it / it.max() * 100.0
                keep = it >= min_rel
                mz, it = mz[keep], it[keep]
                tol = pmz * ppm / 1e6
                near = np.abs(mz - pmz) <= max(tol, 0.005)
                p_int = float(it[near].max()) if near.any() else 0.0
                mz, it = mz[~near], it[~near]
                mz = np.append(mz, round(pmz, 4))
                it = np.append(it, max(p_int, 1.0))
                o = np.argsort(mz)
                info.update(source=f"MS2 (DDA, {len(ms2_idx)} скана)", n_scans=int(len(ms2_idx)))
                return mz[o], it[o], info

    # --- псевдо-MS/MS от MS1 ---
    idx = run.scan_indices(1, polarity, (rt_lo, rt_hi))
    if len(idx) == 0:
        idx = np.array([feat["apex_index"]])
    apex_pos = int(np.argmin(np.abs(run.rt[idx] - feat["rt"])))
    core = idx[max(0, apex_pos - 1):apex_pos + 2]
    mz, it = run.averaged_spectrum(0, 0, ppm=ppm, idx=core)
    if len(mz) == 0:
        info.update(source="MS1", n_scans=0)
        return np.array([pmz]), np.array([100.0]), info
    sel = (mz <= pmz + 2.2) & (it >= it.max() * 0.005)
    mz, it = mz[sel], it[sel]

    _, ref = run.xic(pmz, ppm, idx=idx)
    keep_mz, keep_it = [], []
    for m, v in zip(mz, it):
        if abs(m - pmz) / pmz * 1e6 <= ppm:
            continue
        if len(idx) >= 4:
            _, tr = run.xic(m, ppm, idx=idx)
            if tr.std() == 0 or ref.std() == 0:
                continue
            r = float(np.corrcoef(ref, tr)[0, 1])
            if not np.isfinite(r) or r < corr_min:
                continue
        keep_mz.append(m)
        keep_it.append(v)
    p_int = float(ref.max()) if ref.max() > 0 else (max(keep_it) if keep_it else 1.0)
    mz = np.array(keep_mz + [round(pmz, 4)])
    it = np.array(keep_it + [p_int], dtype=float)
    it = it / it.max() * 100.0
    keep = it >= min_rel
    keep[-1] = True
    mz, it = mz[keep], it[keep]
    o = np.argsort(mz)
    info.update(source=f"MS1 псевдо-MS/MS (корелирани йони, r ≥ {corr_min})",
                n_scans=int(len(idx)))
    return mz[o], it[o], info


# ==========================================================
# ПРАЗНА ПРОБА И ПОДРАВНЯВАНЕ МЕЖДУ ПРОБИТЕ
# ==========================================================
def height_in_run(run, mz, rt, polarity=None, ppm=10.0, rt_tol=0.2):
    idx = run.scan_indices(1, polarity, (rt - rt_tol, rt + rt_tol))
    if len(idx) == 0:
        return 0.0
    _, tr = run.xic(mz, ppm, idx=idx)
    return float(tr.max()) if len(tr) else 0.0


def align_features(per_sample, ppm=10.0, rt_tol=0.2):
    """per_sample: {име: [feature, ...]} -> списък от подравнени групи.

    Всяка група: {"mz", "rt", "members": {проба: feature}}. Алчно групиране,
    започвайки от най-интензивните пикове.
    """
    allf = [(name, f) for name, fl in per_sample.items() for f in fl]
    allf.sort(key=lambda t: -t[1]["height"])
    groups = []
    for name, f in allf:
        best = None
        for g in groups:
            if name in g["members"]:
                continue
            if abs(f["mz"] - g["mz"]) / g["mz"] * 1e6 <= ppm and abs(f["rt"] - g["rt"]) <= rt_tol:
                best = g
                break
        if best is None:
            groups.append({"mz": f["mz"], "rt": f["rt"], "members": {name: f}})
        else:
            best["members"][name] = f
    return groups


# ==========================================================
# ВРЪЗКИ МЕЖДУ СЪЕЛУИРАЩИ ПИКОВЕ (in-source фрагменти, адукти, димери)
# ==========================================================
_ADDUCT_DIFFS = {
    "-": [(46.005479, "[M+HCOO]⁻"), (35.976678, "[M+Cl]⁻")],
    "+": [(21.981944, "[M+Na]⁺"), (17.026549, "[M+NH4]⁺"), (37.955882, "[M+K]⁺")],
}
_PROTON = 1.007276467


def annotate_relationships(feats, polarity, ppm=10.0, rt_tol=0.05):
    """Маркира пиковете, които вероятно НЕ са отделни съединения.

    * in-source фрагмент: по-лекият йон елуира заедно с по-тежък и присъства в
      неговия спектър (MS2 или корелираните MS1 йони);
    * адукт / димер: разликата в масата съвпада с формиат, Cl, Na, NH4, K или 2M.
    Резултатът се записва в f["note"]; пиковете не се изтриват.
    """
    for f in feats:
        f["note"] = ""
        f["related_to"] = None
    by_h = sorted(feats, key=lambda d: -d["height"])
    for f in feats:
        notes = []
        for g in by_h:
            if g is f or abs(f["rt"] - g["rt"]) > rt_tol:
                continue
            tol_g = g["mz"] * ppm * 1.5 / 1e6
            # f е адукт / димер на g
            for d, lbl in _ADDUCT_DIFFS.get(polarity, []):
                if abs(f["mz"] - g["mz"] - d) <= tol_g:
                    notes.append(f"{lbl} на m/z {g['mz']:.4f}")
            dimer = 2 * g["mz"] + (_PROTON if polarity == "-" else -_PROTON)
            if abs(f["mz"] - dimer) <= f["mz"] * ppm * 1.5 / 1e6:
                notes.append(f"димер [2M{'−' if polarity == '-' else '+'}H] на m/z {g['mz']:.4f}")
            # f е in-source фрагмент на по-тежкия g
            sm = g.get("spec_mz")
            if (not notes and g["mz"] > f["mz"] + 1.5 and sm is not None and len(sm)
                    and np.any(np.abs(np.asarray(sm) - f["mz"]) <= f["mz"] * ppm / 1e6)):
                notes.append(f"възможен in-source фрагмент на m/z {g['mz']:.4f}")
            if notes:
                f["related_to"] = round(g["mz"], 4)
                break
        f["note"] = "; ".join(dict.fromkeys(notes))
    return feats


# ==========================================================
# ИЗВАЖДАНЕ НА БЛАНКА
# ==========================================================
def _max_merge(mz, inten, ppm):
    """Слива пикове по m/z (ppm), като пази МАКСИМАЛНИЯ интензитет на всеки йон."""
    if len(mz) == 0:
        return mz, inten
    o = np.argsort(mz)
    mz, inten = mz[o], inten[o]
    starts = np.concatenate([[0], np.nonzero(np.diff(mz) / mz[:-1] * 1e6 > ppm)[0] + 1])
    return mz[starts], np.maximum.reduceat(inten, starts)


def _blank_level(mz, bm, bi, ppm):
    """За всеки m/z от пробата: интензитет на същия йон в бланка (0, ако го няма)."""
    if len(bm) == 0 or len(mz) == 0:
        return np.zeros(len(mz))
    tol = mz * ppm / 1e6
    j = np.searchsorted(bm, mz)
    j0 = np.clip(j - 1, 0, len(bm) - 1)
    j1 = np.clip(j, 0, len(bm) - 1)
    v0 = np.where(np.abs(mz - bm[j0]) <= tol, bi[j0], 0.0)
    v1 = np.where(np.abs(bm[j1] - mz) <= tol, bi[j1], 0.0)
    return np.maximum(v0, v1)


def subtract_blank_spectrum(mz, inten, blank_mz, blank_inten, ppm=10.0, fold=3.0):
    """Изважда бланка от един спектър.

    Йон, който идва от бланка (интензитетът му в пробата е под `fold` × този в
    бланка), се ПРЕМАХВА изцяло. Всички останали йони остават непроменени —
    интензитетите им не се намаляват.
    Връща (mz, intensity, брой_премахнати).
    """
    mz = np.asarray(mz, float)
    it = np.asarray(inten, float)
    bm, bi = _max_merge(np.asarray(blank_mz, float), np.asarray(blank_inten, float), ppm)
    b = _blank_level(mz, bm, bi, ppm)
    keep = (b == 0) | (it >= fold * b)
    return mz[keep], it[keep], int((~keep).sum())


def subtract_blank_run(run, blank, polarity=None, ppm=10.0, rt_tol=0.1, fold=3.0,
                       progress=None):
    """Нов LCMSRun с изваден бланк от всеки MS1 скан.

    За всеки MS1 скан на пробата се взема максималният интензитет на всеки йон в
    бланка в прозорец ±rt_tol мин около същото време и се прилага
    `subtract_blank_spectrum`. MS/MS сканoвете остават непроменени.
    """
    b_idx = blank.scan_indices(1, polarity)
    b_rt = blank.rt[b_idx]
    out_mz, out_it, offs = [], [], [0]
    n_removed = 0
    for i in range(run.n_scans):
        mz, it = run.peaks(i)
        if run.level[i] == 1 and len(mz) and len(b_idx):
            lo = np.searchsorted(b_rt, run.rt[i] - rt_tol)
            hi = np.searchsorted(b_rt, run.rt[i] + rt_tol, side="right")
            if hi <= lo:
                k = int(np.argmin(np.abs(b_rt - run.rt[i])))
                lo, hi = k, k + 1
            bm = np.concatenate([blank.peaks(j)[0] for j in b_idx[lo:hi]])
            bi = np.concatenate([blank.peaks(j)[1] for j in b_idx[lo:hi]]).astype(float)
            mz, it, nr = subtract_blank_spectrum(mz, it, bm, bi, ppm, fold)
            n_removed += nr
        out_mz.append(np.asarray(mz, float))
        out_it.append(np.asarray(it, np.float32))
        offs.append(offs[-1] + len(mz))
        if progress and i % 300 == 0:
            progress(i / max(1, run.n_scans))
    sub = LCMSRun(run.path, run.rt, run.level, run.pol, run.prec, offs,
                  np.concatenate(out_mz) if out_mz else [],
                  np.concatenate(out_it) if out_it else [],
                  run.backend, run.notes + [f"Изваден бланк: {blank.name} "
                                            f"(премахнати {n_removed} фонови йона)"])
    sub.blank_name = blank.name
    sub.n_removed = n_removed
    return sub


# ==========================================================
# КОМАНДЕН РЕД — използва се от read_thermo_raw_isolated
# ==========================================================
if __name__ == "__main__":
    import sys
    if len(sys.argv) == 5 and sys.argv[1] == "--read-raw":
        try:
            _run = read_thermo_raw(sys.argv[2], int(sys.argv[4]))
            _run.save_npz(sys.argv[3])
            if not sys.argv[3].endswith(".npz") and os.path.exists(sys.argv[3] + ".npz"):
                os.replace(sys.argv[3] + ".npz", sys.argv[3])
            print("RAW_OK", flush=True)
            code = 0
        except Exception as _e:
            print(f"{type(_e).__name__}: {_e}", file=sys.stderr, flush=True)
            code = 1
        sys.stdout.flush()
        sys.stderr.flush()
        os._exit(code)        # без финализиране на .NET (Mono може да падне при изход)
