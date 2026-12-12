# -*- coding: utf-8 -*-
"""
pubchem_ms.py — сравнение със спектрите, които PubChem показва за дадено съединение.

PubChem не е спектрална база сама по себе си: в раздел „Spectral Information → Mass
Spectrometry“ той събира спектри от други източници (NIST, HMDB, MoNA, MassBank…). Много
от тях са само „Top 5 Peaks“ с номинални маси (напр. 611.0), без прекурсор. Затова:

  Стъпка 1 — молекулен йон: кандидатите са само съединения, чийто молекулен йон вече
             съвпада с пробата (≤ ppm) — от базата/библиотеката или от отворените бази.
  Стъпка 2 — за всеки кандидат: CID (по InChIKey или име) → MS/MS спектрите в PubChem →
             проверка на полярността и прекурсора (ако е даден) → cosine.
             Номиналните спектри се сравняват с толеранс 0.5 Da и се отбелязват.
"""
import json
import re
import urllib.parse
import urllib.request

import numpy as np

import spectral_db as sdb

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUG_VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{}/JSON"
MS_HEADINGS = ("MS-MS", "LC-MS", "Other MS")


class PubChemError(RuntimeError):
    pass


def _get_json(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "HRMS-Ficus/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.load(r)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        raise PubChemError(f"PubChem върна грешка {e.code}")
    except Exception as e:
        raise PubChemError(f"Няма връзка с PubChem: {e}")


def name_variants(name):
    name = (name or "").strip()
    out = [name]
    for m in re.finditer(r"\(([^)]+)\)", name):
        out.append(m.group(1).strip())
    out.append(re.sub(r"\s*\([^)]*\)", "", name).strip())
    for v in list(out):
        out.append(re.sub(r"\s+(I{1,3}|IV|V|VI{0,3})[a-z]?$", "", v).strip())
    seen, res = set(), []
    for v in out:
        if v and len(v) > 2 and v.lower() not in seen and not re.search(r"[а-яА-Я]", v):
            seen.add(v.lower())
            res.append(v)
    return res


def cid_for(name="", inchikey=""):
    if inchikey:
        js = _get_json(f"{PUG}/compound/inchikey/{inchikey}/cids/JSON")
        cids = ((js or {}).get("IdentifierList") or {}).get("CID") or []
        if cids and cids[0]:
            return int(cids[0])
    for q in name_variants(name):
        js = _get_json(f"{PUG}/compound/name/{urllib.parse.quote(q)}/cids/JSON")
        cids = ((js or {}).get("IdentifierList") or {}).get("CID") or []
        if cids and cids[0]:
            return int(cids[0])
    return None


def _strings(info):
    v = info.get("Value", {}) or {}
    out = [x.get("String", "") for x in v.get("StringWithMarkup", []) or []]
    if not out and v.get("Number") is not None:
        out = [str(n) for n in v["Number"]]
    return [o for o in out if o]


def _peaks(strings):
    peaks = []
    for s in strings:
        for line in re.split(r"[\n;]+", s):
            nums = [float(x) for x in re.findall(r"\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", line)]
            if len(nums) >= 2:
                peaks.append((nums[0], nums[1]))
            elif len(nums) == 1:
                peaks.append((nums[0], 100.0))
    return peaks


def parse_pugview(js):
    """PUG-View JSON → [dict(source, id, precursor, adduct, polarity, instrument, peaks)]."""
    rec = (js or {}).get("Record", {})
    refs = {r.get("ReferenceNumber"): r for r in rec.get("Reference", []) or []}
    out = []

    def walk(sec):
        if sec.get("TOCHeading", "") in MS_HEADINGS:
            groups = {}
            for info in sec.get("Information", []) or []:
                groups.setdefault(info.get("ReferenceNumber"), []).append(info)
            for refn, infos in groups.items():
                ref = refs.get(refn, {})
                cur = {"source": ref.get("SourceName", ""), "url": ref.get("URL", ""),
                       "id": str(ref.get("SourceID", "")), "precursor": None, "adduct": "",
                       "polarity": "", "instrument": "", "energy": "", "peaks": []}
                for info in infos:
                    key = (info.get("Name") or "").strip().lower()
                    vals = _strings(info)
                    if "peak" in key:
                        cur["peaks"] += _peaks(vals)
                    elif "precursor m/z" in key:
                        m = re.search(r"\d+\.\d+|\d+", " ".join(vals))
                        cur["precursor"] = float(m.group()) if m else None
                    elif "precursor type" in key or "adduct" in key:
                        cur["adduct"] = " ".join(vals)
                    elif "ionization mode" in key or key == "polarity":
                        t = " ".join(vals).lower()
                        cur["polarity"] = "-" if "neg" in t else ("+" if "pos" in t else "")
                    elif "instrument" in key:
                        cur["instrument"] = (cur["instrument"] + " " + " ".join(vals)).strip()
                    elif "collision energy" in key:
                        cur["energy"] = " ".join(vals)
                if cur["peaks"]:
                    if not cur["polarity"] and cur["adduct"]:
                        a = cur["adduct"].strip()
                        cur["polarity"] = "-" if a.endswith("-") else ("+" if a.endswith("+") else "")
                    out.append(cur)
        for sub in sec.get("Section", []) or []:
            walk(sub)

    for sec in rec.get("Section", []) or []:
        walk(sec)
    return out


def spectra_for(cid):
    out, seen = [], set()
    for h in MS_HEADINGS:
        js = _get_json(PUG_VIEW.format(cid) + "?heading=" + urllib.parse.quote(h))
        for s in parse_pugview(js):
            k = (s["source"], s["id"], tuple(s["peaks"]))
            if k not in seen:
                seen.add(k)
                out.append(s)
    return out


def is_nominal(peaks):
    return len(peaks) > 0 and all(abs(m - round(m)) < 1e-6 for m, _ in peaks)


def compare(spectra, q_mz, q_int, prec, pol, prec_ppm=10.0, frag_tol=0.01, min_score=0.7):
    """Сравнява пробата с всеки спектър на един кандидат. Връща списък резултати."""
    res = []
    for s in spectra:
        if s["polarity"] and pol and s["polarity"] != pol:
            continue
        nominal = is_nominal(s["peaks"])
        prec_note = "без прекурсор в записа"
        if s["precursor"]:
            if nominal or abs(s["precursor"] - round(s["precursor"])) < 1e-6:
                if abs(s["precursor"] - prec) > 0.5:
                    continue
                prec_note = f"прекурсор {s['precursor']:.1f} (номинален)"
            else:
                ppm = (prec - s["precursor"]) / s["precursor"] * 1e6
                if abs(ppm) > prec_ppm:
                    continue
                prec_note = f"прекурсор {s['precursor']:.4f} ({ppm:+.1f} ppm)"
        tol = 0.5 if nominal else frag_tol
        qm, qi = sdb.prepare_query(np.asarray(q_mz, float), np.asarray(q_int, float), prec)
        rm, ri = sdb._clean([p[0] for p in s["peaks"]], [p[1] for p in s["peaks"]],
                            prec if not s["precursor"] else s["precursor"])
        if len(rm) == 0:
            continue
        sc, pairs = sdb._match(qm, qi, rm, ri, tol)
        need = min(3, len(rm), len(qm))
        res.append({**s, "score": round(sc, 4), "n_matched": len(pairs), "n_ref": int(len(rm)),
                    "n_query": int(len(qm)), "nominal": nominal, "prec_note": prec_note,
                    "passed": sc >= min_score and len(pairs) >= max(1, need),
                    "ref_mz": rm, "ref_it": ri, "pairs": pairs})
    res.sort(key=lambda r: (-r["passed"], -r["score"]))
    return res
