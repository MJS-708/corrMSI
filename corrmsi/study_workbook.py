"""One Excel workbook per study, read by the launcher (no Excel package needed).

Sheets (names are not case sensitive; every sheet is optional):

  samples   sample, bio_id, condition, sex [, status]      -> design.sample_metadata
  features  Feature, Display_name, Group, ...              -> metabolites.metadata
  cells     Cell_type, Lineage [, Notes]                   -> cell_levels.metadata
  pairs     dataset, feature, partner [, partner_type], map, show
              dataset  the results folder name (last part of io.out_dir), e.g. run_a;
                       blank = every dataset
              map      yes/no: compute the local (LISA) map in processing. For each kind of
                       partner (metabolite, ROI__, CELL__, GENE__) the listed "yes" rows are
                       mapped; when every listed row of a kind says yes (or map is blank),
                       all pairs of that kind are mapped, listed or not.
              show     yes: always show this pair's map in the stats report (lisa.include),
                       next to the top-ranked ones.
  anything else (README, notes, ...) is ignored.

The launcher writes what it used into the run (CSV copies and the frozen YAML), so later edits
to the workbook never change how an earlier run is described.
"""
from __future__ import annotations
import csv
import hashlib
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

_M = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_P = "http://schemas.openxmlformats.org/package/2006/relationships"
YES = {"yes", "y", "true", "1", "x"}
NO = {"no", "n", "false", "0"}
SUBSET_KEYS = {"metabolite": "moran.outputs.local.bivariate_desi_desi.pair_subset",
               "cell": "moran.outputs.local.bivariate_desi_cell.pair_subset",
               "roi": "moran.outputs.local.bivariate_desi_roi.pair_subset",
               "gene": "genes.outputs.local_pair_subset"}
REPORT_SHEETS = {"samples": ("design.sample_metadata", ["sample", "bio_id", "condition", "sex"]),
                 "features": ("metabolites.metadata", ["Feature"]),
                 "cells": ("cell_levels.metadata", ["Cell_type"])}
PAIR_COLUMNS = ["dataset", "feature", "partner", "map", "show"]


def _col(ref: str, fallback: int) -> int:
    m = re.match(r"([A-Z]+)", ref or "")
    if not m:
        return fallback
    n = 0
    for ch in m.group(1):
        n = n * 26 + ord(ch) - 64
    return n - 1


def _text(el) -> str:
    return "".join(t.text or "" for t in el.iter(f"{{{_M}}}t"))


def read_xlsx(path) -> dict:
    """{sheet name: rows (lists of strings)} for every worksheet in an .xlsx file."""
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        shared = []
        if "xl/sharedStrings.xml" in names:
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{{{_M}}}si"):
                direct = si.find(f"{{{_M}}}t")   # plain text, or rich-text runs (r/t), never phonetics
                shared.append((direct.text or "") if direct is not None else
                              "".join(_text(r) for r in si.findall(f"{{{_M}}}r")))
        book = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = {r.get("Id"): r.get("Target") for r in rels.findall(f"{{{_P}}}Relationship")}
        out = {}
        for sheet in book.find(f"{{{_M}}}sheets").findall(f"{{{_M}}}sheet"):
            part = target[sheet.get(f"{{{_R}}}id")].lstrip("/")
            part = part if part.startswith("xl/") else "xl/" + part
            rows = []
            for row in ET.fromstring(z.read(part)).iter(f"{{{_M}}}row"):
                values = {}
                for i, c in enumerate(row.findall(f"{{{_M}}}c")):
                    kind, v = c.get("t"), c.find(f"{{{_M}}}v")
                    if kind == "s":
                        value = shared[int(v.text)] if v is not None and v.text else ""
                    elif kind == "inlineStr":
                        value = _text(c)
                    elif kind == "b":
                        value = "TRUE" if v is not None and v.text == "1" else "FALSE"
                    else:
                        value = v.text if v is not None and v.text is not None else ""
                    values[_col(c.get("r"), i)] = value
                rows.append([values.get(i, "") for i in range(max(values) + 1)] if values else [])
            out[sheet.get("name")] = rows
    return out


def records(book: dict, sheet: str):
    """(header, list of dicts) for a sheet, or (None, None) when the sheet is absent."""
    name = next((k for k in book if k.strip().lower() == sheet.lower()), None)
    if name is None:
        return None, None
    rows = [r for r in book[name] if any(str(x).strip() for x in r)]
    if not rows:
        return [], []
    header = [str(h).strip() for h in rows[0]]
    recs = [{h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(header) if h} for r in rows[1:]]
    return [h for h in header if h], recs


def sha256(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def partner_kind(partner: str) -> str:
    p = str(partner)
    return "roi" if p.startswith("ROI__") else "cell" if p.startswith("CELL__") else \
        "gene" if p.startswith("GENE__") else "metabolite"


def _flag(value: str, blank: bool, where: str) -> bool:
    v = str(value).strip().lower()
    if not v:
        return blank
    if v in YES:
        return True
    if v in NO:
        return False
    raise ValueError(f"{where}: use yes or no, not {value!r}")


def _pairs_for(book: dict, dataset: str):
    header, recs = records(book, "pairs")
    if recs is None:
        return None
    missing = [c for c in ["feature", "partner"] if c not in header]
    if missing:
        raise ValueError(f"pairs sheet needs columns {missing}")
    out = []
    for n, r in enumerate(recs, start=2):
        ds = r.get("dataset", "")
        if ds and ds.strip().lower() != str(dataset).lower():
            continue
        if not r.get("feature") or not r.get("partner"):
            raise ValueError(f"pairs sheet row {n}: feature and partner are both needed")
        out.append({"feature": r["feature"], "partner": r["partner"],
                    "map": _flag(r.get("map", ""), True, f"pairs sheet row {n}, map"),
                    "show": _flag(r.get("show", ""), False, f"pairs sheet row {n}, show")})
    return out


def _get(cfg, dotted):
    for k in dotted.split("."):
        if not isinstance(cfg, dict) or k not in cfg:
            return None
        cfg = cfg[k]
    return cfg


def _put(cfg, dotted, value):
    keys = dotted.split(".")
    for k in keys[:-1]:
        cfg = cfg.setdefault(k, {})
    cfg[keys[-1]] = value


def apply_processing(cfg: dict, dataset: str) -> dict:
    """Set the LISA pair subsets of a processing config from the workbook's pairs sheet."""
    path = cfg.get("study_workbook")
    if not path:
        return {}
    pairs = _pairs_for(read_xlsx(path), dataset)
    info = {"study_workbook": str(path), "sha256": sha256(path), "dataset": dataset}
    if not pairs:
        info["pairs"] = "no rows for this dataset: subsets from the YAML"
        return info
    for kind, key in SUBSET_KEYS.items():
        rows = [p for p in pairs if partner_kind(p["partner"]) == kind]
        if not rows:
            continue
        if all(p["map"] for p in rows):
            _put(cfg, key, None)
            info[kind] = f"all pairs ({len(rows)} listed, all yes)"
        else:
            chosen = [[p["feature"], p["partner"]] for p in rows if p["map"]]
            _put(cfg, key, chosen)
            info[kind] = f"{len(chosen)} of {len(rows)} listed pairs"
    return info


def apply_report(cfg: dict, dataset: str, dest) -> dict:
    """Write the workbook's tables as CSVs into dest and point the stats-report config at them.

    Settings already given in the YAML win over the workbook. Pairs marked show join lisa.include.
    """
    path = cfg.get("study_workbook")
    if not path:
        return {}
    book = read_xlsx(path)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    info = {"study_workbook": str(path), "sha256": sha256(path), "dataset": dataset}
    for sheet, (key, required) in REPORT_SHEETS.items():
        if _get(cfg, key):
            info[sheet] = f"YAML {key} used instead"
            continue
        header, recs = records(book, sheet)
        if recs is None:
            continue
        missing = [c for c in required if c not in header]
        if missing:
            raise ValueError(f"{sheet} sheet needs columns {missing}")
        out = dest / f"{sheet}.csv"
        with out.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=header)
            writer.writeheader()
            writer.writerows(recs)
        _put(cfg, key, str(out))
        info[sheet] = f"{len(recs)} rows -> {out.name}"
    pairs = _pairs_for(book, dataset) or []
    shown = [[p["feature"], p["partner"]] for p in pairs if p["show"]]
    if shown:
        current = [list(map(str, p)) for p in (_get(cfg, "lisa.include") or [])]
        _put(cfg, "lisa.include", current + [p for p in shown if p not in current])
        info["show"] = f"{len(shown)} pairs always shown"
    return info


def check(path) -> list:
    """Problems with a workbook (missing file, columns or unreadable values); empty when fine."""
    if not path or not Path(path).is_file():
        return [f"study workbook not found: {path}"]
    try:
        book = read_xlsx(path)
    except (zipfile.BadZipFile, KeyError, ET.ParseError) as error:
        return [f"study workbook is not a readable .xlsx ({error}); save it from Excel as .xlsx"]
    problems = []
    for sheet, (_, required) in REPORT_SHEETS.items():
        header, recs = records(book, sheet)
        if recs is not None and [c for c in required if c not in header]:
            problems.append(f"{sheet} sheet needs columns {required}")
    header, recs = records(book, "pairs")
    if recs is not None:
        missing = [c for c in ["feature", "partner"] if c not in header]
        if missing:
            problems.append(f"pairs sheet needs columns {missing}")
        else:
            for n, r in enumerate(recs, start=2):
                try:
                    if not r.get("feature") or not r.get("partner"):
                        raise ValueError(f"pairs sheet row {n}: feature and partner are both needed")
                    _flag(r.get("map", ""), True, f"pairs sheet row {n}, map")
                    _flag(r.get("show", ""), False, f"pairs sheet row {n}, show")
                except ValueError as error:
                    problems.append(str(error))
                    break
    return problems
