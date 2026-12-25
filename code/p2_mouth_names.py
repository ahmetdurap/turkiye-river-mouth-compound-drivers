"""p2_mouth_names.py  Shared display names of the this study river mouths that have no HydroRIVERS basin name.

Version
  v1 (26 September 2026). New module of the Durusu outlet round (author decision of 26 September 2026: HYRIV 20583903 is labelled
  "Durusu outlet", with the identifier where the house rule adds it, "Durusu outlet (HYRIV 20583903)"; it replaces "Karaburun outlet",
  an OpenStreetMap-derived name, and "unnamed").

Purpose
  One reader of the naming table tables/IJC/p2_mouth_display_names_v1.csv (columns hyriv, label, mouth_set, date, source; meta
  p2_mouth_display_names_v1_meta.json), so that every figure and table script names an unnamed outlet alike. The table holds the
  Durusu outlet (HYRIV 20583903, set A), the Saros outlet (HYRIV 20600865, set A) and the İzmit Bay head outlet (HYRIV 20597551, set B
  only). Scripts 104 (Figure 9) and 107 (Table 4) keep literal copies of the labels and sources, because script 107 compares them with
  those of script 104 read as text; both compare their literals with this table at every run (check_literals).

Functions
  load(path=NAME_TABLE)            {hyriv: dict(label, mouth_set, date, source)}; raises when the file or a column is missing, a
                                   hyriv repeats or a label is empty
  labels(path=NAME_TABLE)          {hyriv: label}
  sources(path=NAME_TABLE)         {hyriv: source}
  label_with_id(hyriv, fallback)   'Durusu outlet (HYRIV 20583903)'; an outlet missing from the table: '<fallback> (HYRIV <id>)'
  check_literals(name_unnamed, name_source, path=NAME_TABLE)
                                   dict(ok, labels_equal, sources_equal, only_in_literals, only_in_table, differing, table, sha256)
  sha256(path=NAME_TABLE)          SHA-256 of the table file

Inputs
  tables/IJC/p2_mouth_display_names_v1.csv (read only). Outputs: none. Standard library only; no import side effect.
"""
import os
import csv
import hashlib

_HERE = os.path.dirname(os.path.abspath(__file__)).replace("\\", "/")
NAME_TABLE = os.path.dirname(_HERE) + "/tables/IJC/p2_mouth_display_names_v1.csv"
COLUMNS = ("hyriv", "label", "mouth_set", "date", "source")
IDENT_LABEL = "HYRIV %d"            # a HydroRIVERS identifier is not a number: no thousands separators


def load(path=NAME_TABLE):
    if not os.path.exists(path):
        raise FileNotFoundError("naming table missing: %s" % path)
    out = {}
    with open(path, encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f)
        miss = [c for c in COLUMNS if c not in (rd.fieldnames or [])]
        if miss:
            raise ValueError("naming table %s lacks the columns %s" % (path, miss))
        for row in rd:
            h = int(row["hyriv"])
            if h in out:
                raise ValueError("naming table %s repeats HYRIV %d" % (path, h))
            lab = (row["label"] or "").strip()
            if not lab:
                raise ValueError("naming table %s has an empty label for HYRIV %d" % (path, h))
            out[h] = dict(label=lab, mouth_set=(row["mouth_set"] or "").strip(), date=(row["date"] or "").strip(),
                          source=(row["source"] or "").strip())
    return out


def labels(path=NAME_TABLE):
    return {h: d["label"] for h, d in load(path).items()}


def sources(path=NAME_TABLE):
    return {h: d["source"] for h, d in load(path).items()}


def label_with_id(hyriv, fallback="Unnamed outlet", path=NAME_TABLE):
    return "%s (%s)" % (labels(path).get(int(hyriv), fallback), IDENT_LABEL % int(hyriv))


def sha256(path=NAME_TABLE):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def check_literals(name_unnamed, name_source, path=NAME_TABLE):
    """Compare the literal dictionaries of a script (NAME_UNNAMED {hyriv: label}, NAME_SOURCE {hyriv: source}) with the table."""
    tab = load(path)
    lab_t = {h: d["label"] for h, d in tab.items()}
    src_t = {h: d["source"] for h, d in tab.items()}
    lab_l = {int(k): v for k, v in (name_unnamed or {}).items()}
    src_l = {int(k): v for k, v in (name_source or {}).items()}
    differing = sorted(h for h in set(lab_t) & set(lab_l) if lab_t[h] != lab_l[h]) + \
        sorted(h for h in set(src_t) & set(src_l) if src_t[h] != src_l[h])
    rec = dict(table=path, sha256=sha256(path), labels_equal=lab_l == lab_t, sources_equal=src_l == src_t,
               only_in_literals=sorted(set(lab_l) - set(lab_t)), only_in_table=sorted(set(lab_t) - set(lab_l)),
               differing=sorted(set(differing)))
    rec["ok"] = bool(rec["labels_equal"] and rec["sources_equal"])
    return rec
