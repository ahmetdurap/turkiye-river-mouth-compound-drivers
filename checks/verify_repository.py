"""Check the released repository: file manifest (SHA-256), mouth table, discharge file and absence of identifying strings.

Usage (from the repository root):
    python checks/verify_repository.py                 # run all checks
    python checks/verify_repository.py --write         # rewrite MANIFEST.sha256 (maintainers, after an intended change)
"""
import csv
import gzip
import hashlib
import io
import os
import re
import sys
import zipfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
MANIFEST = os.path.join(ROOT, "MANIFEST.sha256")
# folders created by running the scripts, and version control; not part of the release
SKIP_TOP = {".git", "cache", "tables", "figures", "revised", "external", "bench", "review", "manuscript"}

# strings that must not occur anywhere (written in two halves so that this file does not match itself)
FORBIDDEN = [a + b for a, b in (("dur", "ap"), ("ahm", "et"), ("medi", "pol"), ("med3", "pol"), ("users", "\\"), ("users", "/"),
                                ("desk", "top"), ("orc", "id"), ("nbi-", "ist"))]
EMAIL = re.compile(rb"[a-z0-9._%+-]{2,}@[a-z0-9-]+(?:\.[a-z0-9-]+)*\.[a-z]{2,}")
ALLOWED_EMAIL = (b"anonymous@users.noreply.github.com",)


def release_files():
    for folder, dirs, files in os.walk(ROOT):
        if folder == ROOT:
            dirs[:] = [d for d in dirs if d not in SKIP_TOP]
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        rel = os.path.relpath(folder, ROOT).replace("\\", "/")
        for name in files:
            path = name if rel == "." else rel + "/" + name
            if path == "MANIFEST.sha256" or (path.startswith("logs/") and name != ".gitkeep"):
                continue
            yield path


def sha256(path):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, path), "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def contents(path):
    """Raw bytes of a file, and of every member for gzip and npz files."""
    with open(os.path.join(ROOT, path), "rb") as f:
        raw = f.read()
    yield path, path.encode("utf-8")
    yield path, raw
    if path.endswith(".gz"):
        yield path, gzip.decompress(raw)
    if path.endswith(".npz"):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for member in z.namelist():
                yield path + "::" + member, z.read(member)


def scan(files):
    hits = []
    for path in files:
        for label, blob in contents(path):
            low = blob.lower()
            for word in FORBIDDEN:
                # plain bytes, and the 4-byte-per-character form used by NumPy text arrays
                if word.encode() in low or word.encode("utf-32-le") in low:
                    hits.append((label, word))
            if label.endswith(".npy"):  # e-mail search only in text arrays, with the padding bytes removed
                low = low.replace(b"\x00", b"") if b"<u" in low[:128] else b""
            for m in EMAIL.finditer(low):
                if m.group(0) not in ALLOWED_EMAIL:
                    hits.append((label, m.group(0).decode()))
    return sorted(set(hits))


def main():
    files = sorted(release_files())
    if "--write" in sys.argv:
        with open(MANIFEST, "w", encoding="utf-8", newline="\n") as f:
            f.writelines("%s  %s\n" % (sha256(p), p) for p in files)
        print("MANIFEST.sha256 written: %d files" % len(files))
        return 0
    failed = []

    def check(name, ok, detail=""):
        print("%-4s %s %s" % ("OK" if ok else "FAIL", name, detail))
        if not ok:
            failed.append(name)

    with open(MANIFEST, encoding="utf-8") as f:
        listed = dict(reversed(line.rstrip("\n").split("  ", 1)) for line in f if line.strip())
    missing = [p for p in listed if p not in files]
    extra = [p for p in files if p not in listed]
    changed = [p for p in files if p in listed and sha256(p) != listed[p]]
    check("manifest", not (missing or extra or changed),
          "%d files listed; missing %s; not listed %s; changed %s" % (len(listed), missing[:5], extra[:5], changed[:5]))

    with open(os.path.join(ROOT, "data", "mouths", "river_mouths.csv"), encoding="utf-8", newline="") as f:
        mouths = list(csv.DictReader(f))
    set_a = [r["hyriv"] for r in mouths if r["set_A"] in ("1", "True")]
    check("mouth table", len(set_a) == 59 and len(mouths) == 77, "%d rows, %d in set A" % (len(mouths), len(set_a)))

    for name, days, first, last in (("discharge_merra2_1980_2024.csv.gz", 16437, "1980-01-01", "2024-12-31"),
                                    ("discharge_era5_member.csv.gz", 10075, "1996-12-31", "2024-07-31")):
        with gzip.open(os.path.join(ROOT, "data", "discharge", name), "rt", encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f))
        head, body = rows[0], rows[1:]
        ok = (len(body) == days and len(head) == 78 and set(set_a) <= set(head[1:]) and body[0][0] == first
              and body[-1][0] == last and all(len(r) == 78 for r in body))
        # the MERRA-2 series has no values before 1980-12-31 (365 empty days); every later day is complete
        empty = 365 if name.startswith("discharge_merra2") else 0
        ok = ok and all(not any(r[1:]) for r in body[:empty]) and all(all(r[1:]) for r in body[empty:])
        check(name, ok, "%d days, %d mouths, %s to %s" % (len(body), len(head) - 1, body[0][0], body[-1][0]))

    hits = scan(files + ["MANIFEST.sha256"])
    check("identifying strings", not hits, "%d files searched, %d hits %s" % (len(files) + 1, len(hits), hits[:10]))
    check("no compiled or log files", not any(p.endswith((".pyc", ".nbc", ".nbi", ".log", ".docx")) for p in files))
    check("file size", all(os.path.getsize(os.path.join(ROOT, p)) < 50 * 2 ** 20 for p in files),
          "total %.1f MB" % (sum(os.path.getsize(os.path.join(ROOT, p)) for p in files) / 2 ** 20))
    print("verification %s" % ("FAILED: %s" % failed if failed else "passed"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
