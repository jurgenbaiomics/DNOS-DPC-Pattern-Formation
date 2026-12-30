"""Verify the delivered files from the repository root; Python standard library only."""
from pathlib import Path
import csv
import hashlib
import sys

ROOT = Path(__file__).resolve().parent

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def check(rows, label):
    bad = []
    count = 0
    for entry in rows:
        count += 1
        path = ROOT / entry["path"]
        if (not path.is_file() or path.stat().st_size != int(entry["bytes"])
                or sha256(path) != entry["sha256"]):
            bad.append(entry["path"])
    if bad:
        print(f"FAIL {label}: {len(bad)} missing or changed files:")
        print("\n".join(bad))
    else:
        print(f"PASS {label}: {count} files verified")
    return not bad

if __name__ == "__main__":
    ok = True
    for file in ("Code/SOURCE_MANIFEST.csv", "REPOSITORY_MANIFEST.csv"):
        with (ROOT / file).open(encoding="utf-8", newline="") as f:
            ok = check(csv.DictReader(f), file) and ok
    sys.exit(0 if ok else 1)
