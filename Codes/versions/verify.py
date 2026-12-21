"""Check frozen source archives without extracting files or running binaries."""
from pathlib import Path
from hashlib import sha256
import csv
import json
import tarfile

HERE = Path(__file__).resolve().parent


def check(ok, path):
    if not ok:
        raise SystemExit(f"Source mismatch in {path}")


def main():
    rows = list(csv.DictReader((HERE / "INDEX.csv").read_text().splitlines()))
    check(len({r["tag"] for r in rows}) == len(rows), "INDEX.csv")
    check({r["tag"] for r in rows} == {p.stem for p in (HERE / "manifests").glob("*.json")}, "manifests")
    check({r["archive"] for r in rows} == {str(p.relative_to(HERE)) for p in (HERE / "snapshots").glob("*.tar.gz")}, "snapshots")
    for row in rows:
        tag = row["tag"]
        meta = json.loads((HERE / "manifests" / (tag + ".json")).read_text())
        file = HERE / row["archive"]
        check(meta["tag"] == tag and meta["file_count"] == int(row["files"]), tag)
        check(sha256(file.read_bytes()).hexdigest() == meta["archive_sha256"] == row["sha256"], file)
        with tarfile.open(file) as archive:
            hashes = {}
            for item in archive:
                check(item.isfile() and item.name not in hashes, item.name)
                hashes[item.name] = sha256(archive.extractfile(item).read()).hexdigest()
            check(hashes == meta["sha256"] and len(hashes) == meta["file_count"], tag)
    print(f"Verified {len(rows)} source archives and their per-file digests.")


if __name__ == "__main__":
    main()
