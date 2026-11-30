"""Restore the frozen proof tree and verify every byte before exposing it."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parent


def copy_checked(source, target, expected):
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("xb") as dest:
        shutil.copyfileobj(source, dest)
    with target.open("rb") as dest:
        digest = hashlib.file_digest(dest, "sha256").hexdigest()
    if digest != expected:
        raise ValueError(f"Digest mismatch for {target.name}: {digest}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory, outside this checkout")
    parser.add_argument("--witness-dir", type=Path,
                        help="use the three original files named in witnesses.json offline")
    args = parser.parse_args()
    target = args.output.resolve()
    if target.exists() or target.is_relative_to(ROOT):
        parser.error("Choose a new directory outside the repository.")
    target.parent.mkdir(parents=True, exist_ok=True)
    entries = json.loads((ROOT / "contents.json").read_text())
    witnesses = json.loads((ROOT / "witnesses.json").read_text())
    with tempfile.TemporaryDirectory(dir=target.parent) as temporary:
        tree = Path(temporary) / "replay"
        for name, item in entries.items():
            stored = ROOT / item["stored"]
            opener = gzip.open if item["stored"] != name else open
            with opener(stored, "rb") as stream:
                copy_checked(stream, tree / name, item["sha256"])
        for item in witnesses:
            if args.witness_dir:
                source = (args.witness_dir / item["name"]).open("rb")
            else:
                source = urlopen(item["url"], timeout=60)
            with source:
                copy_checked(source, tree / item["target"], item["sha256"])
        tree.rename(target)
    print(f"Restored {len(entries)} project files and {len(witnesses)} verified witnesses in {target}.")


if __name__ == "__main__":
    main()
