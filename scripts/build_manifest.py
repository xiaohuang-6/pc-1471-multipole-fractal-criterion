"""Build or verify deterministic SHA-256 manifest.json for PC-1471."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

from _guard import enforce_no_optimize, require_true, write_canonical_json

# Files tracked in manifest.json (excludes manifest.json itself and compiled binaries)
def collect_files(root: Path) -> list[Path]:
    paths: list[Path] = []
    for rel_dir in ["scripts", "cpp", "data", "tests", "trace"]:
        d = root / rel_dir
        if not d.exists():
            continue
        for p in sorted(d.iterdir()):
            if p.is_file() and p.suffix in {".py", ".cpp", ".json", ".jsonl"}:
                paths.append(p)
    for name in ["README.md", "proof.md", "log.md", "verify.sh"]:
        p = root / name
        if p.is_file():
            paths.append(p)
    return sorted(paths, key=lambda x: x.relative_to(root).as_posix())


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    enforce_no_optimize()
    root = Path(__file__).resolve().parent.parent
    mode = sys.argv[1] if len(sys.argv) > 1 else "build"
    files = collect_files(root)
    entries = {p.relative_to(root).as_posix(): sha256_file(p) for p in files}

    if mode == "verify":
        mpath = root / "manifest.json"
        require_true(mpath.is_file(), "manifest.json missing")
        stored = json.loads(mpath.read_text(encoding="utf-8"))["files"]
        require_true(
            set(stored.keys()) == set(entries.keys()),
            f"Manifest key mismatch: extra={set(entries)-set(stored)}, missing={set(stored)-set(entries)}",
        )
        mismatches = [k for k in entries if entries[k] != stored[k]]
        require_true(not mismatches, f"Manifest SHA-256 mismatch on: {mismatches}")
        print(f"MANIFEST VERIFY PASS: {len(entries)} files matched SHA-256.")
    else:
        payload = {
            "problem_id": "PC-1471",
            "n_files": len(entries),
            "files": entries,
        }
        write_canonical_json(root / "manifest.json", payload)
        print(f"MANIFEST BUILD PASS: {len(entries)} files hashed.")


if __name__ == "__main__":
    main()
