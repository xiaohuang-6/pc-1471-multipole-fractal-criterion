"""Shared runtime guards and canonical serialization helpers for PC-1471."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse execution under python -O / -OO or PYTHONOPTIMIZE."""
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "").strip() not in ("", "0"):
        sys.stderr.write("ERROR: optimized Python execution (-O / PYTHONOPTIMIZE) is forbidden.\n")
        sys.exit(2)


def write_canonical_json(path: Path, payload: dict[str, Any]) -> None:
    """Write deterministic, sorted-key UTF-8 JSON with trailing newline."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, sort_keys=True, indent=2, ensure_ascii=True) + "\n"
    path.write_text(text, encoding="utf-8")


def require_true(cond: bool, message: str) -> None:
    """Explicit runtime assertion unaffected by bytecode optimization."""
    if not cond:
        raise AssertionError(message)


def affine_rank(points: list[tuple[int, ...]]) -> int:
    """Exact rank of the affine span of a finite list of integer lattice points."""
    if len(points) <= 1:
        return 0
    pts = [[int(c) for c in p] for p in points]
    origin = pts[0]
    dim = len(origin)
    vecs = [[p[j] - origin[j] for j in range(dim)] for p in pts[1:]]
    # Exact Fraction Gaussian elimination
    from fractions import Fraction

    rows = [[Fraction(x) for x in v] for v in vecs]
    r = 0
    for c in range(dim):
        pivot = None
        for i in range(r, len(rows)):
            if rows[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        pv = rows[r][c]
        for j in range(c, dim):
            rows[r][j] /= pv
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                fac = rows[i][c]
                for j in range(c, dim):
                    rows[i][j] -= fac * rows[r][j]
        r += 1
    return r


def primitive_direction(points: list[tuple[int, ...]]) -> list[int] | None:
    """For a 1D affine support, return a canonical primitive direction vector."""
    import math

    pts = [[int(c) for c in p] for p in points]
    if affine_rank(pts) != 1:
        return None
    origin = pts[0]
    dim = len(origin)
    for p in pts[1:]:
        diff = [p[j] - origin[j] for j in range(dim)]
        if any(d != 0 for d in diff):
            g = 0
            for d in diff:
                g = math.gcd(g, abs(d))
            prim = [d // g for d in diff]
            for d in prim:
                if d != 0:
                    if d < 0:
                        prim = [-x for x in prim]
                    break
            return prim
    return None
