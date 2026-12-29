"""Theorem 4: Koszul/Bianchi exactness (topological order vs SPT/SSB) and exact
torus polynomial-symmetry criterion for Casasola-Delfino-You-Bienzobaz-Gomes
(arXiv:2406.19275v2, PRB 110, 195105, 2024) Table I.

Covers:
  - 4A: Exactness (gcd(f1, f2) == 1 => length-2 Koszul complex is exact at R^2,
        so zero local logical operators / Haah 1204.1063 Prop. 3.2 stability)
        vs codim-1 SPT/SSB models, giving the 2x2 phase table:
          (codim 1, Lambda={0}): SPT/SSB fractal (Gromov 2D p=3, 2D Newman-Moore)
          (codim 2, Lambda!={0}): TO planon/lineon (U(1)-Haah p=3; TD/prism)
          (codim 2, Lambda={0}): TO Type-II strict fractal (Haah p=2,5,7; naive p=3; BB12 p=13)
  - 4B: Exact derivation & proof for arXiv:2406.19275v2 TD model:
        log_2 GSD(Lx, Ly) = 2 * deg gcd_{F_2}(X^{Lx} - 1, (1 + X)^{Ly} - 1),
        independent of Lz, verified directly against F_2 transfer-matrix rank
        (I + S)^{Ly} - I on 21x21, 42x42, and benchmark sizes.
  - 4C: Exhaustive audit of Table I (with building-block rule and x <-> y
        symmetry) over ALL (Lx, Ly) in [2, 64]^2, pinpointing the additive CRT
        omission of Phi_3 + Phi_7 (e.g., 21x21: 16 vs 12; 42x42: 32 vs 24), and
        explicit 8-vector periodic basis on 21x21.
  - 4D: Z_p generalization of the TD model for p = 3, 5, 7.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import flint
import sympy as sp
from sympy.polys.galoistools import gf_gcd

from _guard import enforce_no_optimize, require_true, write_canonical_json


def nm_torus_dim_gcd(Lx: int, Ly: int, p: int = 2) -> int:
    """Exact dim_{F_p} F_p[X,Y]/(X^Lx - 1, Y^Ly - 1, 1 + X + Y) via univariate gcd.

    Since Y = -(1 + X), this is deg gcd_{F_p}(X^Lx - 1, (-1 - X)^Ly - 1).
    """
    X = sp.Symbol("X")
    a = [int(c) % p for c in sp.Poly(X**Lx - 1, X, modulus=p).all_coeffs()]
    b = [int(c) % p for c in sp.Poly((-1 - X) ** Ly - 1, X, modulus=p).all_coeffs()]
    # Strip leading zeros
    while a and a[0] == 0:
        a.pop(0)
    while b and b[0] == 0:
        b.pop(0)
    g = gf_gcd(a, b, p, sp.ZZ)
    return max(0, len(g) - 1)


def td_transfer_nullity_f2(Lx: int, Ly: int) -> tuple[int, list[list[int]]]:
    """Direct F_2 rank of (I + S)^{Ly} - I on F_2^{Lx}, plus explicit nullspace basis."""
    I = flint.nmod_mat([[1 if i == j else 0 for j in range(Lx)] for i in range(Lx)], 2)
    A = flint.nmod_mat(
        [[1 if (i == j or (i + 1) % Lx == j) else 0 for j in range(Lx)] for i in range(Lx)], 2
    )
    # Binary exponentiation A^{Ly}
    res = I
    cur = A
    e = Ly
    while e > 0:
        if e & 1:
            res = res * cur
        e >>= 1
        if e:
            cur = cur * cur
    M = res - I
    null_mat, nullity = M.nullspace()
    k = int(nullity)
    basis = [[int(null_mat[i, j]) for i in range(Lx)] for j in range(k)]
    return k, basis


def table1_single_block_one_dir(Lx: int, Ly: int) -> int:
    """Exact transcription of arXiv:2406.19275v2 Table I + p.13 building-block rule."""
    best = 0
    # Precompute all divisors
    divs_x = [d for d in range(1, Lx + 1) if Lx % d == 0]
    divs_y = [d for d in range(1, Ly + 1) if Ly % d == 0]
    for Lx0 in divs_x:
        for Ly0 in divs_y:
            if Lx0 % Ly0 != 0:
                continue
            r = Lx0 // Ly0
            n = 1
            while (1 << n) <= Lx0 * 2:
                for m in range(n):
                    base = (1 << n) - (1 << m)
                    if base > Lx0 or Lx0 % base != 0:
                        continue
                    k = Lx0 // base
                    if r % k != 0:
                        continue
                    if Ly0 > (1 << m):
                        val = 2 * (Ly0 - (1 << m))
                        if val > best:
                            best = val
                n += 1
    return best


def table1_sym(Lx: int, Ly: int) -> int:
    return max(table1_single_block_one_dir(Lx, Ly), table1_single_block_one_dir(Ly, Lx))


def check_koszul_exactness(
    p: int, f1_dict: dict[tuple[int, int, int], int], f2_dict: dict[tuple[int, int, int], int]
) -> dict[str, Any]:
    """Verify gcd(f1, f2) == 1 in F_p[X,Y,Z] (up to units), proving codim 2 and
    Koszul exactness 0 -> R -> R^2 -> R -> R/(f1,f2) -> 0."""
    ctx = flint.nmod_mpoly_ctx.get(["X", "Y", "Z"], p)
    f1 = ctx.from_dict(f1_dict)
    f2 = ctx.from_dict(f2_dict)
    g = f1.gcd(f2)
    is_unit = len(g.to_dict()) == 1
    require_true(is_unit, f"Expected coprime pair over F_{p}, got gcd={g}")
    return {"p": p, "gcd": str(g), "gcd_is_monomial_unit": is_unit, "koszul_exact": is_unit}


def main() -> None:
    enforce_no_optimize()

    # 4A: Koszul exactness checks across all 3D models
    koszul_checks = []
    # U(1)-Haah (f1, g2) for p = 2, 3, 5, 7, 11, 13
    f1_haah = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1, (0, 0, 0): -3}
    g2_haah = {(1, 1, 0): 1, (0, 1, 1): 1, (1, 0, 1): 1, (0, 0, 0): -3}
    for p in [2, 3, 5, 7, 11, 13]:
        res = check_koszul_exactness(
            p,
            {k: v % p for k, v in f1_haah.items() if v % p != 0},
            {k: v % p for k, v in g2_haah.items() if v % p != 0},
        )
        res["model"] = "Gromov_U1_Haah"
        res["strict_fractal"] = p != 3
        koszul_checks.append(res)

    # Shifted naive Haah at p = 3
    n1 = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1, (0, 0, 0): 1}
    n2 = {(1, 1, 0): 1, (0, 1, 1): 1, (1, 0, 1): 1, (0, 0, 0): 1}
    rn = check_koszul_exactness(3, n1, n2)
    rn["model"] = "Shifted_Naive_Haah"
    rn["strict_fractal"] = True
    koszul_checks.append(rn)

    # BB Eq. (12) 2-gen reduction at p = 13: (3Y - X - 2, 3Z - Y - 2)
    bb_d2 = {(0, 1, 0): 3, (1, 0, 0): 12, (0, 0, 0): 11}
    bb_d3 = {(0, 0, 1): 3, (0, 1, 0): 12, (0, 0, 0): 11}
    rb = check_koszul_exactness(13, bb_d2, bb_d3)
    rb["model"] = "BB_Eq12_2gen"
    rb["strict_fractal"] = True
    koszul_checks.append(rb)

    # Sierpinski prism & TD model (Z-1, XY-X+1) and (Z-1, 1+X+Y) at p = 2, 3
    for p in [2, 3]:
        rt = check_koszul_exactness(
            p,
            {(0, 0, 1): 1, (0, 0, 0): p - 1},
            {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 0): 1},
        )
        rt["model"] = "TD_model_2406_19275"
        rt["strict_fractal"] = False
        koszul_checks.append(rt)

    # 2x2 Phase Classification Matrix (codim vs Lambda_P)
    phase_table = [
        {"model": "Gromov 2D (1,1) p=3", "codim": 1, "koszul_to": False, "strict_fractal": True, "phase": "SPT_or_SSB_fractal"},
        {"model": "2D Newman-Moore p=2", "codim": 1, "koszul_to": False, "strict_fractal": True, "phase": "SPT_or_SSB_fractal"},
        {"model": "Gromov 2D (1,1) p=2 fwd", "codim": 1, "koszul_to": False, "strict_fractal": False, "phase": "SPT_or_SSB_string"},
        {"model": "Gromov 2D (1,1) p=2 ctr", "codim": 1, "koszul_to": False, "strict_fractal": False, "phase": "SPT_or_SSB_composite_T2_only"},
        {"model": "Gromov 3D U(1)-Haah p=3", "codim": 2, "koszul_to": True, "strict_fractal": False, "phase": "TO_2D_planon_stack"},
        {"model": "BB Eq.(12) p=2", "codim": 2, "koszul_to": True, "strict_fractal": False, "phase": "TO_2D_planon_stack"},
        {"model": "TD model 2406.19275 p=2", "codim": 2, "koszul_to": True, "strict_fractal": False, "phase": "TO_hybrid_lineon_z_fractal_xy"},
        {"model": "Sierpinski prism all p", "codim": 2, "koszul_to": True, "strict_fractal": False, "phase": "TO_hybrid_lineon_z_fractal_xy"},
        {"model": "Haah cubic code p=2", "codim": 2, "koszul_to": True, "strict_fractal": True, "phase": "TO_type_II_strict_fractal"},
        {"model": "Gromov 3D U(1)-Haah p=5,7,11,13", "codim": 2, "koszul_to": True, "strict_fractal": True, "phase": "TO_type_II_strict_fractal"},
        {"model": "Shifted naive Haah p=3", "codim": 2, "koszul_to": True, "strict_fractal": True, "phase": "TO_type_II_strict_fractal"},
        {"model": "BB Eq.(12) 2-gen p=13", "codim": 2, "koszul_to": True, "strict_fractal": True, "phase": "TO_type_II_strict_fractal"},
    ]

    # 4B: Direct F_2 transfer-matrix rank vs exact gcd formula for TD model
    bench_sizes = [
        (3, 3), (6, 6), (7, 7), (9, 9), (10, 10), (12, 6), (14, 7), (15, 5),
        (15, 15), (18, 18), (21, 7), (21, 21), (24, 6), (24, 24), (30, 10),
        (30, 20), (35, 35), (42, 42), (45, 45), (51, 51), (63, 63),
    ]
    td_checks = []
    basis_21: list[list[int]] = []
    for Lx, Ly in bench_sizes:
        d_gcd = nm_torus_dim_gcd(Lx, Ly, 2)
        d_mat, basis = td_transfer_nullity_f2(Lx, Ly)
        require_true(d_gcd == d_mat, f"TD mismatch ({Lx},{Ly}): gcd={d_gcd}, mat={d_mat}")
        tb_sym = table1_sym(Lx, Ly)
        td_checks.append(
            {
                "Lx": Lx,
                "Ly": Ly,
                "nullity_gcd": d_gcd,
                "nullity_transfer_matrix": d_mat,
                "exact_log2_GSD": 2 * d_gcd,
                "table1_sym_log2_GSD": tb_sym,
                "matches_table1_sym": (2 * d_gcd) == tb_sym,
                "matches_p10_no_building_block": (
                    (2 * d_gcd) == 0 if Lx == Ly and ((Lx & (Lx + (Lx & -Lx))) != 0) else True
                ),
            }
        )
        if (Lx, Ly) == (21, 21):
            basis_21 = basis
    require_true(len(basis_21) == 8, f"Expected 8 basis vectors on 21x21, got {len(basis_21)}")

    # Verify the explicit 21x21 period-3 + period-7 CRT decomposition (2 + 6 = 8)
    X = sp.Symbol("X")
    f_x21 = sp.Poly(X**21 - 1, X, domain=sp.GF(2))
    f_y21 = sp.Poly((1 + X) ** 21 - 1, X, domain=sp.GF(2))
    g21 = sp.gcd(f_x21, f_y21)
    phi3 = sp.Poly(X**2 + X + 1, X, domain=sp.GF(2))
    phi7 = sp.Poly(X**6 + X**5 + X**4 + X**3 + X**2 + X + 1, X, domain=sp.GF(2))
    # Verify exact factorization of gcd mod 2 = phi3 * phi7
    prod_37 = sp.Poly(phi3.as_expr() * phi7.as_expr(), X, domain=sp.GF(2))
    # Check g21 == phi3 * phi7 mod 2: note (X^7-1)/(X-1) = X^6+...+1 is reducible over F_2 into two cubics!
    # Check exact equality g21 == (X^2+X+1)*(X^6+X^5+X^4+X^3+X^2+X+1)
    require_true(g21 == prod_37, f"Expected Phi3*Phi7, got {g21}")
    # Verify (X^21-1) == (X-1) * phi3 * phi7 * (deg 12)
    f_phi3_div = sp.div(f_y21, phi3, domain=sp.GF(2))[1]
    f_phi7_div = sp.div(f_y21, phi7, domain=sp.GF(2))[1]
    require_true(f_phi3_div.is_zero and f_phi7_div.is_zero, "Phi3/Phi7 should divide (1+X)^21 - 1 mod 2")
    # Also check exact decomposition of period-3 and period-7 subspaces in F_2^{21}
    k3, _ = td_transfer_nullity_f2(3, 3)
    k7, _ = td_transfer_nullity_f2(7, 7)
    require_true(k3 == 2 and k7 == 6 and k3 + k7 == 8, f"Expected 2+6=8, got {k3}+{k7}")

    # 4C: Exhaustive Table I audit over ALL (Lx, Ly) in [2, 64]^2 (3969 pairs!)
    all_diffs = []
    n_pairs = 0
    for Lx in range(2, 65):
        for Ly in range(2, 65):
            n_pairs += 1
            ex = 2 * nm_torus_dim_gcd(Lx, Ly, 2)
            tb = table1_sym(Lx, Ly)
            if ex != tb:
                all_diffs.append(
                    {"Lx": Lx, "Ly": Ly, "exact_log2_GSD": ex, "table1_sym_log2_GSD": tb, "delta": ex - tb}
                )
    # Check (21,21) and (42,42) are in all_diffs
    diff_keys = {(d["Lx"], d["Ly"]) for d in all_diffs}
    require_true((21, 21) in diff_keys and (42, 42) in diff_keys, "Expected (21,21) and (42,42) in diffs")

    # 4C: Check p.10 claim "L != 2^n - 2^m => unique ground state" on L in [2, 64]
    pow_diff_set = {(1 << n) - (1 << m) for n in range(1, 10) for m in range(n)}
    p10_counterexamples = []
    for L in range(2, 65):
        if L not in pow_diff_set:
            ex = 2 * nm_torus_dim_gcd(L, L, 2)
            if ex > 0:
                p10_counterexamples.append({"L": L, "exact_log2_GSD": ex, "table1_sym_log2_GSD": table1_sym(L, L)})

    # 4D: Z_p TD model generalization (1+X+Y, Z-1) for p = 3, 5, 7
    zp_td: dict[str, list[dict[str, int]]] = {}
    for p in [3, 5, 7]:
        rows_p = []
        for L in range(2, 21):
            d = nm_torus_dim_gcd(L, L, p)
            rows_p.append({"L": L, "dim_gcd": d, "log_p_GSD_css": 2 * d})
        zp_td[str(p)] = rows_p

    out = {
        "theorem": "T4_Koszul_exactness_and_2406_19275_torus_audit",
        "koszul_exactness_checks": koszul_checks,
        "phase_classification_matrix": phase_table,
        "td_transfer_matrix_checks": td_checks,
        "td_21x21_explicit_basis_F2": {
            "gcd_mod2": str(g21.as_expr()),
            "factorization_note": "(X^2 + X + 1) * (X^6 + X^5 + X^4 + X^3 + X^2 + X + 1); deg = 2 + 6 = 8",
            "period3_nullity": k3,
            "period7_nullity": k7,
            "sum_nullity": k3 + k7,
            "basis_vectors": basis_21,
        },
        "table1_audit_2_to_64": {
            "total_pairs_checked": n_pairs,
            "n_matches": n_pairs - len(all_diffs),
            "n_discrepancies": len(all_diffs),
            "discrepancies": all_diffs,
        },
        "p10_literal_statement_counterexamples_L2_to_64": p10_counterexamples,
        "zp_td_model_L2_to_20": zp_td,
    }
    root = Path(__file__).resolve().parent.parent
    write_canonical_json(root / "data" / "results_t4.json", out)
    print(
        f"T4 PASS: {len(koszul_checks)} Koszul exactness checks; "
        f"Table I audit {n_pairs - len(all_diffs)}/{n_pairs} match, {len(all_diffs)} CRT-sum discrepancies "
        f"(first: {all_diffs[:3]}); {len(p10_counterexamples)} p.10 non-(2^n-2^m) counterexamples."
    )


if __name__ == "__main__":
    main()
