"""Theorem 1: Principal-ideal GL(D, Z)-UFD fractal criterion and complete
prime-p classification of Gromov's degenerate 2D (n, m) multipole family.

Covers:
  - 1A: Principal-ideal affine-support theorem in all D >= 2, all primes p
        (via unimodular basis extension and UFD factorization of t_1^m - 1).
  - 1B: Gromov's coprime (n, m) family (arXiv:1812.05104v1 Eqs. (58)-(65)),
        arbitrary positive integer scale factors (l1, l2, l3), forward
        differences: exact strict-fractal iff p does not divide n*m*(n+m).
  - 1C: Centered differences on the same continuum (n, m) multipole algebra:
        exact trichotomy via p | n*m vs p | (n^2 - m^2) vs p does not divide
        n*m*(n^2 - m^2), proving discretization sensitivity (at p=2, (1,1)
        flips Test 2 from False to True while keeping Test 3 False; at odd p,
        (1,1) flips Test 3 from True to False!).
  - 1D: Composite modulus Z_N CRT decomposition and prime-power l-torsion check.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import flint
import sympy as sp

from _guard import (
    affine_rank,
    enforce_no_optimize,
    primitive_direction,
    require_true,
    write_canonical_json,
)


def classify_principal_flint(
    poly_dict: dict[tuple[int, int], int], p: int
) -> dict[str, Any]:
    """Factor a bivariate Laurent polynomial (cleared of negative powers) over F_p
    and apply Theorem 1A (exact affine-span criterion)."""
    if not poly_dict:
        return {
            "status": "free_module",
            "factors": [],
            "test1": False,
            "test2": False,
            "test3": False,
        }
    min_x = min(e[0] for e in poly_dict)
    min_y = min(e[1] for e in poly_dict)
    ctx = flint.nmod_mpoly_ctx.get(["X", "Y"], p)
    shifted = {
        (ex - min_x, ey - min_y): c % p
        for (ex, ey), c in poly_dict.items()
        if c % p != 0
    }
    if not shifted:
        return {
            "status": "free_module",
            "factors": [],
            "test1": False,
            "test2": False,
            "test3": False,
        }
    f = ctx.from_dict(shifted)
    _, flist = f.factor()
    # Drop pure monomial units (single-term factors X or Y)
    nonunit_factors = []
    for fac, exp in flist:
        terms = fac.to_dict()
        if len(terms) <= 1:
            continue
        pts = sorted(tuple(int(c) for c in e) for e in terms.keys())
        ar = affine_rank(pts)
        pdir = primitive_direction(pts)
        nonunit_factors.append(
            {
                "poly": str(fac),
                "multiplicity": int(exp),
                "nterms": len(pts),
                "affine_rank": int(ar),
                "string_direction": pdir,
            }
        )
    if not nonunit_factors:
        return {
            "status": "unit_ideal",
            "factors": [],
            "test1": False,
            "test2": False,
            "test3": False,
        }
    test1 = True
    test3 = any(fac["affine_rank"] >= 2 for fac in nonunit_factors)
    if test3:
        test2 = True
    else:
        dirs = {tuple(fac["string_direction"]) for fac in nonunit_factors}
        test2 = len(dirs) >= 2
    return {
        "status": "nontrivial_torsion",
        "factors": nonunit_factors,
        "test1": test1,
        "test2": test2,
        "test3": test3,
    }


def _to_poly_dict(expr: sp.Expr, X: sp.Symbol, Y: sp.Symbol, p: int) -> dict[tuple[int, int], int]:
    """Convert Laurent polynomial expr in X, Y to dict {(ex, ey): coeff mod p}."""
    num, den = sp.fraction(sp.together(expr))
    # Den must be a monomial in X, Y
    dp = sp.Poly(den, X, Y)
    require_true(len(dp.terms()) == 1, f"Expected monomial denominator, got {den}")
    (dx, dy), dc = dp.terms()[0]
    require_true(abs(int(dc)) == 1, f"Expected unit denominator coeff, got {dc}")
    sign = int(dc)
    np = sp.Poly(sp.expand(num), X, Y)
    out: dict[tuple[int, int], int] = {}
    for (ex, ey), c in np.terms():
        cm = (int(c) * sign) % p
        if cm != 0:
            out[(int(ex - dx), int(ey - dy))] = cm
    return out


def verify_gl_ufd_witness(p: int, u: tuple[int, int], m: int) -> dict[str, Any]:
    """Explicitly verify that every non-unit factor of X^{m*u} - 1 over F_p
    has affine_rank == 1 and direction parallel to u."""
    g = math.gcd(abs(u[0]), abs(u[1]))
    require_true(g == 1 and m >= 1, "u must be primitive and m >= 1")
    X, Y = sp.symbols("X Y")
    expr = X ** (m * u[0]) * Y ** (m * u[1]) - 1
    cls = classify_principal_flint(_to_poly_dict(expr, X, Y, p), p)
    prim_u = list(u)
    for c in prim_u:
        if c != 0:
            if c < 0:
                prim_u = [-v for v in prim_u]
            break
    all_parallel = all(
        fac["affine_rank"] == 1 and fac["string_direction"] == prim_u
        for fac in cls["factors"]
    )
    require_true(all_parallel and not cls["test2"] and not cls["test3"], "GL-UFD witness failed")
    return {
        "p": p,
        "u": list(u),
        "m": m,
        "n_factors": len(cls["factors"]),
        "all_parallel_to_u": all_parallel,
    }


def main() -> None:
    enforce_no_optimize()
    X, Y, n_sym, m_sym, l1, l2, l3 = sp.symbols("X Y n m l1 l2 l3")

    # 1A: Symbolic syzygy and GL(2,Z)-UFD factor witnesses
    dx_f, dy_f = X - 1, Y - 1
    L_f = n_sym * dx_f + m_sym * dy_f
    D1_f, D2_f, D3_f = l1 * L_f, l2 * dx_f * L_f, l3 * dy_f * L_f
    syz_fwd = sp.expand((D1_f / l1) ** 2 - (n_sym * D2_f / l2 + m_sym * D3_f / l3))
    require_true(syz_fwd == 0, "Forward syzygy failed")

    dx_c, dy_c = X - 1 / X, Y - 1 / Y
    L_c = n_sym * dx_c + m_sym * dy_c
    D1_c, D2_c, D3_c = l1 * L_c, l2 * dx_c * L_c, l3 * dy_c * L_c
    syz_ctr = sp.expand((D1_c / l1) ** 2 - (n_sym * D2_c / l2 + m_sym * D3_c / l3))
    require_true(syz_ctr == 0, "Centered syzygy failed")

    # Verify Gromov (1,1) Eqs. (108)-(110) exact match mod 3
    H1 = sp.Poly((L_f.subs({n_sym: 1, m_sym: 1})), X, Y, modulus=3)
    H2 = sp.Poly((dx_f * L_f.subs({n_sym: 1, m_sym: 1})), X, Y, modulus=3)
    H3 = sp.Poly((dy_f * L_f.subs({n_sym: 1, m_sym: 1})), X, Y, modulus=3)
    require_true(sp.Poly(H1.as_expr() - (X + Y + 1), X, Y, modulus=3).is_zero, "H1 mismatch")
    require_true(
        sp.Poly(H2.as_expr() - (X**2 + X * Y + 2 * Y + 2), X, Y, modulus=3).is_zero,
        "H2 mismatch",
    )
    require_true(
        sp.Poly(H3.as_expr() - (Y**2 + X * Y + 2 * X + 2), X, Y, modulus=3).is_zero,
        "H3 mismatch",
    )
    require_true(
        sp.Poly(H1.as_expr() ** 2 - (H2.as_expr() + H3.as_expr()), X, Y, modulus=3).is_zero,
        "H1^2 != H2 + H3 mod 3",
    )

    ufd_witnesses = [
        verify_gl_ufd_witness(2, (1, 0), 5),
        verify_gl_ufd_witness(2, (1, -1), 6),
        verify_gl_ufd_witness(3, (2, 1), 4),
        verify_gl_ufd_witness(5, (1, 2), 3),
        verify_gl_ufd_witness(7, (1, -3), 6),
    ]

    # 1B & 1C: Exhaustive sweep over coprime (n, m), 1 <= n, m <= 6, p in {2,3,5,7,11,13}
    primes = [2, 3, 5, 7, 11, 13]
    coprime_pairs = [
        (n, m)
        for n in range(1, 7)
        for m in range(1, 7)
        if math.gcd(n, m) == 1
    ]
    fwd_records = []
    ctr_records = []
    fwd_matches = 0
    ctr_matches = 0
    total_cases = 0

    for n, m in coprime_pairs:
        lf_expr = L_f.subs({n_sym: n, m_sym: m})
        lc_expr = L_c.subs({n_sym: n, m_sym: m})
        for p in primes:
            total_cases += 1
            # Forward classification and theorem prediction
            res_f = classify_principal_flint(_to_poly_dict(lf_expr, X, Y, p), p)
            pred_f_t3 = (n * m * (n + m)) % p != 0
            pred_f_t2 = pred_f_t3
            if n % p == 0:
                pred_f_dir = [0, 1]
            elif m % p == 0:
                pred_f_dir = [1, 0]
            elif (n + m) % p == 0:
                pred_f_dir = [1, -1]
            else:
                pred_f_dir = None
            ok_f = (res_f["test3"] == pred_f_t3) and (res_f["test2"] == pred_f_t2)
            if pred_f_dir is not None:
                ok_f = ok_f and all(
                    fac["string_direction"] == pred_f_dir for fac in res_f["factors"]
                )
            require_true(ok_f, f"Forward theorem mismatch at (n,m)=({n},{m}), p={p}: {res_f}")
            fwd_matches += 1

            # Centered classification and theorem prediction
            res_c = classify_principal_flint(_to_poly_dict(lc_expr, X, Y, p), p)
            if (n * m) % p == 0:
                pred_c_t2, pred_c_t3 = False, False
            elif (n * n - m * m) % p == 0:
                pred_c_t2, pred_c_t3 = True, False
            else:
                pred_c_t2, pred_c_t3 = True, True
            ok_c = (res_c["test2"] == pred_c_t2) and (res_c["test3"] == pred_c_t3)
            require_true(ok_c, f"Centered theorem mismatch at (n,m)=({n},{m}), p={p}: {res_c}")
            ctr_matches += 1

            if (n, m) in [(1, 1), (1, 2), (2, 3), (3, 4), (1, 5)]:
                fwd_records.append(
                    {
                        "n": n,
                        "m": m,
                        "p": p,
                        "nm_np_m": n * m * (n + m),
                        "test1": res_f["test1"],
                        "test2": res_f["test2"],
                        "test3": res_f["test3"],
                        "predicted_dir": pred_f_dir,
                        "factors": res_f["factors"],
                    }
                )
                ctr_records.append(
                    {
                        "n": n,
                        "m": m,
                        "p": p,
                        "nm_n2_m2": n * m * (n * n - m * m),
                        "test1": res_c["test1"],
                        "test2": res_c["test2"],
                        "test3": res_c["test3"],
                        "factors": res_c["factors"],
                    }
                )

    # Check exact embedded-prime behavior when p | l1 (e.g., (n,m)=(1,1), p=3, l1=3, l2=l3=1)
    L11 = X + Y - 2
    G_l1 = sp.groebner(
        [sp.Poly((X - 1) * L11, X, Y, modulus=3), sp.Poly((Y - 1) * L11, X, Y, modulus=3)],
        X,
        Y,
        domain=sp.GF(3),
        order="grevlex",
    )
    L11_in_G = G_l1.reduce(sp.Poly(L11, X, Y, modulus=3))[1] == 0
    xL11_in_G = G_l1.reduce(sp.Poly((X - 1) * L11, X, Y, modulus=3))[1] == 0
    yL11_in_G = G_l1.reduce(sp.Poly((Y - 1) * L11, X, Y, modulus=3))[1] == 0
    require_true((not L11_in_G) and xL11_in_G and yL11_in_G, "p|l1 embedded prime check failed")

    # 1B: Check algebraic cancellation for (n,m)=(1,1) at p=2: Fig. 5 axis note
    # L_{1,1} mod 2 = X + Y = Y*(X*Y^{-1} - 1), so string direction is (1, -1)
    res_11_p2_fwd = classify_principal_flint(_to_poly_dict(X + Y - 2, X, Y, 2), 2)
    res_11_p2_ctr = classify_principal_flint(_to_poly_dict(X - 1 / X + Y - 1 / Y, X, Y, 2), 2)
    require_true(res_11_p2_fwd["factors"][0]["string_direction"] == [1, -1], "Expected (1,-1)")
    require_true(
        (not res_11_p2_fwd["test2"]) and res_11_p2_ctr["test2"] and (not res_11_p2_ctr["test3"]),
        "Discretization flip check failed",
    )

    # 1D: Composite Z_N test on (n,m)=(1,1): strict fractal iff N has an odd prime factor
    # Check exact l-torsion criterion for Z_6 = Z_2 x Z_3 and Z_4 = Z_{2^2}
    comp_cases = []
    for N in [2, 3, 4, 5, 6, 8, 9, 10, 12, 15, 25]:
        pf = sp.factorint(N)
        has_strict_fractal = any((1 * 1 * 2) % p != 0 for p in pf)
        comp_cases.append(
            {
                "N": N,
                "prime_factors": {str(k): int(v) for k, v in sorted(pf.items())},
                "has_strict_fractal_species": has_strict_fractal,
                "all_components_fractal": all((1 * 1 * 2) % p != 0 for p in pf),
            }
        )
    # Explicit Z_4 check: (X+Y)^2 in Z_4[X,Y] vs (X*Y^{-1}-1)^2 = X^2*Y^{-2} - 2*X*Y^{-1} + 1
    # Test Gromov's l-torsion binomial lemma: (1 + z)^{2^j} kills z when z^2 = 0 mod 4
    z = sp.Symbol("z")
    # In Z_4[z]/(z^2), (1+z)^2 = 1 + 2z + z^2 = 1 + 2z; (1+z)^4 = 1 + 4z + ... = 1 mod 4!
    p_pow4 = sp.Poly((1 + z) ** 4 - 1, z, modulus=4).as_expr()
    # Check divisible by z^2 mod 4
    coeffs_z = sp.Poly(p_pow4, z, modulus=4).all_coeffs()[::-1]
    z2_kills_mod4 = (coeffs_z[0] % 4 == 0) and (coeffs_z[1] % 4 == 0)
    require_true(z2_kills_mod4, "Z_4 binomial killing check failed")
    # Also verify for Z_4 on L_{1,1} = X+Y-2: 2*(X-Y) in (2*L_{1,1}, L_{1,1})?
    # Note 2*(X + Y - 2) = 2*X + 2*Y = 2*(X - Y) mod 4, so 2*(X*Y^{-1} - 1) in (L_{1,1}) mod 4!
    rem_z4 = sp.Poly(2 * (X - Y) - 2 * (X + Y - 2), X, Y, modulus=4).as_expr()
    require_true(rem_z4 == 0, "Z_4 2-torsion string witness failed")

    # 1C: Centered-diff proof of discriminant factorization over Q[n,m,X]
    # n^2 (X^2 - 1)^2 + 4 m^2 X^2 evaluated at m = +-n must equal n^2 (X^2 + 1)^2
    disc = n_sym**2 * (X**2 - 1) ** 2 + 4 * m_sym**2 * X**2
    disc_eq = sp.expand(disc.subs(m_sym, n_sym) - n_sym**2 * (X**2 + 1) ** 2)
    disc_neg = sp.expand(disc.subs(m_sym, -n_sym) - n_sym**2 * (X**2 + 1) ** 2)
    require_true(disc_eq == 0 and disc_neg == 0, "Centered discriminant identity failed")

    # Verify explicit centered-diff (1,1) factorization over Z itself:
    # (X - X^{-1}) + (Y - Y^{-1}) = X^{-1} Y^{-1} (X + Y) (X Y - 1)
    ctr11_id = sp.expand(
        (X - 1 / X) + (Y - 1 / Y) - (X + Y) * (X * Y - 1) / (X * Y)
    )
    require_true(ctr11_id == 0, "Centered (1,1) factorization identity failed")

    out = {
        "theorem": "T1_principal_GL_UFD_and_Gromov_nm_family",
        "syzygy_forward_zero": str(syz_fwd),
        "syzygy_centered_zero": str(syz_ctr),
        "centered_discriminant_m_eq_plus_minus_n_zero": [str(disc_eq), str(disc_neg)],
        "centered_11_exact_factorization": "X^(-1)*Y^(-1)*(X + Y)*(X*Y - 1)",
        "gromov_eq108_110_mod3_verified": True,
        "gromov_fig5_cartesian_string_dir": [1, -1],
        "p_divides_l1_embedded_prime_verified": {
            "L11_in_ideal": bool(L11_in_G),
            "dx_L11_in_ideal": bool(xL11_in_G),
            "dy_L11_in_ideal": bool(yL11_in_G),
            "embedded_prime": "(X-1, Y-1)",
        },
        "z4_binomial_kills_z_coeff1_mod4": bool(z2_kills_mod4),
        "z4_2torsion_string_diff_verified": True,
        "ufd_witnesses": ufd_witnesses,
        "sweep_summary": {
            "n_coprime_pairs": len(coprime_pairs),
            "primes": primes,
            "total_cases_each": total_cases,
            "forward_theorem_matches": fwd_matches,
            "centered_theorem_matches": ctr_matches,
        },
        "sample_forward_records": fwd_records,
        "sample_centered_records": ctr_records,
        "composite_Z_N_gromov_11": comp_cases,
    }
    root = Path(__file__).resolve().parent.parent
    write_canonical_json(root / "data" / "results_t1.json", out)
    print(
        f"T1 PASS: {fwd_matches}/{total_cases} forward + {ctr_matches}/{total_cases} centered "
        f"exact matches; {len(ufd_witnesses)} GL-UFD witnesses; Z_4/l1 checks verified."
    )


if __name__ == "__main__":
    main()
