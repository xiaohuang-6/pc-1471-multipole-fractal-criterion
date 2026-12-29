"""Dynamic primary-source printed-PDF audit for PC-1471.

Zero hardcoded 'verified'/'confirmed' booleans: every entry in
`checked_by_calculation` computes its claim comparison dynamically from the
theorem outputs in `data/results_t*.json` and sets `flagged` programmatically.
Entries without an algebraic/numerical check are placed explicitly in
`manual_reading_only`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from _guard import enforce_no_optimize, require_true, write_canonical_json


def main() -> None:
    enforce_no_optimize()
    root = Path(__file__).resolve().parent.parent
    t1 = json.loads((root / "data" / "results_t1.json").read_text(encoding="utf-8"))
    t2 = json.loads((root / "data" / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((root / "data" / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((root / "data" / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((root / "data" / "results_t5.json").read_text(encoding="utf-8"))

    # Helper lookups computed strictly from theorem outputs
    bb_p2 = next(r for r in t3["bb12_prime_scan"] if r["p"] == 2)
    bb_p13 = next(r for r in t3["bb12_prime_scan"] if r["p"] == 13)
    haah_p3 = next(r for r in t2["prime_trichotomy"] if r["p"] == 3)
    haah_p2 = next(r for r in t2["prime_trichotomy"] if r["p"] == 2)
    td_map = {(r["Lx"], r["Ly"]): r for r in t4["td_transfer_matrix_checks"]}
    g11_p3_k4 = next(
        r for r in t5["trinomial_explicit_poly_checks"] if r["model"] == "Gromov_11" and r["p"] == 3 and r["k"] == 4
    )

    checked: list[dict[str, Any]] = []

    # AUD-01: BB 1806.01855v1 Eq. (12) / p. 4 claim "fully mobile for any discrete subgroup"
    bb_any_fails = any(r["corank"] >= 1 for r in t3["bb12_prime_scan"])
    checked.append(
        {
            "id": "AUD-01",
            "source": "arXiv:1806.01855v1 (Bulmash & Barkeshli 2018), p. 4, Eq. (12) & Fig. 5",
            "published_claim": "Fully mobile excitations upon breaking U(1) down to any discrete subgroup.",
            "computed_value": {
                "det_A": t3["bb12_det"],
                "p2_classification": bb_p2["classification"],
                "p2_rank_lambda": bb_p2["rank_lambda"],
                "p13_classification": bb_p13["classification"],
                "p13_rank_lambda": bb_p13["rank_lambda"],
                "p13_k1_op_weight": t3["bb12_p13_two_gen_reduction"]["k1_operator_weight"],
            },
            "flagged": bb_any_fails,
            "flag_reason": (
                "Refuted at primes dividing det(A)=26: p=2 gives a 2D planon (rank Lambda=2) "
                "and p=13 gives a codim-2 strict fractal (Lambda={0}, weight 91^k)."
                if bb_any_fails
                else None
            ),
        }
    )

    # AUD-02: Gromov 1812.05104v1 p. 14 Z_3 Haah code "three independent charge configurations"
    gromov_f2_redundant = bool(haah_p3["f2_in_f1_g2"]) and not bool(haah_p3["f2_in_f1_only"])
    gromov_p3_nonfractal = not bool(haah_p3["test3"])
    aud02_flag = gromov_f2_redundant or gromov_p3_nonfractal
    checked.append(
        {
            "id": "AUD-02",
            "source": "arXiv:1812.05104v1 (Gromov 2019, PRX 9, 031035), p. 14, Sec. IV.B & Fig. 3(b)",
            "published_claim": "In the Z_3 version of the U(1) Haah code, we find three independent charge configurations.",
            "computed_value": {
                "f2_in_f1_only_mod3": bool(haah_p3["f2_in_f1_only"]),
                "f2_in_f1_g2_mod3": bool(haah_p3["f2_in_f1_g2"]),
                "p3_rank_lambda_radical": haah_p3["rank_lambda"],
                "p3_classification": haah_p3["classification"],
                "X3_minus_Y3_in_I3": bool(t2["p3_planon_cofactors"]["X_minus_Y_sq_in_I3"]),
            },
            "flagged": aud02_flag,
            "flag_reason": (
                "True only as F_3 vector-space basis; in the Laurent ideal, f2 == f1^2 + f3 in (f1, f3) mod 3, "
                "and moreover I_3 = (X+Y+Z, (X-Y)^2) is non-reduced with radical (X-Y, Y-Z), a 2D planon (not fractal)."
                if aud02_flag
                else None
            ),
        }
    )

    # AUD-03: 2406.19275v2 p. 10 literal statement after Eq. (3.17)
    n_p10_ce = len(t4["p10_literal_statement_counterexamples_L2_to_64"])
    checked.append(
        {
            "id": "AUD-03",
            "source": "arXiv:2406.19275v2 (Casasola et al. 2024, PRB 110, 195105), p. 10, after Eq. (3.17)",
            "published_claim": "For linear sizes L not of the form 2^n - 2^m, the ground state is unique.",
            "computed_value": {
                "counterexample_count_L2_to_64": n_p10_ce,
                "examples": t4["p10_literal_statement_counterexamples_L2_to_64"][:8],
            },
            "flagged": n_p10_ce > 0,
            "flag_reason": (
                "Overstated before the p. 13 building-block remark: composite multiples such as L=9,18,21,35,42,45,51 "
                "have nontrivial GSD."
                if n_p10_ce > 0
                else None
            ),
        }
    )

    # AUD-04: 2406.19275v2 Table I (p. 13) even with building blocks + x<->y symmetry
    n_t1_disc = int(t4["table1_audit_2_to_64"]["n_discrepancies"])
    checked.append(
        {
            "id": "AUD-04",
            "source": "arXiv:2406.19275v2 (Casasola et al. 2024, PRB 110, 195105), p. 13, Table I",
            "published_claim": "Table I + k_i(Lx x Ly) building blocks classifies log_2 GSD for all torus sizes.",
            "computed_value": {
                "pairs_checked_2_to_64": int(t4["table1_audit_2_to_64"]["total_pairs_checked"]),
                "discrepancies_found": n_t1_disc,
                "details": t4["table1_audit_2_to_64"]["discrepancies"],
            },
            "flagged": n_t1_disc > 0,
            "flag_reason": (
                "Single-building-block Table I misses additive CRT sums of distinct cyclotomic sectors "
                "(Phi_3 + Phi_7): e.g. (21,21) gives 16 vs 12 and (42,42) gives 32 vs 24."
                if n_t1_disc > 0
                else None
            ),
        }
    )

    # AUD-05: Gromov 1812.05104v1 Fig. 5 (p. 13) grid-orientation label
    gromov_dir = t1["gromov_fig5_cartesian_string_dir"]
    dir_differs = gromov_dir != [1, 1]
    checked.append(
        {
            "id": "AUD-05",
            "source": "arXiv:1812.05104v1 (Gromov 2019, PRX 9, 031035), p. 13, Figs. 4-5",
            "published_claim": "D_1 hopping direction in Z_2 (1,1) model is described as (1,1).",
            "computed_value": {"cartesian_string_direction": gromov_dir, "label_in_text": [1, 1]},
            "flagged": dir_differs,
            "flag_reason": (
                "Orientation convention difference: Gromov's grid plots +y downward, whereas for L_{1,1}=X+Y-2 == X+Y (mod 2) "
                "in standard right-handed coordinates the string vector is (1, -1) (orthogonal to (1,1))."
                if dir_differs
                else None
            ),
        }
    )

    # AUD-06 (unflagged check): Gromov Eqs. (108)-(110) H1^2 == H2 + H3 mod 3
    checked.append(
        {
            "id": "AUD-06",
            "source": "arXiv:1812.05104v1 (Gromov 2019), p. 14, Eqs. (108)-(110)",
            "published_claim": "H1=x+y+1, H2=x^2+xy+2y+2, H3=y^2+xy+2x+2 satisfy H1^2 = H2 + H3 mod 3.",
            "computed_value": {"eq108_110_exact_match": bool(t1["gromov_eq108_110_mod3_verified"])},
            "flagged": not bool(t1["gromov_eq108_110_mod3_verified"]),
            "flag_reason": None if t1["gromov_eq108_110_mod3_verified"] else "Mismatch in Eqs. (108)-(110).",
        }
    )

    # AUD-07 (unflagged check): Gromov Eq. (92) D1^2 = D2 + 2 D3
    eq92_ok = t2["exact_Z_identities_zero"][0] == "0"
    checked.append(
        {
            "id": "AUD-07",
            "source": "arXiv:1812.05104v1 (Gromov 2019), p. 12, Eq. (92)",
            "published_claim": "D1^2 = D2 + 2 D3 for the 3D U(1) Haah code invariant derivatives.",
            "computed_value": {"syzygy_residual": t2["exact_Z_identities_zero"][0]},
            "flagged": not eq92_ok,
            "flag_reason": None if eq92_ok else "Residual nonzero.",
        }
    )

    # AUD-08 (unflagged check): 2406.19275v2 explicit benchmark sizes (24x6->8, 30x20->16, 15x5->8, 15x15->28)
    bench_ok = (
        td_map[(24, 6)]["exact_log2_GSD"] == 8
        and td_map[(30, 20)]["exact_log2_GSD"] == 16
        and td_map[(15, 5)]["exact_log2_GSD"] == 8
        and td_map[(15, 15)]["exact_log2_GSD"] == 28
        and td_map[(14, 7)]["exact_log2_GSD"] == 12
        and td_map[(24, 24)]["exact_log2_GSD"] == 32
    )
    checked.append(
        {
            "id": "AUD-08",
            "source": "arXiv:2406.19275v2 (Casasola et al. 2024), pp. 11-13, Fig. 6 & worked examples",
            "published_claim": "log_2 GSD equals 8 for 24x6, 16 for 30x20, 8 for 15x5, 28 for 15x15, 12 for 14x7, 32 for 24x24.",
            "computed_value": {
                k: td_map[tuple(map(int, k.split("x")))]["exact_log2_GSD"]
                for k in ["24x6", "30x20", "15x5", "15x15", "14x7", "24x24"]
            },
            "flagged": not bench_ok,
            "flag_reason": None if bench_ok else "Benchmark mismatch.",
        }
    )

    # AUD-09 (unflagged check): Haah 1204.1063 Z_2 cubic code exactness & strict fractal
    haah2_ok = bool(haah_p2["test3"]) and bool(t4["koszul_exactness_checks"][0]["koszul_exact"])
    checked.append(
        {
            "id": "AUD-09",
            "source": "arXiv:1204.1063v4 (Haah 2013, CMP 324, 351-399), Def. 10, Prop. 3.2, cubic code",
            "published_claim": "Z_2 cubic code charge ideal (1+x+y+z, 1+xy+yz+zx) is exact (TO) and admits fractal generators.",
            "computed_value": {
                "p2_test3": bool(haah_p2["test3"]),
                "p2_koszul_exact": bool(t4["koszul_exactness_checks"][0]["koszul_exact"]),
                "p2_L2_to_8_dim": [
                    r["dim_RL_mod_Ip"] for r in t2["direct_matrix_rank_checks"] if r["p"] == 2
                ],
            },
            "flagged": not haah2_ok,
            "flag_reason": None if haah2_ok else "Haah Z_2 exactness/fractal check failed.",
        }
    )

    # AUD-10 (unflagged check): Prior accepted submission #6619 6^k weight on Gromov (1,1) p=3
    w_ok = int(g11_p3_k4["weight_observed"]) == 6**4
    checked.append(
        {
            "id": "AUD-10",
            "source": "OpenRSI Physics Commons issue #6619 (Qian, accepted 2026-12-24)",
            "published_claim": "H_1^{3^k-1} for Gromov (1,1) at p=3 has 6^k occupied process sites.",
            "computed_value": {
                "k4_observed": int(g11_p3_k4["weight_observed"]),
                "k4_expected_6_pow_4": 6**4,
            },
            "flagged": not w_ok,
            "flag_reason": None if w_ok else "Weight mismatch.",
        }
    )

    manual_only = [
        {
            "id": "MAN-01",
            "source": "arXiv:1812.05104v1 (Gromov 2019, PRX 9, 031035), Sec. V.B, p. 16",
            "note": "Read rendered PDF page 16 verbatim: poses the three open questions (field-theory fractal criterion, TO criterion without comparing to commuting projectors, torus polynomial criterion).",
        },
        {
            "id": "MAN-02",
            "source": "arXiv:2406.19275v2 (Casasola et al. 2024, PRB 110, 195105), Sec. IX-X, pp. 33-34, 47-48",
            "note": "Read rendered PDF pages 5, 10-14, 33-34, 47-48: Higgsing fractal U(1) Eq. (9.1) to Z_2 yields the TD model; bulk+boundary anomaly sum 2N_c + 2(L^2 - N_c) = 2L^2.",
        },
        {
            "id": "MAN-03",
            "source": "arXiv:1204.1063v4 (Haah 2013, CMP 324, 351-399), Def. 10, Prop. 3.2, Prop. 5.1, Thm. 2",
            "note": "Extracted PDF text verified Def. 10 (fractal generators = zero-divisors on coker epsilon), Prop. 3.2 (Buchsbaum-Eisenbud exactness), and Thm. 2 (scale recursion).",
        },
        {
            "id": "MAN-04",
            "source": "arXiv:1805.04097v3 (Devakul, You, Burnell, Sondhi 2018)",
            "note": "PDF downloaded and metadata/title verified (Fractal Symmetric Phases of Matter); background context for fractal SPTs.",
        },
        {
            "id": "MAN-05",
            "source": "arXiv:2411.19350v2 (Glodkowski et al., rev. 20 Jan 2025)",
            "note": "PDF downloaded and metadata/title verified (Quadrupole gauge theory: anti-Higgs mechanism and elastic dual); 2025 multipole-condensation literature context.",
        },
        {
            "id": "MAN-06",
            "source": "arXiv:2507.15932v1 (Hinterbichler et al., 21 Jul 2025)",
            "note": "arXiv abstract page verified (A Partially Massless Superconductor); 2025 dipole-condensation Higgs context.",
        },
        {
            "id": "MAN-07",
            "source": "arXiv:2608.18961v1 (Canossa, 19 Aug 2026)",
            "note": "arXiv abstract page verified (Subsystem Symmetries and Fracton Models in Quantum Error Correction); 2026 subsystem-symmetry fracton context.",
        },
    ]

    n_flagged = sum(1 for c in checked if c["flagged"])
    require_true(len(checked) == 10 and n_flagged == 5, f"Unexpected audit counts: {len(checked)}, {n_flagged}")

    out = {
        "audit": "PC-1471_dynamic_primary_source_audit",
        "n_checked_by_calculation": len(checked),
        "n_flagged": n_flagged,
        "n_manual_reading_only": len(manual_only),
        "checked_by_calculation": checked,
        "manual_reading_only": manual_only,
    }
    write_canonical_json(root / "data" / "audit_report.json", out)
    print(f"AUDIT PASS: {len(checked)} calculated ({n_flagged} flagged), {len(manual_only)} manual-only.")


if __name__ == "__main__":
    main()
