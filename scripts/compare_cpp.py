"""Compare independent ISO C++17 cross-check output against SymPy/FLINT/Arb results."""

from __future__ import annotations

import json
from pathlib import Path

from _guard import enforce_no_optimize, require_true, write_canonical_json


def main() -> None:
    enforce_no_optimize()
    root = Path(__file__).resolve().parent.parent
    cpp = json.loads((root / "data" / "cpp_crosscheck.json").read_text(encoding="utf-8"))
    t2 = json.loads((root / "data" / "results_t2.json").read_text(encoding="utf-8"))
    t3 = json.loads((root / "data" / "results_t3.json").read_text(encoding="utf-8"))
    t4 = json.loads((root / "data" / "results_t4.json").read_text(encoding="utf-8"))
    t5 = json.loads((root / "data" / "results_t5.json").read_text(encoding="utf-8"))

    # 1. Cofactor booleans
    require_true(bool(cpp["cofactor_haah_p3_zero"]), "C++ Haah p=3 cofactor failed")
    require_true(bool(cpp["cofactor_bb_p13_zero"]), "C++ BB p=13 cofactor failed")

    # 2. Poly weights (23 cases)
    py_weights: dict[str, int] = {}
    for r in t5["trinomial_explicit_poly_checks"]:
        py_weights[f"{r['model']}_p{r['p']}_k{r['k']}"] = int(r["weight_observed"])
    for r in t5["tetrahedral_explicit_poly_checks"]:
        py_weights[f"{r['model']}_p{r['p']}_k{r['k']}"] = int(r["weight_observed"])

    n_poly = 0
    for rc in cpp["poly_weight_checks"]:
        name = rc["name"]
        require_true(bool(rc["target_ok"]), f"C++ target failed for {name}")
        require_true(int(rc["weight_obs"]) == int(rc["weight_exp"]), f"C++ weight exp failed for {name}")
        require_true(name in py_weights and py_weights[name] == int(rc["weight_obs"]), f"C++ vs Py mismatch {name}")
        n_poly += 1

    # 3. TD nullities (21 cases)
    py_td = {(r["Lx"], r["Ly"]): int(r["nullity_transfer_matrix"]) for r in t4["td_transfer_matrix_checks"]}
    n_td = 0
    for rc in cpp["td_nullities_f2"]:
        key = (int(rc["Lx"]), int(rc["Ly"]))
        require_true(key in py_td and py_td[key] == int(rc["nullity"]), f"TD mismatch {key}")
        require_true(2 * int(rc["nullity"]) == int(rc["log2_GSD"]), f"TD log2_GSD mismatch {key}")
        n_td += 1

    # 4. 3D torus dims
    py_t3d: dict[tuple[str, int, int], int] = {}
    for r in t2["direct_matrix_rank_checks"]:
        py_t3d[("U1_Haah", int(r["p"]), int(r["L"]))] = int(r["dim_RL_mod_Ip"])
    for r in t3["bb12_direct_torus_checks"]:
        py_t3d[("BB_Eq12", int(r["p"]), int(r["L"]))] = int(r["dim_RL_mod_Ip"])

    n_t3d = 0
    for rc in cpp["torus_3d_dims"]:
        key = (rc["model"], int(rc["p"]), int(rc["L"]))
        require_true(key in py_t3d and py_t3d[key] == int(rc["dim"]), f"3D torus mismatch {key}: {rc['dim']} vs {py_t3d.get(key)}")
        n_t3d += 1

    # 5. Fractal dimension long double vs 80-dps Arb
    max_df_err = 0.0
    for row in t5["dimension_table"]:
        p = str(row["p"])
        c = cpp["df_long_double"][p]
        e_tri = abs(float(c["tri"]) - float(row["d_f_trinomial_mid"]))
        e_tet = abs(float(c["tet"]) - float(row["d_f_tet_mid"]))
        max_df_err = max(max_df_err, e_tri, e_tet)
    require_true(max_df_err < 1e-14, f"Fractal dim C++ vs Arb diff too large: {max_df_err}")

    summary = {
        "crosscheck": "ISO_Cpp17_vs_SymPy_FLINT_Arb",
        "cofactors_exact_match": True,
        "poly_weight_cases_matched": n_poly,
        "td_nullity_cases_matched": n_td,
        "torus_3d_cases_matched": n_t3d,
        "max_df_abs_diff_arb_vs_cpp": max_df_err,
        "status": "PASS",
    }
    write_canonical_json(root / "data" / "crosscheck_summary.json", summary)
    print(
        f"COMPARE PASS: cofactors=2/2, poly={n_poly}/{n_poly}, TD={n_td}/{n_td}, "
        f"torus3D={n_t3d}/{n_t3d}, max_df_diff={max_df_err:.2e}"
    )


if __name__ == "__main__":
    main()
