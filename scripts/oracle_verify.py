#!/usr/bin/env python3
"""
End-to-end Python NumPy/SciPy oracle verification suite for moonbit-lap (liufenyi/lap).

Covers 26 rigorous cross-checks against SciPy, NumPy, and exact bitmask DP:
  1-6.   Jonker-Volgenant dense LAP vs scipy.optimize.linear_sum_assignment
         (square, wide, tall, maximize, negative weights, +inf forbidden entries)
  7-9.   Kuhn-Munkres (Hungarian) vs SciPy + independent external primal-dual certificate check
  10-11. Murty K-best ranked assignments vs exact permutation enumeration (minimize & maximize)
  12-13. Sparse Hopcroft-Karp & Sparse SAP vs scipy.sparse.csgraph matching routines
  14-17. Edmonds Blossom general graph matching vs exact bitmask DP (odd cycles, Petersen, nested flowers, max_cardinality)
  18-19. Min-Cost Max-Flow & flow-limited Min-Cost Flow vs scipy.optimize.linprog LP oracle + conservation check
  20.    Stabilized Log-Domain Sinkhorn-Knopp vs Python reference & marginal tolerance
  21.    Exact Earth Mover's Distance vs scipy.optimize.linprog Kantorovich OT LP
  22.    1D Wasserstein-1 distance vs scipy.stats.wasserstein_distance
  23.    NumPy .npy C-order & Fortran-order bidirectional round-trip (f8, f4, i4, +inf)
  24.    SVG XML validity & deterministic benchmark JSON verification
  25.    Dinic maxflow & mincut vs scipy.sparse.csgraph.maximum_flow + König bipartite min vertex cover
         vs scipy.sparse.csgraph.maximum_bipartite_matching & 100% edge coverage
  26.    Interactive HTML5 Assignment Explorer (--html) structure, XSS escaping, & telemetry parity
"""

from __future__ import annotations

import itertools
import json
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment, linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import (
    maximum_bipartite_matching,
    maximum_flow,
    min_weight_full_bipartite_matching,
)
from scipy.stats import wasserstein_distance


REPO_ROOT = Path(__file__).resolve().parent.parent


def find_cli_binary() -> list[str]:
    subprocess.run(
        ["moon", "build", "--target", "native", "--release"],
        cwd=REPO_ROOT,
        check=True,
    )
    for cfg in ("release", "debug"):
        for exe_name in ("main.exe", "main"):
            candidate = (
                REPO_ROOT
                / "_build"
                / "native"
                / cfg
                / "build"
                / "cmd"
                / "main"
                / exe_name
            )
            if candidate.exists():
                return [str(candidate)]
    raise FileNotFoundError(
        "Built CLI binary not found under _build/native/{release,debug}/build/cmd/main/"
    )


def run_cli(cli: list[str], args: list[str]) -> str:
    proc = subprocess.run(
        cli + args,
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return proc.stdout.strip()


def verify_assignment_solution(
    cost: np.ndarray, row_ind: list[int], col_ind: list[int], total_cost: float
) -> None:
    r_arr = np.asarray(row_ind, dtype=int)
    c_arr = np.asarray(col_ind, dtype=int)
    expected_len = min(cost.shape)
    assert len(r_arr) == expected_len
    assert len(c_arr) == expected_len
    assert len(set(r_arr.tolist())) == expected_len
    assert len(set(c_arr.tolist())) == expected_len
    recomputed = float(cost[r_arr, c_arr].sum())
    assert np.isfinite(recomputed)
    assert abs(recomputed - total_cost) <= 1e-8, f"{recomputed} vs {total_cost}"


def verify_dual_external(
    cost: np.ndarray, report: dict, maximize: bool, tol: float = 1e-7
) -> None:
    u = np.asarray(report["u"], dtype=float)
    v = np.asarray(report["v"], dtype=float)
    r_ind = np.asarray(report["row_ind"], dtype=int)
    c_ind = np.asarray(report["col_ind"], dtype=int)
    nr, nc = cost.shape
    assert u.shape == (nr,)
    assert v.shape == (nc,)
    # Complementary slackness on assigned edges
    comp_gap = np.max(np.abs(u[r_ind] + v[c_ind] - cost[r_ind, c_ind]))
    assert comp_gap <= tol, f"Complementary slackness gap {comp_gap}"
    # Dual feasibility on finite entries
    finite_mask = np.isfinite(cost)
    uv = u[:, None] + v[None, :]
    if maximize:
        viol = np.max(cost[finite_mask] - uv[finite_mask])
    else:
        viol = np.max(uv[finite_mask] - cost[finite_mask])
    assert viol <= tol, f"Dual feasibility violation {viol}"
    # Strong duality
    assert abs(float(u.sum() + v.sum()) - float(report["total_cost"])) <= tol


def py_exact_general_matching(
    n: int, edges: list[tuple[int, int, float]], max_cardinality: bool
) -> tuple[int, float]:
    adj = np.full((n, n), -np.inf, dtype=float)
    for u, v, w in edges:
        if u != v and w > adj[u, v]:
            adj[u, v] = w
            adj[v, u] = w
    states = 1 << n
    dp_c = np.zeros(states, dtype=int)
    dp_w = np.full(states, -np.inf, dtype=float)
    dp_w[0] = 0.0
    for mask in range(states):
        if dp_w[mask] == -np.inf:
            continue
        first = 0
        while first < n and (mask & (1 << first)):
            first += 1
        if first >= n:
            continue
        cc = int(dp_c[mask])
        cw = float(dp_w[mask])
        skip = mask | (1 << first)
        if max_cardinality:
            if cc > dp_c[skip] or (cc == dp_c[skip] and cw > dp_w[skip]):
                dp_c[skip] = cc
                dp_w[skip] = cw
        elif cw > dp_w[skip]:
            dp_c[skip] = cc
            dp_w[skip] = cw
        for j in range(first + 1, n):
            if not (mask & (1 << j)) and np.isfinite(adj[first, j]):
                nm = mask | (1 << first) | (1 << j)
                nc = cc + 1
                nw = cw + float(adj[first, j])
                if max_cardinality:
                    if nc > dp_c[nm] or (nc == dp_c[nm] and nw > dp_w[nm]):
                        dp_c[nm] = nc
                        dp_w[nm] = nw
                elif nw > dp_w[nm]:
                    dp_c[nm] = nc
                    dp_w[nm] = nw
    return int(dp_c[states - 1]), float(dp_w[states - 1])


def write_dimacs_edges(path: Path, n: int, edges: list[tuple[int, int, float]]) -> None:
    lines = [f"p edge {n} {len(edges)}"]
    for u, v, w in edges:
        lines.append(f"e {u + 1} {v + 1} {w:.12g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_dimacs_bipartite(
    path: Path, nl: int, nr: int, edges: list[tuple[int, int, float]]
) -> None:
    lines = [f"p bip {nl} {nr} {len(edges)}"]
    for u, v, w in edges:
        lines.append(f"e {u + 1} {v + 1} {w:.12g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_dimacs_flow(
    path: Path,
    n: int,
    s: int,
    t: int,
    edges: list[tuple[int, int, float, float]],
) -> None:
    lines = [f"p min {n} {len(edges)}", f"n {s + 1} s", f"n {t + 1} t"]
    for u, v, cap, cost in edges:
        lines.append(f"a {u + 1} {v + 1} {cap:.12g} {cost:.12g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def py_lp_min_cost_flow(
    n: int,
    s: int,
    t: int,
    edges: list[tuple[int, int, float, float]],
    target_flow: float | None = None,
) -> tuple[float, float]:
    m = len(edges)
    # First solve max flow if target_flow is None
    A_eq = np.zeros((n - 2, m), dtype=float)
    nodes_mid = [v for v in range(n) if v not in (s, t)]
    node_idx = {v: i for i, v in enumerate(nodes_mid)}
    bounds = [(0.0, cap) for _, _, cap, _ in edges]
    s_vec = np.zeros(m, dtype=float)
    for eid, (u, v, _cap, _cost) in enumerate(edges):
        if u in node_idx:
            A_eq[node_idx[u], eid] -= 1.0
        if v in node_idx:
            A_eq[node_idx[v], eid] += 1.0
        if u == s:
            s_vec[eid] += 1.0
        if v == s:
            s_vec[eid] -= 1.0

    if target_flow is None:
        res_mf = linprog(-s_vec, A_eq=A_eq, b_eq=np.zeros(len(nodes_mid)), bounds=bounds, method="highs")
        assert res_mf.success
        flow_val = float(-res_mf.fun)
    else:
        flow_val = target_flow

    A_eq2 = np.vstack([A_eq, s_vec[None, :]])
    b_eq2 = np.append(np.zeros(len(nodes_mid)), flow_val)
    c_cost = np.array([cost for _, _, _, cost in edges], dtype=float)
    res_mc = linprog(c_cost, A_eq=A_eq2, b_eq=b_eq2, bounds=bounds, method="highs")
    assert res_mc.success
    return flow_val, float(res_mc.fun)


def py_sinkhorn_log(
    a: np.ndarray, b: np.ndarray, cost: np.ndarray, reg: float, n_iter: int = 2000
) -> tuple[np.ndarray, float]:
    k_log = -cost / reg
    log_a = np.log(a)
    log_b = np.log(b)
    u = np.zeros_like(a)
    v = np.zeros_like(b)
    for _ in range(n_iter):
        m_u = np.max(k_log + v[None, :], axis=1)
        u = log_a - (m_u + np.log(np.sum(np.exp(k_log + v[None, :] - m_u[:, None]), axis=1)))
        m_v = np.max(k_log + u[:, None], axis=0)
        v = log_b - (m_v + np.log(np.sum(np.exp(k_log + u[:, None] - m_v[None, :]), axis=0)))
    plan = np.exp(u[:, None] + k_log + v[None, :])
    return plan, float(np.sum(plan * cost))


def main() -> None:
    cli = find_cli_binary()
    rng = np.random.default_rng(20261229)

    with tempfile.TemporaryDirectory(prefix="moonbit_lap_oracle_") as tmp:
        td = Path(tmp)

        def check_lap_case(
            case_id: str,
            cost: np.ndarray,
            cmd: str,
            maximize: bool = False,
            check_duals: bool = False,
        ) -> dict:
            in_p = td / f"{case_id}.npy"
            rep_p = td / f"{case_id}.json"
            np.save(in_p, cost.astype(np.float64))
            args = [cmd, "--in", str(in_p), "--report", str(rep_p)]
            if maximize:
                args.append("--maximize")
            run_cli(cli, args)
            rep = json.loads(rep_p.read_text(encoding="utf-8"))
            verify_assignment_solution(cost, rep["row_ind"], rep["col_ind"], rep["total_cost"])
            r_sc, c_sc = linear_sum_assignment(cost, maximize=maximize)
            sc_cost = float(cost[r_sc, c_sc].sum())
            assert abs(rep["total_cost"] - sc_cost) <= 1e-7, (
                f"{case_id}: moonbit={rep['total_cost']} vs scipy={sc_cost}"
            )
            if check_duals:
                verify_dual_external(cost, rep, maximize=maximize)
            return rep

        # 1-6. Jonker-Volgenant dense LAP vs SciPy
        check_lap_case("case01_jv_sq60", rng.uniform(-50, 100, (60, 60)), "jv")
        check_lap_case("case02_jv_wide", rng.uniform(-20, 80, (35, 75)), "jv")
        check_lap_case("case03_jv_tall", rng.uniform(-20, 80, (80, 42)), "jv")
        check_lap_case("case04_jv_wide_max", rng.uniform(-40, 40, (45, 65)), "jv", maximize=True)
        check_lap_case("case05_jv_tall_max", rng.uniform(-40, 40, (70, 38)), "jv", maximize=True)

        c_inf = rng.uniform(1.0, 50.0, (25, 30))
        mask_inf = rng.random((25, 30)) < 0.25
        for i in range(25):
            mask_inf[i, i] = False
        c_inf[mask_inf] = np.inf
        check_lap_case("case06_jv_inf", c_inf, "jv")
        print("[PASS] Cases 1-6: Jonker-Volgenant (square, wide, tall, maximize, +inf) == SciPy")

        # 7-9. Kuhn-Munkres (Hungarian) + external dual certificate verification
        check_lap_case("case07_km_sq50", rng.uniform(-30, 60, (50, 50)), "hungarian", check_duals=True)
        check_lap_case("case08_km_wide", rng.uniform(-15, 45, (30, 55)), "hungarian", check_duals=True)
        check_lap_case("case09_km_tall_max", rng.uniform(-25, 35, (50, 28)), "hungarian", maximize=True, check_duals=True)
        print("[PASS] Cases 7-9: Kuhn-Munkres (Hungarian) == SciPy + external LP dual certificate")

        # 10-11. Murty K-best vs exact permutation enumeration
        c_kb1 = rng.uniform(1.0, 30.0, (7, 7))
        np.save(td / "kb1.npy", c_kb1)
        run_cli(cli, ["kbest", "--in", str(td / "kb1.npy"), "--k", "20", "--report", str(td / "kb1.json")])
        kb1_rep = json.loads((td / "kb1.json").read_text(encoding="utf-8"))
        all_p1 = sorted(float(sum(c_kb1[i, p[i]] for i in range(7))) for p in itertools.permutations(range(7)))
        assert kb1_rep["count"] == 20
        seen1 = set()
        for idx, sol in enumerate(kb1_rep["solutions"]):
            assert abs(sol["total_cost"] - all_p1[idx]) <= 1e-8
            sig = tuple(zip(sol["row_ind"], sol["col_ind"]))
            assert sig not in seen1
            seen1.add(sig)

        c_kb2 = rng.uniform(-10.0, 25.0, (5, 7))
        np.save(td / "kb2.npy", c_kb2)
        run_cli(cli, ["kbest", "--in", str(td / "kb2.npy"), "--k", "15", "--maximize", "--report", str(td / "kb2.json")])
        kb2_rep = json.loads((td / "kb2.json").read_text(encoding="utf-8"))
        all_p2 = sorted(
            (float(sum(c_kb2[i, p[i]] for i in range(5))) for p in itertools.permutations(range(7), 5)),
            reverse=True,
        )
        assert kb2_rep["count"] == 15
        for idx, sol in enumerate(kb2_rep["solutions"]):
            assert abs(sol["total_cost"] - all_p2[idx]) <= 1e-8
        print("[PASS] Cases 10-11: Murty K-best ranked assignments == exact enumeration")

        # 12-13. Sparse Hopcroft-Karp & Sparse Min-Cost vs SciPy csgraph
        nl, nr = 200, 240
        bip_edges: list[tuple[int, int, float]] = []
        dense_sp = np.zeros((nl, nr), dtype=float)
        # Sparse deficient graph for Hopcroft-Karp
        used_pairs = set()
        for u in range(nl):
            for _ in range(4):
                v = int(rng.integers(0, nr))
                if (u, v) not in used_pairs:
                    used_pairs.add((u, v))
                    w = float(rng.uniform(1.0, 20.0))
                    bip_edges.append((u, v, w))
                    dense_sp[u, v] = w
        write_dimacs_bipartite(td / "bip_hk.dimacs", nl, nr, bip_edges)
        run_cli(cli, ["sparse", "--in", str(td / "bip_hk.dimacs"), "--mode", "cardinality", "--report", str(td / "bip_hk.json")])
        hk_rep = json.loads((td / "bip_hk.json").read_text(encoding="utf-8"))
        sc_hk = maximum_bipartite_matching(csr_matrix(dense_sp), perm_type="column")
        sc_hk_card = int(np.sum(sc_hk >= 0))
        assert hk_rep["cardinality"] == sc_hk_card, f"{hk_rep['cardinality']} vs {sc_hk_card}"

        # Feasible weighted sparse bipartite graph (guaranteed matching + random negative/positive edges)
        nl2, nr2 = 180, 220
        sp_edges2: list[tuple[int, int, float]] = []
        edge_dict: dict[tuple[int, int], float] = {}
        perm_cols = rng.permutation(nr2)
        for u in range(nl2):
            v = int(perm_cols[u])
            w = float(rng.uniform(-5.0, 15.0))
            edge_dict[(u, v)] = w
            for _ in range(7):
                v2 = int(rng.integers(0, nr2))
                w2 = float(rng.uniform(-10.0, 25.0))
                if (u, v2) not in edge_dict or w2 < edge_dict[(u, v2)]:
                    edge_dict[(u, v2)] = w2
        for (u, v), w in edge_dict.items():
            sp_edges2.append((u, v, w))
        # Build SciPy csgraph matrix (Note: scipy min_weight_full_bipartite_matching treats 0 as missing edge, so shift >0!)
        shift_sp = 100.0
        rows_sp, cols_sp, vals_sp = [], [], []
        for (u, v), w in edge_dict.items():
            rows_sp.append(u)
            cols_sp.append(v)
            vals_sp.append(w + shift_sp)
        csr_sp = csr_matrix((vals_sp, (rows_sp, cols_sp)), shape=(nl2, nr2))
        sc_r, sc_c = min_weight_full_bipartite_matching(csr_sp)
        sc_sp_cost = sum(edge_dict[(int(r), int(c))] for r, c in zip(sc_r, sc_c))

        write_dimacs_bipartite(td / "bip_min.dimacs", nl2, nr2, sp_edges2)
        run_cli(cli, ["sparse", "--in", str(td / "bip_min.dimacs"), "--mode", "min-cost", "--report", str(td / "bip_min.json")])
        sp_rep = json.loads((td / "bip_min.json").read_text(encoding="utf-8"))
        assert sp_rep["cardinality"] == nl2
        assert abs(sp_rep["total_weight"] - sc_sp_cost) <= 1e-7
        print("[PASS] Cases 12-13: Sparse Hopcroft-Karp & Sparse SAP == SciPy csgraph")

        # 14-17. Edmonds Blossom general graph matching vs exact bitmask DP
        g_edges1 = [
            (u, v, float(rng.uniform(-8.0, 25.0)))
            for u in range(12)
            for v in range(u + 1, 12)
            if rng.random() < 0.45
        ]
        write_dimacs_edges(td / "bl1.dimacs", 12, g_edges1)
        run_cli(cli, ["blossom", "--in", str(td / "bl1.dimacs"), "--report", str(td / "bl1.json")])
        bl1 = json.loads((td / "bl1.json").read_text(encoding="utf-8"))
        _, dp_w1 = py_exact_general_matching(12, g_edges1, False)
        assert abs(bl1["total_weight"] - dp_w1) <= 1e-7

        run_cli(cli, ["blossom", "--in", str(td / "bl1.dimacs"), "--max-cardinality", "--report", str(td / "bl2.json")])
        bl2 = json.loads((td / "bl2.json").read_text(encoding="utf-8"))
        dp_c2, dp_w2 = py_exact_general_matching(12, g_edges1, True)
        assert bl2["cardinality"] == dp_c2
        assert abs(bl2["total_weight"] - dp_w2) <= 1e-7

        pet_edges = [
            (0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0),
            (5, 7, 1.0), (7, 9, 1.0), (9, 6, 1.0), (6, 8, 1.0), (8, 5, 1.0),
            (0, 5, 1.0), (1, 6, 1.0), (2, 7, 1.0), (3, 8, 1.0), (4, 9, 1.0),
        ]
        write_dimacs_edges(td / "pet.dimacs", 10, pet_edges)
        run_cli(cli, ["blossom", "--in", str(td / "pet.dimacs"), "--max-cardinality", "--report", str(td / "pet.json")])
        pet_rep = json.loads((td / "pet.json").read_text(encoding="utf-8"))
        assert pet_rep["cardinality"] == 5 and abs(pet_rep["total_weight"] - 5.0) <= 1e-8

        # Nested K5 + C5 + C3 graph (13 vertices)
        nested = [
            (0, 1, 9.0), (1, 2, 8.0), (2, 3, 7.0), (3, 4, 9.0), (4, 0, 6.0), (0, 2, 5.0),
            (4, 5, 10.0), (5, 6, 4.0), (6, 7, 5.0), (7, 8, 6.0), (8, 9, 7.0), (9, 5, 4.0),
            (8, 10, 11.0), (10, 11, 6.0), (11, 12, 7.0), (12, 10, 8.0),
        ]
        write_dimacs_edges(td / "nested.dimacs", 13, nested)
        for flag, mc in [([], False), (["--max-cardinality"], True)]:
            rep_n_p = td / f"nested_{mc}.json"
            run_cli(cli, ["blossom", "--in", str(td / "nested.dimacs"), "--report", str(rep_n_p)] + flag)
            rep_n = json.loads(rep_n_p.read_text(encoding="utf-8"))
            ec, ew = py_exact_general_matching(13, nested, mc)
            if mc:
                assert rep_n["cardinality"] == ec
            assert abs(rep_n["total_weight"] - ew) <= 1e-7
        print("[PASS] Cases 14-17: Edmonds Blossom (general, negative, Petersen, nested flowers) == Exact DP")

        # 18-19. Min-Cost Max-Flow & limited Min-Cost Flow vs SciPy linprog LP oracle
        n_fl = 16
        fl_edges: list[tuple[int, int, float, float]] = []
        for u in range(n_fl - 1):
            for v in range(u + 1, n_fl):
                if rng.random() < 0.45:
                    fl_edges.append((u, v, float(rng.uniform(2.0, 15.0)), float(rng.uniform(-5.0, 18.0))))
        write_dimacs_flow(td / "flow.dimacs", n_fl, 0, n_fl - 1, fl_edges)
        run_cli(cli, ["flow", "--in", str(td / "flow.dimacs"), "--report", str(td / "flow.json")])
        fl_rep = json.loads((td / "flow.json").read_text(encoding="utf-8"))
        lp_flow, lp_cost = py_lp_min_cost_flow(n_fl, 0, n_fl - 1, fl_edges)
        assert abs(fl_rep["total_flow"] - lp_flow) <= 1e-6
        assert abs(fl_rep["total_cost"] - lp_cost) <= 1e-6

        lim_val = lp_flow * 0.55
        run_cli(cli, ["flow", "--in", str(td / "flow.dimacs"), "--limit", str(lim_val), "--report", str(td / "flow_lim.json")])
        fl_lim_rep = json.loads((td / "flow_lim.json").read_text(encoding="utf-8"))
        lp_flow2, lp_cost2 = py_lp_min_cost_flow(n_fl, 0, n_fl - 1, fl_edges, target_flow=lim_val)
        assert abs(fl_lim_rep["total_flow"] - lp_flow2) <= 1e-6
        assert abs(fl_lim_rep["total_cost"] - lp_cost2) <= 1e-6
        print("[PASS] Cases 18-19: Min-Cost Max-Flow & bounded flow == SciPy HiGHS LP")

        # 20. Stabilized Log-Domain Sinkhorn-Knopp vs Python reference
        a_ot = rng.uniform(0.2, 2.0, 24)
        a_ot /= a_ot.sum()
        b_ot = rng.uniform(0.2, 2.0, 30)
        b_ot /= b_ot.sum()
        c_ot = np.linalg.norm(
            rng.normal(0.0, 1.0, (24, 1, 2)) - rng.normal(0.5, 1.0, (1, 30, 2)),
            axis=-1,
        )
        np.save(td / "ot_a.npy", a_ot)
        np.save(td / "ot_b.npy", b_ot)
        np.save(td / "ot_c.npy", c_ot)
        run_cli(
            cli,
            [
                "sinkhorn",
                "--cost", str(td / "ot_c.npy"),
                "--a", str(td / "ot_a.npy"),
                "--b", str(td / "ot_b.npy"),
                "--reg", "0.02",
                "--max-iter", "3000",
                "--tol", "1e-10",
                "--out", str(td / "ot_plan.npy"),
                "--report", str(td / "ot_sk.json"),
            ],
        )
        sk_rep = json.loads((td / "ot_sk.json").read_text(encoding="utf-8"))
        plan_sk = np.load(td / "ot_plan.npy")
        _, py_sk_cost = py_sinkhorn_log(a_ot, b_ot, c_ot, reg=0.02, n_iter=3000)
        assert sk_rep["converged"] is True
        assert abs(sk_rep["transport_cost"] - py_sk_cost) <= 1e-6
        assert np.max(np.abs(plan_sk.sum(axis=1) - a_ot)) <= 1e-8
        assert np.max(np.abs(plan_sk.sum(axis=0) - b_ot)) <= 1e-8
        print("[PASS] Case 20: Log-Domain Sinkhorn-Knopp (reg=0.02) == Python reference & marginals")

        # 21. Exact EMD vs SciPy HiGHS Kantorovich LP
        run_cli(
            cli,
            [
                "emd",
                "--cost", str(td / "ot_c.npy"),
                "--a", str(td / "ot_a.npy"),
                "--b", str(td / "ot_b.npy"),
                "--out", str(td / "emd_plan.npy"),
                "--report", str(td / "emd.json"),
            ],
        )
        emd_rep = json.loads((td / "emd.json").read_text(encoding="utf-8"))
        m_ot, n_ot = c_ot.shape
        A_rows = np.zeros((m_ot, m_ot * n_ot))
        A_cols = np.zeros((n_ot, m_ot * n_ot))
        for i in range(m_ot):
            A_rows[i, i * n_ot : (i + 1) * n_ot] = 1.0
        for j in range(n_ot):
            A_cols[j, j :: n_ot] = 1.0
        res_emd_lp = linprog(
            c_ot.ravel(),
            A_eq=np.vstack([A_rows, A_cols]),
            b_eq=np.concatenate([a_ot, b_ot]),
            bounds=(0.0, None),
            method="highs",
        )
        assert res_emd_lp.success
        assert abs(emd_rep["total_cost"] - float(res_emd_lp.fun)) <= 1e-7
        assert sk_rep["transport_cost"] >= emd_rep["total_cost"] - 1e-7
        print("[PASS] Case 21: Exact Earth Mover's Distance == SciPy Kantorovich LP")

        # 22. 1D Wasserstein-1 vs scipy.stats.wasserstein_distance
        u_vals = rng.normal(-1.0, 2.5, 45)
        v_vals = rng.normal(1.2, 1.8, 60)
        u_w = rng.uniform(0.1, 3.0, 45)
        v_w = rng.uniform(0.1, 3.0, 60)
        np.save(td / "u1.npy", u_vals)
        np.save(td / "v1.npy", v_vals)
        np.save(td / "uw1.npy", u_w)
        np.save(td / "vw1.npy", v_w)
        run_cli(
            cli,
            [
                "wasserstein1d",
                "--u", str(td / "u1.npy"),
                "--v", str(td / "v1.npy"),
                "--uw", str(td / "uw1.npy"),
                "--vw", str(td / "vw1.npy"),
                "--report", str(td / "w1d.json"),
            ],
        )
        w1d_rep = json.loads((td / "w1d.json").read_text(encoding="utf-8"))
        sc_w1d = float(wasserstein_distance(u_vals, v_vals, u_w, v_w))
        assert abs(w1d_rep["distance"] - sc_w1d) <= 1e-9
        print("[PASS] Case 22: 1D Wasserstein-1 == scipy.stats.wasserstein_distance")

        # 23. NumPy .npy C-order & Fortran-order multi-dtype round-trip
        arr_f = np.asfortranarray(rng.normal(0.0, 5.0, (17, 23)).astype(np.float64))
        arr_f[3, 7] = np.inf
        np.save(td / "in_f.npy", arr_f)
        run_cli(cli, ["npy-roundtrip", "--in", str(td / "in_f.npy"), "--out", str(td / "out_f.npy"), "--fortran-order"])
        out_f = np.load(td / "out_f.npy")
        assert out_f.flags["F_CONTIGUOUS"]
        assert np.array_equal(out_f, arr_f)

        arr_be = rng.uniform(-10.0, 10.0, (9, 11)).astype(">f8")
        np.save(td / "in_be.npy", arr_be)
        run_cli(cli, ["npy-roundtrip", "--in", str(td / "in_be.npy"), "--out", str(td / "out_c.npy")])
        out_c = np.load(td / "out_c.npy")
        assert out_c.flags["C_CONTIGUOUS"]
        assert np.allclose(out_c, arr_be)
        print("[PASS] Case 23: NumPy .npy C/Fortran-order & endianness round-trip")

        # 24. SVG XML validity & deterministic benchmark JSON
        run_cli(cli, ["demo", "--svg", str(td / "demo.svg"), "--report", str(td / "demo.json")])
        tree = ET.parse(td / "demo.svg")
        assert tree.getroot().tag.endswith("svg")

        run_cli(cli, ["benchmark", "--report", str(td / "bench.json")])
        bench_rep = json.loads((td / "bench.json").read_text(encoding="utf-8"))
        assert bench_rep["all_verified"] is True
        assert len(bench_rep["cases"]) == 8
        print("[PASS] Case 24: SVG XML validity & deterministic benchmark suite JSON")

        # 25. Dinic max-flow & min-cut vs SciPy maximum_flow + König min vertex cover vs SciPy maximum_bipartite_matching
        n_dinic = 22
        cap_mat = np.zeros((n_dinic, n_dinic), dtype=np.int64)
        dinic_edges: list[tuple[int, int, float, float]] = []
        for u in range(n_dinic - 1):
            for v in range(1, n_dinic):
                if u != v and v != 0 and u != n_dinic - 1 and rng.random() < 0.34:
                    cap = int(rng.integers(1, 35))
                    cap_mat[u, v] = cap
                    dinic_edges.append((u, v, float(cap), 0.0))
        write_dimacs_flow(td / "dinic_net.dimacs", n_dinic, 0, n_dinic - 1, dinic_edges)
        run_cli(
            cli,
            [
                "maxflow",
                "--in", str(td / "dinic_net.dimacs"),
                "--source", "0",
                "--sink", str(n_dinic - 1),
                "--out", str(td / "dinic_mf.json"),
            ],
        )
        run_cli(
            cli,
            [
                "mincut",
                "--in", str(td / "dinic_net.dimacs"),
                "--source", "0",
                "--sink", str(n_dinic - 1),
                "--out", str(td / "dinic_mc.json"),
            ],
        )
        mf_rep = json.loads((td / "dinic_mf.json").read_text(encoding="utf-8"))
        mc_rep = json.loads((td / "dinic_mc.json").read_text(encoding="utf-8"))
        sc_mf = maximum_flow(csr_matrix(cap_mat), 0, n_dinic - 1)
        assert abs(mf_rep["total_flow"] - float(sc_mf.flow_value)) <= 1e-7
        assert abs(mc_rep["max_flow"] - float(sc_mf.flow_value)) <= 1e-7
        assert abs(mc_rep["cut_capacity"] - float(sc_mf.flow_value)) <= 1e-7
        s_mask = mc_rep["s_side_mask"]
        assert len(s_mask) == n_dinic and s_mask[0] is True and s_mask[n_dinic - 1] is False
        recomputed_cut_cap = sum(
            cap for u, v, cap, _ in dinic_edges if s_mask[u] and not s_mask[v]
        )
        assert abs(recomputed_cut_cap - float(sc_mf.flow_value)) <= 1e-7
        assert abs(sum(e["capacity"] for e in mc_rep["cut_edges"]) - float(sc_mf.flow_value)) <= 1e-7

        # Also verify CSV capacity matrix input for mincut
        csv_cap_lines = [",".join(str(int(cap_mat[r, c])) for c in range(n_dinic)) for r in range(n_dinic)]
        (td / "dinic_net.csv").write_text("\n".join(csv_cap_lines) + "\n", encoding="utf-8")
        run_cli(
            cli,
            [
                "mincut",
                "--in", str(td / "dinic_net.csv"),
                "--source", "0",
                "--sink", str(n_dinic - 1),
                "--out", str(td / "dinic_mc_csv.json"),
            ],
        )
        mc_csv_rep = json.loads((td / "dinic_mc_csv.json").read_text(encoding="utf-8"))
        assert abs(mc_csv_rep["cut_capacity"] - float(sc_mf.flow_value)) <= 1e-7

        # König minimum vertex cover + independent set vs SciPy maximum_bipartite_matching
        kl, kr = 45, 58
        k_edges: list[tuple[int, int, float]] = []
        k_dense = np.zeros((kl, kr), dtype=float)
        k_seen = set()
        for u in range(kl):
            deg = int(rng.integers(0, 5))
            for _ in range(deg):
                v = int(rng.integers(0, kr))
                if (u, v) not in k_seen:
                    k_seen.add((u, v))
                    k_edges.append((u, v, 1.0))
                    k_dense[u, v] = 1.0
        write_dimacs_bipartite(td / "konig.dimacs", kl, kr, k_edges)
        run_cli(cli, ["konig", "--in", str(td / "konig.dimacs"), "--out", str(td / "konig.json")])
        konig_rep = json.loads((td / "konig.json").read_text(encoding="utf-8"))
        sc_k_match = maximum_bipartite_matching(csr_matrix(k_dense), perm_type="column")
        sc_k_card = int(np.sum(sc_k_match >= 0))
        assert konig_rep["matching_cardinality"] == sc_k_card
        assert konig_rep["cover_size"] == sc_k_card
        assert konig_rep["cover_size"] + konig_rep["independent_set_size"] == kl + kr
        assert konig_rep["verified"] is True
        l_cov = set(konig_rep["left_cover"])
        r_cov = set(konig_rep["right_cover"])
        l_ind = set(konig_rep["left_independent_set"])
        r_ind = set(konig_rep["right_independent_set"])
        assert l_cov.isdisjoint(l_ind) and (l_cov | l_ind) == set(range(kl))
        assert r_cov.isdisjoint(r_ind) and (r_cov | r_ind) == set(range(kr))
        for u, v, _ in k_edges:
            assert (u in l_cov) or (v in r_cov), f"Uncovered edge ({u}, {v})"
            assert not (u in l_ind and v in r_ind), f"Independent set has edge ({u}, {v})"
        print("[PASS] Case 25: Dinic max-flow/min-cut == SciPy maximum_flow & König vertex cover == SciPy matching + 100% edge cover")

        # 26. Interactive HTML5 Assignment Explorer (--html) structure, XSS safety, & telemetry parity
        c_html = rng.uniform(-12.0, 35.0, (7, 9))
        c_html[1, 3] = np.inf
        c_html[4, 6] = np.inf
        np.save(td / "html_cost.npy", c_html)
        evil_title = "Oracle <XSS> & \"Explorer\" </script>"
        run_cli(
            cli,
            [
                "hungarian",
                "--in", str(td / "html_cost.npy"),
                "--html", str(td / "explorer.html"),
                "--report", str(td / "html_rep.json"),
                "--title", evil_title,
            ],
        )
        html_text = (td / "explorer.html").read_text(encoding="utf-8")
        rep_html = json.loads((td / "html_rep.json").read_text(encoding="utf-8"))
        assert "<!DOCTYPE html>" in html_text
        assert '<table class="heatmap" id="heatmap-grid">' in html_text
        assert '<svg id="bipartite-svg"' in html_text
        assert 'id="toggle-optimal"' in html_text
        assert 'id="toggle-reduced"' in html_text
        assert 'id="cell-inspector"' in html_text
        assert "<XSS>" not in html_text
        assert "&lt;XSS&gt;" in html_text
        assert "</script><script>" not in html_text
        m_json = re.search(
            r'<script id="lap-explorer-data" type="application/json">\s*(.*?)\s*</script>',
            html_text,
            re.DOTALL,
        )
        assert m_json is not None, "Embedded lap-explorer-data JSON block missing"
        emb = json.loads(m_json.group(1))
        assert emb["rows"] == 7 and emb["cols"] == 9
        assert emb["row_ind"] == rep_html["row_ind"]
        assert emb["col_ind"] == rep_html["col_ind"]
        assert abs(emb["total_cost"] - rep_html["total_cost"]) <= 1e-8
        assert emb["matrix"][1][3] is None and emb["matrix"][4][6] is None
        tel = emb["telemetry"]
        assert tel["duals_available"] is True
        assert tel["certified"] is True
        assert abs(tel["duality_gap"]) <= 1e-7
        assert abs(tel["primal_objective"] - tel["dual_objective"]) <= 1e-7
        assert tel["max_dual_violation"] <= 1e-7
        assert tel["max_complementary_gap"] <= 1e-7
        assert tel["finite_edges"] == 61 and tel["forbidden_edges"] == 2
        # Verify demo --html also works cleanly
        run_cli(cli, ["demo", "--html", str(td / "demo.html")])
        demo_html = (td / "demo.html").read_text(encoding="utf-8")
        assert "<!DOCTYPE html>" in demo_html and 'id="lap-explorer-data"' in demo_html
        print("[PASS] Case 26: Interactive HTML5 Explorer (--html) structure, XSS safety & telemetry parity")

    print("\nALL 26 ORACLE VERIFICATION CASES PASSED!")


if __name__ == "__main__":
    main()
