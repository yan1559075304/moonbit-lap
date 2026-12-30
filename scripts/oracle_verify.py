#!/usr/bin/env python3
"""
Large-scale randomized Python NumPy/SciPy oracle verification suite for moonbit-lap (yan1559075304/lap).

Runs 550+ cross-checks in parallel using the compiled native release CLI against
SciPy, NumPy, and exact DP/enumeration references:
  1. 120+ random dense LAP across all 4 solvers (jv, hungarian, sparse, flow)
     and 1e-9 / 1.0 / 1e9 scales vs scipy.optimize.linear_sum_assignment + LP duals
  2. 100+ random exact EMD (including 1e-9, 1e6, 1e9 scales + 3x3 hang reproducer)
     vs scipy.optimize.linprog (HiGHS)
  3. 100+ random Dinic maxflow & mincut (including 1e9 fractional capacities +
     20,000-node chain) vs scipy.sparse.csgraph.maximum_flow
  4. 100 random Murty K-best assignments vs exact permutation enumeration
  5. 100 random Edmonds Blossom general matchings (both max-weight and max-cardinality)
     vs exact bitmask DP
  6. Sparse Hopcroft-Karp & Sparse SAP, Konig min vertex cover, Log-domain Sinkhorn,
     1D Wasserstein-1, NumPy .npy C/Fortran round-trips, and benchmark JSON
  7. CLI error-handling checks confirming exit code 1 and zero PanicError output
"""

from __future__ import annotations

import itertools
import json
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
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
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"CLI failed (rc={proc.returncode}): {args}\nstdout={proc.stdout}\nstderr={proc.stderr}"
        )
    return proc.stdout.strip()


def verify_assignment_solution(
    cost: np.ndarray,
    row_ind: list[int],
    col_ind: list[int],
    total_cost: float,
    tol: float,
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
    assert abs(recomputed - total_cost) <= tol, f"{recomputed} vs {total_cost}"


def verify_dual_external(
    cost: np.ndarray, report: dict, maximize: bool, tol: float
) -> None:
    u = np.asarray(report["u"], dtype=float)
    v = np.asarray(report["v"], dtype=float)
    r_ind = np.asarray(report["row_ind"], dtype=int)
    c_ind = np.asarray(report["col_ind"], dtype=int)
    nr, nc = cost.shape
    assert u.shape == (nr,)
    assert v.shape == (nc,)
    comp_gap = float(np.max(np.abs(u[r_ind] + v[c_ind] - cost[r_ind, c_ind])))
    assert comp_gap <= tol, f"Complementary slackness gap {comp_gap} > {tol}"
    finite_mask = np.isfinite(cost)
    uv = u[:, None] + v[None, :]
    if maximize:
        viol = float(np.max(cost[finite_mask] - uv[finite_mask]))
    else:
        viol = float(np.max(uv[finite_mask] - cost[finite_mask]))
    assert viol <= tol, f"Dual feasibility violation {viol} > {tol}"
    if nr < nc:
        matched_cols = set(r for r in c_ind.tolist())
        sign_viol = float(np.max(-v if maximize else v))
        assert sign_viol <= tol, f"Wide matrix column dual sign violation {sign_viol} > {tol}"
        for c in range(nc):
            if c not in matched_cols:
                assert abs(float(v[c])) <= tol, f"Unmatched column {c} dual slack {v[c]} != 0"
    elif nr > nc:
        matched_rows = set(r for r in r_ind.tolist())
        sign_viol = float(np.max(-u if maximize else u))
        assert sign_viol <= tol, f"Tall matrix row dual sign violation {sign_viol} > {tol}"
        for r in range(nr):
            if r not in matched_rows:
                assert abs(float(u[r])) <= tol, f"Unmatched row {r} dual slack {u[r]} != 0"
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
        lines.append(f"e {u + 1} {v + 1} {w:.17g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_dimacs_bipartite(
    path: Path, nl: int, nr: int, edges: list[tuple[int, int, float]]
) -> None:
    lines = [f"p bip {nl} {nr} {len(edges)}"]
    for u, v, w in edges:
        lines.append(f"e {u + 1} {v + 1} {w:.17g}")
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
        lines.append(f"a {u + 1} {v + 1} {cap:.17g} {cost:.17g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def py_lp_min_cost_flow(
    n: int,
    s: int,
    t: int,
    edges: list[tuple[int, int, float, float]],
    target_flow: float | None = None,
) -> tuple[float, float]:
    m = len(edges)
    nodes_mid = [v for v in range(n) if v not in (s, t)]
    A_eq = np.zeros((len(nodes_mid), m), dtype=float)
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
    a: np.ndarray, b: np.ndarray, cost: np.ndarray, reg: float, n_iter: int = 3000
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


def run_lap_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    solvers = ["jv", "hungarian", "sparse", "flow"]
    scales = [1e-9, 1.0, 1e9]
    specs: list[tuple[int, np.ndarray, str, bool, float]] = []
    for idx in range(120):
        solver = solvers[idx % len(solvers)]
        scale = scales[(idx // len(solvers)) % len(scales)]
        nr = int(rng.integers(3, 14))
        nc = int(rng.integers(3, 14))
        maximize = (idx % 2 == 1)
        cost = rng.uniform(-25.0, 40.0, (nr, nc)) * scale
        if idx % 5 == 0 and min(nr, nc) >= 3:
            # Inject forbidden entries while guaranteeing at least one diagonal matching
            forbid = rng.random((nr, nc)) < 0.25
            k_min = min(nr, nc)
            perm = rng.permutation(max(nr, nc))
            for k in range(k_min):
                if nr <= nc:
                    forbid[k, perm[k]] = False
                else:
                    forbid[perm[k], k] = False
            cost[forbid] = -np.inf if maximize else np.inf
        specs.append((idx, cost, solver, maximize, scale))

    def check_one(item: tuple[int, np.ndarray, str, bool, float]) -> None:
        idx, cost, solver, maximize, scale = item
        in_p = td / f"lap_{idx}.npy"
        rep_p = td / f"lap_{idx}.json"
        np.save(in_p, cost.astype(np.float64))
        args = ["lap", "--solver", solver, "--in", str(in_p), "--report", str(rep_p)]
        if maximize:
            args.append("--maximize")
        run_cli(cli, args)
        rep = json.loads(rep_p.read_text(encoding="utf-8"))
        tol = max(1e-7 * scale * max(cost.shape), 1e-16)
        verify_assignment_solution(cost, rep["row_ind"], rep["col_ind"], rep["total_cost"], tol=tol)
        r_sc, c_sc = linear_sum_assignment(cost, maximize=maximize)
        sc_cost = float(cost[r_sc, c_sc].sum())
        assert abs(rep["total_cost"] - sc_cost) <= tol, (
            f"lap_{idx} ({solver}, scale={scale}): moonbit={rep['total_cost']} vs scipy={sc_cost}"
        )
        if solver in ("jv", "hungarian"):
            dual_tol = max(1e-7, 1e-8 * scale * max(cost.shape))
            verify_dual_external(cost, rep, maximize=maximize, tol=dual_tol)

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_one, specs))
    return len(specs)


def run_emd_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    specs: list[tuple[int, np.ndarray, np.ndarray, np.ndarray, float]] = []
    # Case 0: exact 3x3 hang reproducer
    c_hang = np.array(
        [
            [182738.1, 176559.6, 13054.1],
            [109421.7, 166997.6, 16886.4],
            [76363.0, 101739.4, 65109.1],
        ],
        dtype=np.float64,
    )
    specs.append((0, np.array([7.0, 9.0, 4.0]), np.array([8.0, 2.0, 5.0]), c_hang, 1e6))

    scales = [1e-9, 1.0, 1e6, 1e9]
    for idx in range(1, 105):
        scale = scales[idx % len(scales)]
        m = int(rng.integers(2, 9))
        n = int(rng.integers(2, 9))
        a = rng.uniform(0.5, 10.0, m)
        b = rng.uniform(0.5, 10.0, n)
        c = rng.uniform(0.1, 50.0, (m, n)) * scale
        specs.append((idx, a, b, c, scale))

    def check_one(item: tuple[int, np.ndarray, np.ndarray, np.ndarray, float]) -> None:
        idx, a, b, c, scale = item
        ap = td / f"emd_a_{idx}.npy"
        bp = td / f"emd_b_{idx}.npy"
        cp = td / f"emd_c_{idx}.npy"
        rp = td / f"emd_r_{idx}.json"
        np.save(ap, a.astype(np.float64))
        np.save(bp, b.astype(np.float64))
        np.save(cp, c.astype(np.float64))
        run_cli(cli, ["emd", "--cost", str(cp), "--a", str(ap), "--b", str(bp), "--report", str(rp)])
        rep = json.loads(rp.read_text(encoding="utf-8"))
        an = a / a.sum()
        bn = b / b.sum()
        m_ot, n_ot = c.shape
        A_rows = np.zeros((m_ot, m_ot * n_ot))
        A_cols = np.zeros((n_ot, m_ot * n_ot))
        for i in range(m_ot):
            A_rows[i, i * n_ot : (i + 1) * n_ot] = 1.0
        for j in range(n_ot):
            A_cols[j, j :: n_ot] = 1.0
        # Normalize cost by scale for HiGHS LP because HiGHS uses fixed 1e-7 dual tolerance
        res_lp = linprog(
            (c / scale).ravel(),
            A_eq=np.vstack([A_rows, A_cols]),
            b_eq=np.concatenate([an, bn]),
            bounds=(0.0, None),
            method="highs",
        )
        assert res_lp.success
        lp_cost = float(res_lp.fun) * scale
        tol = max(1e-6 * scale * max(m_ot, n_ot), 1e-16)
        assert abs(rep["total_cost"] - lp_cost) <= tol, (
            f"emd_{idx} (scale={scale}): moonbit={rep['total_cost']} vs highs={lp_cost}"
        )
        assert abs(rep["total_mass"] - 1.0) <= 1e-9

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_one, specs))
    return len(specs)


def run_maxflow_mincut_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    # 100 random integer/scaled networks vs scipy.sparse.csgraph.maximum_flow
    specs: list[tuple[int, int, list[tuple[int, int, float, float]], np.ndarray]] = []
    for idx in range(100):
        n = int(rng.integers(6, 18))
        cap_mat = np.zeros((n, n), dtype=np.int64)
        edges: list[tuple[int, int, float, float]] = []
        for u in range(n - 1):
            for v in range(1, n):
                if u != v and v != 0 and u != n - 1 and rng.random() < 0.38:
                    cap = int(rng.integers(1, 5000))
                    cap_mat[u, v] = cap
                    edges.append((u, v, float(cap), 0.0))
        specs.append((idx, n, edges, cap_mat))

    def check_one(item: tuple[int, int, list[tuple[int, int, float, float]], np.ndarray]) -> None:
        idx, n, edges, cap_mat = item
        dp = td / f"mf_{idx}.dimacs"
        mfp = td / f"mf_{idx}.json"
        mcp = td / f"mc_{idx}.json"
        write_dimacs_flow(dp, n, 0, n - 1, edges)
        run_cli(cli, ["maxflow", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--out", str(mfp)])
        run_cli(cli, ["mincut", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--out", str(mcp)])
        mf_rep = json.loads(mfp.read_text(encoding="utf-8"))
        mc_rep = json.loads(mcp.read_text(encoding="utf-8"))
        sc_mf = float(maximum_flow(csr_matrix(cap_mat), 0, n - 1).flow_value)
        assert abs(mf_rep["total_flow"] - sc_mf) <= 1e-6
        assert abs(mc_rep["max_flow"] - sc_mf) <= 1e-6
        assert abs(mc_rep["cut_capacity"] - sc_mf) <= 1e-6
        s_mask = mc_rep["s_side_mask"]
        assert s_mask[0] is True and s_mask[n - 1] is False
        recomputed_cut = sum(cap for u, v, cap, _ in edges if s_mask[u] and not s_mask[v])
        assert abs(recomputed_cut - sc_mf) <= 1e-6

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_one, specs))

    # Extra case 1: 1e9 fractional capacities (scaled integer check vs SciPy int64)
    frac_edges = [
        (0, 1, 1.0e9 + 0.125, 0.0),
        (0, 2, 1.0e9 + 0.25, 0.0),
        (1, 3, 1.0e9 + 0.125, 0.0),
        (2, 3, 1.0e9 + 0.25, 0.0),
        (1, 2, 0.5, 0.0),
    ]
    write_dimacs_flow(td / "mf_1e9.dimacs", 4, 0, 3, frac_edges)
    run_cli(cli, ["maxflow", "--in", str(td / "mf_1e9.dimacs"), "--source", "0", "--sink", "3", "--out", str(td / "mf_1e9.json")])
    run_cli(cli, ["mincut", "--in", str(td / "mf_1e9.dimacs"), "--source", "0", "--sink", "3", "--out", str(td / "mc_1e9.json")])
    mf_1e9 = json.loads((td / "mf_1e9.json").read_text(encoding="utf-8"))
    mc_1e9 = json.loads((td / "mc_1e9.json").read_text(encoding="utf-8"))
    assert abs(mf_1e9["total_flow"] - (2.0e9 + 0.375)) <= 1e-3
    assert abs(mc_1e9["cut_capacity"] - (2.0e9 + 0.375)) <= 1e-3

    # Extra case 2: 20,000-node chain maxflow + mincut vs SciPy maximum_flow
    n_chain = 20000
    lines = [f"p min {n_chain} {n_chain - 1}", "n 1 s", f"n {n_chain} t"]
    rows_c = np.arange(n_chain - 1, dtype=np.int32)
    cols_c = rows_c + 1
    caps_c = np.full(n_chain - 1, 100, dtype=np.int64)
    caps_c[12345] = 37
    for u, v, cap in zip(rows_c, cols_c, caps_c):
        lines.append(f"a {int(u) + 1} {int(v) + 1} {int(cap)} 0")
    (td / "chain_20k.dimacs").write_text("\n".join(lines) + "\n", encoding="utf-8")
    run_cli(cli, ["maxflow", "--in", str(td / "chain_20k.dimacs"), "--source", "0", "--sink", str(n_chain - 1), "--out", str(td / "chain_mf.json")])
    run_cli(cli, ["mincut", "--in", str(td / "chain_20k.dimacs"), "--source", "0", "--sink", str(n_chain - 1), "--out", str(td / "chain_mc.json")])
    chain_mf = json.loads((td / "chain_mf.json").read_text(encoding="utf-8"))
    chain_mc = json.loads((td / "chain_mc.json").read_text(encoding="utf-8"))
    sc_chain = float(maximum_flow(csr_matrix((caps_c, (rows_c, cols_c)), shape=(n_chain, n_chain)), 0, n_chain - 1).flow_value)
    assert abs(chain_mf["total_flow"] - sc_chain) <= 1e-6
    assert abs(chain_mc["cut_capacity"] - sc_chain) <= 1e-6

    return len(specs) + 2


def run_kbest_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    specs: list[tuple[int, np.ndarray, int, bool]] = []
    for idx in range(100):
        nr = int(rng.integers(4, 7))
        nc = int(rng.integers(nr, 8))
        maximize = (idx % 2 == 1)
        cost = rng.uniform(-15.0, 30.0, (nr, nc))
        k = int(rng.integers(5, 16))
        specs.append((idx, cost, k, maximize))

    def check_one(item: tuple[int, np.ndarray, int, bool]) -> None:
        idx, cost, k, maximize = item
        in_p = td / f"kb_{idx}.npy"
        rep_p = td / f"kb_{idx}.json"
        np.save(in_p, cost.astype(np.float64))
        args = ["kbest", "--in", str(in_p), "--k", str(k), "--report", str(rep_p)]
        if maximize:
            args.append("--maximize")
        run_cli(cli, args)
        rep = json.loads(rep_p.read_text(encoding="utf-8"))
        nr, nc = cost.shape
        all_p = sorted(
            (float(sum(cost[i, p[i]] for i in range(nr))) for p in itertools.permutations(range(nc), nr)),
            reverse=maximize,
        )
        expected_cnt = min(k, len(all_p))
        assert rep["count"] == expected_cnt
        seen = set()
        for rank, sol in enumerate(rep["solutions"]):
            assert abs(sol["total_cost"] - all_p[rank]) <= 1e-8
            sig = tuple(zip(sol["row_ind"], sol["col_ind"]))
            assert sig not in seen
            seen.add(sig)

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_one, specs))
    return len(specs)


def run_blossom_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    specs: list[tuple[int, int, list[tuple[int, int, float]], bool]] = []
    for idx in range(100):
        n = int(rng.integers(5, 12))
        max_card = (idx % 2 == 1)
        edges = [
            (u, v, float(rng.uniform(-10.0, 25.0)))
            for u in range(n)
            for v in range(u + 1, n)
            if rng.random() < 0.45
        ]
        specs.append((idx, n, edges, max_card))

    def check_one(item: tuple[int, int, list[tuple[int, int, float]], bool]) -> None:
        idx, n, edges, max_card = item
        dp_c, dp_w = py_exact_general_matching(n, edges, max_card)
        gp = td / f"bl_{idx}.dimacs"
        rp = td / f"bl_{idx}.json"
        write_dimacs_edges(gp, n, edges)
        args = ["blossom", "--in", str(gp), "--report", str(rp)]
        if max_card:
            args.append("--max-cardinality")
        run_cli(cli, args)
        rep = json.loads(rp.read_text(encoding="utf-8"))
        if max_card:
            assert rep["cardinality"] == dp_c, f"bl_{idx}: card {rep['cardinality']} vs {dp_c}"
        assert abs(rep["total_weight"] - dp_w) <= 1e-7, (
            f"bl_{idx}: weight {rep['total_weight']} vs {dp_w}"
        )

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_one, specs))
    return len(specs)


def run_extra_checks(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    count = 0
    # 1. Sparse Hopcroft-Karp + Sparse SAP + Konig cover
    nl, nr = 160, 200
    sp_dict: dict[tuple[int, int], float] = {}
    perm = rng.permutation(nr)
    for u in range(nl):
        sp_dict[(u, int(perm[u]))] = float(rng.uniform(-5.0, 15.0))
        for _ in range(6):
            sp_dict[(u, int(rng.integers(0, nr)))] = float(rng.uniform(-10.0, 25.0))
    sp_edges = [(u, v, w) for (u, v), w in sp_dict.items()]
    write_dimacs_bipartite(td / "sp.dimacs", nl, nr, sp_edges)
    run_cli(cli, ["sparse", "--in", str(td / "sp.dimacs"), "--mode", "cardinality", "--report", str(td / "sp_hk.json")])
    hk_rep = json.loads((td / "sp_hk.json").read_text(encoding="utf-8"))
    assert hk_rep["cardinality"] == nl

    rows_sp, cols_sp, vals_sp = [], [], []
    for (u, v), w in sp_dict.items():
        rows_sp.append(u)
        cols_sp.append(v)
        vals_sp.append(w + 100.0)
    sc_r, sc_c = min_weight_full_bipartite_matching(csr_matrix((vals_sp, (rows_sp, cols_sp)), shape=(nl, nr)))
    sc_sp_cost = sum(sp_dict[(int(r), int(c))] for r, c in zip(sc_r, sc_c))
    run_cli(cli, ["sparse", "--in", str(td / "sp.dimacs"), "--mode", "min-cost", "--report", str(td / "sp_min.json")])
    sp_rep = json.loads((td / "sp_min.json").read_text(encoding="utf-8"))
    assert abs(sp_rep["total_weight"] - sc_sp_cost) <= 1e-7

    # Deficient graph for Hopcroft-Karp & Konig
    kl, kr = 50, 65
    k_edges: list[tuple[int, int, float]] = []
    k_dense = np.zeros((kl, kr), dtype=float)
    k_seen = set()
    for u in range(kl):
        for _ in range(int(rng.integers(0, 5))):
            v = int(rng.integers(0, kr))
            if (u, v) not in k_seen:
                k_seen.add((u, v))
                k_edges.append((u, v, 1.0))
                k_dense[u, v] = 1.0
    write_dimacs_bipartite(td / "konig.dimacs", kl, kr, k_edges)
    run_cli(cli, ["konig", "--in", str(td / "konig.dimacs"), "--out", str(td / "konig.json")])
    konig_rep = json.loads((td / "konig.json").read_text(encoding="utf-8"))
    sc_k_card = int(np.sum(maximum_bipartite_matching(csr_matrix(k_dense), perm_type="column") >= 0))
    assert konig_rep["matching_cardinality"] == sc_k_card
    assert konig_rep["cover_size"] == sc_k_card
    assert konig_rep["verified"] is True
    count += 3

    # 2. Min-Cost Max-Flow + bounded flow vs HiGHS LP
    n_fl = 14
    fl_edges = [
        (u, v, float(rng.uniform(2.0, 15.0)), float(rng.uniform(-5.0, 18.0)))
        for u in range(n_fl - 1)
        for v in range(u + 1, n_fl)
        if rng.random() < 0.45
    ]
    write_dimacs_flow(td / "mcmf.dimacs", n_fl, 0, n_fl - 1, fl_edges)
    run_cli(cli, ["flow", "--in", str(td / "mcmf.dimacs"), "--report", str(td / "mcmf.json")])
    fl_rep = json.loads((td / "mcmf.json").read_text(encoding="utf-8"))
    lp_f, lp_c = py_lp_min_cost_flow(n_fl, 0, n_fl - 1, fl_edges)
    assert abs(fl_rep["total_flow"] - lp_f) <= 1e-6 and abs(fl_rep["total_cost"] - lp_c) <= 1e-6
    lim_v = lp_f * 0.55
    run_cli(cli, ["flow", "--in", str(td / "mcmf.dimacs"), "--limit", str(lim_v), "--report", str(td / "mcmf_lim.json")])
    fl_lim = json.loads((td / "mcmf_lim.json").read_text(encoding="utf-8"))
    lp_f2, lp_c2 = py_lp_min_cost_flow(n_fl, 0, n_fl - 1, fl_edges, target_flow=lim_v)
    assert abs(fl_lim["total_flow"] - lp_f2) <= 1e-6 and abs(fl_lim["total_cost"] - lp_c2) <= 1e-6
    count += 2

    # 3. Log-domain Sinkhorn-Knopp & 1D Wasserstein-1
    a_ot = rng.uniform(0.2, 2.0, 20)
    a_ot /= a_ot.sum()
    b_ot = rng.uniform(0.2, 2.0, 25)
    b_ot /= b_ot.sum()
    c_ot = np.linalg.norm(
        rng.normal(0.0, 1.0, (20, 1, 2)) - rng.normal(0.5, 1.0, (1, 25, 2)),
        axis=-1,
    )
    np.save(td / "sk_a.npy", a_ot)
    np.save(td / "sk_b.npy", b_ot)
    np.save(td / "sk_c.npy", c_ot)
    run_cli(
        cli,
        [
            "sinkhorn",
            "--cost", str(td / "sk_c.npy"),
            "--a", str(td / "sk_a.npy"),
            "--b", str(td / "sk_b.npy"),
            "--reg", "0.02",
            "--max-iter", "3000",
            "--tol", "1e-10",
            "--out", str(td / "sk_plan.npy"),
            "--report", str(td / "sk.json"),
        ],
    )
    sk_rep = json.loads((td / "sk.json").read_text(encoding="utf-8"))
    _, py_sk_cost = py_sinkhorn_log(a_ot, b_ot, c_ot, reg=0.02, n_iter=3000)
    assert sk_rep["converged"] is True and abs(sk_rep["transport_cost"] - py_sk_cost) <= 1e-6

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
    assert abs(w1d_rep["distance"] - float(wasserstein_distance(u_vals, v_vals, u_w, v_w))) <= 1e-9
    count += 2

    # 4. .npy C/Fortran roundtrip & benchmark JSON
    arr_f = np.asfortranarray(rng.normal(0.0, 5.0, (17, 23)).astype(np.float64))
    arr_f[3, 7] = np.inf
    np.save(td / "in_f.npy", arr_f)
    run_cli(cli, ["npy-roundtrip", "--in", str(td / "in_f.npy"), "--out", str(td / "out_f.npy"), "--fortran-order"])
    out_f = np.load(td / "out_f.npy")
    assert out_f.flags["F_CONTIGUOUS"] and np.array_equal(out_f, arr_f)

    run_cli(cli, ["benchmark", "--report", str(td / "bench.json")])
    bench_rep = json.loads((td / "bench.json").read_text(encoding="utf-8"))
    assert bench_rep["all_verified"] is True and len(bench_rep["cases"]) == 8
    count += 2
    return count


def run_cli_error_checks(cli: list[str], td: Path) -> int:
    bad_csv = td / "bad_cell.csv"
    bad_csv.write_text("1.0,2.0\n3.0,not_a_number\n", encoding="utf-8")
    ragged_csv = td / "ragged.csv"
    ragged_csv.write_text("1.0,2.0\n3.0\n", encoding="utf-8")
    infeasible_csv = td / "infeasible.csv"
    infeasible_csv.write_text("1.0,inf,inf\n2.0,inf,inf\n3.0,4.0,5.0\n", encoding="utf-8")

    err_cases = [
        ["unknown-subcommand"],
        ["jv", "--bogus-flag"],
        ["jv", "--in", str(td / "nonexistent_file.npy")],
        ["kbest", "--in", str(bad_csv), "--k", "not_an_int"],
        ["jv", "--in", str(bad_csv)],
        ["jv", "--in", str(ragged_csv)],
        ["jv", "--in", str(infeasible_csv)],
        ["sinkhorn", "--cost", str(bad_csv), "--a", str(bad_csv), "--b", str(bad_csv), "--reg", "-1.0"],
    ]
    for args in err_cases:
        proc = subprocess.run(cli + args, cwd=REPO_ROOT, capture_output=True, text=True)
        combined = (proc.stdout + proc.stderr).strip()
        assert proc.returncode == 1, f"Expected rc=1 for {args}, got {proc.returncode}"
        assert "PanicError" not in combined and "panic" not in combined.lower(), (
            f"Unexpected panic output for {args}: {combined!r}"
        )
        assert combined.startswith("Error:") and "\n" not in combined, (
            f"Expected one-line 'Error: ...' for {args}, got {combined!r}"
        )
    return len(err_cases)


def py_exact_int_mcmf(
    n: int,
    s: int,
    t: int,
    edges: list[tuple[int, int, int, int]],
) -> tuple[int, int]:
    """Exact arbitrary-precision integer Successive Shortest Path MCMF reference."""
    import heapq
    from collections import deque

    adj: list[list[list[int]]] = [[] for _ in range(n)]
    for u, v, cap, cost in edges:
        rev_u = len(adj[v])
        rev_v = len(adj[u])
        adj[u].append([v, cap, cost, rev_u])
        adj[v].append([u, 0, -cost, rev_v])

    inf_val = 10**40
    # SPFA for initial potentials
    dist_init = [inf_val] * n
    in_q = [False] * n
    dist_init[s] = 0
    q = deque([s])
    in_q[s] = True
    while q:
        u = q.popleft()
        in_q[u] = False
        for v, cap, cost, _ in adj[u]:
            if cap > 0 and dist_init[u] + cost < dist_init[v]:
                dist_init[v] = dist_init[u] + cost
                if not in_q[v]:
                    q.append(v)
                    in_q[v] = True
    pot = [d if d < inf_val else 0 for d in dist_init]

    total_flow = 0
    total_cost = 0
    while True:
        dist = [inf_val] * n
        pv = [-1] * n
        pe = [-1] * n
        dist[s] = 0
        pq: list[tuple[int, int]] = [(0, s)]
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u]:
                continue
            pu = pot[u]
            for idx, (v, cap, cost, _rev) in enumerate(adj[u]):
                if cap > 0:
                    rc = cost + pu - pot[v]
                    nd = d + rc
                    if nd < dist[v]:
                        dist[v] = nd
                        pv[v] = u
                        pe[v] = idx
                        heapq.heappush(pq, (nd, v))
        if dist[t] >= inf_val:
            break
        for i in range(n):
            if dist[i] < inf_val:
                pot[i] += dist[i]
        push = inf_val
        cur = t
        while cur != s:
            u = pv[cur]
            idx = pe[cur]
            push = min(push, adj[u][idx][1])
            cur = u
        cur = t
        path_cost = 0
        while cur != s:
            u = pv[cur]
            idx = pe[cur]
            rev = adj[u][idx][3]
            path_cost += adj[u][idx][2]
            adj[u][idx][1] -= push
            adj[cur][rev][1] += push
            cur = u
        total_flow += push
        total_cost += push * path_cost
    return total_flow, total_cost


def py_exact_int_maxflow(
    n: int,
    s: int,
    t: int,
    edges: list[tuple[int, int, int]],
) -> int:
    """Exact arbitrary-precision integer Edmonds-Karp max-flow reference (avoids int32 overflow in SciPy)."""
    from collections import deque

    adj: list[list[list[int]]] = [[] for _ in range(n)]
    for u, v, cap in edges:
        rev_u = len(adj[v])
        rev_v = len(adj[u])
        adj[u].append([v, cap, rev_u])
        adj[v].append([u, 0, rev_v])

    total = 0
    while True:
        pv = [-1] * n
        pe = [-1] * n
        q = deque([s])
        pv[s] = s
        while q and pv[t] == -1:
            u = q.popleft()
            for idx, (v, cap, _rev) in enumerate(adj[u]):
                if cap > 0 and pv[v] == -1:
                    pv[v] = u
                    pe[v] = idx
                    q.append(v)
        if pv[t] == -1:
            break
        push = 10**40
        cur = t
        while cur != s:
            u = pv[cur]
            idx = pe[cur]
            if adj[u][idx][1] < push:
                push = adj[u][idx][1]
            cur = u
        cur = t
        while cur != s:
            u = pv[cur]
            idx = pe[cur]
            rev = adj[u][idx][2]
            adj[u][idx][1] -= push
            adj[cur][rev][1] += push
            cur = u
        total += push
    return total


def run_mixed_scale_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    # 1. 105 mixed 1e14 + small integer capacity maxflow/mincut/flow vs exact Python int maxflow
    cap_specs: list[tuple[int, int, list[tuple[int, int, int]]]] = []
    for idx in range(105):
        if idx == 0:
            # Exact minimal counterexample: s->a = 1e15, a->t = 5
            n = 3
            edges_int = [(0, 1, 10**15), (1, 2, 5)]
        else:
            n = int(rng.integers(5, 13))
            edges_int = []
            for u in range(n - 1):
                for v in range(u + 1, n):
                    if rng.random() < 0.45:
                        # Mix small capacities (1..25) and huge 1e14 capacities
                        cap = int(rng.integers(1, 5)) * (10**14) if rng.random() < 0.35 else int(rng.integers(1, 30))
                        edges_int.append((u, v, cap))
        cap_specs.append((idx, n, edges_int))

    def check_cap(item: tuple[int, int, list[tuple[int, int, int]]]) -> None:
        idx, n, edges_int = item
        dp = td / f"mix_cap_{idx}.dimacs"
        mfp = td / f"mix_mf_{idx}.json"
        mcp = td / f"mix_mc_{idx}.json"
        flp = td / f"mix_flcap_{idx}.json"
        write_dimacs_flow(dp, n, 0, n - 1, [(u, v, float(cap), 0.0) for u, v, cap in edges_int])
        run_cli(cli, ["maxflow", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--out", str(mfp)])
        run_cli(cli, ["mincut", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--out", str(mcp)])
        run_cli(cli, ["flow", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--report", str(flp)])
        ex_mf = float(py_exact_int_maxflow(n, 0, n - 1, edges_int))
        mf_rep = json.loads(mfp.read_text(encoding="utf-8"))
        mc_rep = json.loads(mcp.read_text(encoding="utf-8"))
        fl_rep = json.loads(flp.read_text(encoding="utf-8"))
        assert abs(mf_rep["total_flow"] - ex_mf) <= max(1e-6, 1e-12 * ex_mf), (
            f"mix_cap_{idx}: dinic={mf_rep['total_flow']} vs exact={ex_mf}"
        )
        assert abs(mc_rep["max_flow"] - ex_mf) <= max(1e-6, 1e-12 * ex_mf)
        assert abs(mc_rep["cut_capacity"] - ex_mf) <= max(1e-6, 1e-12 * ex_mf)
        assert abs(fl_rep["total_flow"] - ex_mf) <= max(1e-6, 1e-12 * ex_mf), (
            f"mix_cap_{idx}: flow={fl_rep['total_flow']} vs exact={ex_mf}"
        )

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_cap, cap_specs))

    # 2. 105 mixed 1e13 cost + small cost MCMF vs exact Python int SSP
    cost_specs: list[tuple[int, int, list[tuple[int, int, int, int]]]] = []
    for idx in range(105):
        n = int(rng.integers(5, 11))
        edges_int: list[tuple[int, int, int, int]] = []
        # Always include one cheap small-cost path and mix with 1e13-cost & high-capacity edges
        for u in range(n - 1):
            for v in range(u + 1, n):
                if rng.random() < 0.5:
                    cap = int(rng.integers(1, 4)) * (10**13) if rng.random() < 0.2 else int(rng.integers(1, 12))
                    cost = int(rng.integers(1, 4)) * (10**13) if rng.random() < 0.35 else int(rng.integers(-20, 40))
                    edges_int.append((u, v, cap, cost))
        cost_specs.append((idx, n, edges_int))

    def check_cost(item: tuple[int, int, list[tuple[int, int, int, int]]]) -> None:
        idx, n, edges_int = item
        dp = td / f"mix_cost_{idx}.dimacs"
        rp = td / f"mix_cost_{idx}.json"
        write_dimacs_flow(dp, n, 0, n - 1, [(u, v, float(cap), float(cost)) for u, v, cap, cost in edges_int])
        run_cli(cli, ["flow", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--report", str(rp)])
        rep = json.loads(rp.read_text(encoding="utf-8"))
        ex_f, ex_c = py_exact_int_mcmf(n, 0, n - 1, edges_int)
        assert abs(rep["total_flow"] - float(ex_f)) <= max(1e-6, 1e-10 * abs(float(ex_f))), (
            f"mix_cost_{idx}: flow {rep['total_flow']} vs exact {ex_f}"
        )
        assert abs(rep["total_cost"] - float(ex_c)) <= max(1e-6, 1e-9 * abs(float(ex_c))), (
            f"mix_cost_{idx}: cost {rep['total_cost']} vs exact {ex_c}"
        )

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_cost, cost_specs))

    # 3. 55 randomized FlowSsp LAP cases with 1e12 forbidden/sentinel edges vs SciPy
    lap_specs: list[tuple[int, np.ndarray, bool]] = []
    for idx in range(55):
        nr = int(rng.integers(4, 11))
        nc = int(rng.integers(nr, 13))
        maximize = (idx % 2 == 1)
        mat = rng.uniform(-15.0, 25.0, (nr, nc))
        # Mark ~65% entries with 1e12 sentinel while leaving a valid random matching of O(1) weights
        mask = rng.random((nr, nc)) < 0.65
        perm = rng.permutation(nc)
        for r in range(nr):
            mask[r, perm[r]] = False
        mat[mask] = -1.0e12 if maximize else 1.0e12
        lap_specs.append((idx, mat, maximize))

    def check_sent_lap(item: tuple[int, np.ndarray, bool]) -> None:
        idx, mat, maximize = item
        ip = td / f"mix_lap_{idx}.npy"
        rp = td / f"mix_lap_{idx}.json"
        np.save(ip, mat.astype(np.float64))
        args = ["lap", "--solver", "flow", "--in", str(ip), "--report", str(rp)]
        if maximize:
            args.append("--maximize")
        run_cli(cli, args)
        rep = json.loads(rp.read_text(encoding="utf-8"))
        r_sc, c_sc = linear_sum_assignment(mat, maximize=maximize)
        sc_cost = float(mat[r_sc, c_sc].sum())
        assert abs(rep["total_cost"] - sc_cost) <= 1e-6, (
            f"mix_lap_{idx} (maximize={maximize}): flow={rep['total_cost']} vs scipy={sc_cost}"
        )

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_sent_lap, lap_specs))

    return len(cap_specs) + len(cost_specs) + len(lap_specs)


def py_exact_fraction_has_neg_cycle(
    n: int,
    s: int,
    edges: list[tuple[int, int, int, str]],
) -> bool:
    """Exact rational Bellman-Ford check for reachable negative-cost cycles."""
    from fractions import Fraction

    dist: list[Fraction | None] = [None] * n
    dist[s] = Fraction(0)
    parsed = [(u, v, cap, Fraction(c_str)) for u, v, cap, c_str in edges if cap > 0]
    for _ in range(n - 1):
        updated = False
        for u, v, _cap, c in parsed:
            du = dist[u]
            if du is not None:
                nd = du + c
                dv = dist[v]
                if dv is None or nd < dv:
                    dist[v] = nd
                    updated = True
        if not updated:
            break
    for u, v, _cap, c in parsed:
        du = dist[u]
        dv = dist[v]
        if du is not None and (dv is None or du + c < dv):
            return True
    return False


def run_neg_cycle_batch(cli: list[str], td: Path, rng: np.random.Generator) -> int:
    # 1. Exact 5-node 13-edge fractional negative-cycle reproducer (1->3->5->2->1 cost -0.5)
    repro_edges = [
        (0, 1, 2, "2.7"),
        (0, 2, 7, "0.3"),
        (0, 3, 4, "2.9"),
        (1, 0, 1, "-2.6"),
        (1, 4, 8, "-3.4"),
        (2, 0, 7, "0.2"),
        (2, 1, 5, "2.9"),
        (2, 4, 7, "-1.6"),
        (3, 1, 2, "0.1"),
        (3, 2, 5, "-0.5"),
        (3, 4, 3, "-2.1"),
        (4, 1, 3, "3.4"),
        (4, 2, 6, "1.6"),
    ]
    repro_path = td / "neg_repro.dimacs"
    lines = ["p min 5 13", "n 1 s", "n 5 t"]
    for u, v, cap, c_str in repro_edges:
        lines.append(f"a {u + 1} {v + 1} {cap} {c_str}")
    repro_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    proc_rep = subprocess.run(
        cli + ["flow", "--in", str(repro_path), "--source", "0", "--sink", "4", "--report", str(td / "neg_repro.json")],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    out_rep = (proc_rep.stdout + proc_rep.stderr).strip()
    assert proc_rep.returncode == 1 and "PanicError" not in out_rep and out_rep.startswith("Error:"), (
        f"Expected negative-cycle rejection on reproducer, got rc={proc_rep.returncode} out={out_rep!r}"
    )

    # 2. 120 randomized fractional-cost graphs with cycles (including zero-cost fractional cycles)
    specs: list[tuple[int, int, list[tuple[int, int, int, str]], bool]] = []
    for idx in range(120):
        n = int(rng.integers(4, 8))
        edges: list[tuple[int, int, int, str]] = []
        if idx < 10:
            # Deliberately embed a zero-cost decimal rounding cycle (sum == 0 exactly in rationals) + path to sink
            b1 = int(rng.integers(1, 15))
            b2 = int(rng.integers(1, 15))
            b3 = -(b1 + b2)
            edges.append((0, 1, 5, f"{b1 / 10.0:.1f}"))
            edges.append((1, 2, 5, f"{b2 / 10.0:.1f}"))
            edges.append((2, 0, 5, f"{b3 / 10.0:.1f}"))
            edges.append((2, n - 1, 4, "1.3"))
            for u in range(n):
                for v in range(n):
                    if u != v and v != 0 and rng.random() < 0.35:
                        edges.append((u, v, int(rng.integers(1, 9)), f"{int(rng.integers(1, 30)) / 10.0:.1f}"))
        else:
            for u in range(n):
                for v in range(n):
                    if u != v and rng.random() < 0.45:
                        cap = int(rng.integers(1, 10))
                        # 1-decimal costs between -3.5 and +4.0
                        c_tenths = int(rng.integers(-35, 41))
                        edges.append((u, v, cap, f"{c_tenths / 10.0:.1f}"))
        has_neg = py_exact_fraction_has_neg_cycle(n, 0, edges)
        specs.append((idx, n, edges, has_neg))

    def check_neg(item: tuple[int, int, list[tuple[int, int, int, str]], bool]) -> None:
        idx, n, edges, has_neg = item
        dp = td / f"neg_{idx}.dimacs"
        rp = td / f"neg_{idx}.json"
        dlines = [f"p min {n} {len(edges)}", "n 1 s", f"n {n} t"]
        for u, v, cap, c_str in edges:
            dlines.append(f"a {u + 1} {v + 1} {cap} {c_str}")
        dp.write_text("\n".join(dlines) + "\n", encoding="utf-8")
        proc = subprocess.run(
            cli + ["flow", "--in", str(dp), "--source", "0", "--sink", str(n - 1), "--report", str(rp)],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        combined = (proc.stdout + proc.stderr).strip()
        if has_neg:
            assert proc.returncode == 1 and "PanicError" not in combined and combined.startswith("Error:"), (
                f"neg_{idx}: expected Negative-cost cycle Error, got rc={proc.returncode}, out={combined!r}"
            )
        else:
            assert proc.returncode == 0, (
                f"neg_{idx}: expected rc=0 (no negative cycle), got rc={proc.returncode}, out={combined!r}"
            )

    with ThreadPoolExecutor(max_workers=8) as ex:
        list(ex.map(check_neg, specs))

    return 1 + len(specs)


def main() -> None:
    t0 = time.perf_counter()
    cli = find_cli_binary()
    rng = np.random.default_rng(20261229)

    with tempfile.TemporaryDirectory(prefix="moonbit_lap_oracle_") as tmp:
        td = Path(tmp)

        n_lap = run_lap_batch(cli, td, rng)
        print(f"[PASS] LAP randomized oracle: {n_lap} cases (jv/hungarian/sparse/flow across 1e-9..1e9) == SciPy")

        n_emd = run_emd_batch(cli, td, rng)
        print(f"[PASS] EMD randomized oracle: {n_emd} cases (incl. 3x3 hang matrix & 1e-9..1e9) == SciPy HiGHS LP")

        n_mf = run_maxflow_mincut_batch(cli, td, rng)
        print(f"[PASS] MaxFlow/MinCut oracle: {n_mf} cases (incl. 1e9 fractional & 20k-node chain) == SciPy maximum_flow")

        n_kb = run_kbest_batch(cli, td, rng)
        print(f"[PASS] Murty K-Best oracle: {n_kb} cases == exact permutation enumeration")

        n_bl = run_blossom_batch(cli, td, rng)
        print(f"[PASS] Edmonds Blossom oracle: {n_bl} cases == exact bitmask DP")

        n_extra = run_extra_checks(cli, td, rng)
        print(f"[PASS] Sparse/Konig/MCMF/Sinkhorn/W1D/NPY/Benchmark checks: {n_extra} cases")

        n_err = run_cli_error_checks(cli, td)
        print(f"[PASS] CLI clean error exit (rc=1, zero PanicError): {n_err} cases")

        n_mix = run_mixed_scale_batch(cli, td, rng)
        print(f"[PASS] Mixed-scale stress oracle (1e15/1e14 caps, 1e13 costs, 1e12 LAP sentinels): {n_mix} cases")

        n_neg = run_neg_cycle_batch(cli, td, rng)
        print(f"[PASS] Fractional negative-cycle & zero-cycle oracle: {n_neg} cases")

    elapsed = time.perf_counter() - t0
    total = n_lap + n_emd + n_mf + n_kb + n_bl + n_extra + n_err + n_mix + n_neg
    print(f"\nALL {total} ORACLE VERIFICATION CASES PASSED in {elapsed:.2f}s!")


if __name__ == "__main__":
    main()
