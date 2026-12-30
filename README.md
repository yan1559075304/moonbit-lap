# moonbit-lap (`yan1559075304/lap`)

[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-yan1559075304%2Flap-blue)](https://mooncakes.io/docs/yan1559075304/lap) [![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-green.svg)](LICENSE) [![CI](https://github.com/yan1559075304/moonbit-lap/actions/workflows/ci.yml/badge.svg)](https://github.com/yan1559075304/moonbit-lap/actions/workflows/ci.yml)

Pure-MoonBit **Linear Assignment, K-Best Matching, Exact Optimal Transport, and Graph Optimization** engine and standalone CLI (`cmd/main`).

- **Install (`mooncakes.io`)**: `moon add yan1559075304/lap`
- **Package Docs**: <https://mooncakes.io/docs/yan1559075304/lap>

`moonbit-lap` focuses on **MoonBit's `scipy.optimize.linear_sum_assignment`** (rectangular **Jonker-Volgenant** + **Kuhn-Munkres** with primal-dual optimality certificates) + **Murty K-Best** assignments & replacement-cost sensitivity margins + **Exact Earth Mover's Distance (EMD)** + **C/Fortran-order NumPy `.npy` & DIMACS I/O**, alongside stack-safe iterative sparse matching (**Hopcroft-Karp**, **König's Minimum Vertex Cover & Maximum Independent Set**, **Sparse Dijkstra-with-Potentials**), **Edmonds Blossom** general graph matching, **Dinic Max-Flow / Residual S-T Min-Cut**, **Min-Cost Max-Flow**, stabilized log-domain **Sinkhorn-Knopp**, and **1D Wasserstein-1** — all in 100% pure MoonBit with zero C/FFI runtime dependencies in the library package and scale-adaptive numerical tolerances across `1e-9` to `1e9`.

---

## Ecosystem Context & Upstream Credits

Within the MoonBit ecosystem, general graph algorithms and dedicated Optimal Transport libraries exist in **[`moonbitstack/moongraph`](https://github.com/moonbitstack/moongraph)** and **[`xubowen1234/moonot`](https://github.com/xubowen1234/moonot)**; we gratefully acknowledge their ecosystem contributions. `moonbit-lap` complements them by centering on:
- Full rectangular `scipy.optimize.linear_sum_assignment` parity (wide, tall, negative weights, `+Inf`/`-Inf` forbidden edges, and 4 selectable backends: `JonkerVolgenant`, `KuhnMunkres`, `SparseSap`, `FlowSsp`)
- Independent LP primal-dual optimality certificates (`verify_duality` -> `DualCertificate`)
- **Murty (1968)** K-best ranked assignments (`murty_k_best`) & edge replacement-cost sensitivity margins (`compute_assignment_margins`)
- Exact **Earth Mover's Distance** via Johnson-potential Successive Shortest Path (`earth_movers_distance`)
- Zero-dependency bidirectional **C/Fortran-order NumPy `.npy`** (v1/v2/v3, `<f8`, `>f8`, `<f4`, `>f4`, `<i4`, `>i4`, `<i8`, `>i8`), CSV, and DIMACS parsers/serializers

---

## Verified Toolchain & Compilation Targets

Verified with (`moonc >= 1.0.0-rc3`):

```text
moon 0.1.20261218 (6ec65ea 2026-12-18)
moonc v1.0.0-rc3+59b6157b9 (2026-12-22)
moonrun 0.1.20261218 (6ec65ea 2026-12-18)
```

Supported compilation targets (all verified under `--deny-warn` in both debug and `--release` modes):
- `wasm`
- `wasm-gc` (`--release` verified)
- `js` (`--release` verified)
- `native` (`--release` verified)

---

## Feature Matrix

| Capability | Functions / Modes | Targets & Parity |
| :--- | :--- | :--- |
| Dense Rectangular LSAP | `linear_sum_assignment`, `jv_solve`, `hungarian_solve` (`minimize` / `maximize`, `±Inf`) | `scipy.optimize.linear_sum_assignment` |
| Primal-Dual Optimality Certificate | `verify_duality` (`DualCertificate`, per-edge tolerance & full rectangular sign checks) | Exact LP KKT parity |
| K-Best & Sensitivity Analysis | `murty_k_best`, `compute_assignment_margins` | Exact permutation enumeration |
| Sparse Bipartite Matching & Cover | `hopcroft_karp`, `sparse_min_cost_assignment`, `bipartite_konig_cover` | Stack-safe iterative DFS, SciPy parity |
| General Graph Matching | `blossom_max_weight_matching`, `blossom_max_cardinality_matching` | Bitmask DP parity |
| Max-Flow / Min-Cut & MCMF | `dinic_max_flow`, `dinic_min_cut`, `min_cost_max_flow` (Bellman-Ford + zero-eps Dijkstra) | Exact integer SSP & SciPy parity |
| Exact & Entropic OT | `earth_movers_distance`, `sinkhorn_knopp`, `sinkhorn_divergence`, `wasserstein_1d` | SciPy HiGHS LP & `wasserstein_distance` |
| Scientific I/O & CLI | NumPy `.npy` (C/Fortran, v1–v3), CSV, DIMACS, standalone CLI (`cmd/main`) | Zero-FFI pure MoonBit |

---

## Modules & Architecture

| Module | Algorithms & Features | Complexity |
| :--- | :--- | :--- |
| `types.mbt` | `CostMatrix`, `SparseBipartiteGraph` (CSR), `Edge`, `DirectedEdge`, `LapError`, `LapRng`, `MinHeap[T]` | — |
| `jv.mbt` | Improved Jonker-Volgenant dense rectangular LSAP (`rows <= cols`, `rows > cols`, `minimize`, `maximize`, `+Inf` forbidden edges) | $O(N^3)$ |
| `hungarian.mbt` | Kuhn-Munkres dual-potential solver & `verify_duality` (`DualCertificate` with per-edge local tolerances, full rectangular excess-side dual sign checks, & unmatched zero-slack verification) | $O(N^3)$ |
| `murty.mbt` | Murty (1968) K-best ranked assignments without duplicates (`murty_k_best`) + `compute_assignment_margins` | $O(K N^4)$ |
| `sparse_lap.mbt` | Explicit-stack iterative Hopcroft-Karp (`hopcroft_karp`) & CSR Dijkstra-with-potentials sparse LAP (`sparse_min_cost_assignment`) | $O(E\sqrt{V})$ / $O(N(N+E)\log N)$ |
| `blossom.mbt` | Edmonds primal-dual Blossom maximum-weight & max-cardinality general graph matching (`blossom_max_weight_matching`, `blossom_max_cardinality_matching`) | $O(V^3)$ |
| `flow.mbt` | Successive Shortest Path Min-Cost Max-Flow (`min_cost_max_flow`) with alternating-scan Bellman-Ford negative-cycle detection, zero-tolerance mixed-scale Dijkstra, & `verify_flow_conservation` | $O(F(V+E)\log V)$ |
| `dinic.mbt` | Explicit-stack iterative Dinic Max-Flow (`dinic_max_flow`), residual S-T Min-Cut (`dinic_min_cut`), & König min vertex cover / max independent set (`bipartite_konig_cover`) | $O(V^2 E)$ / $O(E\sqrt{V})$ |
| `transport.mbt` | Exact EMD via MCMF (`earth_movers_distance`), log-domain Sinkhorn-Knopp (`sinkhorn_knopp`), `sinkhorn_divergence`, and exact 1D Wasserstein-1 (`wasserstein_1d`) | $O(T N^2)$ / $O(N\log N)$ |
| `io.mbt` | CSV (`inf`/`-inf`), NumPy `.npy` v1/v2/v3 2D/1D C- & Fortran-order, and DIMACS edge/bipartite/flow I/O | — |
| `bench.mbt` | Deterministic cost/graph/flow/OT benchmark generators, invariant verification, and JSON reporting | — |
| `lib.mbt` | Unified `linear_sum_assignment` dispatch across `JonkerVolgenant`, `KuhnMunkres`, `SparseSap`, and `FlowSsp` | — |
| `cmd/main/` | Standalone CLI (`lap`, `jv`, `hungarian`, `kbest`, `sparse`, `blossom`, `flow`, `maxflow`, `mincut`, `konig`, `sinkhorn`, `emd`, `wasserstein1d`, `npy-roundtrip`, `demo`, `benchmark`) with clean exit-code-1 diagnostics | — |

---

## Library Quickstart

```moonbit
// 1. Dense rectangular linear sum assignment (Jonker-Volgenant or Kuhn-Munkres)
let cost = @lap.CostMatrix::from_rows([
  [4.0, 1.0, 3.0, 9.0],
  [2.0, 0.0, 5.0, 4.0],
  [3.0, 2.0, 2.0, 1.0],
])
let jv = @lap.linear_sum_assignment(cost)
let km = @lap.linear_sum_assignment(cost, solver=KuhnMunkres)
let cert = @lap.verify_duality(cost, km) // cert.certified == true

// 2. Murty K-best ranked assignments and edge sensitivity margins
let top5 = @lap.murty_k_best(cost, 5)
let margins = @lap.compute_assignment_margins(cost)

// 3. Edmonds Blossom general graph maximum-weight matching (odd cycles & flowers)
let edges = [
  @lap.Edge::new(0, 1, 10.0),
  @lap.Edge::new(1, 2, 10.0),
  @lap.Edge::new(2, 0, 10.0),
  @lap.Edge::new(2, 3, 12.0),
]
let blossom = @lap.blossom_max_weight_matching(4, edges)

// 4. Dinic max-flow / min-cut & Min-Cost Max-Flow on a directed network
let net = @lap.FlowNetwork::new(4)
net.add_edge(0, 1, 5.0, 2.0)
net.add_edge(0, 2, 5.0, 4.0)
net.add_edge(1, 3, 5.0, 1.0)
net.add_edge(2, 3, 5.0, 1.0)
let mf = @lap.dinic_max_flow(net, 0, 3)
let (cut_flow, s_mask, cut_edges) = @lap.dinic_min_cut(net, 0, 3)
let mcmf = @lap.min_cost_max_flow(net, 0, 3)

// 5. Exact EMD & Log-domain Sinkhorn-Knopp Optimal Transport
let sub = cost.submatrix([0, 1], [0, 1])
let emd = @lap.earth_movers_distance([0.5, 0.5], [0.4, 0.6], sub)
let sk = @lap.sinkhorn_knopp([0.5, 0.5], [0.4, 0.6], sub, reg=0.05)
```

---

## CLI Usage

```bash
# Run built-in 8-case verified benchmark suite
moon run cmd/main -- benchmark

# Solve dense assignment from NumPy .npy or CSV, export pairs & dual-certified JSON
moon run cmd/main -- hungarian --in cost.npy --out pairs.csv --report res.json

# Find top-10 ranked assignments
moon run cmd/main -- kbest --in cost.npy --k 10 --report kbest.json

# Sparse bipartite matching (Hopcroft-Karp or min-cost SAP) on DIMACS input
moon run cmd/main -- sparse --in bip.dimacs --mode min-cost --report sparse.json

# König minimum vertex cover & maximum independent set on bipartite DIMACS or CSV
moon run cmd/main -- konig --in bip.dimacs --out konig.json

# General graph Edmonds Blossom matching
moon run cmd/main -- blossom --in graph.dimacs --max-cardinality --report blossom.json

# Dinic max-flow, residual S-T min-cut, and Min-Cost Max-Flow
moon run cmd/main -- maxflow --in net.dimacs --source 0 --sink 5 --out maxflow.json
moon run cmd/main -- mincut --in net.dimacs --source 0 --sink 5 --out mincut.json
moon run cmd/main -- flow --in net.dimacs --limit 25.0 --report flow.json

# Exact EMD and stabilized Sinkhorn Optimal Transport
moon run cmd/main -- emd --cost c.npy --a a.npy --b b.npy --out emd_plan.npy
moon run cmd/main -- sinkhorn --cost c.npy --a a.npy --b b.npy --reg 0.02 --out plan.npy
```

---

## Verification & Large-Scale Python SciPy/NumPy Oracle

Run all MoonBit formatting, interface generation, type-checks, cross-target debug & `--release` tests, and builds:

```bash
python3 tools/check-moonc-version.py
moon fmt --check
moon info --target wasm-gc
moon check --target all --deny-warn
moon test --target all --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn
moon build --target js --release --deny-warn
moon build --target wasm-gc --release --deny-warn
moon build --target native --release --deny-warn
moon package --list
(cd examples/public_consumer && moon run .)
```

Run the 930-case randomized Python oracle verification suite (`scripts/oracle_verify.py`, covering 120 LAP across all 4 solvers & `1e-9`–`1e9` scales vs `scipy.optimize.linear_sum_assignment` + LP dual checks; 105 EMD incl. `1e-9`–`1e9` & 3×3 fractional-mass matrix vs HiGHS LP; 102 Dinic maxflow/mincut incl. `1e9` fractional capacities & 20,000-node chain vs `scipy.sparse.csgraph.maximum_flow`; 100 Murty K-best vs exact enumeration; 100 Edmonds Blossom vs exact bitmask DP; 265 mixed-scale `1e15`/`1e14`/`1e13`/`1e12` stress checks; 121 fractional negative-cycle & zero-cycle checks vs `fractions.Fraction`; Sparse/König/MCMF/Sinkhorn/Wasserstein-1D/NPY/Benchmark checks; and CLI exit-code-1 error checks):

```bash
python3 scripts/oracle_verify.py
```

---

## License & Upstream Attribution

Licensed under the **Apache License, Version 2.0** (see [LICENSE](LICENSE), [NOTICE](NOTICE), and [SOURCES.md](SOURCES.md)).

### Contributors & Commit History

This repository is owned, maintained, and submitted by **`yan1559075304`**. Historical commits authored under local git username `uiwcvh-art` represent collaborative development work on the core solvers, tests, and oracle suite alongside `yan1559075304`.

Algorithmic references acknowledged in `NOTICE`:
- **SciPy** (`BSD-3-Clause`): `linear_sum_assignment` (Jonker-Volgenant rectangular LSAP) & `csgraph` bipartite matching.
- **NetworkX** (`BSD-3-Clause`): `max_weight_matching` (Edmonds Blossom) & network flow references.
