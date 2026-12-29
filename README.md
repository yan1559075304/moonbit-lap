# moonbit-lap (`liufenyi/lap`)

Pure-MoonBit **Combinatorial Optimization, Linear Assignment, Graph Matching, Network Flow, and Optimal Transport** engine and standalone CLI (`cmd/main`).

All core solvers — dense rectangular **Jonker-Volgenant**, **Kuhn-Munkres (Hungarian)** with strong primal-dual optimality certificates, **Murty K-Best** assignments & replacement-cost sensitivity margins, **Hopcroft-Karp** & **Sparse Dijkstra-with-Potentials LAP**, **Edmonds Blossom** maximum-weight general graph matching, **Min-Cost Max-Flow** (Successive Shortest Path + Johnson potentials & Dinic Max-Flow / Min-Cut), stabilized log-domain **Sinkhorn-Knopp** entropic Optimal Transport, exact **Earth Mover's Distance (EMD)**, **1D Wasserstein-1**, NumPy `.npy` / CSV / DIMACS I/O, and SVG visualizers — are written in 100% pure MoonBit with zero C/FFI runtime dependencies in the library package.

---

## Verified Toolchain & Compilation Targets

Verified with:

```text
moon 0.1.20261207 (454d7df 2026-12-07)
moonc v1.0.0-rc2+ca74ebe6d (2026-12-04)
moonrun 0.1.20261207 (454d7df 2026-12-07)
```

Supported compilation targets (all verified under `--deny-warn`):
- `wasm`
- `wasm-gc`
- `js`
- `native`

---

## Algorithms & Architecture

| Module | Algorithms & Features | Complexity |
| :--- | :--- | :--- |
| `types.mbt` | `CostMatrix`, `SparseBipartiteGraph` (CSR), `Edge`, `DirectedEdge`, `LapError`, `LapRng`, `MinHeap[T]` | — |
| `jv.mbt` | Improved Jonker-Volgenant dense rectangular LSAP (`rows <= cols`, `rows > cols`, `minimize`, `maximize`, `+Inf` forbidden edges) | $O(N^3)$ |
| `hungarian.mbt` | Kuhn-Munkres dual-potential solver & `verify_duality` (`DualCertificate` checking $u_i + v_j \le c_{ij}$ & complementary slackness) | $O(N^3)$ |
| `murty.mbt` | Murty (1968) K-best ranked assignments without duplicates + `compute_assignment_margins` replacement-cost sensitivity | $O(K N^4)$ |
| `sparse_lap.mbt` | Hopcroft-Karp maximum bipartite matching, König minimum vertex cover, & CSR Dijkstra-with-potentials sparse LAP | $O(E\sqrt{V})$ / $O(N(N+E)\log N)$ |
| `blossom.mbt` | Edmonds primal-dual Blossom maximum-weight & max-cardinality general graph matching (odd cycles & nested flowers) | $O(V^3)$ |
| `flow.mbt` | Dinic Max-Flow / Min-Cut & Successive Shortest Path Min-Cost Max-Flow with SPFA initialization + Johnson potentials | $O(F(V+E)\log V)$ |
| `transport.mbt` | Log-domain Sinkhorn-Knopp entropic OT, debiased Sinkhorn divergence, exact EMD via MCMF, and exact 1D Wasserstein-1 | $O(T N^2)$ / $O(N\log N)$ |
| `io.mbt` | CSV (`inf`/`-inf`), NumPy `.npy` v1/v2/v3 2D/1D C- & Fortran-order (`<f8`,`>f8`,`<f4`,`>f4`,`<i4`,`>i4`,`<i8`,`>i8`), DIMACS, & SVG plots | — |
| `bench.mbt` | Deterministic cost/graph/flow/OT benchmark generators, invariant verification, and JSON reporting | — |
| `lib.mbt` | Unified `linear_sum_assignment`, `k_best_assignments`, `max_weight_matching`, `solve_min_cost_max_flow`, `optimal_transport_*` facade | — |
| `cmd/main/` | Standalone CLI: `lap`, `hungarian`, `kbest`, `sparse`, `blossom`, `flow`, `sinkhorn`, `emd`, `wasserstein1d`, `demo`, `benchmark` | — |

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
let top5 = @lap.k_best_assignments(cost, 5)
let margins = @lap.compute_assignment_margins(cost)

// 3. Edmonds Blossom general graph maximum-weight matching (odd cycles & flowers)
let edges = [
  @lap.Edge::new(0, 1, 10.0),
  @lap.Edge::new(1, 2, 10.0),
  @lap.Edge::new(2, 0, 10.0),
  @lap.Edge::new(2, 3, 12.0),
]
let blossom = @lap.max_weight_matching(4, edges)

// 4. Min-Cost Max-Flow on a directed network
let net = @lap.FlowNetwork::new(4)
net.add_edge(0, 1, 5.0, 2.0)
net.add_edge(0, 2, 5.0, 4.0)
net.add_edge(1, 3, 5.0, 1.0)
net.add_edge(2, 3, 5.0, 1.0)
let flow = @lap.solve_min_cost_max_flow(net, 0, 3)

// 5. Log-domain Sinkhorn-Knopp Optimal Transport & exact EMD
let sk = @lap.optimal_transport_sinkhorn([0.5, 0.5], [0.4, 0.6], cost.submatrix([0, 1], [0, 1]), reg=0.05)
let emd = @lap.optimal_transport_emd([0.5, 0.5], [0.4, 0.6], cost.submatrix([0, 1], [0, 1]))
```

---

## CLI Usage

```bash
# Run built-in 8-case verified benchmark suite
moon run cmd/main -- benchmark

# Solve dense assignment from NumPy .npy or CSV, export SVG & dual-certified JSON
moon run cmd/main -- hungarian --in cost.npy --out pairs.csv --svg assign.svg --report res.json

# Find top-10 ranked assignments
moon run cmd/main -- kbest --in cost.npy --k 10 --report kbest.json

# Sparse bipartite matching (Hopcroft-Karp or min-cost SAP) on DIMACS input
moon run cmd/main -- sparse --in bip.dimacs --mode min-cost --svg bip.svg

# General graph Edmonds Blossom matching
moon run cmd/main -- blossom --in graph.dimacs --max-cardinality --svg blossom.svg

# Min-Cost Max-Flow with optional target flow limit
moon run cmd/main -- flow --in net.dimacs --limit 25.0 --report flow.json

# Stabilized Sinkhorn Optimal Transport and Exact EMD
moon run cmd/main -- sinkhorn --cost c.npy --a a.npy --b b.npy --reg 0.02 --out plan.npy
moon run cmd/main -- emd --cost c.npy --a a.npy --b b.npy --out emd_plan.npy
```

---

## Verification & Python SciPy/NumPy Oracle

Run all MoonBit formatting, interface generation, type-checks, and cross-target tests:

```bash
moon fmt --check
moon info
moon check --deny-warn --target all
moon test --deny-warn --target all
moon build --target all
```

Run the 24-case end-to-end Python oracle suite (against `scipy.optimize.linear_sum_assignment`, `scipy.sparse.csgraph`, `scipy.optimize.linprog` HiGHS LP, `scipy.stats.wasserstein_distance`, exact bitmask DP for general graph matching, and NumPy `.npy` C/Fortran round-trips):

```bash
python3 scripts/oracle_verify.py
```

---

## License & Upstream Attribution

Licensed under the **Apache License, Version 2.0** (see [LICENSE](LICENSE) and [NOTICE](NOTICE)).

Algorithmic references acknowledged in `NOTICE`:
- **SciPy** (`BSD-3-Clause`): `linear_sum_assignment` (Jonker-Volgenant rectangular LSAP) & `csgraph` bipartite matching.
- **NetworkX** (`BSD-3-Clause`): `max_weight_matching` (Edmonds Blossom) & network flow references.
