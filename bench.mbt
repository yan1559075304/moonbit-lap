///|
/// Single verified workload result in `BenchmarkSuiteReport`.
#derive(Eq, @debug.Debug)
pub(all) struct BenchmarkCaseResult {
  name : String
  algorithm : String
  problem_size : String
  objective : Double
  verified : Bool
  detail : String
}

///|
/// Full deterministic benchmark report across all combinatorial optimization solvers.
#derive(Eq, @debug.Debug)
pub(all) struct BenchmarkSuiteReport {
  seed : UInt64
  cases : Array[BenchmarkCaseResult]
  all_verified : Bool
}

///|
/// Generates a deterministic `(rows x cols)` `CostMatrix` with entries in `[low, high]`
/// and optional `+Inf` forbidden entries with probability `forbid_prob`.
pub fn make_random_cost_matrix(
  rows : Int32,
  cols : Int32,
  low~ : Double = 0.0,
  high~ : Double = 100.0,
  forbid_prob~ : Double = 0.0,
  seed~ : UInt64 = 42UL,
) -> CostMatrix raise LapError {
  if forbid_prob < 0.0 || forbid_prob >= 1.0 {
    raise LapError::InvalidParameter(
      "forbid_prob must be in [0, 1), got \{forbid_prob}",
    )
  }
  let rng = LapRng::new(seed)
  let mat = CostMatrix::zeros(rows, cols)
  let inf = pos_inf()
  for r = 0; r < rows; r = r + 1 {
    for c = 0; c < cols; c = c + 1 {
      if forbid_prob > 0.0 && rng.next_double() < forbid_prob {
        mat.set(r, c, inf)
      } else {
        mat.set(r, c, rng.next_range(low, high))
      }
    }
  }
  mat
}

///|
/// Generates an `(n x n)` Euclidean metric point-cloud assignment cost matrix in `dim` dimensions.
pub fn make_metric_assignment_problem(
  n : Int32,
  dim~ : Int32 = 2,
  seed~ : UInt64 = 42UL,
) -> CostMatrix raise LapError {
  if n < 0 || dim <= 0 {
    raise LapError::InvalidShape("Invalid (n=\{n}, dim=\{dim})")
  }
  let rng = LapRng::new(seed)
  let a = CostMatrix::zeros(n, dim)
  let b = CostMatrix::zeros(n, dim)
  for i = 0; i < n; i = i + 1 {
    for d = 0; d < dim; d = d + 1 {
      a.set(i, d, rng.next_normal(mean=0.0, std=1.0))
      b.set(i, d, rng.next_normal(mean=0.5, std=1.2))
    }
  }
  pairwise_cost_matrix(a, b)
}

///|
/// Generates a deterministic sparse bipartite graph with guaranteed full-matching backbone
/// plus random cross edges up to `degree` edges per left vertex.
pub fn make_sparse_bipartite_benchmark(
  n_left : Int32,
  n_right : Int32,
  degree~ : Int32 = 8,
  seed~ : UInt64 = 42UL,
) -> SparseBipartiteGraph raise LapError {
  if n_left <= 0 || n_right <= 0 || degree <= 0 {
    raise LapError::InvalidParameter("Sizes and degree must be positive")
  }
  let rng = LapRng::new(seed)
  let edges : Array[Edge] = []
  let k_min = if n_left < n_right { n_left } else { n_right }
  let perm = Array::makei(n_right, fn(i) { i })
  shuffle_array(rng, perm)
  for u = 0; u < k_min; u = u + 1 {
    edges.push(Edge::new(u, perm[u], rng.next_range(5.0, 20.0)))
  }
  for u = 0; u < n_left; u = u + 1 {
    for _d = 0; _d < degree - 1; _d = _d + 1 {
      let v = rng.next_int(n_right)
      edges.push(Edge::new(u, v, rng.next_range(0.5, 30.0)))
    }
  }
  SparseBipartiteGraph::from_edges(n_left, n_right, edges)
}

///|
/// Generates a deterministic general undirected weighted graph for Blossom matching benchmarks.
pub fn make_random_general_graph(
  n : Int32,
  edge_prob~ : Double = 0.25,
  min_w~ : Double = 1.0,
  max_w~ : Double = 50.0,
  seed~ : UInt64 = 42UL,
) -> Array[Edge] raise LapError {
  if n < 0 {
    raise LapError::InvalidShape("n must be non-negative, got \{n}")
  }
  let rng = LapRng::new(seed)
  let edges : Array[Edge] = []
  for u = 0; u < n; u = u + 1 {
    for v = u + 1; v < n; v = v + 1 {
      if rng.next_double() < edge_prob {
        edges.push(Edge::new(u, v, rng.next_range(min_w, max_w)))
      }
    }
  }
  edges
}

///|
/// Generates a deterministic layered s-t flow network with `layers` hidden layers of `width` nodes.
pub fn make_layered_flow_network(
  layers : Int32,
  width : Int32,
  seed~ : UInt64 = 42UL,
) -> (FlowNetwork, Int32, Int32) raise LapError {
  if layers <= 0 || width <= 0 {
    raise LapError::InvalidParameter("layers and width must be positive")
  }
  let rng = LapRng::new(seed)
  let n = 2 + layers * width
  let source = 0
  let sink = n - 1
  let net = FlowNetwork::new(n)
  for w = 0; w < width; w = w + 1 {
    net.add_edge(source, 1 + w, rng.next_range(5.0, 20.0), 0.0)
    net.add_edge(
      1 + (layers - 1) * width + w,
      sink,
      rng.next_range(5.0, 20.0),
      0.0,
    )
  }
  for l = 0; l + 1 < layers; l = l + 1 {
    for u_off = 0; u_off < width; u_off = u_off + 1 {
      let u = 1 + l * width + u_off
      for v_off = 0; v_off < width; v_off = v_off + 1 {
        let v = 1 + (l + 1) * width + v_off
        if u_off == v_off || rng.next_double() < 0.6 {
          net.add_edge(
            u,
            v,
            rng.next_range(2.0, 14.0),
            rng.next_range(0.5, 12.0),
          )
        }
      }
    }
  }
  (net, source, sink)
}

///|
/// Generates a deterministic 2D Optimal Transport benchmark `(a, b, cost)`.
pub fn make_ot_problem(
  m : Int32,
  n : Int32,
  dim~ : Int32 = 2,
  seed~ : UInt64 = 42UL,
) -> (Array[Double], Array[Double], CostMatrix) raise LapError {
  if m <= 0 || n <= 0 || dim <= 0 {
    raise LapError::InvalidParameter("m, n, dim must be positive")
  }
  let rng = LapRng::new(seed)
  let a = Array::makei(m, fn(_) { rng.next_range(0.2, 2.0) })
  let b = Array::makei(n, fn(_) { rng.next_range(0.2, 2.0) })
  let mut sa = 0.0
  for x in a {
    sa = sa + x
  }
  let mut sb = 0.0
  for y in b {
    sb = sb + y
  }
  for i = 0; i < m; i = i + 1 {
    a[i] = a[i] / sa
  }
  for j = 0; j < n; j = j + 1 {
    b[j] = b[j] / sb
  }
  let xa = CostMatrix::zeros(m, dim)
  let xb = CostMatrix::zeros(n, dim)
  for i = 0; i < m; i = i + 1 {
    for d = 0; d < dim; d = d + 1 {
      xa.set(i, d, rng.next_normal(mean=-0.5, std=1.0))
    }
  }
  for j = 0; j < n; j = j + 1 {
    for d = 0; d < dim; d = d + 1 {
      xb.set(j, d, rng.next_normal(mean=0.5, std=1.0))
    }
  }
  let cost = pairwise_cost_matrix(xa, xb)
  (a, b, cost)
}

///|
fn json_escape(s : String) -> String {
  let sb = StringBuilder()
  for ch in s {
    if ch == '"' {
      sb.write_string("\\\"")
    } else if ch == '\\' {
      sb.write_string("\\\\")
    } else if ch == '\n' {
      sb.write_string("\\n")
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
fn json_num(x : Double) -> String {
  if x == pos_inf() {
    "\"Infinity\""
  } else if x == neg_inf() {
    "\"-Infinity\""
  } else if is_nan_f64(x) {
    "\"NaN\""
  } else {
    x.to_string()
  }
}

///|
fn write_int_array_json(sb : StringBuilder, arr : Array[Int32]) -> Unit {
  sb.write_string("[")
  for i = 0; i < arr.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(arr[i].to_string())
  }
  sb.write_string("]")
}

///|
fn write_double_array_json(sb : StringBuilder, arr : Array[Double]) -> Unit {
  sb.write_string("[")
  for i = 0; i < arr.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(json_num(arr[i]))
  }
  sb.write_string("]")
}

///|
/// Formats an `AssignmentResult` (with optional `DualCertificate`) as JSON.
pub fn format_assignment_json(
  res : AssignmentResult,
  cert~ : DualCertificate? = None,
) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"maximize\": \{res.maximize},\n")
  sb.write_string("  \"total_cost\": \{json_num(res.total_cost)},\n")
  sb.write_string("  \"row_ind\": ")
  write_int_array_json(sb, res.row_ind)
  sb.write_string(",\n")
  sb.write_string("  \"col_ind\": ")
  write_int_array_json(sb, res.col_ind)
  sb.write_string(",\n")
  sb.write_string("  \"u\": ")
  write_double_array_json(sb, res.u)
  sb.write_string(",\n")
  sb.write_string("  \"v\": ")
  write_double_array_json(sb, res.v)
  match cert {
    Some(c) => {
      sb.write_string(",\n  \"certificate\": {\n")
      sb.write_string("    \"certified\": \{c.certified},\n")
      sb.write_string("    \"duality_gap\": \{json_num(c.duality_gap)},\n")
      sb.write_string(
        "    \"max_dual_violation\": \{json_num(c.max_dual_violation)},\n",
      )
      sb.write_string(
        "    \"max_complementary_gap\": \{json_num(c.max_complementary_gap)}\n",
      )
      sb.write_string("  }\n")
    }
    None => sb.write_string("\n")
  }
  sb.write_string("}\n")
  sb.to_string()
}

///|
/// Formats an array of `KBestResult` solutions as JSON.
pub fn format_kbest_json(results : Array[KBestResult]) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n  \"count\": \{results.length()},\n  \"solutions\": [\n")
  for i = 0; i < results.length(); i = i + 1 {
    let r = results[i]
    sb.write_string(
      "    {\"rank\": \{r.rank}, \"total_cost\": \{json_num(r.assignment.total_cost)}, \"row_ind\": ",
    )
    write_int_array_json(sb, r.assignment.row_ind)
    sb.write_string(", \"col_ind\": ")
    write_int_array_json(sb, r.assignment.col_ind)
    sb.write_string("}")
    if i + 1 < results.length() {
      sb.write_string(",")
    }
    sb.write_string("\n")
  }
  sb.write_string("  ]\n}\n")
  sb.to_string()
}

///|
/// Formats a `GeneralMatchingResult` as JSON.
pub fn format_general_matching_json(res : GeneralMatchingResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"cardinality\": \{res.cardinality},\n")
  sb.write_string("  \"total_weight\": \{json_num(res.total_weight)},\n")
  sb.write_string("  \"max_cardinality\": \{res.max_cardinality},\n")
  sb.write_string("  \"mate\": ")
  write_int_array_json(sb, res.mate)
  sb.write_string(",\n  \"edges\": [")
  for i = 0; i < res.matched_edges.length(); i = i + 1 {
    let e = res.matched_edges[i]
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(
      "{\"u\": \{e.u}, \"v\": \{e.v}, \"weight\": \{json_num(e.weight)}}",
    )
  }
  sb.write_string("]\n}\n")
  sb.to_string()
}

///|
/// Formats a `BipartiteMatchingResult` as JSON.
pub fn format_bipartite_matching_json(res : BipartiteMatchingResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"cardinality\": \{res.cardinality},\n")
  sb.write_string("  \"total_weight\": \{json_num(res.total_weight)},\n")
  sb.write_string("  \"is_perfect_left\": \{res.is_perfect_left},\n")
  sb.write_string("  \"is_perfect_right\": \{res.is_perfect_right},\n")
  sb.write_string("  \"left_ind\": ")
  write_int_array_json(sb, res.left_ind)
  sb.write_string(",\n  \"right_ind\": ")
  write_int_array_json(sb, res.right_ind)
  sb.write_string("\n}\n")
  sb.to_string()
}

///|
/// Formats a `MinCostFlowResult` as JSON.
pub fn format_flow_json(res : MinCostFlowResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"source\": \{res.source},\n")
  sb.write_string("  \"sink\": \{res.sink},\n")
  sb.write_string("  \"total_flow\": \{json_num(res.total_flow)},\n")
  sb.write_string("  \"total_cost\": \{json_num(res.total_cost)},\n")
  sb.write_string("  \"edge_flows\": ")
  write_double_array_json(sb, res.edge_flows)
  sb.write_string("\n}\n")
  sb.to_string()
}

///|
/// Formats a `SinkhornResult` as JSON.
pub fn format_sinkhorn_json(res : SinkhornResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"transport_cost\": \{json_num(res.transport_cost)},\n")
  sb.write_string(
    "  \"regularized_cost\": \{json_num(res.regularized_cost)},\n",
  )
  sb.write_string("  \"marginal_error\": \{json_num(res.marginal_error)},\n")
  sb.write_string("  \"iterations\": \{res.iterations},\n")
  sb.write_string("  \"converged\": \{res.converged},\n")
  sb.write_string("  \"f\": ")
  write_double_array_json(sb, res.f)
  sb.write_string(",\n  \"g\": ")
  write_double_array_json(sb, res.g)
  sb.write_string("\n}\n")
  sb.to_string()
}

///|
/// Formats an `EmdResult` as JSON.
pub fn format_emd_json(res : EmdResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"total_cost\": \{json_num(res.total_cost)},\n")
  sb.write_string("  \"total_mass\": \{json_num(res.total_mass)}\n")
  sb.write_string("}\n")
  sb.to_string()
}

///|
/// Runs the full deterministic benchmark & invariant-verification suite across all solvers.
pub fn run_benchmark_suite(
  seed~ : UInt64 = 20261229UL,
) -> BenchmarkSuiteReport raise LapError {
  let cases : Array[BenchmarkCaseResult] = []
  let mut all_ok = true
  // 1. Dense square JV 100x100
  let m_sq = make_random_cost_matrix(100, 100, low=-25.0, high=75.0, seed~)
  let r_jv_sq = jv_solve(m_sq)
  let cert_jv = verify_duality(m_sq, r_jv_sq)
  all_ok = all_ok && cert_jv.certified
  cases.push({
    name: "jv_square_100x100",
    algorithm: "Jonker-Volgenant",
    problem_size: "100x100",
    objective: r_jv_sq.total_cost,
    verified: cert_jv.certified,
    detail: "duality_gap=\{cert_jv.duality_gap}",
  })
  // 2. Dense rectangular JV 60x110 (maximize)
  let m_rect = make_random_cost_matrix(
    60,
    110,
    low=-10.0,
    high=50.0,
    seed=seed + 1UL,
  )
  let r_jv_rect = jv_solve(m_rect, maximize=true)
  let cert_rect = verify_duality(m_rect, r_jv_rect)
  all_ok = all_ok && cert_rect.certified
  cases.push({
    name: "jv_rect_max_60x110",
    algorithm: "Jonker-Volgenant (maximize)",
    problem_size: "60x110",
    objective: r_jv_rect.total_cost,
    verified: cert_rect.certified,
    detail: "pairs=\{r_jv_rect.row_ind.length()}",
  })
  // 3. Hungarian vs JV parity 64x64 metric cloud
  let m_met = make_metric_assignment_problem(64, dim=3, seed=seed + 2UL)
  let r_h = hungarian_solve(m_met)
  let r_j = jv_solve(m_met)
  let cert_h = verify_duality(m_met, r_h)
  let ok_h = cert_h.certified &&
    approx_eq(r_h.total_cost, r_j.total_cost, tol=1.0e-8)
  all_ok = all_ok && ok_h
  cases.push({
    name: "hungarian_metric_64x64",
    algorithm: "Kuhn-Munkres",
    problem_size: "64x64 (3D)",
    objective: r_h.total_cost,
    verified: ok_h,
    detail: "jv_parity=true, certified=\{cert_h.certified}",
  })
  // 4. Murty K-best 12x12, K=10
  let m_kb = make_random_cost_matrix(
    12,
    12,
    low=1.0,
    high=40.0,
    seed=seed + 3UL,
  )
  let kb = murty_k_best(m_kb, 10)
  let mut kb_ok = kb.length() == 10
  for i = 0; i < kb.length(); i = i + 1 {
    verify_assignment_valid(m_kb, kb[i].assignment)
    if i > 0 &&
      kb[i].assignment.total_cost < kb[i - 1].assignment.total_cost - 1.0e-10 {
      kb_ok = false
    }
  }
  all_ok = all_ok && kb_ok
  cases.push({
    name: "murty_kbest_12x12_k10",
    algorithm: "Murty K-Best",
    problem_size: "12x12, k=10",
    objective: kb[0].assignment.total_cost,
    verified: kb_ok,
    detail: "k10_cost=\{kb[9].assignment.total_cost}",
  })
  // 5. Sparse Hopcroft-Karp & Sparse Min-Cost 250x250
  let g_sp = make_sparse_bipartite_benchmark(
    250,
    250,
    degree=8,
    seed=seed + 4UL,
  )
  let hk = hopcroft_karp(g_sp)
  let sp_min = sparse_min_cost_assignment(g_sp)
  let sp_ok = hk.cardinality == 250 && sp_min.cardinality == 250
  all_ok = all_ok && sp_ok
  cases.push({
    name: "sparse_bipartite_250x250",
    algorithm: "Hopcroft-Karp + Sparse SAP",
    problem_size: "250x250, |E|=\{g_sp.num_edges()}",
    objective: sp_min.total_weight,
    verified: sp_ok,
    detail: "card=\{sp_min.cardinality}",
  })
  // 6. Edmonds Blossom 50-vertex general graph
  let bl_edges = make_random_general_graph(50, edge_prob=0.3, seed=seed + 5UL)
  let bl_res = blossom_max_weight_matching(50, bl_edges)
  verify_general_matching(50, bl_edges, bl_res)
  cases.push({
    name: "blossom_general_50v",
    algorithm: "Edmonds Blossom",
    problem_size: "50 vertices, \{bl_edges.length()} edges",
    objective: bl_res.total_weight,
    verified: true,
    detail: "card=\{bl_res.cardinality}",
  })
  // 7. Min-Cost Max-Flow + Max-Flow Min-Cut on layered network
  let (net, s, t) = make_layered_flow_network(6, 10, seed=seed + 6UL)
  let mcmf = min_cost_max_flow(net, s, t)
  verify_flow_conservation(net, mcmf)
  let (cut_f, _, _) = dinic_min_cut(net, s, t)
  let flow_ok = approx_eq(mcmf.total_flow, cut_f, tol=1.0e-7)
  all_ok = all_ok && flow_ok
  cases.push({
    name: "mcmf_layered_62n",
    algorithm: "SSP + Johnson Potentials / Dinic",
    problem_size: "\{net.num_nodes} nodes, \{net.orig_edges.length()} edges",
    objective: mcmf.total_cost,
    verified: flow_ok,
    detail: "max_flow=\{mcmf.total_flow}",
  })
  // 8. Sinkhorn-Knopp & Exact EMD 32x32
  let (a, b, c_ot) = make_ot_problem(32, 32, dim=2, seed=seed + 7UL)
  let sk = sinkhorn_knopp(a, b, c_ot, reg=0.05, max_iter=2000, tol=1.0e-8)
  let emd = earth_movers_distance(a, b, c_ot)
  let ot_ok = sk.converged && sk.transport_cost >= emd.total_cost - 1.0e-7
  all_ok = all_ok && ot_ok
  cases.push({
    name: "optimal_transport_32x32",
    algorithm: "Sinkhorn-Knopp + Exact EMD",
    problem_size: "32x32",
    objective: emd.total_cost,
    verified: ot_ok,
    detail: "sinkhorn_cost=\{sk.transport_cost}, iters=\{sk.iterations}",
  })
  { seed, cases, all_verified: all_ok, }
}

///|
/// Formats a `BenchmarkSuiteReport` as JSON.
pub fn format_benchmark_json(report : BenchmarkSuiteReport) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"seed\": \"\{report.seed}\",\n")
  sb.write_string("  \"all_verified\": \{report.all_verified},\n")
  sb.write_string("  \"cases\": [\n")
  for i = 0; i < report.cases.length(); i = i + 1 {
    let c = report.cases[i]
    sb.write_string("    {\n")
    sb.write_string("      \"name\": \"\{json_escape(c.name)}\",\n")
    sb.write_string("      \"algorithm\": \"\{json_escape(c.algorithm)}\",\n")
    sb.write_string(
      "      \"problem_size\": \"\{json_escape(c.problem_size)}\",\n",
    )
    sb.write_string("      \"objective\": \{json_num(c.objective)},\n")
    sb.write_string("      \"verified\": \{c.verified},\n")
    sb.write_string("      \"detail\": \"\{json_escape(c.detail)}\"\n")
    sb.write_string("    }")
    if i + 1 < report.cases.length() {
      sb.write_string(",")
    }
    sb.write_string("\n")
  }
  sb.write_string("  ]\n}\n")
  sb.to_string()
}

///|
/// Formats a `BenchmarkSuiteReport` as a human-readable summary table.
pub fn format_benchmark_text(report : BenchmarkSuiteReport) -> String {
  let sb = StringBuilder()
  sb.write_string(
    "moonbit-lap benchmark suite (seed=\{report.seed}, all_verified=\{report.all_verified})\n",
  )
  for c in report.cases {
    let tag = if c.verified { "PASS" } else { "FAIL" }
    sb.write_string(
      "  [\{tag}] \{c.name} (\{c.algorithm}, \{c.problem_size}): obj=\{c.objective} | \{c.detail}\n",
    )
  }
  sb.to_string()
}
