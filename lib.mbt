///|
/// Returns the library semantic version string.
pub fn library_version() -> String {
  "0.1.0"
}

///|
/// Solver backend selection for `linear_sum_assignment`.
#derive(Eq, @debug.Debug)
pub(all) enum LapSolver {
  JonkerVolgenant
  KuhnMunkres
  SparseSap
  FlowSsp
}

///|
/// Returns the names of all major optimization algorithms exposed by `liufenyi/lap`.
pub fn supported_solvers() -> Array[String] {
  [
    "JonkerVolgenant", "KuhnMunkres", "MurtyKBest", "HopcroftKarp", "SparseSap",
    "EdmondsBlossom", "MinCostMaxFlow", "DinicMaxFlow", "SinkhornKnopp", "EarthMoversDistance",
    "Wasserstein1D",
  ]
}

///|
/// Unified entry point for the Linear Sum Assignment Problem, matching
/// `scipy.optimize.linear_sum_assignment` semantics across multiple solver backends.
pub fn linear_sum_assignment(
  cost : CostMatrix,
  maximize~ : Bool = false,
  solver~ : LapSolver = JonkerVolgenant,
) -> AssignmentResult raise LapError {
  match solver {
    JonkerVolgenant => jv_solve(cost, maximize~)
    KuhnMunkres => hungarian_solve(cost, maximize~)
    SparseSap => {
      cost.validate_no_nan()
      let nr = cost.rows
      let nc = cost.cols
      if nr == 0 || nc == 0 {
        return {
          row_ind: [],
          col_ind: [],
          total_cost: 0.0,
          u: Array::make(nr, 0.0),
          v: Array::make(nc, 0.0),
          maximize,
        }
      }
      let edges : Array[Edge] = []
      for r = 0; r < nr; r = r + 1 {
        for c = 0; c < nc; c = c + 1 {
          let w = cost.get(r, c)
          let work_w = if maximize { -w } else { w }
          if work_w == neg_inf() {
            raise LapError::NumericalError(
              "Unbounded entry at (\{r}, \{c}) for maximize=\{maximize}",
            )
          }
          if is_finite_f64(w) {
            edges.push(Edge::new(r, c, w))
          }
        }
      }
      let g = SparseBipartiteGraph::from_edges(nr, nc, edges)
      let res = sparse_min_cost_assignment(g, maximize~)
      {
        row_ind: res.left_ind,
        col_ind: res.right_ind,
        total_cost: res.total_weight,
        u: [],
        v: [],
        maximize,
      }
    }
    FlowSsp => {
      cost.validate_no_nan()
      let nr = cost.rows
      let nc = cost.cols
      if nr == 0 || nc == 0 {
        return {
          row_ind: [],
          col_ind: [],
          total_cost: 0.0,
          u: Array::make(nr, 0.0),
          v: Array::make(nc, 0.0),
          maximize,
        }
      }
      let transposed = nr > nc
      let w_r = if transposed { nc } else { nr }
      let w_c = if transposed { nr } else { nc }
      let s = w_r + w_c
      let t = s + 1
      let net = FlowNetwork::new(t + 1)
      let edge_ids = Array::make(w_r * w_c, -1)
      for r = 0; r < w_r; r = r + 1 {
        net.add_edge(s, r, 1.0, 0.0)
        for c = 0; c < w_c; c = c + 1 {
          let raw = if transposed { cost.get(c, r) } else { cost.get(r, c) }
          let w = if maximize { -raw } else { raw }
          if w == neg_inf() {
            raise LapError::NumericalError("Unbounded entry in FlowSsp LAP")
          }
          if w < pos_inf() {
            let eid = net.orig_edges.length()
            net.add_edge(r, w_r + c, 1.0, w)
            edge_ids[r * w_c + c] = eid
          }
        }
      }
      for c = 0; c < w_c; c = c + 1 {
        net.add_edge(w_r + c, t, 1.0, 0.0)
      }
      let flow = min_cost_max_flow(net, s, t)
      let cap_eps = max_f64(1.0e-7, 1.0e-9 * w_r.to_double())
      if flow.total_flow < w_r.to_double() - cap_eps {
        raise LapError::Infeasible("No feasible full assignment in FlowSsp LAP")
      }
      let pairs : Array[(Int32, Int32)] = []
      for r = 0; r < w_r; r = r + 1 {
        for c = 0; c < w_c; c = c + 1 {
          let eid = edge_ids[r * w_c + c]
          if eid >= 0 && flow.edge_flows[eid] > 0.5 {
            if transposed {
              pairs.push((c, r))
            } else {
              pairs.push((r, c))
            }
          }
        }
      }
      pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
      let row_ind : Array[Int32] = Array(capacity=pairs.length())
      let col_ind : Array[Int32] = Array(capacity=pairs.length())
      let mut total_cost = 0.0
      for p in pairs {
        row_ind.push(p.0)
        col_ind.push(p.1)
        total_cost = total_cost + cost.get(p.0, p.1)
      }
      { row_ind, col_ind, total_cost, u: [], v: [], maximize, }
    }
  }
}

///|
/// Computes up to `k` best distinct assignments via Murty's algorithm.
pub fn k_best_assignments(
  cost : CostMatrix,
  k : Int32,
  maximize~ : Bool = false,
) -> Array[KBestResult] raise LapError {
  murty_k_best(cost, k, maximize~)
}

///|
/// Computes maximum-cardinality bipartite matching (Hopcroft-Karp).
pub fn maximum_bipartite_matching(
  graph : SparseBipartiteGraph,
) -> BipartiteMatchingResult {
  hopcroft_karp(graph)
}

///|
/// Computes minimum/maximum weight full bipartite matching on a sparse CSR graph.
pub fn min_weight_full_bipartite_matching(
  graph : SparseBipartiteGraph,
  maximize~ : Bool = false,
) -> BipartiteMatchingResult raise LapError {
  sparse_min_cost_assignment(graph, maximize~)
}

///|
/// Computes maximum-weight general graph matching (Edmonds Blossom).
pub fn max_weight_matching(
  n : Int32,
  edges : Array[Edge],
  max_cardinality~ : Bool = false,
) -> GeneralMatchingResult raise LapError {
  blossom_max_weight_matching(n, edges, max_cardinality~)
}

///|
/// Computes unweighted maximum-cardinality general graph matching (Edmonds Blossom).
pub fn max_cardinality_matching(
  n : Int32,
  edges : Array[(Int32, Int32)],
) -> GeneralMatchingResult raise LapError {
  blossom_max_cardinality_matching(n, edges)
}

///|
/// Computes Min-Cost Max-Flow (or bounded Min-Cost Flow) on a directed network.
pub fn solve_min_cost_max_flow(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
  flow_limit~ : Double? = None,
) -> MinCostFlowResult raise LapError {
  min_cost_max_flow(net, source, sink, flow_limit~)
}

///|
/// Computes Dinic maximum s-t flow.
pub fn max_flow_dinic(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> MinCostFlowResult raise LapError {
  dinic_max_flow(net, source, sink)
}

///|
/// Computes Dinic maximum s-t flow (compatibility alias for `max_flow_dinic`).
pub fn solve_max_flow(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> MinCostFlowResult raise LapError {
  dinic_max_flow(net, source, sink)
}

///|
/// Computes residual reachable S-T minimum cut via Dinic's algorithm, returning
/// `(max_flow, s_side_mask, cut_edges)`.
pub fn min_cut_dinic(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> (Double, Array[Bool], Array[DirectedEdge]) raise LapError {
  dinic_min_cut(net, source, sink)
}

///|
/// Computes minimum vertex cover and maximum independent set on a bipartite graph via König's theorem.
pub fn bipartite_min_vertex_cover(
  graph : SparseBipartiteGraph,
) -> KonigCoverResult raise LapError {
  bipartite_konig_cover(graph)
}

///|
/// Computes minimum s-t cut.
pub fn solve_min_cut(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> MinCutResult raise LapError {
  min_cut(net, source, sink)
}

///|
/// Computes Sinkhorn-Knopp entropic Optimal Transport.
pub fn optimal_transport_sinkhorn(
  a : Array[Double],
  b : Array[Double],
  cost : CostMatrix,
  reg~ : Double = 0.1,
  max_iter~ : Int32 = 1000,
  tol~ : Double = 1.0e-9,
  normalize~ : Bool = true,
) -> SinkhornResult raise LapError {
  sinkhorn_knopp(a, b, cost, reg~, max_iter~, tol~, normalize~)
}

///|
/// Computes exact Earth Mover's Distance (discrete Kantorovich OT).
pub fn optimal_transport_emd(
  a : Array[Double],
  b : Array[Double],
  cost : CostMatrix,
  normalize~ : Bool = true,
) -> EmdResult raise LapError {
  earth_movers_distance(a, b, cost, normalize~)
}

///|
/// Computes exact 1D Wasserstein-1 distance.
pub fn wasserstein_distance_1d(
  u_values : Array[Double],
  v_values : Array[Double],
  u_weights~ : Array[Double]? = None,
  v_weights~ : Array[Double]? = None,
) -> Double raise LapError {
  wasserstein_1d(u_values, v_values, u_weights~, v_weights~)
}
