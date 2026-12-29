///|
/// Telemetry produced alongside a Dinic maximum-flow solve.
#derive(Eq, @debug.Debug)
pub(all) struct DinicDiagnostics {
  total_flow : Double
  phases : Int32
  augmentations : Int32
  reachable_from_source : Int32
  saturated_edge_count : Int32
}

///|
/// König's theorem certificate on a bipartite graph:
/// minimum vertex cover $K$ and maximum independent set $I = V \setminus K$.
#derive(Eq, @debug.Debug)
pub(all) struct KonigCoverResult {
  left_cover : Array[Int32]
  right_cover : Array[Int32]
  left_independent_set : Array[Int32]
  right_independent_set : Array[Int32]
  cover_size : Int32
  independent_set_size : Int32
  matching_cardinality : Int32
  matched_left : Array[Int32]
  matched_right : Array[Int32]
  verified : Bool
}

///|
priv struct DinicArc {
  to : Int32
  rev : Int32
  mut cap : Double
}

///|
fn build_dinic_residual(
  net : FlowNetwork,
) -> (Array[Array[DinicArc]], Array[(Int32, Int32)]) {
  let adj : Array[Array[DinicArc]] = Array::makei(net.num_nodes, fn(_) { [] })
  let edge_loc : Array[(Int32, Int32)] = Array(capacity=net.orig_edges.length())
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    let u = e.from
    let v = e.to
    let fwd_idx = adj[u].length()
    let rev_idx = if u == v { fwd_idx + 1 } else { adj[v].length() }
    adj[u].push({ to: v, rev: rev_idx, cap: e.capacity, })
    adj[v].push({ to: u, rev: fwd_idx, cap: 0.0, })
    edge_loc.push((u, fwd_idx))
  }
  (adj, edge_loc)
}

///|
fn run_dinic_core(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> (MinCostFlowResult, Array[Array[DinicArc]], DinicDiagnostics) raise LapError {
  validate_source_sink(net, source, sink)
  let n = net.num_nodes
  let (adj, edge_loc) = build_dinic_residual(net)
  let mut cap_scale = 0.0
  for e in net.orig_edges {
    if is_finite_f64(e.capacity) && e.capacity > cap_scale {
      cap_scale = e.capacity
    }
  }
  if cap_scale <= 0.0 {
    cap_scale = 1.0
  }
  let eps = max_f64(1.0e-30, 1.0e-12 * cap_scale)
  let level = Array::make(n, -1)
  let iter = Array::make(n, 0)
  let queue : Array[Int32] = []
  fn bfs() -> Bool {
    for i = 0; i < n; i = i + 1 {
      level[i] = -1
    }
    level[source] = 0
    queue.clear()
    queue.push(source)
    let mut head = 0
    while head < queue.length() {
      let v = queue[head]
      head = head + 1
      let list = adj[v]
      for idx = 0; idx < list.length(); idx = idx + 1 {
        let arc = list[idx]
        if arc.cap > eps && level[arc.to] < 0 {
          level[arc.to] = level[v] + 1
          queue.push(arc.to)
        }
      }
    }
    level[sink] >= 0
  }

  let path_v : Array[Int32] = []
  let path_e : Array[Int32] = []
  let path_push : Array[Double] = []
  fn dfs_iter() -> Double {
    path_v.clear()
    path_e.clear()
    path_push.clear()
    path_v.push(source)
    path_push.push(pos_inf())
    while !path_v.is_empty() {
      let top = path_v.length() - 1
      let v = path_v[top]
      let pushed = path_push[top]
      if v == sink {
        for k = 0; k < top; k = k + 1 {
          let u = path_v[k]
          let idx = path_e[k]
          let to = adj[u][idx].to
          let rev = adj[u][idx].rev
          adj[u][idx].cap = adj[u][idx].cap - pushed
          adj[to][rev].cap = adj[to][rev].cap + pushed
        }
        return pushed
      }
      let list = adj[v]
      let mut advanced = false
      while iter[v] < list.length() {
        let idx = iter[v]
        let arc = list[idx]
        if arc.cap > eps && level[v] + 1 == level[arc.to] {
          let avail = if pushed < arc.cap { pushed } else { arc.cap }
          if avail > eps {
            path_e.push(idx)
            path_v.push(arc.to)
            path_push.push(avail)
            advanced = true
            break
          }
        }
        iter[v] = iter[v] + 1
      }
      if !advanced {
        // Dead-end pruning prevents revisiting exhausted vertices within the phase.
        level[v] = -1
        let _ = path_v.pop()
        let _ = path_push.pop()
        if !path_e.is_empty() {
          let _ = path_e.pop()
          let parent = path_v[path_v.length() - 1]
          iter[parent] = iter[parent] + 1
        }
      }
    }
    0.0
  }

  let mut total_flow = 0.0
  let mut phases = 0
  let mut augmentations = 0
  while bfs() {
    phases = phases + 1
    for i = 0; i < n; i = i + 1 {
      iter[i] = 0
    }
    while true {
      let pushed = dfs_iter()
      if pushed <= eps {
        break
      }
      total_flow = total_flow + pushed
      augmentations = augmentations + 1
    }
  }
  let edge_flows : Array[Double] = Array(capacity=net.orig_edges.length())
  let mut total_cost = 0.0
  let mut saturated = 0
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let (u, idx) = edge_loc[i]
    let cap_left = adj[u][idx].cap
    let raw_f = net.orig_edges[i].capacity - cap_left
    let f = if abs_f64(raw_f) <= eps { 0.0 } else { raw_f }
    edge_flows.push(f)
    total_cost = total_cost + f * net.orig_edges[i].cost
    if net.orig_edges[i].capacity > eps && cap_left <= eps {
      saturated = saturated + 1
    }
  }
  // Count vertices still reachable from source in the final residual graph.
  let vis = Array::make(n, false)
  let rq = [source]
  vis[source] = true
  let mut rhead = 0
  while rhead < rq.length() {
    let u = rq[rhead]
    rhead = rhead + 1
    for arc in adj[u] {
      if arc.cap > eps && !vis[arc.to] {
        vis[arc.to] = true
        rq.push(arc.to)
      }
    }
  }
  let res : MinCostFlowResult = {
    total_flow,
    total_cost,
    edge_flows,
    source,
    sink,
  }
  let diag : DinicDiagnostics = {
    total_flow,
    phases,
    augmentations,
    reachable_from_source: rq.length(),
    saturated_edge_count: saturated,
  }
  (res, adj, diag)
}

///|
/// Computes maximum s-t flow using Dinic's algorithm (BFS level graph + current-arc DFS
/// with dead-end pruning).
pub fn dinic_max_flow(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> MinCostFlowResult raise LapError {
  let (res, _, _) = run_dinic_core(net, source, sink)
  verify_flow_conservation(net, res)
  res
}

///|
/// Computes Dinic maximum s-t flow together with phase/augmentation/reachability diagnostics.
pub fn dinic_max_flow_with_diagnostics(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> (MinCostFlowResult, DinicDiagnostics) raise LapError {
  let (res, _, diag) = run_dinic_core(net, source, sink)
  verify_flow_conservation(net, res)
  (res, diag)
}

///|
/// Extracts the residual reachable S-T minimum cut after running Dinic's max-flow.
///
/// Returns `(max_flow, s_side_mask, cut_edges)` where:
/// - `max_flow` is the exact maximum s-t flow value;
/// - `s_side_mask[v]` is `true` iff vertex `v` is reachable from `source` in the final residual graph;
/// - `cut_edges` are all directed edges `(u -> v)` crossing from `S` (`s_side_mask[u]`) to `T` (`!s_side_mask[v]`).
///
/// Automatically verifies the Max-Flow == Min-Cut capacity theorem (`sum(cut_edges.capacity) == max_flow`).
pub fn dinic_min_cut(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> (Double, Array[Bool], Array[DirectedEdge]) raise LapError {
  let (res, adj, _) = run_dinic_core(net, source, sink)
  let n = net.num_nodes
  let mut cap_scale = 0.0
  for e in net.orig_edges {
    if is_finite_f64(e.capacity) && e.capacity > cap_scale {
      cap_scale = e.capacity
    }
  }
  if cap_scale <= 0.0 {
    cap_scale = 1.0
  }
  let eps = max_f64(1.0e-30, 1.0e-12 * cap_scale)
  let s_side_mask = Array::make(n, false)
  let queue = [source]
  s_side_mask[source] = true
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head = head + 1
    let list = adj[u]
    for idx = 0; idx < list.length(); idx = idx + 1 {
      let arc = list[idx]
      if arc.cap > eps && !s_side_mask[arc.to] {
        s_side_mask[arc.to] = true
        queue.push(arc.to)
      }
    }
  }
  let cut_edges : Array[DirectedEdge] = []
  for e in net.orig_edges {
    if s_side_mask[e.from] && !s_side_mask[e.to] {
      cut_edges.push(e)
    }
  }
  verify_min_cut_theorem(
    net,
    source,
    sink,
    res.total_flow,
    s_side_mask,
    cut_edges,
  )
  (res.total_flow, s_side_mask, cut_edges)
}

///|
/// Verifies that `(s_side_mask, cut_edges)` forms a valid `source`-`sink` cut whose capacity
/// matches `max_flow` within `tol`, proving the Max-Flow Min-Cut theorem.
pub fn verify_min_cut_theorem(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
  max_flow : Double,
  s_side_mask : Array[Bool],
  cut_edges : Array[DirectedEdge],
  tol~ : Double = 1.0e-7,
) -> Unit raise LapError {
  validate_source_sink(net, source, sink)
  if s_side_mask.length() != net.num_nodes {
    raise LapError::InvalidShape(
      "s_side_mask length \{s_side_mask.length()} != num_nodes \{net.num_nodes}",
    )
  }
  if !s_side_mask[source] {
    raise LapError::NumericalError("Source \{source} must belong to S side")
  }
  if s_side_mask[sink] {
    raise LapError::NumericalError(
      "Sink \{sink} is reachable from source in residual graph (flow not maximal)",
    )
  }
  let mut expected_cut_count = 0
  let mut expected_cap = 0.0
  for e in net.orig_edges {
    if s_side_mask[e.from] && !s_side_mask[e.to] {
      expected_cut_count = expected_cut_count + 1
      expected_cap = expected_cap + e.capacity
    }
  }
  if cut_edges.length() != expected_cut_count {
    raise LapError::InvalidShape(
      "cut_edges length \{cut_edges.length()} != expected crossing edge count \{expected_cut_count}",
    )
  }
  let mut cut_cap = 0.0
  for ce in cut_edges {
    if !s_side_mask[ce.from] || s_side_mask[ce.to] {
      raise LapError::NumericalError(
        "Cut edge (\{ce.from} -> \{ce.to}) does not cross from S to T",
      )
    }
    cut_cap = cut_cap + ce.capacity
  }
  let eff_tol = max_f64(tol, 1.0e-9 * max_f64(1.0, max_flow))
  if !approx_eq(cut_cap, expected_cap, tol=eff_tol) {
    raise LapError::NumericalError(
      "Cut edge capacity sum \{cut_cap} != crossing capacity \{expected_cap}",
    )
  }
  if !approx_eq(cut_cap, max_flow, tol=eff_tol) {
    raise LapError::NumericalError(
      "Max-Flow Min-Cut theorem violated: max_flow=\{max_flow}, cut_capacity=\{cut_cap}",
    )
  }
}

///|
/// Builds a multi-source, multi-sink `FlowNetwork` by adding a super-source and super-sink
/// connected to the given `(vertex, capacity)` terminals. Returns `(network, super_source, super_sink)`.
pub fn make_multi_terminal_flow_network(
  num_nodes : Int32,
  edges : Array[DirectedEdge],
  sources : Array[(Int32, Double)],
  sinks : Array[(Int32, Double)],
) -> (FlowNetwork, Int32, Int32) raise LapError {
  if num_nodes < 0 {
    raise LapError::InvalidShape(
      "num_nodes must be non-negative, got \{num_nodes}",
    )
  }
  let super_s = num_nodes
  let super_t = num_nodes + 1
  let net = FlowNetwork::new(num_nodes + 2)
  for e in edges {
    net.add_edge(e.from, e.to, e.capacity, e.cost)
  }
  for pair in sources {
    let (v, cap) = pair
    if v < 0 || v >= num_nodes {
      raise LapError::InvalidShape(
        "Source terminal \{v} out of bounds [0, \{num_nodes})",
      )
    }
    net.add_edge(super_s, v, cap, 0.0)
  }
  for pair in sinks {
    let (v, cap) = pair
    if v < 0 || v >= num_nodes {
      raise LapError::InvalidShape(
        "Sink terminal \{v} out of bounds [0, \{num_nodes})",
      )
    }
    net.add_edge(v, super_t, cap, 0.0)
  }
  (net, super_s, super_t)
}

///|
/// Solves unweighted maximum-cardinality bipartite matching on `graph` via Dinic's
/// unit-capacity $O(E\sqrt{V})$ network flow reduction.
pub fn dinic_bipartite_matching(
  graph : SparseBipartiteGraph,
) -> BipartiteMatchingResult raise LapError {
  let nl = graph.n_left
  let nr = graph.n_right
  let s = nl + nr
  let t = s + 1
  let net = FlowNetwork::new(t + 1)
  for u = 0; u < nl; u = u + 1 {
    net.add_edge(s, u, 1.0, 0.0)
  }
  let edge_ids : Array[(Int32, Int32, Double, Int32)] = []
  for u = 0; u < nl; u = u + 1 {
    let start = graph.row_ptr[u]
    let stop = graph.row_ptr[u + 1]
    for p = start; p < stop; p = p + 1 {
      let v = graph.col_idx[p]
      let eid = net.orig_edges.length()
      net.add_edge(u, nl + v, 1.0, 0.0)
      edge_ids.push((u, v, graph.weights[p], eid))
    }
  }
  for v = 0; v < nr; v = v + 1 {
    net.add_edge(nl + v, t, 1.0, 0.0)
  }
  let flow = dinic_max_flow(net, s, t)
  let left_ind : Array[Int32] = []
  let right_ind : Array[Int32] = []
  let mut total_weight = 0.0
  for item in edge_ids {
    let (u, v, w, eid) = item
    if flow.edge_flows[eid] > 0.5 {
      left_ind.push(u)
      right_ind.push(v)
      total_weight = total_weight + w
    }
  }
  let card = left_ind.length()
  {
    left_ind,
    right_ind,
    cardinality: card,
    total_weight,
    is_perfect_left: card == nl,
    is_perfect_right: card == nr,
  }
}

///|
/// Computes a minimum vertex cover and complementary maximum independent set on a bipartite
/// graph via König's theorem:
/// 1. Compute a maximum-cardinality matching via Hopcroft-Karp;
/// 2. Run alternating BFS from all unmatched left vertices (left->right along non-matching edges,
///    right->left along matching edges) to obtain reachable sets $Z_L, Z_R$;
/// 3. Return cover $K = (L \setminus Z_L) \cup Z_R$ and independent set $I = Z_L \cup (R \setminus Z_R)$;
/// 4. Verify $|K| = |\text{matching}|$, $|K| + |I| = |L| + |R|$, and 100% edge coverage.
pub fn bipartite_konig_cover(
  graph : SparseBipartiteGraph,
) -> KonigCoverResult raise LapError {
  let matching = hopcroft_karp(graph)
  let nl = graph.n_left
  let nr = graph.n_right
  let pair_u = Array::make(nl, -1)
  let pair_v = Array::make(nr, -1)
  for k = 0; k < matching.left_ind.length(); k = k + 1 {
    let u = matching.left_ind[k]
    let v = matching.right_ind[k]
    pair_u[u] = v
    pair_v[v] = u
  }
  let vis_l = Array::make(nl, false)
  let vis_r = Array::make(nr, false)
  let queue : Array[Int32] = []
  for u = 0; u < nl; u = u + 1 {
    if pair_u[u] == -1 {
      vis_l[u] = true
      queue.push(u)
    }
  }
  let mut head = 0
  while head < queue.length() {
    let u = queue[head]
    head = head + 1
    let start = graph.row_ptr[u]
    let stop = graph.row_ptr[u + 1]
    for p = start; p < stop; p = p + 1 {
      let v = graph.col_idx[p]
      // Follow non-matching edge u -> v, then matching edge v -> pair_v[v].
      if v != pair_u[u] && !vis_r[v] {
        vis_r[v] = true
        let pu = pair_v[v]
        if pu != -1 && !vis_l[pu] {
          vis_l[pu] = true
          queue.push(pu)
        }
      }
    }
  }
  let left_cover : Array[Int32] = []
  let left_independent_set : Array[Int32] = []
  for u = 0; u < nl; u = u + 1 {
    if vis_l[u] {
      left_independent_set.push(u)
    } else {
      left_cover.push(u)
    }
  }
  let right_cover : Array[Int32] = []
  let right_independent_set : Array[Int32] = []
  for v = 0; v < nr; v = v + 1 {
    if vis_r[v] {
      right_cover.push(v)
    } else {
      right_independent_set.push(v)
    }
  }
  let res : KonigCoverResult = {
    left_cover,
    right_cover,
    left_independent_set,
    right_independent_set,
    cover_size: left_cover.length() + right_cover.length(),
    independent_set_size: left_independent_set.length() +
    right_independent_set.length(),
    matching_cardinality: matching.cardinality,
    matched_left: matching.left_ind,
    matched_right: matching.right_ind,
    verified: true,
  }
  verify_konig_cover(graph, res)
  res
}

///|
/// Verifies König's theorem invariants for `KonigCoverResult` on `graph`:
/// - `|vertex_cover| == |max_matching|`;
/// - `left_cover`/`left_independent_set` and `right_cover`/`right_independent_set` partition `L` and `R`;
/// - every edge `(u, v)` has at least one endpoint in the cover;
/// - no edge has both endpoints in the independent set.
pub fn verify_konig_cover(
  graph : SparseBipartiteGraph,
  res : KonigCoverResult,
) -> Unit raise LapError {
  let nl = graph.n_left
  let nr = graph.n_right
  if res.cover_size != res.left_cover.length() + res.right_cover.length() {
    raise LapError::InvalidShape("Konig cover_size mismatch")
  }
  if res.independent_set_size !=
    res.left_independent_set.length() + res.right_independent_set.length() {
    raise LapError::InvalidShape("Konig independent_set_size mismatch")
  }
  if res.cover_size != res.matching_cardinality {
    raise LapError::NumericalError(
      "König theorem violated: cover_size=\{res.cover_size} != matching_cardinality=\{res.matching_cardinality}",
    )
  }
  if res.cover_size + res.independent_set_size != nl + nr {
    raise LapError::NumericalError(
      "Cover + independent set size \{res.cover_size + res.independent_set_size} != |V|=\{nl + nr}",
    )
  }
  let in_lc = Array::make(nl, false)
  let in_li = Array::make(nl, false)
  for u in res.left_cover {
    if u < 0 || u >= nl || in_lc[u] {
      raise LapError::InvalidShape(
        "Invalid or duplicate left_cover vertex \{u}",
      )
    }
    in_lc[u] = true
  }
  for u in res.left_independent_set {
    if u < 0 || u >= nl || in_li[u] || in_lc[u] {
      raise LapError::InvalidShape(
        "Invalid or overlapping left_independent_set vertex \{u}",
      )
    }
    in_li[u] = true
  }
  let in_rc = Array::make(nr, false)
  let in_ri = Array::make(nr, false)
  for v in res.right_cover {
    if v < 0 || v >= nr || in_rc[v] {
      raise LapError::InvalidShape(
        "Invalid or duplicate right_cover vertex \{v}",
      )
    }
    in_rc[v] = true
  }
  for v in res.right_independent_set {
    if v < 0 || v >= nr || in_ri[v] || in_rc[v] {
      raise LapError::InvalidShape(
        "Invalid or overlapping right_independent_set vertex \{v}",
      )
    }
    in_ri[v] = true
  }
  for u = 0; u < nl; u = u + 1 {
    if !in_lc[u] && !in_li[u] {
      raise LapError::InvalidShape("Left vertex \{u} missing from partition")
    }
  }
  for v = 0; v < nr; v = v + 1 {
    if !in_rc[v] && !in_ri[v] {
      raise LapError::InvalidShape("Right vertex \{v} missing from partition")
    }
  }
  for u = 0; u < nl; u = u + 1 {
    for p = graph.row_ptr[u]; p < graph.row_ptr[u + 1]; p = p + 1 {
      let v = graph.col_idx[p]
      if !in_lc[u] && !in_rc[v] {
        raise LapError::NumericalError(
          "Uncovered edge (\{u}, \{v}) not in Konig vertex cover",
        )
      }
      if in_li[u] && in_ri[v] {
        raise LapError::NumericalError(
          "Independent set contains edge (\{u}, \{v})",
        )
      }
    }
  }
}

///|
/// Formats a `dinic_min_cut` result as structured JSON.
pub fn format_dinic_min_cut_json(
  source : Int32,
  sink : Int32,
  max_flow : Double,
  s_side_mask : Array[Bool],
  cut_edges : Array[DirectedEdge],
) -> String {
  let s_side : Array[Int32] = []
  let t_side : Array[Int32] = []
  for v = 0; v < s_side_mask.length(); v = v + 1 {
    if s_side_mask[v] {
      s_side.push(v)
    } else {
      t_side.push(v)
    }
  }
  let mut cut_cap = 0.0
  for e in cut_edges {
    cut_cap = cut_cap + e.capacity
  }
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"source\": \{source},\n")
  sb.write_string("  \"sink\": \{sink},\n")
  sb.write_string("  \"max_flow\": \{json_num(max_flow)},\n")
  sb.write_string("  \"cut_capacity\": \{json_num(cut_cap)},\n")
  sb.write_string("  \"s_side_mask\": [")
  for i = 0; i < s_side_mask.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(if s_side_mask[i] { "true" } else { "false" })
  }
  sb.write_string("],\n")
  sb.write_string("  \"source_side\": ")
  write_int_array_json(sb, s_side)
  sb.write_string(",\n  \"sink_side\": ")
  write_int_array_json(sb, t_side)
  sb.write_string(",\n  \"cut_edges\": [")
  for i = 0; i < cut_edges.length(); i = i + 1 {
    let e = cut_edges[i]
    if i > 0 {
      sb.write_string(", ")
    }
    sb.write_string(
      "{\"from\": \{e.from}, \"to\": \{e.to}, \"capacity\": \{json_num(e.capacity)}, \"cost\": \{json_num(e.cost)}}",
    )
  }
  sb.write_string("]\n}\n")
  sb.to_string()
}

///|
/// Formats a `KonigCoverResult` as structured JSON.
pub fn format_konig_cover_json(res : KonigCoverResult) -> String {
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"cover_size\": \{res.cover_size},\n")
  sb.write_string("  \"independent_set_size\": \{res.independent_set_size},\n")
  sb.write_string("  \"matching_cardinality\": \{res.matching_cardinality},\n")
  sb.write_string("  \"verified\": \{res.verified},\n")
  sb.write_string("  \"left_cover\": ")
  write_int_array_json(sb, res.left_cover)
  sb.write_string(",\n  \"right_cover\": ")
  write_int_array_json(sb, res.right_cover)
  sb.write_string(",\n  \"left_independent_set\": ")
  write_int_array_json(sb, res.left_independent_set)
  sb.write_string(",\n  \"right_independent_set\": ")
  write_int_array_json(sb, res.right_independent_set)
  sb.write_string(",\n  \"matched_left\": ")
  write_int_array_json(sb, res.matched_left)
  sb.write_string(",\n  \"matched_right\": ")
  write_int_array_json(sb, res.matched_right)
  sb.write_string("\n}\n")
  sb.to_string()
}
