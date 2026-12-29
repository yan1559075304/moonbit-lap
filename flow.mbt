///|
/// Directed capacitated flow network supporting Dinic max-flow, min-cut, and
/// Min-Cost Max-Flow (Successive Shortest Path with Johnson potentials).
pub struct FlowNetwork {
  num_nodes : Int32
  orig_edges : Array[DirectedEdge]
}

///|
/// Creates an empty `FlowNetwork` with `num_nodes` vertices `[0, num_nodes)`.
pub fn FlowNetwork::new(num_nodes : Int32) -> FlowNetwork raise LapError {
  if num_nodes < 0 {
    raise LapError::InvalidShape(
      "FlowNetwork num_nodes must be non-negative, got \{num_nodes}",
    )
  }
  { num_nodes, orig_edges: [], }
}

///|
/// Builds a `FlowNetwork` from an array of `DirectedEdge`s.
pub fn FlowNetwork::from_edges(
  num_nodes : Int32,
  edges : Array[DirectedEdge],
) -> FlowNetwork raise LapError {
  let net = FlowNetwork::new(num_nodes)
  for e in edges {
    net.add_edge(e.from, e.to, e.capacity, e.cost)
  }
  net
}

///|
/// Adds a directed edge `(from -> to)` with non-negative `capacity` and finite `cost`.
pub fn FlowNetwork::add_edge(
  self : FlowNetwork,
  from : Int32,
  to : Int32,
  capacity : Double,
  cost : Double,
) -> Unit raise LapError {
  if from < 0 || from >= self.num_nodes || to < 0 || to >= self.num_nodes {
    raise LapError::InvalidShape(
      "Flow edge (\{from} -> \{to}) out of vertex bounds [0, \{self.num_nodes})",
    )
  }
  if !is_finite_f64(capacity) || capacity < 0.0 {
    raise LapError::InvalidParameter(
      "Flow edge capacity must be finite and >= 0, got \{capacity}",
    )
  }
  if !is_finite_f64(cost) {
    raise LapError::NumericalError("Flow edge cost must be finite, got \{cost}")
  }
  self.orig_edges.push(DirectedEdge::new(from, to, capacity, cost))
}

///|
/// Solution returned by `min_cost_max_flow` and `max_flow_dinic`.
#derive(Eq, @debug.Debug)
pub(all) struct MinCostFlowResult {
  total_flow : Double
  total_cost : Double
  edge_flows : Array[Double]
  source : Int32
  sink : Int32
}

///|
/// Minimum s-t cut certificate extracted from a residual Dinic network.
#derive(Eq, @debug.Debug)
pub(all) struct MinCutResult {
  max_flow : Double
  cut_capacity : Double
  source_side : Array[Int32]
  sink_side : Array[Int32]
  cut_edge_indices : Array[Int32]
}

///|
priv struct ResidualEdge {
  to : Int32
  rev : Int32
  mut cap : Double
  cost : Double
  orig_idx : Int32
}

///|
fn build_residual_graph(
  net : FlowNetwork,
) -> (Array[Array[ResidualEdge]], Array[(Int32, Int32)]) {
  let adj : Array[Array[ResidualEdge]] = Array::makei(net.num_nodes, fn(_) {
    []
  })
  let edge_loc : Array[(Int32, Int32)] = Array(capacity=net.orig_edges.length())
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    let u = e.from
    let v = e.to
    let fwd_idx = adj[u].length()
    let rev_idx = if u == v { fwd_idx + 1 } else { adj[v].length() }
    adj[u].push({
      to: v,
      rev: rev_idx,
      cap: e.capacity,
      cost: e.cost,
      orig_idx: i,
    })
    adj[v].push({ to: u, rev: fwd_idx, cap: 0.0, cost: -e.cost, orig_idx: -1, })
    edge_loc.push((u, fwd_idx))
  }
  (adj, edge_loc)
}

///|
fn validate_source_sink(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> Unit raise LapError {
  if source < 0 || source >= net.num_nodes {
    raise LapError::InvalidShape(
      "Source \{source} out of bounds [0, \{net.num_nodes})",
    )
  }
  if sink < 0 || sink >= net.num_nodes {
    raise LapError::InvalidShape(
      "Sink \{sink} out of bounds [0, \{net.num_nodes})",
    )
  }
  if source == sink {
    raise LapError::InvalidParameter(
      "Source and sink must be distinct vertices, got \{source}",
    )
  }
}

///|
fn flow_scales(net : FlowNetwork) -> (Double, Double, Double, Double) {
  let mut cap_scale = 0.0
  let mut cost_scale = 0.0
  for e in net.orig_edges {
    if is_finite_f64(e.capacity) && e.capacity > cap_scale {
      cap_scale = e.capacity
    }
    let ac = abs_f64(e.cost)
    if is_finite_f64(ac) && ac > cost_scale {
      cost_scale = ac
    }
  }
  if cap_scale <= 0.0 {
    cap_scale = 1.0
  }
  let cap_eps = max_f64(1.0e-30, 1.0e-12 * cap_scale)
  let cost_eps = if cost_scale > 0.0 {
    max_f64(1.0e-30, 1.0e-12 * cost_scale)
  } else {
    0.0
  }
  (cap_scale, cap_eps, cost_scale, cost_eps)
}

///|
/// Verifies capacity bounds, flow conservation at all intermediate nodes,
/// source/sink balance, and objective cost parity.
pub fn verify_flow_conservation(
  net : FlowNetwork,
  res : MinCostFlowResult,
  tol~ : Double = 1.0e-7,
) -> Unit raise LapError {
  if res.edge_flows.length() != net.orig_edges.length() {
    raise LapError::InvalidShape(
      "edge_flows length \{res.edge_flows.length()} != edge count \{net.orig_edges.length()}",
    )
  }
  let (cap_scale, _, _, _) = flow_scales(net)
  let eff_flow_tol = max_f64(
    tol,
    1.0e-9 * max_f64(1.0, max_f64(cap_scale, abs_f64(res.total_flow))),
  )
  let balance = Array::make(net.num_nodes, 0.0)
  let mut cost_sum = 0.0
  let mut abs_cost_sum = 0.0
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    let f = res.edge_flows[i]
    if f < -eff_flow_tol || f > e.capacity + eff_flow_tol {
      raise LapError::NumericalError(
        "Edge \{i} flow \{f} violates [0, \{e.capacity}]",
      )
    }
    balance[e.from] = balance[e.from] - f
    balance[e.to] = balance[e.to] + f
    let term = f * e.cost
    cost_sum = cost_sum + term
    abs_cost_sum = abs_cost_sum + abs_f64(term)
  }
  for v = 0; v < net.num_nodes; v = v + 1 {
    if v == res.source {
      if !approx_eq(-balance[v], res.total_flow, tol=eff_flow_tol) {
        raise LapError::NumericalError(
          "Source net outflow \{-balance[v]} != total_flow \{res.total_flow}",
        )
      }
    } else if v == res.sink {
      if !approx_eq(balance[v], res.total_flow, tol=eff_flow_tol) {
        raise LapError::NumericalError(
          "Sink net inflow \{balance[v]} != total_flow \{res.total_flow}",
        )
      }
    } else if abs_f64(balance[v]) > eff_flow_tol {
      raise LapError::NumericalError(
        "Flow conservation violated at intermediate node \{v}: net=\{balance[v]}",
      )
    }
  }
  let eff_cost_tol = max_f64(
    tol,
    1.0e-9 * max_f64(1.0, max_f64(abs_cost_sum, abs_f64(res.total_cost))),
  )
  if !approx_eq(cost_sum, res.total_cost, tol=eff_cost_tol) {
    raise LapError::NumericalError(
      "Reported total_cost \{res.total_cost} != recomputed \{cost_sum}",
    )
  }
}

///|
/// Computes Min-Cost Max-Flow (or Min-Cost Flow up to `flow_limit` when provided)
/// using Successive Shortest Path with Johnson potentials and a binary-heap Dijkstra.
///
/// Automatically initializes potentials via SPFA if negative edge costs are present,
/// raising `LapError::NumericalError` if a negative-cost cycle is reachable from `source`.
pub fn min_cost_max_flow(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
  flow_limit~ : Double? = None,
) -> MinCostFlowResult raise LapError {
  validate_source_sink(net, source, sink)
  let limit = match flow_limit {
    Some(l) => {
      if !is_finite_f64(l) || l < 0.0 {
        raise LapError::InvalidParameter(
          "flow_limit must be finite and >= 0, got \{l}",
        )
      }
      l
    }
    None => pos_inf()
  }
  let n = net.num_nodes
  let (adj, edge_loc) = build_residual_graph(net)
  let (_, cap_eps, _, cost_eps) = flow_scales(net)
  let inf = pos_inf()
  let pot = Array::make(n, 0.0)
  let mut has_neg_cost = false
  for e in net.orig_edges {
    if e.cost < 0.0 && e.capacity > cap_eps {
      has_neg_cost = true
      break
    }
  }
  if has_neg_cost {
    // SPFA from source to compute initial feasible potentials and detect negative cycles.
    let spfa_dist = Array::make(n, inf)
    let in_q = Array::make(n, false)
    let relax_cnt = Array::make(n, 0)
    let q : Array[Int32] = []
    spfa_dist[source] = 0.0
    q.push(source)
    in_q[source] = true
    let mut head = 0
    let max_pops = n * (net.orig_edges.length() + 1) + 1
    let mut pops = 0
    while head < q.length() {
      let u = q[head]
      head = head + 1
      in_q[u] = false
      pops = pops + 1
      if pops > max_pops {
        raise LapError::NumericalError(
          "Negative-cost cycle or numerical drift in SPFA from source \{source}",
        )
      }
      for edge in adj[u] {
        if edge.cap > cap_eps {
          let nd = spfa_dist[u] + edge.cost
          if nd < spfa_dist[edge.to] - cost_eps {
            spfa_dist[edge.to] = nd
            if !in_q[edge.to] {
              relax_cnt[edge.to] = relax_cnt[edge.to] + 1
              if relax_cnt[edge.to] > n {
                raise LapError::NumericalError(
                  "Negative-cost cycle reachable from source \{source}",
                )
              }
              q.push(edge.to)
              in_q[edge.to] = true
            }
          }
        }
      }
    }
    for v = 0; v < n; v = v + 1 {
      if spfa_dist[v] < inf {
        pot[v] = spfa_dist[v]
      }
    }
  }
  let dist = Array::make(n, inf)
  let prev_v = Array::make(n, -1)
  let prev_e = Array::make(n, -1)
  let mut total_flow = 0.0
  let mut total_cost = 0.0
  while total_flow + cap_eps < limit {
    for i = 0; i < n; i = i + 1 {
      dist[i] = inf
      prev_v[i] = -1
      prev_e[i] = -1
    }
    dist[source] = 0.0
    let pq : MinHeap[Int32] = make_min_heap()
    min_heap_push(pq, 0.0, source)
    while !min_heap_is_empty(pq) {
      let popped = min_heap_pop(pq)
      match popped {
        None => break
        Some((d, u)) => {
          if d > dist[u] + cost_eps {
            continue
          }
          let pu = pot[u]
          let list = adj[u]
          for idx = 0; idx < list.length(); idx = idx + 1 {
            let edge = list[idx]
            if edge.cap > cap_eps {
              let mut rc = edge.cost + pu - pot[edge.to]
              if rc < 0.0 {
                rc = 0.0
              }
              let nd = d + rc
              if nd < dist[edge.to] - cost_eps {
                dist[edge.to] = nd
                prev_v[edge.to] = u
                prev_e[edge.to] = idx
                min_heap_push(pq, nd, edge.to)
              }
            }
          }
        }
      }
    }
    if dist[sink] >= inf {
      break
    }
    for v = 0; v < n; v = v + 1 {
      if dist[v] < inf {
        pot[v] = pot[v] + dist[v]
      }
    }
    let mut push_flow = limit - total_flow
    let mut cur = sink
    while cur != source {
      let u = prev_v[cur]
      let idx = prev_e[cur]
      let cap = adj[u][idx].cap
      if cap < push_flow {
        push_flow = cap
      }
      cur = u
    }
    if push_flow <= cap_eps {
      break
    }
    let mut path_cost = 0.0
    cur = sink
    while cur != source {
      let u = prev_v[cur]
      let idx = prev_e[cur]
      let rev = adj[u][idx].rev
      path_cost = path_cost + adj[u][idx].cost
      adj[u][idx].cap = adj[u][idx].cap - push_flow
      adj[cur][rev].cap = adj[cur][rev].cap + push_flow
      cur = u
    }
    total_flow = total_flow + push_flow
    total_cost = total_cost + push_flow * path_cost
  }
  let edge_flows : Array[Double] = Array(capacity=net.orig_edges.length())
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let (u, idx) = edge_loc[i]
    let f = net.orig_edges[i].capacity - adj[u][idx].cap
    edge_flows.push(if abs_f64(f) <= cap_eps { 0.0 } else { f })
  }
  { total_flow, total_cost, edge_flows, source, sink, }
}

///|
/// Computes a minimum s-t cut via residual reachability after Dinic's max-flow.
pub fn min_cut(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
) -> MinCutResult raise LapError {
  validate_source_sink(net, source, sink)
  let n = net.num_nodes
  let res = dinic_max_flow(net, source, sink)
  // Reconstruct residual reachability from source using res.edge_flows.
  let (adj, _) = build_residual_graph(net)
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    let f = res.edge_flows[i]
    // Find matching forward edge in adj[e.from]
    for idx = 0; idx < adj[e.from].length(); idx = idx + 1 {
      if adj[e.from][idx].orig_idx == i {
        let rev = adj[e.from][idx].rev
        adj[e.from][idx].cap = e.capacity - f
        adj[e.to][rev].cap = f
        break
      }
    }
  }
  let (_, eps, _, _) = flow_scales(net)
  let vis = Array::make(n, false)
  let q = [source]
  vis[source] = true
  let mut head = 0
  while head < q.length() {
    let u = q[head]
    head = head + 1
    for edge in adj[u] {
      if edge.cap > eps && !vis[edge.to] {
        vis[edge.to] = true
        q.push(edge.to)
      }
    }
  }
  let source_side : Array[Int32] = []
  let sink_side : Array[Int32] = []
  for v = 0; v < n; v = v + 1 {
    if vis[v] {
      source_side.push(v)
    } else {
      sink_side.push(v)
    }
  }
  let cut_edge_indices : Array[Int32] = []
  let mut cut_capacity = 0.0
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    if vis[e.from] && !vis[e.to] {
      cut_edge_indices.push(i)
      cut_capacity = cut_capacity + e.capacity
    }
  }
  {
    max_flow: res.total_flow,
    cut_capacity,
    source_side,
    sink_side,
    cut_edge_indices,
  }
}
