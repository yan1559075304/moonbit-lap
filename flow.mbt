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
priv struct ResidualEdge {
  to : Int32
  rev : Int32
  mut cap : Double
  cost : Double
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
    adj[u].push({ to: v, rev: rev_idx, cap: e.capacity, cost: e.cost, })
    adj[v].push({ to: u, rev: fwd_idx, cap: 0.0, cost: -e.cost, })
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
  let balance = Array::make(net.num_nodes, 0.0)
  let node_abs_flow = Array::make(net.num_nodes, 0.0)
  let mut cost_sum = 0.0
  let mut abs_cost_sum = 0.0
  for i = 0; i < net.orig_edges.length(); i = i + 1 {
    let e = net.orig_edges[i]
    let f = res.edge_flows[i]
    let edge_tol = max_f64(tol, 1.0e-9 * e.capacity)
    if f < -edge_tol || f > e.capacity + edge_tol {
      raise LapError::NumericalError(
        "Edge \{i} flow \{f} violates [0, \{e.capacity}]",
      )
    }
    let af = abs_f64(f)
    balance[e.from] = balance[e.from] - f
    balance[e.to] = balance[e.to] + f
    node_abs_flow[e.from] = node_abs_flow[e.from] + af
    node_abs_flow[e.to] = node_abs_flow[e.to] + af
    let term = f * e.cost
    cost_sum = cost_sum + term
    abs_cost_sum = abs_cost_sum + abs_f64(term)
  }
  for v = 0; v < net.num_nodes; v = v + 1 {
    let local_tol = max_f64(tol, 1.0e-9 * node_abs_flow[v])
    if v == res.source {
      let src_tol = max_f64(
        local_tol,
        1.0e-9 * (node_abs_flow[v] + abs_f64(res.total_flow)),
      )
      if !approx_eq(-balance[v], res.total_flow, tol=src_tol) {
        raise LapError::NumericalError(
          "Source net outflow \{-balance[v]} != total_flow \{res.total_flow}",
        )
      }
    } else if v == res.sink {
      let snk_tol = max_f64(
        local_tol,
        1.0e-9 * (node_abs_flow[v] + abs_f64(res.total_flow)),
      )
      if !approx_eq(balance[v], res.total_flow, tol=snk_tol) {
        raise LapError::NumericalError(
          "Sink net inflow \{balance[v]} != total_flow \{res.total_flow}",
        )
      }
    } else if abs_f64(balance[v]) > local_tol {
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
/// Automatically initializes potentials via Bellman-Ford if negative edge costs are present,
/// raising `LapError::NumericalError` if a negative-cost cycle is reachable from `source`
/// (negative-cost cycles unreachable from `source` are not reported).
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
  let inf = pos_inf()
  let pot = Array::make(n, 0.0)
  let mut has_neg_cost = false
  for e in net.orig_edges {
    if e.cost < 0.0 && e.capacity > 0.0 {
      has_neg_cost = true
      break
    }
  }
  if has_neg_cost {
    // Bellman-Ford from source to compute initial feasible potentials and detect negative cycles.
    let bf_dist = Array::make(n, inf)
    let path_abs = Array::make(n, 0.0)
    bf_dist[source] = 0.0
    for round = 0; round < n; round = round + 1 {
      let mut updated = false
      let rev_scan = round % 2 == 1
      for k = 0; k < n; k = k + 1 {
        let u = if rev_scan { n - 1 - k } else { k }
        if bf_dist[u] >= inf {
          continue
        }
        let du = bf_dist[u]
        let pu_abs = path_abs[u]
        for edge in adj[u] {
          if edge.cap > 0.0 {
            let nd = du + edge.cost
            if nd < bf_dist[edge.to] {
              bf_dist[edge.to] = nd
              path_abs[edge.to] = pu_abs + abs_f64(edge.cost)
              updated = true
            }
          }
        }
      }
      if !updated {
        break
      }
    }
    let nf = n.to_double()
    for u = 0; u < n; u = u + 1 {
      if bf_dist[u] >= inf {
        continue
      }
      let du = bf_dist[u]
      let pu_abs = path_abs[u]
      for edge in adj[u] {
        if edge.cap > 0.0 {
          let abs_c = abs_f64(edge.cost)
          let tol = 1.0e-15 * nf * (pu_abs + path_abs[edge.to] + abs_c)
          if du + edge.cost < bf_dist[edge.to] - tol {
            raise LapError::NumericalError(
              "Negative-cost cycle reachable from source \{source}",
            )
          }
        }
      }
    }
    for v = 0; v < n; v = v + 1 {
      if bf_dist[v] < inf {
        pot[v] = bf_dist[v]
      }
    }
  }
  let dist = Array::make(n, inf)
  let prev_v = Array::make(n, -1)
  let prev_e = Array::make(n, -1)
  let mut total_flow = 0.0
  let mut total_cost = 0.0
  while total_flow < limit {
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
          if d > dist[u] {
            continue
          }
          let pu = pot[u]
          let list = adj[u]
          for idx = 0; idx < list.length(); idx = idx + 1 {
            let edge = list[idx]
            if edge.cap > 0.0 {
              let mut rc = edge.cost + pu - pot[edge.to]
              if rc < 0.0 {
                rc = 0.0
              }
              let nd = d + rc
              if nd < dist[edge.to] {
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
    if push_flow <= 0.0 {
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
    edge_flows.push(if f <= 0.0 { 0.0 } else { f })
  }
  { total_flow, total_cost, edge_flows, source, sink, }
}
