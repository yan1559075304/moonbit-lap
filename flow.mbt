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
    // SPFA from source to compute initial feasible potentials and detect negative cycles.
    let spfa_dist = Array::make(n, inf)
    let spfa_prev_v = Array::make(n, -1)
    let spfa_prev_cost = Array::make(n, 0.0)
    let spfa_len = Array::make(n, 0)
    let in_q = Array::make(n, false)
    let q : Array[Int32] = []
    let seen = Array::make(n, 0)
    let mut seen_stamp = 0
    spfa_dist[source] = 0.0
    q.push(source)
    in_q[source] = true
    let mut head = 0
    let max_pops = 4 * n * (net.orig_edges.length() + 1) + n * n + 1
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
        if edge.cap > 0.0 {
          let nd = spfa_dist[u] + edge.cost
          if nd < spfa_dist[edge.to] {
            let next_len = spfa_len[u] + 1
            if next_len >= n {
              let old_pv = spfa_prev_v[edge.to]
              let old_pc = spfa_prev_cost[edge.to]
              spfa_prev_v[edge.to] = u
              spfa_prev_cost[edge.to] = edge.cost
              seen_stamp = seen_stamp + 1
              let mut cur = edge.to
              let mut steps = 0
              while cur != -1 && seen[cur] != seen_stamp && steps <= n {
                seen[cur] = seen_stamp
                cur = spfa_prev_v[cur]
                steps = steps + 1
              }
              if cur != -1 && seen[cur] == seen_stamp {
                let start_node = cur
                let mut cyc_cost = 0.0
                let mut cyc_abs = 0.0
                let mut cyc_steps = 0
                while true {
                  cyc_cost = cyc_cost + spfa_prev_cost[cur]
                  cyc_abs = cyc_abs + abs_f64(spfa_prev_cost[cur])
                  cur = spfa_prev_v[cur]
                  cyc_steps = cyc_steps + 1
                  if cur == start_node || cur == -1 || cyc_steps > n {
                    break
                  }
                }
                let cyc_tol = 1.0e-12 * max_f64(1.0e-30, cyc_abs)
                if cyc_cost < -cyc_tol {
                  raise LapError::NumericalError(
                    "Negative-cost cycle reachable from source \{source}",
                  )
                }
                spfa_prev_v[edge.to] = old_pv
                spfa_prev_cost[edge.to] = old_pc
                continue
              }
              spfa_prev_v[edge.to] = old_pv
              spfa_prev_cost[edge.to] = old_pc
            }
            spfa_dist[edge.to] = nd
            spfa_prev_v[edge.to] = u
            spfa_prev_cost[edge.to] = edge.cost
            spfa_len[edge.to] = next_len
            if !in_q[edge.to] {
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
