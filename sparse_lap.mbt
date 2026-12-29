///|
/// Result of unweighted or weighted sparse bipartite matching.
#derive(Eq, @debug.Debug)
pub(all) struct BipartiteMatchingResult {
  left_ind : Array[Int32]
  right_ind : Array[Int32]
  cardinality : Int32
  total_weight : Double
  is_perfect_left : Bool
  is_perfect_right : Bool
}

///|
/// Result of minimum vertex cover on a bipartite graph (König's theorem).
#derive(Eq, @debug.Debug)
pub(all) struct BipartiteVertexCover {
  left_cover : Array[Int32]
  right_cover : Array[Int32]
  size : Int32
}

///|
/// Computes a maximum-cardinality bipartite matching on `graph` using the
/// $O(E \sqrt{V})$ Hopcroft-Karp algorithm.
///
/// Matches `scipy.sparse.csgraph.maximum_bipartite_matching`.
pub fn hopcroft_karp(graph : SparseBipartiteGraph) -> BipartiteMatchingResult {
  let nl = graph.n_left
  let nr = graph.n_right
  let pair_u = Array::make(nl, -1)
  let pair_v = Array::make(nr, -1)
  let dist = Array::make(nl, -1)
  let queue = Array::make(nl, 0)
  fn bfs() -> Bool {
    let mut head = 0
    let mut tail = 0
    for u = 0; u < nl; u = u + 1 {
      if pair_u[u] == -1 {
        dist[u] = 0
        queue[tail] = u
        tail = tail + 1
      } else {
        dist[u] = -1
      }
    }
    let mut found = false
    while head < tail {
      let u = queue[head]
      head = head + 1
      let start = graph.row_ptr[u]
      let stop = graph.row_ptr[u + 1]
      for p = start; p < stop; p = p + 1 {
        let v = graph.col_idx[p]
        let pu = pair_v[v]
        if pu == -1 {
          found = true
        } else if dist[pu] == -1 {
          dist[pu] = dist[u] + 1
          queue[tail] = pu
          tail = tail + 1
        }
      }
    }
    found
  }

  let stk_u : Array[Int32] = []
  let stk_p : Array[Int32] = []
  let stk_v : Array[Int32] = []
  fn dfs(start_u : Int32) -> Bool {
    stk_u.clear()
    stk_p.clear()
    stk_v.clear()
    stk_u.push(start_u)
    stk_p.push(graph.row_ptr[start_u])
    while !stk_u.is_empty() {
      let top = stk_u.length() - 1
      let u = stk_u[top]
      let p = stk_p[top]
      let stop = graph.row_ptr[u + 1]
      if p >= stop {
        dist[u] = -1
        let _ = stk_u.pop()
        let _ = stk_p.pop()
        if !stk_v.is_empty() {
          let _ = stk_v.pop()
        }
        continue
      }
      stk_p[top] = p + 1
      let v = graph.col_idx[p]
      let pu = pair_v[v]
      if pu == -1 {
        pair_v[v] = u
        pair_u[u] = v
        let mut idx = top
        while idx > 0 {
          let prev_u = stk_u[idx - 1]
          let prev_v = stk_v[idx - 1]
          pair_v[prev_v] = prev_u
          pair_u[prev_u] = prev_v
          idx = idx - 1
        }
        return true
      } else if dist[pu] == dist[u] + 1 {
        stk_v.push(v)
        stk_u.push(pu)
        stk_p.push(graph.row_ptr[pu])
      }
    }
    false
  }

  let mut matching_size = 0
  while bfs() {
    for u = 0; u < nl; u = u + 1 {
      if pair_u[u] == -1 && dfs(u) {
        matching_size = matching_size + 1
      }
    }
  }
  let left_ind : Array[Int32] = Array(capacity=matching_size)
  let right_ind : Array[Int32] = Array(capacity=matching_size)
  let mut total_weight = 0.0
  for u = 0; u < nl; u = u + 1 {
    let v = pair_u[u]
    if v != -1 {
      left_ind.push(u)
      right_ind.push(v)
      // Look up edge weight for reporting total_weight.
      let start = graph.row_ptr[u]
      let stop = graph.row_ptr[u + 1]
      for p = start; p < stop; p = p + 1 {
        if graph.col_idx[p] == v {
          total_weight = total_weight + graph.weights[p]
          break
        }
      }
    }
  }
  {
    left_ind,
    right_ind,
    cardinality: matching_size,
    total_weight,
    is_perfect_left: matching_size == nl,
    is_perfect_right: matching_size == nr,
  }
}

///|
/// Extracts a minimum vertex cover of `graph` via König's theorem from Hopcroft-Karp.
/// Guaranteed to have `size == hopcroft_karp(graph).cardinality` and cover every edge.
pub fn minimum_vertex_cover_bipartite(
  graph : SparseBipartiteGraph,
) -> BipartiteVertexCover {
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
  let vis_u = Array::make(nl, false)
  let vis_v = Array::make(nr, false)
  let queue : Array[Int32] = []
  for u = 0; u < nl; u = u + 1 {
    if pair_u[u] == -1 {
      vis_u[u] = true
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
      if v != pair_u[u] && !vis_v[v] {
        vis_v[v] = true
        let pu = pair_v[v]
        if pu != -1 && !vis_u[pu] {
          vis_u[pu] = true
          queue.push(pu)
        }
      }
    }
  }
  let left_cover : Array[Int32] = []
  let right_cover : Array[Int32] = []
  for u = 0; u < nl; u = u + 1 {
    if !vis_u[u] {
      left_cover.push(u)
    }
  }
  for v = 0; v < nr; v = v + 1 {
    if vis_v[v] {
      right_cover.push(v)
    }
  }
  { left_cover, right_cover, size: left_cover.length() + right_cover.length(), }
}

///|
/// Transposes a `SparseBipartiteGraph` in $O(V + E)$ time.
pub fn SparseBipartiteGraph::transpose(
  self : SparseBipartiteGraph,
) -> SparseBipartiteGraph {
  let nl = self.n_right
  let nr = self.n_left
  let counts = Array::make(nl, 0)
  for p = 0; p < self.col_idx.length(); p = p + 1 {
    let v = self.col_idx[p]
    counts[v] = counts[v] + 1
  }
  let row_ptr = Array::make(nl + 1, 0)
  for i = 0; i < nl; i = i + 1 {
    row_ptr[i + 1] = row_ptr[i] + counts[i]
  }
  let cursor = row_ptr.copy()
  let nnz = self.col_idx.length()
  let col_idx = Array::make(nnz, 0)
  let weights = Array::make(nnz, 0.0)
  for u = 0; u < self.n_left; u = u + 1 {
    let start = self.row_ptr[u]
    let stop = self.row_ptr[u + 1]
    for p = start; p < stop; p = p + 1 {
      let v = self.col_idx[p]
      let dst = cursor[v]
      cursor[v] = dst + 1
      col_idx[dst] = u
      weights[dst] = self.weights[p]
    }
  }
  { n_left: nl, n_right: nr, row_ptr, col_idx, weights, }
}

///|
/// Core sparse Dijkstra-with-potentials shortest-augmenting-path solver on a wide/square
/// CSR bipartite graph (`nr <= nc`), minimizing total edge cost.
fn sparse_solve_wide_min(
  g : SparseBipartiteGraph,
  sign : Double,
) -> Array[Int32] raise LapError {
  let nr = g.n_left
  let nc = g.n_right
  let inf = pos_inf()
  let mut max_abs_w = 0.0
  for w in g.weights {
    let aw = abs_f64(w)
    if is_finite_f64(aw) && aw > max_abs_w {
      max_abs_w = aw
    }
  }
  let cost_eps = if max_abs_w > 0.0 {
    max_f64(1.0e-30, 1.0e-12 * max_abs_w)
  } else {
    0.0
  }
  let u = Array::make(nr, 0.0)
  let v = Array::make(nc, 0.0)
  // Initialize left potentials u[i] = min_j (sign * w_ij) so reduced costs >= 0.
  for r = 0; r < nr; r = r + 1 {
    let start = g.row_ptr[r]
    let stop = g.row_ptr[r + 1]
    if start == stop {
      raise LapError::Infeasible(
        "Sparse bipartite graph has isolated vertex \{r} on smaller side",
      )
    }
    let mut best = inf
    for p = start; p < stop; p = p + 1 {
      let w = sign * g.weights[p]
      if w < best {
        best = w
      }
    }
    u[r] = best
  }
  let row4col = Array::make(nc, -1)
  let col4row = Array::make(nr, -1)
  let dist = Array::make(nc, inf)
  let pred_left = Array::make(nc, -1)
  let vis_c = Array::make(nc, false)
  let touched_c : Array[Int32] = []
  for cur_row = 0; cur_row < nr; cur_row = cur_row + 1 {
    touched_c.clear()
    let pq : MinHeap[Int32] = make_min_heap()
    let start0 = g.row_ptr[cur_row]
    let stop0 = g.row_ptr[cur_row + 1]
    for p = start0; p < stop0; p = p + 1 {
      let j = g.col_idx[p]
      let mut rc = sign * g.weights[p] - u[cur_row] - v[j]
      if rc < 0.0 {
        rc = 0.0
      }
      if rc < dist[j] {
        if dist[j] == inf {
          touched_c.push(j)
        }
        dist[j] = rc
        pred_left[j] = cur_row
        min_heap_push(pq, rc, j)
      }
    }
    let mut sink = -1
    let mut min_val = inf
    while !min_heap_is_empty(pq) {
      let popped = min_heap_pop(pq)
      match popped {
        None => break
        Some((d, j)) => {
          if vis_c[j] || d > dist[j] + cost_eps {
            continue
          }
          vis_c[j] = true
          if row4col[j] == -1 {
            sink = j
            min_val = d
            break
          }
          let next_r = row4col[j]
          let s1 = g.row_ptr[next_r]
          let s2 = g.row_ptr[next_r + 1]
          let u_nr = u[next_r]
          for p = s1; p < s2; p = p + 1 {
            let j2 = g.col_idx[p]
            if vis_c[j2] {
              continue
            }
            let mut rc = sign * g.weights[p] - u_nr - v[j2]
            if rc < 0.0 {
              rc = 0.0
            }
            let nd = d + rc
            if nd < dist[j2] {
              if dist[j2] == inf {
                touched_c.push(j2)
              }
              dist[j2] = nd
              pred_left[j2] = next_r
              min_heap_push(pq, nd, j2)
            }
          }
        }
      }
    }
    if sink == -1 {
      // Clean touched state before raising.
      for j in touched_c {
        dist[j] = inf
        pred_left[j] = -1
        vis_c[j] = false
      }
      raise LapError::Infeasible(
        "No full matching in sparse bipartite graph (blocked at vertex \{cur_row})",
      )
    }
    u[cur_row] = u[cur_row] + min_val
    for j in touched_c {
      if vis_c[j] {
        let delta = min_val - dist[j]
        v[j] = v[j] - delta
        let r = row4col[j]
        if r != -1 {
          u[r] = u[r] + delta
        }
      }
      dist[j] = inf
      vis_c[j] = false
    }
    // Augment along path ending at sink.
    let mut j = sink
    while true {
      let r = pred_left[j]
      row4col[j] = r
      let prev_j = col4row[r]
      col4row[r] = j
      pred_left[j] = -1
      if r == cur_row {
        break
      }
      j = prev_j
    }
  }
  col4row
}

///|
/// Solves the minimum-weight (or maximum-weight when `maximize=true`) full bipartite
/// matching on a `SparseBipartiteGraph` using Johnson-potential + binary-heap Dijkstra
/// shortest augmenting paths.
///
/// Matches `scipy.sparse.csgraph.min_weight_full_bipartite_matching`:
/// requires a matching of cardinality `min(n_left, n_right)`, otherwise raises `Infeasible`.
pub fn sparse_min_cost_assignment(
  graph : SparseBipartiteGraph,
  maximize~ : Bool = false,
) -> BipartiteMatchingResult raise LapError {
  let nl = graph.n_left
  let nr = graph.n_right
  if nl == 0 || nr == 0 {
    return {
      left_ind: [],
      right_ind: [],
      cardinality: 0,
      total_weight: 0.0,
      is_perfect_left: nl == 0,
      is_perfect_right: nr == 0,
    }
  }
  let transposed = nl > nr
  let work_g = if transposed { graph.transpose() } else { graph }
  let sign = if maximize { -1.0 } else { 1.0 }
  let col4row = sparse_solve_wide_min(work_g, sign)
  let pairs : Array[(Int32, Int32, Double)] = Array(capacity=col4row.length())
  for i = 0; i < col4row.length(); i = i + 1 {
    let j = col4row[i]
    // Retrieve original weight from work_g.
    let mut w = 0.0
    let start = work_g.row_ptr[i]
    let stop = work_g.row_ptr[i + 1]
    for p = start; p < stop; p = p + 1 {
      if work_g.col_idx[p] == j {
        w = work_g.weights[p]
        break
      }
    }
    if transposed {
      pairs.push((j, i, w))
    } else {
      pairs.push((i, j, w))
    }
  }
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let left_ind : Array[Int32] = Array(capacity=pairs.length())
  let right_ind : Array[Int32] = Array(capacity=pairs.length())
  let mut total_weight = 0.0
  for p in pairs {
    left_ind.push(p.0)
    right_ind.push(p.1)
    total_weight = total_weight + p.2
  }
  {
    left_ind,
    right_ind,
    cardinality: pairs.length(),
    total_weight,
    is_perfect_left: pairs.length() == nl,
    is_perfect_right: pairs.length() == nr,
  }
}
