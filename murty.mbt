///|
/// Ranked solution container returned by Murty's K-best assignment algorithm.
#derive(Eq, @debug.Debug)
pub(all) struct KBestResult {
  rank : Int32
  assignment : AssignmentResult
}

///|
/// Sensitivity margin for a single assigned pair `(row, col)` in an optimal assignment.
/// `replacement_cost` is the optimal objective when `(row, col)` is forbidden (`+Inf` / `-Inf`
/// if removing the edge makes the problem infeasible). `margin` is the non-negative objective
/// degradation (`replacement_cost - optimal_cost` for minimize; `optimal_cost - replacement_cost`
/// for maximize).
#derive(Eq, @debug.Debug)
pub(all) struct AssignmentMargin {
  row : Int32
  col : Int32
  edge_cost : Double
  optimal_cost : Double
  replacement_cost : Double
  margin : Double
  essential : Bool
}

///|
priv struct MurtyNode {
  fixed_pairs : Array[(Int32, Int32)]
  excluded : Array[(Int32, Int32)]
  solution : AssignmentResult
}

///|
fn solve_constrained_lap(
  cost : CostMatrix,
  fixed_pairs : Array[(Int32, Int32)],
  excluded : Array[(Int32, Int32)],
  maximize : Bool,
) -> AssignmentResult? raise LapError {
  let nr = cost.rows
  let nc = cost.cols
  let fixed_r = Array::make(nr, false)
  let fixed_c = Array::make(nc, false)
  for p in fixed_pairs {
    fixed_r[p.0] = true
    fixed_c[p.1] = true
  }
  let rem_rows : Array[Int32] = []
  let rem_cols : Array[Int32] = []
  let row_to_sub = Array::make(nr, -1)
  let col_to_sub = Array::make(nc, -1)
  for r = 0; r < nr; r = r + 1 {
    if !fixed_r[r] {
      row_to_sub[r] = rem_rows.length()
      rem_rows.push(r)
    }
  }
  for c = 0; c < nc; c = c + 1 {
    if !fixed_c[c] {
      col_to_sub[c] = rem_cols.length()
      rem_cols.push(c)
    }
  }
  let pairs : Array[(Int32, Int32)] = fixed_pairs.copy()
  if rem_rows.length() > 0 && rem_cols.length() > 0 {
    let sub = cost.submatrix(rem_rows, rem_cols)
    let forbid = if maximize { neg_inf() } else { pos_inf() }
    for ex in excluded {
      let sr = row_to_sub[ex.0]
      let sc = col_to_sub[ex.1]
      if sr >= 0 && sc >= 0 {
        sub.set(sr, sc, forbid)
      }
    }
    let sub_res = Some(jv_solve(sub, maximize~)) catch {
      Infeasible(_) => None
      e => raise e
    }
    match sub_res {
      None => return None
      Some(sr) =>
        for k = 0; k < sr.row_ind.length(); k = k + 1 {
          let orig_r = rem_rows[sr.row_ind[k]]
          let orig_c = rem_cols[sr.col_ind[k]]
          pairs.push((orig_r, orig_c))
        }
    }
  }
  let expected = if nr < nc { nr } else { nc }
  if pairs.length() != expected {
    return None
  }
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let row_ind : Array[Int32] = Array(capacity=expected)
  let col_ind : Array[Int32] = Array(capacity=expected)
  let mut total_cost = 0.0
  for p in pairs {
    row_ind.push(p.0)
    col_ind.push(p.1)
    total_cost = total_cost + cost.get(p.0, p.1)
  }
  Some({ row_ind, col_ind, total_cost, u: [], v: [], maximize, })
}

///|
/// Computes up to `k` best distinct assignments in non-decreasing cost order
/// (or non-increasing order when `maximize=true`) using Murty's (1968)
/// branch-and-bound partitioning algorithm.
///
/// If fewer than `k` feasible assignments exist, returns all feasible assignments.
pub fn murty_k_best(
  cost : CostMatrix,
  k : Int32,
  maximize~ : Bool = false,
) -> Array[KBestResult] raise LapError {
  if k < 0 {
    raise LapError::InvalidParameter("k must be non-negative, got \{k}")
  }
  cost.validate_no_nan()
  if k == 0 {
    return []
  }
  let root_opt = solve_constrained_lap(cost, [], [], maximize)
  match root_opt {
    None =>
      raise LapError::Infeasible(
        "CostMatrix has no feasible assignment for Murty K-best",
      )
    Some(root_sol) => {
      let pq : MinHeap[MurtyNode] = make_min_heap()
      let key0 = if maximize {
        -root_sol.total_cost
      } else {
        root_sol.total_cost
      }
      min_heap_push(pq, key0, {
        fixed_pairs: [],
        excluded: [],
        solution: root_sol,
      })
      let results : Array[KBestResult] = []
      while !min_heap_is_empty(pq) && results.length() < k {
        let popped = min_heap_pop(pq)
        match popped {
          None => break
          Some((_, node)) => {
            results.push({ rank: results.length(), assignment: node.solution, })
            if results.length() >= k {
              break
            }
            // Collect edges in node.solution that are not yet fixed.
            let sol = node.solution
            let free_edges : Array[(Int32, Int32)] = []
            for idx = 0; idx < sol.row_ind.length(); idx = idx + 1 {
              let r = sol.row_ind[idx]
              let c = sol.col_ind[idx]
              let mut is_fixed = false
              for fp in node.fixed_pairs {
                if fp.0 == r && fp.1 == c {
                  is_fixed = true
                  break
                }
              }
              if !is_fixed {
                free_edges.push((r, c))
              }
            }
            let cur_fixed = node.fixed_pairs.copy()
            for s = 0; s < free_edges.length(); s = s + 1 {
              let edge = free_edges[s]
              let child_excluded = node.excluded.copy()
              child_excluded.push(edge)
              let child_sol_opt = solve_constrained_lap(
                cost, cur_fixed, child_excluded, maximize,
              )
              match child_sol_opt {
                Some(child_sol) => {
                  let child_key = if maximize {
                    -child_sol.total_cost
                  } else {
                    child_sol.total_cost
                  }
                  min_heap_push(pq, child_key, {
                    fixed_pairs: cur_fixed.copy(),
                    excluded: child_excluded,
                    solution: child_sol,
                  })
                }
                None => ()
              }
              cur_fixed.push(edge)
            }
          }
        }
      }
      results
    }
  }
}

///|
/// Computes replacement-cost sensitivity margins for every edge in the optimal assignment.
pub fn compute_assignment_margins(
  cost : CostMatrix,
  maximize~ : Bool = false,
) -> Array[AssignmentMargin] raise LapError {
  let opt = jv_solve(cost, maximize~)
  let forbid = if maximize { neg_inf() } else { pos_inf() }
  let margins : Array[AssignmentMargin] = Array(capacity=opt.row_ind.length())
  for idx = 0; idx < opt.row_ind.length(); idx = idx + 1 {
    let r = opt.row_ind[idx]
    let c = opt.col_ind[idx]
    let edge_cost = cost.get(r, c)
    let perturbed = cost.clone()
    perturbed.set(r, c, forbid)
    let alt_res : AssignmentResult? = Some(jv_solve(perturbed, maximize~)) catch {
      Infeasible(_) => None
      e => raise e
    }
    match alt_res {
      None =>
        margins.push({
          row: r,
          col: c,
          edge_cost,
          optimal_cost: opt.total_cost,
          replacement_cost: forbid,
          margin: pos_inf(),
          essential: true,
        })
      Some(alt) => {
        let diff = if maximize {
          opt.total_cost - alt.total_cost
        } else {
          alt.total_cost - opt.total_cost
        }
        let margin = if diff < 0.0 && diff > -1.0e-12 { 0.0 } else { diff }
        margins.push({
          row: r,
          col: c,
          edge_cost,
          optimal_cost: opt.total_cost,
          replacement_cost: alt.total_cost,
          margin,
          essential: false,
        })
      }
    }
  }
  margins
}
