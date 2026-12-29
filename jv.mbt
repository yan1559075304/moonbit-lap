///|
/// Computes the total cost of an explicit `(row_ind, col_ind)` assignment on `cost`,
/// validating bounds, duplicate indices, and forbidden (`+/-Inf`, `NaN`) entries.
pub fn assignment_cost(
  cost : CostMatrix,
  row_ind : Array[Int32],
  col_ind : Array[Int32],
) -> Double raise LapError {
  cost.validate_no_nan()
  if row_ind.length() != col_ind.length() {
    raise LapError::InvalidShape(
      "row_ind length (\{row_ind.length()}) != col_ind length (\{col_ind.length()})",
    )
  }
  let used_r = Array::make(cost.rows, false)
  let used_c = Array::make(cost.cols, false)
  let mut total = 0.0
  for k = 0; k < row_ind.length(); k = k + 1 {
    let r = row_ind[k]
    let c = col_ind[k]
    if r < 0 || r >= cost.rows {
      raise LapError::InvalidShape(
        "Assigned row \{r} out of bounds [0, \{cost.rows})",
      )
    }
    if c < 0 || c >= cost.cols {
      raise LapError::InvalidShape(
        "Assigned col \{c} out of bounds [0, \{cost.cols})",
      )
    }
    if used_r[r] {
      raise LapError::InvalidParameter("Duplicate assigned row \{r}")
    }
    if used_c[c] {
      raise LapError::InvalidParameter("Duplicate assigned col \{c}")
    }
    used_r[r] = true
    used_c[c] = true
    let w = cost.get(r, c)
    if !is_finite_f64(w) {
      raise LapError::Infeasible(
        "Assigned edge (\{r}, \{c}) has non-finite weight",
      )
    }
    total = total + w
  }
  total
}

///|
/// Validates structural feasibility and exact objective parity of an `AssignmentResult`.
///
/// When `tol` is `None`, tolerance scales strictly with the assigned entries' cost sum
/// (`1e-9 * sum(|c_{i,j}|)`), never inflating from unassigned huge entries or a fixed floor.
/// When `tol` is `Some(t)`, `t` is enforced strictly without relaxation.
pub fn verify_assignment_valid(
  cost : CostMatrix,
  res : AssignmentResult,
  tol~ : Double? = None,
) -> Unit raise LapError {
  match tol {
    Some(t) =>
      if !is_finite_f64(t) || t < 0.0 {
        raise LapError::InvalidParameter(
          "tol must be finite and >= 0, got \{t}",
        )
      }
    None => ()
  }
  let expected_len = if cost.rows < cost.cols { cost.rows } else { cost.cols }
  if res.row_ind.length() != expected_len {
    raise LapError::InvalidShape(
      "Expected \{expected_len} assigned pairs, got \{res.row_ind.length()}",
    )
  }
  let recomputed = assignment_cost(cost, res.row_ind, res.col_ind)
  let mut primal_abs_sum = 0.0
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    primal_abs_sum = primal_abs_sum +
      abs_f64(cost.get(res.row_ind[k], res.col_ind[k]))
  }
  let eff_tol = match tol {
    Some(t) => t
    None => 1.0e-9 * primal_abs_sum
  }
  if !(abs_f64(recomputed - res.total_cost) <= eff_tol) {
    raise LapError::NumericalError(
      "Reported total_cost \{res.total_cost} != recomputed \{recomputed}",
    )
  }
}

///|
/// Core Jonker-Volgenant shortest-augmenting-path solver on a wide/square matrix (`nr <= nc`)
/// in minimization form, where `+Inf` represents forbidden edges.
fn jv_solve_wide_min(
  nr : Int32,
  nc : Int32,
  work : Array[Double],
) -> (Array[Int32], Array[Double], Array[Double]) raise LapError {
  let inf = pos_inf()
  let u = Array::make(nr, 0.0)
  let v = Array::make(nc, 0.0)
  let path = Array::make(nc, -1)
  let row4col = Array::make(nc, -1)
  let col4row = Array::make(nr, -1)
  let remaining = Array::make(nc, 0)
  let sr = Array::make(nr, false)
  let sc = Array::make(nc, false)
  let shortest_path_costs = Array::make(nc, inf)
  for cur_row = 0; cur_row < nr; cur_row = cur_row + 1 {
    let mut min_val = 0.0
    let mut num_remaining = nc
    for k = 0; k < nc; k = k + 1 {
      remaining[k] = nc - 1 - k
      sc[k] = false
      shortest_path_costs[k] = inf
    }
    for r = 0; r < nr; r = r + 1 {
      sr[r] = false
    }
    let mut sink = -1
    let mut i = cur_row
    while sink == -1 {
      sr[i] = true
      let row_base = i * nc
      let ui = u[i]
      let mut lowest = inf
      let mut best_it = -1
      for it = 0; it < num_remaining; it = it + 1 {
        let j = remaining[it]
        let c_ij = work[row_base + j]
        if c_ij < inf {
          let r = min_val + c_ij - ui - v[j]
          if r < shortest_path_costs[j] {
            shortest_path_costs[j] = r
            path[j] = i
          }
        }
        let sp = shortest_path_costs[j]
        if sp < lowest || (sp == lowest && row4col[j] == -1) {
          lowest = sp
          best_it = it
        }
      }
      min_val = lowest
      if best_it == -1 || min_val >= inf {
        raise LapError::Infeasible(
          "CostMatrix has no feasible full assignment (blocked at row \{cur_row})",
        )
      }
      let j = remaining[best_it]
      if row4col[j] == -1 {
        sink = j
      } else {
        i = row4col[j]
      }
      sc[j] = true
      num_remaining = num_remaining - 1
      remaining[best_it] = remaining[num_remaining]
    }
    u[cur_row] = u[cur_row] + min_val
    for r = 0; r < nr; r = r + 1 {
      if sr[r] && r != cur_row {
        u[r] = u[r] + min_val - shortest_path_costs[col4row[r]]
      }
    }
    for c = 0; c < nc; c = c + 1 {
      if sc[c] {
        v[c] = v[c] - min_val + shortest_path_costs[c]
      }
    }
    let mut j = sink
    while true {
      let row_i = path[j]
      row4col[j] = row_i
      let prev_j = col4row[row_i]
      col4row[row_i] = j
      if row_i == cur_row {
        break
      }
      j = prev_j
    }
  }
  (col4row, u, v)
}

///|
/// Shared preprocessing/postprocessing wrapper for wide-minimization dense LAP kernels.
fn dispatch_rectangular_lap(
  cost : CostMatrix,
  maximize : Bool,
  kernel : (Int32, Int32, Array[Double]) -> (
    Array[Int32],
    Array[Double],
    Array[Double],
  ) raise LapError,
) -> AssignmentResult raise LapError {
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
  let w_rows = if transposed { nc } else { nr }
  let w_cols = if transposed { nr } else { nc }
  let work = Array::make(w_rows * w_cols, 0.0)
  for r = 0; r < nr; r = r + 1 {
    for c = 0; c < nc; c = c + 1 {
      let raw = cost.get(r, c)
      let val = if maximize { -raw } else { raw }
      if val == neg_inf() {
        raise LapError::NumericalError(
          "Unbounded entry at (\{r}, \{c}) for maximize=\{maximize}",
        )
      }
      if transposed {
        work[c * w_cols + r] = val
      } else {
        work[r * w_cols + c] = val
      }
    }
  }
  let (col4row_w, u_w, v_w) = kernel(w_rows, w_cols, work)
  let k = w_rows
  let pairs : Array[(Int32, Int32)] = Array(capacity=k)
  for i = 0; i < k; i = i + 1 {
    let j = col4row_w[i]
    if transposed {
      pairs.push((j, i))
    } else {
      pairs.push((i, j))
    }
  }
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let row_ind : Array[Int32] = Array(capacity=k)
  let col_ind : Array[Int32] = Array(capacity=k)
  let mut total_cost = 0.0
  for p in pairs {
    row_ind.push(p.0)
    col_ind.push(p.1)
    total_cost = total_cost + cost.get(p.0, p.1)
  }
  let u_out = if transposed { v_w } else { u_w }
  let v_out = if transposed { u_w } else { v_w }
  if maximize {
    for i = 0; i < u_out.length(); i = i + 1 {
      u_out[i] = -u_out[i]
    }
    for j = 0; j < v_out.length(); j = j + 1 {
      v_out[j] = -v_out[j]
    }
  }
  { row_ind, col_ind, total_cost, u: u_out, v: v_out, maximize, }
}

///|
/// Solves the dense rectangular Linear Sum Assignment Problem using the
/// improved Jonker-Volgenant $O(N^3)$ shortest-augmenting-path algorithm.
///
/// Matches `scipy.optimize.linear_sum_assignment(cost, maximize=maximize)`:
/// - Supports square, wide (`rows < cols`), and tall (`rows > cols`) matrices.
/// - Supports negative finite weights.
/// - `+Inf` represents forbidden edges when `maximize=false`; `-Inf` represents
///   forbidden edges when `maximize=true`.
/// - Raises `LapError::Infeasible` if no cardinality-`min(rows, cols)` matching exists.
pub fn jv_solve(
  cost : CostMatrix,
  maximize~ : Bool = false,
) -> AssignmentResult raise LapError {
  dispatch_rectangular_lap(cost, maximize, jv_solve_wide_min)
}
