///|
/// Optimality certificate verifying LP primal-dual feasibility and complementary slackness
/// for a dense linear assignment solution.
#derive(Eq, @debug.Debug)
pub(all) struct DualCertificate {
  primal_objective : Double
  dual_objective : Double
  duality_gap : Double
  max_dual_violation : Double
  max_complementary_gap : Double
  certified : Bool
  maximize : Bool
}

///|
/// Verifies primal feasibility, dual feasibility (`u_i + v_j <= c_ij` for minimize,
/// `u_i + v_j >= c_ij` for maximize, and zero duals on unmatched excess vertices),
/// and complementary slackness (`|u_i + v_j - c_ij| <= tol` on assigned pairs).
pub fn verify_duality(
  cost : CostMatrix,
  res : AssignmentResult,
  tol~ : Double = 1.0e-7,
) -> DualCertificate raise LapError {
  let nr = cost.rows
  let nc = cost.cols
  let mut max_abs_cost = 0.0
  for v in cost.data {
    let av = abs_f64(v)
    if is_finite_f64(av) && av > max_abs_cost {
      max_abs_cost = av
    }
  }
  let dim = if nr > nc { nr } else { nc }
  let scale = max_abs_cost * (if dim > 0 { dim.to_double() } else { 1.0 })
  let eff_tol = max_f64(tol, 1.0e-9 * scale)
  verify_assignment_valid(cost, res, tol=eff_tol)
  if res.u.length() != nr || res.v.length() != nc {
    raise LapError::InvalidShape(
      "Dual vector lengths (\{res.u.length()}, \{res.v.length()}) != matrix shape (\{nr}, \{nc})",
    )
  }
  let matched_r = Array::make(nr, false)
  let matched_c = Array::make(nc, false)
  let mut max_comp_gap = 0.0
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    let r = res.row_ind[k]
    let c = res.col_ind[k]
    matched_r[r] = true
    matched_c[c] = true
    let gap = abs_f64(res.u[r] + res.v[c] - cost.get(r, c))
    if gap > max_comp_gap {
      max_comp_gap = gap
    }
  }
  let mut max_viol = 0.0
  for r = 0; r < nr; r = r + 1 {
    for c = 0; c < nc; c = c + 1 {
      let cij = cost.get(r, c)
      if !is_finite_f64(cij) {
        continue
      }
      let uv = res.u[r] + res.v[c]
      let viol = if res.maximize { cij - uv } else { uv - cij }
      if viol > max_viol {
        max_viol = viol
      }
    }
  }
  // Unmatched rows (when rows > cols) or unmatched cols (when rows < cols)
  // correspond to dummy 0-cost slack variables; their duals should stay <= 0
  // for minimize (or >= 0 for maximize).
  for r = 0; r < nr; r = r + 1 {
    if !matched_r[r] {
      let viol = if res.maximize { -res.u[r] } else { res.u[r] }
      if viol > max_viol {
        max_viol = viol
      }
    }
  }
  for c = 0; c < nc; c = c + 1 {
    if !matched_c[c] {
      let viol = if res.maximize { -res.v[c] } else { res.v[c] }
      if viol > max_viol {
        max_viol = viol
      }
    }
  }
  let mut dual_obj = 0.0
  for r = 0; r < nr; r = r + 1 {
    if matched_r[r] || !is_nan_f64(res.u[r]) {
      dual_obj = dual_obj + res.u[r]
    }
  }
  for c = 0; c < nc; c = c + 1 {
    if matched_c[c] || !is_nan_f64(res.v[c]) {
      dual_obj = dual_obj + res.v[c]
    }
  }
  let gap = abs_f64(res.total_cost - dual_obj)
  let certified = max_viol <= eff_tol &&
    max_comp_gap <= eff_tol &&
    gap <= eff_tol
  {
    primal_objective: res.total_cost,
    dual_objective: dual_obj,
    duality_gap: gap,
    max_dual_violation: max_viol,
    max_complementary_gap: max_comp_gap,
    certified,
    maximize: res.maximize,
  }
}

///|
/// Core 1-indexed Kuhn-Munkres (Hungarian) primal-dual solver for wide/square matrices (`nr <= nc`)
/// in minimization mode, with `+Inf` marking forbidden edges.
fn hungarian_solve_wide_min(
  nr : Int32,
  nc : Int32,
  work : Array[Double],
) -> (Array[Int32], Array[Double], Array[Double]) raise LapError {
  let inf = pos_inf()
  let u = Array::make(nr + 1, 0.0)
  let v = Array::make(nc + 1, 0.0)
  let p = Array::make(nc + 1, 0)
  let way = Array::make(nc + 1, 0)
  let minv = Array::make(nc + 1, inf)
  let used = Array::make(nc + 1, false)
  for i = 1; i <= nr; i = i + 1 {
    p[0] = i
    let mut j0 = 0
    for j = 0; j <= nc; j = j + 1 {
      minv[j] = inf
      used[j] = false
      way[j] = 0
    }
    while true {
      used[j0] = true
      let i0 = p[j0]
      let row_base = (i0 - 1) * nc
      let ui0 = u[i0]
      let mut delta = inf
      let mut j1 = 0
      for j = 1; j <= nc; j = j + 1 {
        if !used[j] {
          let c = work[row_base + (j - 1)]
          if c < inf {
            let cur = c - ui0 - v[j]
            if cur < minv[j] {
              minv[j] = cur
              way[j] = j0
            }
          }
          if minv[j] < delta {
            delta = minv[j]
            j1 = j
          }
        }
      }
      if j1 == 0 || delta >= inf {
        raise LapError::Infeasible(
          "CostMatrix has no feasible full assignment (blocked at row \{i - 1})",
        )
      }
      for j = 0; j <= nc; j = j + 1 {
        if used[j] {
          u[p[j]] = u[p[j]] + delta
          v[j] = v[j] - delta
        } else {
          minv[j] = minv[j] - delta
        }
      }
      j0 = j1
      if p[j0] == 0 {
        break
      }
    }
    while true {
      let j1 = way[j0]
      p[j0] = p[j1]
      j0 = j1
      if j0 == 0 {
        break
      }
    }
  }
  let col4row = Array::make(nr, -1)
  for j = 1; j <= nc; j = j + 1 {
    if p[j] != 0 {
      col4row[p[j] - 1] = j - 1
    }
  }
  let u_out = Array::makei(nr, fn(i) { u[i + 1] })
  let v_out = Array::makei(nc, fn(j) { v[j + 1] })
  (col4row, u_out, v_out)
}

///|
/// Solves the dense rectangular Linear Sum Assignment Problem using the
/// Kuhn-Munkres (Hungarian) $O(N^3)$ dual-potential algorithm.
///
/// Guarantees a dual certificate (`u`, `v`) satisfying `u_i + v_j <= c_ij`
/// (or `>=` when `maximize=true`) and exact complementary slackness on assigned pairs.
pub fn hungarian_solve(
  cost : CostMatrix,
  maximize~ : Bool = false,
) -> AssignmentResult raise LapError {
  dispatch_rectangular_lap(cost, maximize, hungarian_solve_wide_min)
}
