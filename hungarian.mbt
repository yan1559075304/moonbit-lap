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
/// `u_i + v_j >= c_ij` for maximize, and full rectangular sign constraints `v_j <= 0`
/// for all `j` when `rows < cols` or `u_i <= 0` for all `i` when `rows > cols`, reversed
/// for `maximize=true`), complementary slackness (including `0` dual slack on unmatched
/// excess vertices), and strong duality gap.
///
/// Intended for verifying primal-dual outputs produced by this library's solvers;
/// artificially huge canceling duals (e.g. `u = 1e12, v = -1e12`) inflate the local
/// per-edge tolerance. Note that `certified == false` does not necessarily imply the
/// assignment is suboptimal: when a matrix mixes extreme magnitude scales (such as
/// `1e12` alongside `O(1)` entries), floating-point precision in dual values may be
/// insufficient. When `tol` is `None`, checks use per-edge local tolerance
/// `1e-9 * (|u_i| + |v_j| + |c_ij|)` with no fixed floor and no global matrix maximum
/// inflation. When `tol` is `Some(t)`, `t` is enforced strictly without silent relaxation.
pub fn verify_duality(
  cost : CostMatrix,
  res : AssignmentResult,
  tol~ : Double? = None,
) -> DualCertificate raise LapError {
  match tol {
    Some(t) =>
      if !is_finite_f64(t) || t < 0.0 {
        raise LapError::InvalidParameter(
          "tol must be finite and >= 0, got \{t}",
        )
      }
    None => ()
  }
  let nr = cost.rows
  let nc = cost.cols
  verify_assignment_valid(cost, res, tol~)
  if res.u.length() != nr || res.v.length() != nc {
    raise LapError::InvalidShape(
      "Dual vector lengths (\{res.u.length()}, \{res.v.length()}) != matrix shape (\{nr}, \{nc})",
    )
  }
  let matched_r = Array::make(nr, false)
  let matched_c = Array::make(nc, false)
  let mut primal_abs_sum = 0.0
  let mut max_comp_gap = 0.0
  let mut comp_ok = true
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    let r = res.row_ind[k]
    let c = res.col_ind[k]
    matched_r[r] = true
    matched_c[c] = true
    let cij = cost.get(r, c)
    primal_abs_sum = primal_abs_sum + abs_f64(cij)
    let cgap = abs_f64(res.u[r] + res.v[c] - cij)
    if cgap > max_comp_gap || is_nan_f64(cgap) {
      max_comp_gap = cgap
    }
    let comp_tol = match tol {
      Some(t) => t
      None => 1.0e-9 * (abs_f64(res.u[r]) + abs_f64(res.v[c]) + abs_f64(cij))
    }
    if !(cgap <= comp_tol) {
      comp_ok = false
    }
  }
  let mut max_viol = 0.0
  let mut feasible_ok = true
  for r = 0; r < nr; r = r + 1 {
    for c = 0; c < nc; c = c + 1 {
      let cij = cost.get(r, c)
      if !is_finite_f64(cij) {
        continue
      }
      let uv = res.u[r] + res.v[c]
      let viol = if res.maximize { cij - uv } else { uv - cij }
      if viol > max_viol || is_nan_f64(viol) {
        max_viol = viol
      }
      let edge_tol = match tol {
        Some(t) => t
        None => 1.0e-9 * (abs_f64(res.u[r]) + abs_f64(res.v[c]) + abs_f64(cij))
      }
      if !(viol <= edge_tol) {
        feasible_ok = false
      }
    }
  }
  // For rectangular matrices, the excess side has <= 1 inequality constraints, so ALL
  // duals on that side (both matched and unmatched) must satisfy v_j <= 0 (or u_i <= 0)
  // for minimize (reversed for maximize), and unmatched vertices must have zero dual slack.
  if nr != nc {
    let (duals, matched) = if nr < nc {
      (res.v, matched_c)
    } else {
      (res.u, matched_r)
    }
    for idx = 0; idx < duals.length(); idx = idx + 1 {
      let dval = duals[idx]
      let sign_viol = if res.maximize { -dval } else { dval }
      if sign_viol > max_viol || is_nan_f64(sign_viol) {
        max_viol = sign_viol
      }
      let side_tol = match tol {
        Some(t) => t
        None => 1.0e-9 * (abs_f64(dval) + primal_abs_sum)
      }
      if !(sign_viol <= side_tol) {
        feasible_ok = false
      }
      if !matched[idx] {
        let slack_gap = abs_f64(dval)
        if slack_gap > max_comp_gap || is_nan_f64(slack_gap) {
          max_comp_gap = slack_gap
        }
        if !(slack_gap <= side_tol) {
          comp_ok = false
        }
      }
    }
  }
  let mut dual_obj = 0.0
  let mut dual_abs_sum = 0.0
  for r = 0; r < nr; r = r + 1 {
    dual_obj = dual_obj + res.u[r]
    dual_abs_sum = dual_abs_sum + abs_f64(res.u[r])
  }
  for c = 0; c < nc; c = c + 1 {
    dual_obj = dual_obj + res.v[c]
    dual_abs_sum = dual_abs_sum + abs_f64(res.v[c])
  }
  let gap = abs_f64(res.total_cost - dual_obj)
  let gap_tol = match tol {
    Some(t) => t
    None => 1.0e-9 * (primal_abs_sum + dual_abs_sum)
  }
  let gap_ok = gap <= gap_tol
  let certified = feasible_ok && comp_ok && gap_ok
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
