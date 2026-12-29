///|
/// Result returned by Sinkhorn-Knopp entropic Optimal Transport.
#derive(Eq, @debug.Debug)
pub(all) struct SinkhornResult {
  plan : CostMatrix
  f : Array[Double]
  g : Array[Double]
  transport_cost : Double
  regularized_cost : Double
  marginal_error : Double
  iterations : Int32
  converged : Bool
}

///|
/// Result returned by exact Earth Mover's Distance (EMD) via Min-Cost Max-Flow.
#derive(Eq, @debug.Debug)
pub(all) struct EmdResult {
  plan : CostMatrix
  total_cost : Double
  total_mass : Double
}

///|
fn prepare_distributions(
  a : Array[Double],
  b : Array[Double],
  cost : CostMatrix,
  normalize : Bool,
) -> (Array[Double], Array[Double]) raise LapError {
  cost.validate_finite()
  if a.length() != cost.rows || b.length() != cost.cols {
    raise LapError::InvalidShape(
      "Distribution lengths (\{a.length()}, \{b.length()}) != cost shape (\{cost.rows}, \{cost.cols})",
    )
  }
  if a.is_empty() || b.is_empty() {
    raise LapError::InvalidShape("Distributions must be non-empty")
  }
  let mut sum_a = 0.0
  for i = 0; i < a.length(); i = i + 1 {
    if !is_finite_f64(a[i]) || a[i] < 0.0 {
      raise LapError::InvalidParameter(
        "Source mass a[\{i}] must be finite and >= 0, got \{a[i]}",
      )
    }
    sum_a = sum_a + a[i]
  }
  let mut sum_b = 0.0
  for j = 0; j < b.length(); j = j + 1 {
    if !is_finite_f64(b[j]) || b[j] < 0.0 {
      raise LapError::InvalidParameter(
        "Target mass b[\{j}] must be finite and >= 0, got \{b[j]}",
      )
    }
    sum_b = sum_b + b[j]
  }
  if sum_a <= 0.0 || sum_b <= 0.0 {
    raise LapError::InvalidParameter(
      "Distribution total masses must be strictly positive",
    )
  }
  if normalize {
    let na = Array::makei(a.length(), fn(i) { a[i] / sum_a })
    let nb = Array::makei(b.length(), fn(j) { b[j] / sum_b })
    (na, nb)
  } else {
    let rel_tol = 1.0e-6 * max_f64(1.0, max_f64(sum_a, sum_b))
    if !approx_eq(sum_a, sum_b, tol=rel_tol) {
      raise LapError::InvalidParameter(
        "Unbalanced distributions: sum(a)=\{sum_a} != sum(b)=\{sum_b} (pass normalize=true to auto-normalize)",
      )
    }
    (a.copy(), b.copy())
  }
}

///|
/// Computes entropic Optimal Transport using stabilized log-domain Sinkhorn-Knopp iterations.
///
/// Works reliably even for small entropic regularization `reg` (e.g. `1e-2` or `5e-3`)
/// without floating-point underflow.
pub fn sinkhorn_knopp(
  a : Array[Double],
  b : Array[Double],
  cost : CostMatrix,
  reg~ : Double = 0.1,
  max_iter~ : Int32 = 1000,
  tol~ : Double = 1.0e-9,
  normalize~ : Bool = true,
) -> SinkhornResult raise LapError {
  if !is_finite_f64(reg) || reg <= 0.0 {
    raise LapError::InvalidParameter(
      "Entropic regularization reg must be finite and > 0, got \{reg}",
    )
  }
  if max_iter <= 0 {
    raise LapError::InvalidParameter("max_iter must be > 0, got \{max_iter}")
  }
  if !is_finite_f64(tol) || tol <= 0.0 {
    raise LapError::InvalidParameter("tol must be > 0, got \{tol}")
  }
  let (pa, pb) = prepare_distributions(a, b, cost, normalize)
  let m = pa.length()
  let n = pb.length()
  let active_i : Array[Int32] = []
  let active_j : Array[Int32] = []
  for i = 0; i < m; i = i + 1 {
    if pa[i] > 0.0 {
      active_i.push(i)
    }
  }
  for j = 0; j < n; j = j + 1 {
    if pb[j] > 0.0 {
      active_j.push(j)
    }
  }
  let log_a = Array::makei(m, fn(i) {
    if pa[i] > 0.0 {
      @math.ln(pa[i])
    } else {
      0.0
    }
  })
  let log_b = Array::makei(n, fn(j) {
    if pb[j] > 0.0 {
      @math.ln(pb[j])
    } else {
      0.0
    }
  })
  let k_log = Array::makei(m * n, fn(idx) { -cost.data[idx] / reg })
  let u = Array::make(m, 0.0)
  let v = Array::make(n, 0.0)
  let plan = CostMatrix::zeros(m, n)
  let mut err = pos_inf()
  let mut iters_done = 0
  let mut converged = false
  for it = 1; it <= max_iter; it = it + 1 {
    iters_done = it
    // Update u on active rows: u_i = log_a_i - logsumexp_j (k_log_ij + v_j)
    for i in active_i {
      let base = i * n
      let mut max_val = neg_inf()
      for j in active_j {
        let z = k_log[base + j] + v[j]
        if z > max_val {
          max_val = z
        }
      }
      let mut sum_exp = 0.0
      for j in active_j {
        sum_exp = sum_exp + @math.exp(k_log[base + j] + v[j] - max_val)
      }
      u[i] = log_a[i] - (max_val + @math.ln(sum_exp))
    }
    // Update v on active cols: v_j = log_b_j - logsumexp_i (k_log_ij + u_i)
    for j in active_j {
      let mut max_val = neg_inf()
      for i in active_i {
        let z = k_log[i * n + j] + u[i]
        if z > max_val {
          max_val = z
        }
      }
      let mut sum_exp = 0.0
      for i in active_i {
        sum_exp = sum_exp + @math.exp(k_log[i * n + j] + u[i] - max_val)
      }
      v[j] = log_b[j] - (max_val + @math.ln(sum_exp))
    }
    if it % 10 == 0 || it == max_iter {
      // Check L1 marginal error.
      let row_sums = Array::make(m, 0.0)
      let col_sums = Array::make(n, 0.0)
      for i in active_i {
        let base = i * n
        let ui = u[i]
        for j in active_j {
          let pij = @math.exp(ui + k_log[base + j] + v[j])
          plan.data[base + j] = pij
          row_sums[i] = row_sums[i] + pij
          col_sums[j] = col_sums[j] + pij
        }
      }
      let mut e_sum = 0.0
      for i = 0; i < m; i = i + 1 {
        e_sum = e_sum + abs_f64(row_sums[i] - pa[i])
      }
      for j = 0; j < n; j = j + 1 {
        e_sum = e_sum + abs_f64(col_sums[j] - pb[j])
      }
      err = e_sum
      if err <= tol {
        converged = true
        break
      }
    }
  }
  // Ensure plan is synchronized on exit even if max_iter wasn't hit on % 10.
  let mut transport_cost = 0.0
  let mut kl_term = 0.0
  for i in active_i {
    let base = i * n
    let ui = u[i]
    for j in active_j {
      let pij = @math.exp(ui + k_log[base + j] + v[j])
      plan.data[base + j] = pij
      transport_cost = transport_cost + pij * cost.data[base + j]
      if pij > 1.0e-300 {
        kl_term = kl_term + pij * (@math.ln(pij) - log_a[i] - log_b[j])
      }
    }
  }
  // Dual potentials shifted by centering so f_i + g_j aligns with reg * (u_i + v_j).
  let f = Array::makei(m, fn(i) { if pa[i] > 0.0 { reg * u[i] } else { 0.0 } })
  let g = Array::makei(n, fn(j) { if pb[j] > 0.0 { reg * v[j] } else { 0.0 } })
  let regularized_cost = transport_cost + reg * kl_term
  {
    plan,
    f,
    g,
    transport_cost,
    regularized_cost,
    marginal_error: err,
    iterations: iters_done,
    converged,
  }
}

///|
/// Computes the debiased Sinkhorn divergence:
/// `S_reg(a, b) = OT_reg(a, b) - 0.5 * OT_reg(a, a) - 0.5 * OT_reg(b, b)`,
/// where `OT_reg` is `<P, C> + reg * KL(P || a x b)`.
pub fn sinkhorn_divergence(
  a : Array[Double],
  b : Array[Double],
  cost_ab : CostMatrix,
  cost_aa : CostMatrix,
  cost_bb : CostMatrix,
  reg~ : Double = 0.1,
  max_iter~ : Int32 = 1000,
  tol~ : Double = 1.0e-9,
  normalize~ : Bool = true,
) -> Double raise LapError {
  let ot_ab = sinkhorn_knopp(a, b, cost_ab, reg~, max_iter~, tol~, normalize~)
  let ot_aa = sinkhorn_knopp(a, a, cost_aa, reg~, max_iter~, tol~, normalize~)
  let ot_bb = sinkhorn_knopp(b, b, cost_bb, reg~, max_iter~, tol~, normalize~)
  ot_ab.regularized_cost -
  0.5 * ot_aa.regularized_cost -
  0.5 * ot_bb.regularized_cost
}

///|
/// Computes the exact Earth Mover's Distance (discrete Kantorovich Optimal Transport)
/// by formulating the problem as a Min-Cost Max-Flow network solved with Johnson-potential SSP.
pub fn earth_movers_distance(
  a : Array[Double],
  b : Array[Double],
  cost : CostMatrix,
  normalize~ : Bool = true,
) -> EmdResult raise LapError {
  let (pa, pb) = prepare_distributions(a, b, cost, normalize)
  let m = pa.length()
  let n = pb.length()
  let source = m + n
  let sink = source + 1
  let net = FlowNetwork::new(sink + 1)
  for i = 0; i < m; i = i + 1 {
    if pa[i] > 0.0 {
      net.add_edge(source, i, pa[i], 0.0)
    }
  }
  let edge_grid_idx = Array::make(m * n, -1)
  for i = 0; i < m; i = i + 1 {
    if pa[i] <= 0.0 {
      continue
    }
    for j = 0; j < n; j = j + 1 {
      if pb[j] <= 0.0 {
        continue
      }
      let cap = min_f64(pa[i], pb[j])
      let eid = net.orig_edges.length()
      net.add_edge(i, m + j, cap, cost.get(i, j))
      edge_grid_idx[i * n + j] = eid
    }
  }
  for j = 0; j < n; j = j + 1 {
    if pb[j] > 0.0 {
      net.add_edge(m + j, sink, pb[j], 0.0)
    }
  }
  let flow_res = min_cost_max_flow(net, source, sink)
  let plan = CostMatrix::zeros(m, n)
  for i = 0; i < m; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let eid = edge_grid_idx[i * n + j]
      if eid >= 0 {
        plan.set(i, j, flow_res.edge_flows[eid])
      }
    }
  }
  { plan, total_cost: flow_res.total_cost, total_mass: flow_res.total_flow, }
}

///|
/// Computes the exact 1D Wasserstein-1 (Earth Mover's) distance between two empirical
/// weighted 1D distributions in $O((m + n) \log(m + n))$ time.
///
/// Matches `scipy.stats.wasserstein_distance(u_values, v_values, u_weights, v_weights)`.
pub fn wasserstein_1d(
  u_values : Array[Double],
  v_values : Array[Double],
  u_weights~ : Array[Double]? = None,
  v_weights~ : Array[Double]? = None,
) -> Double raise LapError {
  if u_values.is_empty() || v_values.is_empty() {
    raise LapError::InvalidShape("wasserstein_1d requires non-empty samples")
  }
  let uw = match u_weights {
    Some(w) => {
      if w.length() != u_values.length() {
        raise LapError::InvalidShape(
          "u_weights length \{w.length()} != u_values length \{u_values.length()}",
        )
      }
      w
    }
    None => Array::make(u_values.length(), 1.0)
  }
  let vw = match v_weights {
    Some(w) => {
      if w.length() != v_values.length() {
        raise LapError::InvalidShape(
          "v_weights length \{w.length()} != v_values length \{v_values.length()}",
        )
      }
      w
    }
    None => Array::make(v_values.length(), 1.0)
  }
  let mut sum_u = 0.0
  let u_pairs : Array[(Double, Double)] = Array(capacity=u_values.length())
  for i = 0; i < u_values.length(); i = i + 1 {
    if !is_finite_f64(u_values[i]) || !is_finite_f64(uw[i]) || uw[i] < 0.0 {
      raise LapError::InvalidParameter("Invalid 1D sample or negative weight")
    }
    sum_u = sum_u + uw[i]
    u_pairs.push((u_values[i], uw[i]))
  }
  let mut sum_v = 0.0
  let v_pairs : Array[(Double, Double)] = Array(capacity=v_values.length())
  for j = 0; j < v_values.length(); j = j + 1 {
    if !is_finite_f64(v_values[j]) || !is_finite_f64(vw[j]) || vw[j] < 0.0 {
      raise LapError::InvalidParameter("Invalid 1D sample or negative weight")
    }
    sum_v = sum_v + vw[j]
    v_pairs.push((v_values[j], vw[j]))
  }
  if sum_u <= 0.0 || sum_v <= 0.0 {
    raise LapError::InvalidParameter("Distribution weights must sum to > 0")
  }
  u_pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  v_pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let all_x : Array[Double] = Array(
    capacity=u_pairs.length() + v_pairs.length(),
  )
  for p in u_pairs {
    all_x.push(p.0)
  }
  for p in v_pairs {
    all_x.push(p.0)
  }
  all_x.sort_by(fn(a, b) { a.compare(b) })
  let mut iu = 0
  let mut iv = 0
  let mut cdf_u = 0.0
  let mut cdf_v = 0.0
  let mut dist = 0.0
  for k = 0; k + 1 < all_x.length(); k = k + 1 {
    let x = all_x[k]
    while iu < u_pairs.length() && u_pairs[iu].0 <= x {
      cdf_u = cdf_u + u_pairs[iu].1 / sum_u
      iu = iu + 1
    }
    while iv < v_pairs.length() && v_pairs[iv].0 <= x {
      cdf_v = cdf_v + v_pairs[iv].1 / sum_v
      iv = iv + 1
    }
    let dx = all_x[k + 1] - x
    if dx > 0.0 {
      dist = dist + abs_f64(cdf_u - cdf_v) * dx
    }
  }
  dist
}

///|
/// Builds an `(m x n)` pairwise cost matrix between two point clouds `x` (`m x d`)
/// and `y` (`n x d`), using Euclidean (`squared=false`) or squared-Euclidean (`squared=true`) cost.
pub fn pairwise_cost_matrix(
  x : CostMatrix,
  y : CostMatrix,
  squared~ : Bool = false,
) -> CostMatrix raise LapError {
  x.validate_finite()
  y.validate_finite()
  if x.cols != y.cols {
    raise LapError::InvalidShape(
      "Feature dimensions must match: x.cols=\{x.cols} != y.cols=\{y.cols}",
    )
  }
  let m = x.rows
  let n = y.rows
  let d = x.cols
  let out = CostMatrix::zeros(m, n)
  for i = 0; i < m; i = i + 1 {
    let bx = i * d
    for j = 0; j < n; j = j + 1 {
      let by = j * d
      let mut sq = 0.0
      for k = 0; k < d; k = k + 1 {
        let diff = x.data[bx + k] - y.data[by + k]
        sq = sq + diff * diff
      }
      out.set(i, j, if squared { sq } else { sq.sqrt() })
    }
  }
  out
}
