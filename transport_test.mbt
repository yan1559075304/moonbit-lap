///|
test "Sinkhorn log-domain convergence, small reg stability, and divergence symmetry" {
  let pts_a = @lap.CostMatrix::from_rows([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
  let pts_b = @lap.CostMatrix::from_rows([
    [1.0, 1.0],
    [2.0, 0.0],
    [0.0, 2.0],
    [2.0, 2.0],
  ])
  let cost_ab = @lap.pairwise_cost_matrix(pts_a, pts_b)
  let cost_aa = @lap.pairwise_cost_matrix(pts_a, pts_a)
  let cost_bb = @lap.pairwise_cost_matrix(pts_b, pts_b)
  let a = [0.2, 0.5, 0.3]
  let b = [0.1, 0.4, 0.2, 0.3]
  let sk = @lap.sinkhorn_knopp(
    a,
    b,
    cost_ab,
    reg=0.05,
    max_iter=2000,
    tol=1.0e-10,
  )
  assert_true(sk.converged)
  assert_true(sk.marginal_error < 1.0e-9)
  // Very small regularization remains finite and accurate in log-domain
  let sk_sharp = @lap.sinkhorn_knopp(
    a,
    b,
    cost_ab,
    reg=0.01,
    max_iter=4000,
    tol=1.0e-8,
  )
  assert_true(@lap.is_finite_f64(sk_sharp.transport_cost))
  assert_true(sk_sharp.marginal_error < 1.0e-7)
  let emd = @lap.earth_movers_distance(a, b, cost_ab)
  assert_true(@lap.approx_eq(emd.total_mass, 1.0, tol=1.0e-9))
  // Entropic OT transport cost is always >= exact EMD cost and approaches it as reg -> 0
  assert_true(sk.transport_cost >= emd.total_cost - 1.0e-8)
  assert_true(sk_sharp.transport_cost <= sk.transport_cost + 1.0e-8)
  assert_true(sk_sharp.transport_cost - emd.total_cost < 0.05)
  // Debiased Sinkhorn divergence: S(a, a) == 0 and S(a, b) > 0
  let s_aa = @lap.sinkhorn_divergence(a, a, cost_aa, cost_aa, cost_aa, reg=0.1)
  assert_true(@lap.approx_eq(s_aa, 0.0, tol=1.0e-9))
  let s_ab = @lap.sinkhorn_divergence(a, b, cost_ab, cost_aa, cost_bb, reg=0.1)
  assert_true(s_ab > 0.0)
}

///|
test "Exact EMD reduces to JV on uniform square assignment and matches 1D Wasserstein" {
  let cost = @lap.CostMatrix::from_rows([
    [1.0, 4.0, 7.0],
    [5.0, 2.0, 3.0],
    [6.0, 8.0, 1.0],
  ])
  let n = 3
  let u = [1.0, 1.0, 1.0]
  let v = [1.0, 1.0, 1.0]
  let emd = @lap.earth_movers_distance(u, v, cost, normalize=false)
  let jv = @lap.jv_solve(cost)
  assert_true(@lap.approx_eq(emd.total_mass, n.to_double()))
  assert_true(@lap.approx_eq(emd.total_cost, jv.total_cost, tol=1.0e-9))
  // 1D Wasserstein vs 1D EMD with |x - y| ground metric
  let x1 = [0.0, 1.0, 3.0]
  let w1 = [0.2, 0.5, 0.3]
  let y1 = [0.5, 2.0, 4.0]
  let w2 = [0.4, 0.4, 0.2]
  let w_dist = @lap.wasserstein_1d(
    x1,
    y1,
    u_weights=Some(w1),
    v_weights=Some(w2),
  )
  let c1d = @lap.CostMatrix::zeros(3, 3)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      c1d.set(i, j, @lap.abs_f64(x1[i] - y1[j]))
    }
  }
  let emd1d = @lap.earth_movers_distance(w1, w2, c1d)
  assert_true(@lap.approx_eq(w_dist, emd1d.total_cost, tol=1.0e-9))
}

///|
test "Regression: large-scale 3x3 EMD with non-terminating fractional masses terminates with exact cost" {
  let cost = @lap.CostMatrix::from_rows([
    [182738.1, 176559.6, 13054.1],
    [109421.7, 166997.6, 16886.4],
    [76363.0, 101739.4, 65109.1],
  ])
  let a = [7.0, 9.0, 4.0]
  let b = [8.0, 2.0, 5.0]
  let emd = @lap.earth_movers_distance(a, b, cost)
  assert_true(@lap.approx_eq(emd.total_mass, 1.0, tol=1.0e-12))
  assert_true(@lap.approx_eq(emd.total_cost, 74766.97166666666, tol=1.0e-6))
}

///|
test "Exact EMD works cleanly across 1e-9 and 1e9 cost scales and large balanced supplies" {
  let base_cost = @lap.CostMatrix::from_rows([
    [1.0, 4.0, 7.0],
    [5.0, 2.0, 3.0],
    [6.0, 8.0, 1.0],
  ])
  let jv = @lap.jv_solve(base_cost)
  for scale in [1.0e-9, 1.0e9] {
    let scaled_c = @lap.CostMatrix::zeros(3, 3)
    for r = 0; r < 3; r = r + 1 {
      for c = 0; c < 3; c = c + 1 {
        scaled_c.set(r, c, base_cost.get(r, c) * scale)
      }
    }
    let a = [1.0e9, 1.0e9, 1.0e9]
    let b = [1.0e9, 1.0e9 + 0.5, 1.0e9 - 0.5]
    let emd = @lap.earth_movers_distance(a, b, scaled_c, normalize=false)
    assert_true(@lap.approx_eq(emd.total_mass, 3.0e9, tol=1.0e-2))
    let emd_u = @lap.earth_movers_distance(
      [1.0, 1.0, 1.0],
      [1.0, 1.0, 1.0],
      scaled_c,
      normalize=false,
    )
    assert_true(
      @lap.approx_eq(
        emd_u.total_cost,
        jv.total_cost * scale,
        tol=1.0e-6 * scale,
      ),
    )
  }
}
