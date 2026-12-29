///|
test "Unified facade cross-checks JV, Hungarian, SparseSap, FlowSsp, Murty, and EMD" {
  assert_true(@lap.supported_solvers().length() >= 10)
  let mat = @lap.make_random_cost_matrix(6, 9, low=-10.0, high=25.0, seed=99UL)
  for max_flag in [false, true] {
    let r_jv = @lap.linear_sum_assignment(
      mat,
      maximize=max_flag,
      solver=JonkerVolgenant,
    )
    let r_km = @lap.linear_sum_assignment(
      mat,
      maximize=max_flag,
      solver=KuhnMunkres,
    )
    let r_sp = @lap.linear_sum_assignment(
      mat,
      maximize=max_flag,
      solver=SparseSap,
    )
    let r_fl = @lap.linear_sum_assignment(
      mat,
      maximize=max_flag,
      solver=FlowSsp,
    )
    let kb = @lap.k_best_assignments(mat, 1, maximize=max_flag)
    assert_true(@lap.approx_eq(r_jv.total_cost, r_km.total_cost, tol=1.0e-8))
    assert_true(@lap.approx_eq(r_jv.total_cost, r_sp.total_cost, tol=1.0e-8))
    assert_true(@lap.approx_eq(r_jv.total_cost, r_fl.total_cost, tol=1.0e-8))
    assert_true(
      @lap.approx_eq(r_jv.total_cost, kb[0].assignment.total_cost, tol=1.0e-8),
    )
  }
  let sq = @lap.make_random_cost_matrix(5, 5, low=1.0, high=20.0, seed=101UL)
  let jv_sq = @lap.linear_sum_assignment(sq)
  let emd = @lap.optimal_transport_emd(
    [1.0, 1.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 1.0],
    sq,
    normalize=false,
  )
  assert_true(@lap.approx_eq(jv_sq.total_cost, emd.total_cost, tol=1.0e-8))
}
