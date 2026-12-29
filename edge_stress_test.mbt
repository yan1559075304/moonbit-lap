///|
test "Edge cases: empty 0x0, 0x5, 1x1, and degenerate all-equal matrices across solvers" {
  let empty0 = @lap.CostMatrix::zeros(0, 0)
  let r0 = @lap.linear_sum_assignment(empty0)
  assert_eq(r0.row_ind.length(), 0)
  assert_true(@lap.approx_eq(r0.total_cost, 0.0))
  let empty05 = @lap.CostMatrix::zeros(0, 5)
  let r05 = @lap.linear_sum_assignment(empty05, solver=KuhnMunkres)
  assert_eq(r05.row_ind.length(), 0)
  let one = @lap.CostMatrix::from_rows([[7.25]])
  for
    solver in [
      @lap.LapSolver::JonkerVolgenant,
      @lap.LapSolver::KuhnMunkres,
      @lap.LapSolver::SparseSap,
      @lap.LapSolver::FlowSsp,
    ] {
    let r1 = @lap.linear_sum_assignment(one, solver~)
    assert_eq(r1.row_ind, [0])
    assert_eq(r1.col_ind, [0])
    assert_true(@lap.approx_eq(r1.total_cost, 7.25))
  }
  // Highly degenerate 8x12 constant cost matrix
  let const_mat = @lap.CostMatrix::filled(8, 12, -3.5)
  let r_jv = @lap.jv_solve(const_mat)
  let r_km = @lap.hungarian_solve(const_mat)
  assert_true(@lap.approx_eq(r_jv.total_cost, -28.0))
  assert_true(@lap.approx_eq(r_km.total_cost, -28.0))
  assert_true(@lap.verify_duality(const_mat, r_km).certified)
  let kb = @lap.murty_k_best(const_mat, 12)
  assert_eq(kb.length(), 12)
  for sol in kb {
    assert_true(@lap.approx_eq(sol.assignment.total_cost, -28.0))
  }
}

///|
test "DIMACS 0-indexed roundtrip, Blossom self-loop/multi-edge, and Sinkhorn auto-normalization" {
  let edges = [
    @lap.Edge::new(0, 0, 999.0), // self-loop should be ignored
    @lap.Edge::new(0, 1, 3.0),
    @lap.Edge::new(0, 1, 8.5), // parallel edge keeps max 8.5
    @lap.Edge::new(1, 2, 4.0),
    @lap.Edge::new(2, 0, 6.0),
  ]
  let bl = @lap.max_weight_matching(3, edges)
  @lap.verify_general_matching(3, edges, bl)
  assert_true(@lap.approx_eq(bl.total_weight, 8.5))
  let dimacs0 = @lap.format_dimacs_edges(3, edges, one_indexed=false)
  let (n0, parsed0) = @lap.parse_dimacs_edges(dimacs0, one_indexed=false)
  assert_eq(n0, 3)
  assert_eq(parsed0.length(), edges.length())
  let cost = @lap.CostMatrix::from_rows([[0.0, 2.0], [2.0, 0.0]])
  let sk = @lap.optimal_transport_sinkhorn(
    [2.0, 6.0],
    [4.0, 4.0],
    cost,
    reg=0.1,
    normalize=true,
  )
  assert_true(sk.converged)
  let row0 = sk.plan.get(0, 0) + sk.plan.get(0, 1)
  let row1 = sk.plan.get(1, 0) + sk.plan.get(1, 1)
  assert_true(@lap.approx_eq(row0, 0.25, tol=1.0e-7))
  assert_true(@lap.approx_eq(row1, 0.75, tol=1.0e-7))
}
