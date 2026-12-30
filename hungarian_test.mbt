///|
test "Hungarian matches JV and produces certified duals on square & rectangular matrices" {
  let cases = [
    @lap.CostMatrix::from_rows([
      [4.0, 1.0, 3.0],
      [2.0, 0.0, 5.0],
      [3.0, 2.0, 2.0],
    ]),
    @lap.CostMatrix::from_rows([
      [-3.5, 2.0, -1.0, 4.0, 0.0],
      [1.0, -5.25, 2.0, -2.0, 3.0],
      [0.0, 4.0, -6.5, 1.0, -4.0],
    ]),
    @lap.CostMatrix::from_rows([
      [10.0, 19.0, 8.0],
      [15.0, 8.0, 12.0],
      [7.0, 11.0, 9.0],
      [14.0, 12.0, 5.0],
      [2.0, 20.0, 18.0],
    ]),
  ]
  for mat in cases {
    let h_min = @lap.hungarian_solve(mat)
    let j_min = @lap.jv_solve(mat)
    assert_true(@lap.approx_eq(h_min.total_cost, j_min.total_cost, tol=1.0e-9))
    let cert_min = @lap.verify_duality(mat, h_min)
    assert_true(cert_min.certified)
    let h_max = @lap.hungarian_solve(mat, maximize=true)
    let j_max = @lap.jv_solve(mat, maximize=true)
    assert_true(@lap.approx_eq(h_max.total_cost, j_max.total_cost, tol=1.0e-9))
    let cert_max = @lap.verify_duality(mat, h_max)
    assert_true(cert_max.certified)
  }
}

///|
test "Hungarian randomized parity with JV + DualCertificate across 60 matrices" {
  let rng = @lap.LapRng::new(987654321UL)
  let inf = @lap.pos_inf()
  for trial = 0; trial < 60; trial = trial + 1 {
    let nr = 1 + rng.next_int(10)
    let nc = 1 + rng.next_int(10)
    let maximize = trial % 2 == 1
    let mat = @lap.CostMatrix::zeros(nr, nc)
    for r = 0; r < nr; r = r + 1 {
      for c = 0; c < nc; c = c + 1 {
        if rng.next_double() < 0.15 {
          mat.set(r, c, if maximize { -inf } else { inf })
        } else {
          mat.set(r, c, rng.next_range(-50.0, 50.0))
        }
      }
    }
    let j_res : Result[@lap.AssignmentResult, @lap.LapError] = Ok(
      @lap.jv_solve(mat, maximize~),
    ) catch {
      e => Err(e)
    }
    let h_res : Result[@lap.AssignmentResult, @lap.LapError] = Ok(
      @lap.hungarian_solve(mat, maximize~),
    ) catch {
      e => Err(e)
    }
    match (j_res, h_res) {
      (Ok(jr), Ok(hr)) => {
        assert_true(@lap.approx_eq(jr.total_cost, hr.total_cost, tol=1.0e-8))
        let cert_h = @lap.verify_duality(mat, hr, tol=Some(1.0e-7))
        assert_true(cert_h.certified)
        let cert_j = @lap.verify_duality(mat, jr, tol=Some(1.0e-7))
        assert_true(cert_j.certified)
      }
      (Err(Infeasible(_)), Err(Infeasible(_))) => ()
      _ => assert_true(false)
    }
  }
}

///|
test "Scale-adaptive tolerances: 1e9 large costs certify cleanly and 1e-9 tiny costs match across all 4 LAP solvers" {
  let base = @lap.make_random_cost_matrix(
    12,
    16,
    low=-5.0,
    high=15.0,
    seed=314159UL,
  )
  // 1e9 scale
  let large = @lap.CostMatrix::zeros(12, 16)
  // 1e-9 scale
  let tiny = @lap.CostMatrix::zeros(12, 16)
  for r = 0; r < 12; r = r + 1 {
    for c = 0; c < 16; c = c + 1 {
      let v = base.get(r, c)
      large.set(r, c, v * 1.0e9)
      tiny.set(r, c, v * 1.0e-9)
    }
  }
  let j_large = @lap.jv_solve(large)
  let h_large = @lap.hungarian_solve(large)
  let cert_h_large = @lap.verify_duality(large, h_large)
  let cert_j_large = @lap.verify_duality(large, j_large)
  assert_true(cert_h_large.certified)
  assert_true(cert_j_large.certified)
  assert_true(
    @lap.approx_eq(j_large.total_cost, h_large.total_cost, tol=1.0e-3),
  )

  let j_tiny = @lap.linear_sum_assignment(tiny, solver=JonkerVolgenant)
  let h_tiny = @lap.linear_sum_assignment(tiny, solver=KuhnMunkres)
  let s_tiny = @lap.linear_sum_assignment(tiny, solver=SparseSap)
  let f_tiny = @lap.linear_sum_assignment(tiny, solver=FlowSsp)
  assert_true(@lap.verify_duality(tiny, h_tiny).certified)
  assert_true(@lap.verify_duality(tiny, j_tiny).certified)
  assert_true(@lap.approx_eq(j_tiny.total_cost, h_tiny.total_cost, tol=1.0e-18))
  assert_true(@lap.approx_eq(j_tiny.total_cost, s_tiny.total_cost, tol=1.0e-18))
  assert_true(@lap.approx_eq(j_tiny.total_cost, f_tiny.total_cost, tol=1.0e-18))
}

///|
test "verify_duality rejects suboptimal forged assignments even with 1e10 outliers, 1e-9 tiny scale, or strict user tol" {
  // 1. 3x3 matrix with a 1e10 outlier: optimal is 3.0 (diagonal 1+1+1), forged suboptimal is 19.0 (1+9+9).
  let mat_outlier = @lap.CostMatrix::from_rows([
    [1.0, 1.0e10, 100.0],
    [100.0, 1.0, 9.0],
    [100.0, 9.0, 1.0],
  ])
  let opt_out = @lap.hungarian_solve(mat_outlier)
  assert_true(@lap.approx_eq(opt_out.total_cost, 3.0, tol=1.0e-9))
  assert_true(@lap.verify_duality(mat_outlier, opt_out).certified)

  let forged_with_opt_duals : @lap.AssignmentResult = {
    row_ind: [0, 1, 2],
    col_ind: [0, 2, 1],
    total_cost: 19.0,
    u: opt_out.u,
    v: opt_out.v,
    maximize: false,
  }
  assert_false(
    @lap.verify_duality(mat_outlier, forged_with_opt_duals).certified,
  )

  // Even if duals are shifted up to match 19.0, dual feasibility on optimal edges (1,1)/(2,2) rejects it.
  let forged_with_shifted_duals : @lap.AssignmentResult = {
    row_ind: [0, 1, 2],
    col_ind: [0, 2, 1],
    total_cost: 19.0,
    u: [opt_out.u[0], opt_out.u[1] + 8.0, opt_out.u[2] + 8.0],
    v: opt_out.v,
    maximize: false,
  }
  assert_false(
    @lap.verify_duality(mat_outlier, forged_with_shifted_duals).certified,
  )

  // 2. 1e-9 tiny matrix: optimal is 2e-9, forged suboptimal is 18e-9 -> must NOT certify.
  let mat_tiny = @lap.CostMatrix::from_rows([[1.0e-9, 9.0e-9], [9.0e-9, 1.0e-9]])
  let opt_tiny = @lap.hungarian_solve(mat_tiny)
  assert_true(@lap.approx_eq(opt_tiny.total_cost, 2.0e-9, tol=1.0e-18))
  assert_true(@lap.verify_duality(mat_tiny, opt_tiny).certified)
  let forged_tiny : @lap.AssignmentResult = {
    row_ind: [0, 1],
    col_ind: [1, 0],
    total_cost: 18.0e-9,
    u: opt_tiny.u,
    v: opt_tiny.v,
    maximize: false,
  }
  assert_false(@lap.verify_duality(mat_tiny, forged_tiny).certified)

  // 3. Explicit user tol is never silently relaxed (1e-12 violation vs strict tol=1e-15 -> false).
  let perturbed : @lap.AssignmentResult = {
    row_ind: opt_out.row_ind,
    col_ind: opt_out.col_ind,
    total_cost: opt_out.total_cost,
    u: [opt_out.u[0] + 1.0e-12, opt_out.u[1], opt_out.u[2]],
    v: opt_out.v,
    maximize: false,
  }
  assert_false(
    @lap.verify_duality(mat_outlier, perturbed, tol=Some(1.0e-15)).certified,
  )
  let bad_total : @lap.AssignmentResult = {
    row_ind: opt_out.row_ind,
    col_ind: opt_out.col_ind,
    total_cost: opt_out.total_cost + 1.0e-12,
    u: opt_out.u,
    v: opt_out.v,
    maximize: false,
  }
  let strict_check : Result[Unit, @lap.LapError] = Ok(
    @lap.verify_assignment_valid(mat_outlier, bad_total, tol=Some(1.0e-15)),
  ) catch {
    e => Err(e)
  }
  assert_true(strict_check is Err(NumericalError(_)))
}

///|
test "verify_duality enforces rectangular dual sign constraints on matched and unmatched excess vertices" {
  // 1. Minimal wide minimize counterexample (1x2): opt=1 at col 0; forged col 1 cost 10 with v=[0, 10].
  let wide_min = @lap.CostMatrix::from_rows([[1.0, 10.0]])
  let opt_wm = @lap.hungarian_solve(wide_min)
  assert_true(@lap.approx_eq(opt_wm.total_cost, 1.0, tol=1.0e-9))
  assert_true(@lap.verify_duality(wide_min, opt_wm).certified)
  let forged_wm : @lap.AssignmentResult = {
    row_ind: [0],
    col_ind: [1],
    total_cost: 10.0,
    u: [0.0],
    v: [0.0, 10.0],
    maximize: false,
  }
  let cert_wm = @lap.verify_duality(wide_min, forged_wm)
  assert_false(cert_wm.certified)
  assert_true(cert_wm.max_dual_violation >= 9.9)

  // 2. Wide maximize counterexample (1x2): opt=10 at col 0; forged col 1 cost 1 with u=[10], v=[0, -9].
  let wide_max = @lap.CostMatrix::from_rows([[10.0, 1.0]])
  let opt_wx = @lap.hungarian_solve(wide_max, maximize=true)
  assert_true(@lap.verify_duality(wide_max, opt_wx).certified)
  let forged_wx : @lap.AssignmentResult = {
    row_ind: [0],
    col_ind: [1],
    total_cost: 1.0,
    u: [10.0],
    v: [0.0, -9.0],
    maximize: true,
  }
  let cert_wx = @lap.verify_duality(wide_max, forged_wx)
  assert_false(cert_wx.certified)
  assert_true(cert_wx.max_dual_violation >= 8.9)

  // 3. Minimal tall minimize counterexample (2x1): opt=1 at row 0; forged row 1 cost 10 with u=[0, 10], v=[0].
  let tall_min = @lap.CostMatrix::from_rows([[1.0], [10.0]])
  let opt_tm = @lap.hungarian_solve(tall_min)
  assert_true(@lap.verify_duality(tall_min, opt_tm).certified)
  let forged_tm : @lap.AssignmentResult = {
    row_ind: [1],
    col_ind: [0],
    total_cost: 10.0,
    u: [0.0, 10.0],
    v: [0.0],
    maximize: false,
  }
  assert_false(@lap.verify_duality(tall_min, forged_tm).certified)

  // 4. Minimal tall maximize counterexample (2x1): opt=10 at row 0; forged row 1 cost 1 with u=[0, -9], v=[10].
  let tall_max = @lap.CostMatrix::from_rows([[10.0], [1.0]])
  let opt_tx = @lap.hungarian_solve(tall_max, maximize=true)
  assert_true(@lap.verify_duality(tall_max, opt_tx).certified)
  let forged_tx : @lap.AssignmentResult = {
    row_ind: [1],
    col_ind: [0],
    total_cost: 1.0,
    u: [0.0, -9.0],
    v: [10.0],
    maximize: true,
  }
  assert_false(@lap.verify_duality(tall_max, forged_tx).certified)

  // 5. Unmatched excess column must have zero dual slack even if sign <= 0.
  let forged_unmatched_slack : @lap.AssignmentResult = {
    row_ind: [0],
    col_ind: [0],
    total_cost: 1.0,
    u: [6.0],
    v: [-5.0, -5.0],
    maximize: false,
  }
  assert_false(@lap.verify_duality(wide_min, forged_unmatched_slack).certified)

  // 6. Legitimate wide 2x3 and tall 3x2 negative-weight solutions from both JV and Hungarian certify cleanly.
  let rect_w = @lap.CostMatrix::from_rows([[-3.0, 5.0, -1.0], [2.0, -7.0, 4.0]])
  let rect_t = rect_w.transpose()
  for maximize in [false, true] {
    assert_true(
      @lap.verify_duality(rect_w, @lap.jv_solve(rect_w, maximize~)).certified,
    )
    assert_true(
      @lap.verify_duality(rect_w, @lap.hungarian_solve(rect_w, maximize~)).certified,
    )
    assert_true(
      @lap.verify_duality(rect_t, @lap.jv_solve(rect_t, maximize~)).certified,
    )
    assert_true(
      @lap.verify_duality(rect_t, @lap.hungarian_solve(rect_t, maximize~)).certified,
    )
  }
}
