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
        let cert_h = @lap.verify_duality(mat, hr, tol=1.0e-7)
        assert_true(cert_h.certified)
        let cert_j = @lap.verify_duality(mat, jr, tol=1.0e-7)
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
  assert_true(@lap.verify_duality(tiny, h_tiny, tol=1.0e-18).certified)
  assert_true(@lap.approx_eq(j_tiny.total_cost, h_tiny.total_cost, tol=1.0e-18))
  assert_true(@lap.approx_eq(j_tiny.total_cost, s_tiny.total_cost, tol=1.0e-18))
  assert_true(@lap.approx_eq(j_tiny.total_cost, f_tiny.total_cost, tol=1.0e-18))
}
