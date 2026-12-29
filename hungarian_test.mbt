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
