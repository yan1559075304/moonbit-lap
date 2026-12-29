///|
fn brute_force_best_cost(cost : @lap.CostMatrix, maximize : Bool) -> Double {
  let nr = cost.rows
  let nc = cost.cols
  if nr == 0 || nc == 0 {
    return 0.0
  }
  if nr <= nc {
    let used = Array::make(nc, false)
    let mut best = if maximize { @lap.neg_inf() } else { @lap.pos_inf() }
    fn dfs(r : Int32, acc : Double) -> Unit {
      if r == nr {
        if maximize {
          if acc > best {
            best = acc
          }
        } else if acc < best {
          best = acc
        }
        return
      }
      for c = 0; c < nc; c = c + 1 {
        if !used[c] {
          let w = cost.get(r, c)
          if @lap.is_finite_f64(w) {
            used[c] = true
            dfs(r + 1, acc + w)
            used[c] = false
          }
        }
      }
    }

    dfs(0, 0.0)
    best
  } else {
    brute_force_best_cost(cost.transpose(), maximize)
  }
}

///|
test "JV classic 3x3 and 4x4 square minimize and maximize" {
  let c = @lap.CostMatrix::from_rows([
    [4.0, 1.0, 3.0],
    [2.0, 0.0, 5.0],
    [3.0, 2.0, 2.0],
  ])
  let res_min = @lap.jv_solve(c)
  @lap.verify_assignment_valid(c, res_min)
  assert_eq(res_min.row_ind, [0, 1, 2])
  assert_eq(res_min.col_ind, [1, 0, 2])
  assert_true(@lap.approx_eq(res_min.total_cost, 5.0))
  let res_max = @lap.jv_solve(c, maximize=true)
  @lap.verify_assignment_valid(c, res_max)
  assert_true(
    @lap.approx_eq(res_max.total_cost, brute_force_best_cost(c, true)),
  )
}

///|
test "JV rectangular rows < cols and rows > cols with negative weights" {
  let wide = @lap.CostMatrix::from_rows([
    [-3.0, 2.0, -1.0, 4.0, 0.0],
    [1.0, -5.0, 2.0, -2.0, 3.0],
    [0.0, 4.0, -6.0, 1.0, -4.0],
  ])
  let res_w = @lap.jv_solve(wide)
  @lap.verify_assignment_valid(wide, res_w)
  assert_true(
    @lap.approx_eq(res_w.total_cost, brute_force_best_cost(wide, false)),
  )
  let tall = wide.transpose()
  let res_t = @lap.jv_solve(tall)
  @lap.verify_assignment_valid(tall, res_t)
  assert_true(@lap.approx_eq(res_t.total_cost, res_w.total_cost))
  let res_t_max = @lap.jv_solve(tall, maximize=true)
  @lap.verify_assignment_valid(tall, res_t_max)
  assert_true(
    @lap.approx_eq(res_t_max.total_cost, brute_force_best_cost(tall, true)),
  )
}

///|
test "JV forbidden Inf entries and infeasible detection" {
  let inf = @lap.pos_inf()
  let partial = @lap.CostMatrix::from_rows([
    [1.0, inf, 5.0],
    [inf, 2.0, inf],
    [4.0, 3.0, inf],
  ])
  let res = @lap.jv_solve(partial)
  @lap.verify_assignment_valid(partial, res)
  assert_eq(res.col_ind, [2, 1, 0])
  assert_true(@lap.approx_eq(res.total_cost, 11.0))
  let hall_bad = @lap.CostMatrix::from_rows([
    [1.0, inf, inf],
    [2.0, inf, inf],
    [3.0, 4.0, 5.0],
  ])
  let err_res : Result[@lap.AssignmentResult, @lap.LapError] = Ok(
    @lap.jv_solve(hall_bad),
  ) catch {
    e => Err(e)
  }
  assert_true(err_res is Err(Infeasible(_)))
}

///|
test "JV randomized cross-check against brute force (N <= 6)" {
  let rng = @lap.LapRng::new(20261229UL)
  let inf = @lap.pos_inf()
  for trial = 0; trial < 30; trial = trial + 1 {
    let nr = 2 + rng.next_int(4)
    let nc = 2 + rng.next_int(4)
    let mat = @lap.CostMatrix::zeros(nr, nc)
    for r = 0; r < nr; r = r + 1 {
      for c = 0; c < nc; c = c + 1 {
        if rng.next_double() < 0.12 {
          mat.set(r, c, inf)
        } else {
          mat.set(r, c, rng.next_range(-20.0, 25.0))
        }
      }
    }
    let bf = brute_force_best_cost(mat, false)
    if @lap.is_finite_f64(bf) {
      let res = @lap.jv_solve(mat)
      @lap.verify_assignment_valid(mat, res)
      assert_true(@lap.approx_eq(res.total_cost, bf, tol=1.0e-8))
    } else {
      let err_res : Result[@lap.AssignmentResult, @lap.LapError] = Ok(
        @lap.jv_solve(mat),
      ) catch {
        e => Err(e)
      }
      assert_true(err_res is Err(Infeasible(_)))
    }
  }
}
