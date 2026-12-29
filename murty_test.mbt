///|
fn enumerate_all_assignments(
  cost : @lap.CostMatrix,
  maximize : Bool,
) -> Array[Double] {
  let nr = cost.rows
  let nc = cost.cols
  if nr > nc {
    return enumerate_all_assignments(cost.transpose(), maximize)
  }
  let used = Array::make(nc, false)
  let totals : Array[Double] = []
  fn dfs(r : Int32, acc : Double) -> Unit {
    if r == nr {
      totals.push(acc)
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
  if maximize {
    totals.sort_by(fn(a, b) { b.compare(a) })
  } else {
    totals.sort_by(fn(a, b) { a.compare(b) })
  }
  totals
}

///|
fn assignment_signature(res : @lap.AssignmentResult) -> String {
  let sb = StringBuilder()
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    if k > 0 {
      sb.write_string(";")
    }
    sb.write_string("\{res.row_ind[k]}:\{res.col_ind[k]}")
  }
  sb.to_string()
}

///|
test "Murty K-best exact match with brute-force all permutations (minimize & maximize)" {
  let mat = @lap.CostMatrix::from_rows([
    [10.0, 19.0, 8.0, 15.0],
    [10.0, 18.0, 7.0, 17.0],
    [13.0, 16.0, 9.0, 14.0],
    [12.0, 19.0, 8.0, 18.0],
  ])
  let all_min = enumerate_all_assignments(mat, false)
  let k_min = @lap.murty_k_best(mat, 24)
  assert_eq(k_min.length(), all_min.length())
  let seen : Array[String] = []
  for i = 0; i < k_min.length(); i = i + 1 {
    let sol = k_min[i].assignment
    @lap.verify_assignment_valid(mat, sol)
    assert_true(@lap.approx_eq(sol.total_cost, all_min[i], tol=1.0e-9))
    if i > 0 {
      assert_true(
        sol.total_cost >= k_min[i - 1].assignment.total_cost - 1.0e-12,
      )
    }
    let sig = assignment_signature(sol)
    for prev in seen {
      assert_true(sig != prev)
    }
    seen.push(sig)
  }
  let all_max = enumerate_all_assignments(mat, true)
  let k_max = @lap.murty_k_best(mat, 10, maximize=true)
  assert_eq(k_max.length(), 10)
  for i = 0; i < k_max.length(); i = i + 1 {
    @lap.verify_assignment_valid(mat, k_max[i].assignment)
    assert_true(
      @lap.approx_eq(k_max[i].assignment.total_cost, all_max[i], tol=1.0e-9),
    )
  }
}

///|
test "Murty rectangular truncation and sensitivity margins with essential edge" {
  let inf = @lap.pos_inf()
  let mat = @lap.CostMatrix::from_rows([
    [1.0, inf, inf],
    [4.0, 2.0, 5.0],
    [7.0, 6.0, 3.0],
  ])
  // Only 2 feasible assignments exist because row 0 can only take col 0.
  let top = @lap.murty_k_best(mat, 10)
  assert_eq(top.length(), 2)
  assert_true(@lap.approx_eq(top[0].assignment.total_cost, 6.0))
  assert_true(@lap.approx_eq(top[1].assignment.total_cost, 12.0))
  let margins = @lap.compute_assignment_margins(mat)
  assert_eq(margins.length(), 3)
  assert_true(margins[0].essential)
  assert_true(!margins[1].essential)
  assert_true(@lap.approx_eq(margins[1].margin, 6.0))
  assert_true(@lap.approx_eq(margins[2].margin, 6.0))
}
