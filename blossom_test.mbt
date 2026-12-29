///|
fn dp_exact_general_matching(
  n : Int32,
  edges : Array[@lap.Edge],
  max_cardinality : Bool,
) -> (Int32, Double) {
  let adj = Array::make(n * n, @lap.neg_inf())
  for e in edges {
    if e.u != e.v {
      let cur = adj[e.u * n + e.v]
      if e.weight > cur {
        adj[e.u * n + e.v] = e.weight
        adj[e.v * n + e.u] = e.weight
      }
    }
  }
  let states = 1 << n
  let dp_card = Array::make(states, 0)
  let dp_weight = Array::make(states, @lap.neg_inf())
  dp_weight[0] = 0.0
  for mask = 0; mask < states; mask = mask + 1 {
    if dp_weight[mask] == @lap.neg_inf() {
      continue
    }
    let mut first = 0
    while first < n && (mask & (1 << first)) != 0 {
      first = first + 1
    }
    if first >= n {
      continue
    }
    // Option 1: leave `first` unmatched.
    let skip_mask = mask | (1 << first)
    let cw = dp_weight[mask]
    let cc = dp_card[mask]
    if max_cardinality {
      if cc > dp_card[skip_mask] ||
        (cc == dp_card[skip_mask] && cw > dp_weight[skip_mask]) {
        dp_card[skip_mask] = cc
        dp_weight[skip_mask] = cw
      }
    } else if cw > dp_weight[skip_mask] {
      dp_card[skip_mask] = cc
      dp_weight[skip_mask] = cw
    }
    // Option 2: match `first` with `j > first`.
    for j = first + 1; j < n; j = j + 1 {
      if (mask & (1 << j)) == 0 {
        let w = adj[first * n + j]
        if @lap.is_finite_f64(w) {
          let nmask = mask | (1 << first) | (1 << j)
          let nc = cc + 1
          let nw = cw + w
          if max_cardinality {
            if nc > dp_card[nmask] ||
              (nc == dp_card[nmask] && nw > dp_weight[nmask]) {
              dp_card[nmask] = nc
              dp_weight[nmask] = nw
            }
          } else if nw > dp_weight[nmask] {
            dp_card[nmask] = nc
            dp_weight[nmask] = nw
          }
        }
      }
    }
  }
  (dp_card[states - 1], dp_weight[states - 1])
}

///|
test "Blossom handles odd cycles, triangles, nested flowers, and Petersen graph" {
  // Triangle (C3)
  let tri = [
    @lap.Edge::new(0, 1, 5.0),
    @lap.Edge::new(1, 2, 7.0),
    @lap.Edge::new(0, 2, 6.0),
  ]
  let res_tri = @lap.blossom_max_weight_matching(3, tri)
  @lap.verify_general_matching(3, tri, res_tri)
  assert_eq(res_tri.cardinality, 1)
  assert_true(@lap.approx_eq(res_tri.total_weight, 7.0))
  // 5-cycle + stem (classic blossom test)
  let flower = [
    @lap.Edge::new(0, 1, 10.0),
    @lap.Edge::new(1, 2, 10.0),
    @lap.Edge::new(2, 3, 10.0),
    @lap.Edge::new(3, 4, 10.0),
    @lap.Edge::new(4, 0, 10.0),
    @lap.Edge::new(2, 5, 11.0),
  ]
  let res_fl = @lap.blossom_max_weight_matching(6, flower)
  @lap.verify_general_matching(6, flower, res_fl)
  let (_, exact_fl) = dp_exact_general_matching(6, flower, false)
  assert_true(@lap.approx_eq(res_fl.total_weight, exact_fl, tol=1.0e-8))
  // Petersen graph (10 vertices, 15 edges, cubic 3-regular -> perfect matching of size 5)
  let pet_pairs = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 4),
    (4, 0),
    (5, 7),
    (7, 9),
    (9, 6),
    (6, 8),
    (8, 5),
    (0, 5),
    (1, 6),
    (2, 7),
    (3, 8),
    (4, 9),
  ]
  let res_pet = @lap.blossom_max_cardinality_matching(10, pet_pairs)
  assert_eq(res_pet.cardinality, 5)
  assert_true(@lap.approx_eq(res_pet.total_weight, 5.0))
  // Nested odd cycles (K5 + attached C3 + bridge) exercising T-blossom expansion
  let nested = [
    @lap.Edge::new(0, 1, 8.0),
    @lap.Edge::new(1, 2, 9.0),
    @lap.Edge::new(2, 3, 7.0),
    @lap.Edge::new(3, 4, 8.0),
    @lap.Edge::new(4, 0, 9.0),
    @lap.Edge::new(0, 2, 6.0),
    @lap.Edge::new(2, 5, 10.0),
    @lap.Edge::new(5, 6, 4.0),
    @lap.Edge::new(6, 7, 5.0),
    @lap.Edge::new(7, 5, 6.0),
    @lap.Edge::new(6, 8, 9.0),
  ]
  for mc in [false, true] {
    let r_n = @lap.blossom_max_weight_matching(9, nested, max_cardinality=mc)
    @lap.verify_general_matching(9, nested, r_n)
    let (ec, ew) = dp_exact_general_matching(9, nested, mc)
    if mc {
      assert_eq(r_n.cardinality, ec)
    }
    assert_true(@lap.approx_eq(r_n.total_weight, ew, tol=1.0e-8))
  }
}

///|
test "Blossom matches exact bitmask DP across 80 random general graphs (positive, negative, maxcardinality)" {
  let rng = @lap.LapRng::new(20260777UL)
  for trial = 0; trial < 80; trial = trial + 1 {
    let n = 4 + rng.next_int(7)
    let max_card = trial % 2 == 1
    let p = 0.25 + 0.55 * rng.next_double()
    let edges : Array[@lap.Edge] = []
    for u = 0; u < n; u = u + 1 {
      for v = u + 1; v < n; v = v + 1 {
        if rng.next_double() < p {
          let w = rng.next_range(-10.0, 25.0)
          edges.push(@lap.Edge::new(u, v, w))
        }
      }
    }
    let res = @lap.blossom_max_weight_matching(
      n,
      edges,
      max_cardinality=max_card,
    )
    @lap.verify_general_matching(n, edges, res)
    let (exp_card, exp_w) = dp_exact_general_matching(n, edges, max_card)
    if max_card {
      assert_eq(res.cardinality, exp_card)
    }
    assert_true(@lap.approx_eq(res.total_weight, exp_w, tol=1.0e-7))
  }
}
