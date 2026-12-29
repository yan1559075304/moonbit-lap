///|
test "Hopcroft-Karp maximum matching and König minimum vertex cover" {
  let edges = [
    @lap.Edge::new(0, 0, 1.0),
    @lap.Edge::new(0, 1, 1.0),
    @lap.Edge::new(1, 0, 1.0),
    @lap.Edge::new(1, 3, 1.0),
    @lap.Edge::new(2, 1, 1.0),
    @lap.Edge::new(2, 2, 1.0),
    @lap.Edge::new(3, 2, 1.0),
    @lap.Edge::new(4, 3, 1.0),
    @lap.Edge::new(4, 4, 1.0),
  ]
  let g = @lap.SparseBipartiteGraph::from_edges(5, 5, edges)
  let hk = @lap.hopcroft_karp(g)
  assert_eq(hk.cardinality, 5)
  assert_true(hk.is_perfect_left)
  assert_true(hk.is_perfect_right)
  // Deficient graph (4 left vertices sharing 2 right neighbors + 1 extra)
  let def_edges = [
    @lap.Edge::new(0, 0, 1.0),
    @lap.Edge::new(0, 1, 1.0),
    @lap.Edge::new(1, 0, 1.0),
    @lap.Edge::new(2, 0, 1.0),
    @lap.Edge::new(3, 2, 1.0),
  ]
  let g_def = @lap.SparseBipartiteGraph::from_edges(4, 3, def_edges)
  let hk_def = @lap.hopcroft_karp(g_def)
  assert_eq(hk_def.cardinality, 3)
  assert_true(!hk_def.is_perfect_left)
  let vc = @lap.minimum_vertex_cover_bipartite(g_def)
  assert_eq(vc.size, hk_def.cardinality)
  // Verify every edge is covered by left_cover U right_cover.
  for e in def_edges {
    let in_l = vc.left_cover.contains(e.u)
    let in_r = vc.right_cover.contains(e.v)
    assert_true(in_l || in_r)
  }
}

///|
test "Sparse min-cost assignment matches dense JV on sparse & rectangular graphs" {
  let rng = @lap.LapRng::new(135792468UL)
  for trial = 0; trial < 35; trial = trial + 1 {
    let nl = 3 + rng.next_int(10)
    let nr = 3 + rng.next_int(10)
    let maximize = trial % 2 == 1
    let edges : Array[@lap.Edge] = []
    for u = 0; u < nl; u = u + 1 {
      for v = 0; v < nr; v = v + 1 {
        if rng.next_double() < 0.55 {
          edges.push(@lap.Edge::new(u, v, rng.next_range(-15.0, 20.0)))
        }
      }
    }
    let g = @lap.SparseBipartiteGraph::from_edges(nl, nr, edges)
    let absent = if maximize { @lap.neg_inf() } else { @lap.pos_inf() }
    let dense = g.to_cost_matrix(absent_fill=absent)
    let s_res : Result[@lap.BipartiteMatchingResult, @lap.LapError] = Ok(
      @lap.sparse_min_cost_assignment(g, maximize~),
    ) catch {
      e => Err(e)
    }
    let j_res : Result[@lap.AssignmentResult, @lap.LapError] = Ok(
      @lap.jv_solve(dense, maximize~),
    ) catch {
      e => Err(e)
    }
    match (s_res, j_res) {
      (Ok(sr), Ok(jr)) => {
        assert_eq(sr.cardinality, jr.row_ind.length())
        assert_true(@lap.approx_eq(sr.total_weight, jr.total_cost, tol=1.0e-8))
      }
      (Err(Infeasible(_)), Err(Infeasible(_))) => ()
      _ => assert_true(false)
    }
  }
}

///|
test "Sparse LAP scales smoothly to 300x300 degree-8 graph" {
  let rng = @lap.LapRng::new(777777UL)
  let n = 300
  let edges : Array[@lap.Edge] = []
  for u = 0; u < n; u = u + 1 {
    // Guarantee feasibility via shifted cycle + 7 random edges per vertex.
    edges.push(@lap.Edge::new(u, u, rng.next_range(5.0, 15.0)))
    edges.push(@lap.Edge::new(u, (u + 1) % n, rng.next_range(1.0, 10.0)))
    for _k = 0; _k < 6; _k = _k + 1 {
      let v = rng.next_int(n)
      edges.push(@lap.Edge::new(u, v, rng.next_range(0.5, 25.0)))
    }
  }
  let g = @lap.SparseBipartiteGraph::from_edges(n, n, edges)
  let hk = @lap.hopcroft_karp(g)
  assert_eq(hk.cardinality, n)
  let res = @lap.sparse_min_cost_assignment(g)
  assert_eq(res.cardinality, n)
  assert_true(res.total_weight >= 0.0)
}
