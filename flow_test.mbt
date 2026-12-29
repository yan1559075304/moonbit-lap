///|
test "Min-Cost Max-Flow matches Dinic max flow, conservation, and max-flow min-cut theorem" {
  let net = @lap.FlowNetwork::new(6)
  net.add_edge(0, 1, 10.0, 2.0)
  net.add_edge(0, 2, 10.0, 4.0)
  net.add_edge(1, 2, 2.0, 1.0)
  net.add_edge(1, 3, 4.0, 3.0)
  net.add_edge(1, 4, 8.0, 5.0)
  net.add_edge(2, 4, 9.0, 1.0)
  net.add_edge(3, 5, 10.0, 2.0)
  net.add_edge(4, 3, 6.0, 1.0)
  net.add_edge(4, 5, 10.0, 3.0)
  let mf = @lap.max_flow_dinic(net, 0, 5)
  @lap.verify_flow_conservation(net, mf)
  let mc = @lap.min_cut(net, 0, 5)
  assert_true(@lap.approx_eq(mc.max_flow, mf.total_flow))
  assert_true(@lap.approx_eq(mc.cut_capacity, mf.total_flow))
  let mcmf = @lap.min_cost_max_flow(net, 0, 5)
  @lap.verify_flow_conservation(net, mcmf)
  assert_true(@lap.approx_eq(mcmf.total_flow, mf.total_flow))
  assert_true(mcmf.total_cost <= mf.total_cost + 1.0e-9)
  // Flow limit test
  let lim = @lap.min_cost_max_flow(net, 0, 5, flow_limit=Some(8.0))
  @lap.verify_flow_conservation(net, lim)
  assert_true(@lap.approx_eq(lim.total_flow, 8.0))
}

///|
test "Min-Cost Max-Flow solves rectangular assignment equivalently to JV and handles negative costs" {
  let rng = @lap.LapRng::new(55667788UL)
  let nr = 5
  let nc = 7
  let cost_mat = @lap.CostMatrix::zeros(nr, nc)
  let s = nr + nc
  let t = s + 1
  let net = @lap.FlowNetwork::new(t + 1)
  for r = 0; r < nr; r = r + 1 {
    net.add_edge(s, r, 1.0, 0.0)
    for c = 0; c < nc; c = c + 1 {
      let w = rng.next_range(-12.0, 18.0)
      cost_mat.set(r, c, w)
      net.add_edge(r, nr + c, 1.0, w)
    }
  }
  for c = 0; c < nc; c = c + 1 {
    net.add_edge(nr + c, t, 1.0, 0.0)
  }
  let jv = @lap.jv_solve(cost_mat)
  let mcmf = @lap.min_cost_max_flow(net, s, t)
  @lap.verify_flow_conservation(net, mcmf)
  assert_true(@lap.approx_eq(mcmf.total_flow, nr.to_double()))
  assert_true(@lap.approx_eq(mcmf.total_cost, jv.total_cost, tol=1.0e-8))
}

///|
test "Min-Cost Max-Flow detects negative-cost cycle reachable from source" {
  let net = @lap.FlowNetwork::new(4)
  net.add_edge(0, 1, 5.0, 1.0)
  net.add_edge(1, 2, 5.0, -3.0)
  net.add_edge(2, 1, 5.0, 1.0)
  net.add_edge(2, 3, 5.0, 2.0)
  let res : Result[@lap.MinCostFlowResult, @lap.LapError] = Ok(
    @lap.min_cost_max_flow(net, 0, 3),
  ) catch {
    e => Err(e)
  }
  assert_true(res is Err(NumericalError(_)))
}

///|
test "Min-Cost Max-Flow handles 1e-9 tiny costs/capacities and 1e9 large costs/capacities" {
  for scale in [1.0e-9, 1.0e9] {
    let net = @lap.FlowNetwork::new(4)
    net.add_edge(0, 1, 2.0 * scale, 1.0 * scale)
    net.add_edge(0, 2, 2.0 * scale, 5.0 * scale)
    net.add_edge(1, 2, 1.0 * scale, 1.0 * scale)
    net.add_edge(1, 3, 2.0 * scale, 2.0 * scale)
    net.add_edge(2, 3, 2.0 * scale, 1.0 * scale)
    let res = @lap.min_cost_max_flow(net, 0, 3)
    @lap.verify_flow_conservation(net, res)
    // Optimal flow: 2*scale via 0->1->3 (cost 3*scale) + 2*scale via 0->2->3 (cost 6*scale) = 18*scale^2
    let expected_flow = 4.0 * scale
    let expected_cost = 18.0 * scale * scale
    assert_true(
      @lap.approx_eq(res.total_flow, expected_flow, tol=1.0e-6 * scale),
    )
    assert_true(
      @lap.approx_eq(res.total_cost, expected_cost, tol=1.0e-5 * scale * scale),
    )
  }
}
