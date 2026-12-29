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
  let mf = @lap.dinic_max_flow(net, 0, 5)
  @lap.verify_flow_conservation(net, mf)
  let (cut_f, _, _) = @lap.dinic_min_cut(net, 0, 5)
  assert_true(@lap.approx_eq(cut_f, mf.total_flow))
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

///|
test "Min-Cost Max-Flow handles mixed 1e15 capacities, 1e13 costs, 1e12 LAP sentinels, and zero-cost fractional cycles" {
  // 1. Minimal mixed capacity: s->a = 1e15, a->t = 5 -> max flow = 5
  let net_min = @lap.FlowNetwork::new(3)
  net_min.add_edge(0, 1, 1.0e15, 2.0)
  net_min.add_edge(1, 2, 5.0, 3.0)
  let res_min = @lap.min_cost_max_flow(net_min, 0, 2)
  @lap.verify_flow_conservation(net_min, res_min)
  assert_true(@lap.approx_eq(res_min.total_flow, 5.0, tol=1.0e-9))
  assert_true(@lap.approx_eq(res_min.total_cost, 25.0, tol=1.0e-9))

  // 2. Mixed 1e13 high-cost branch vs small-cost optimal path
  let net_mix = @lap.FlowNetwork::new(4)
  net_mix.add_edge(0, 1, 1.0e14, 1.0)
  net_mix.add_edge(1, 3, 2.0, 1.5)
  net_mix.add_edge(0, 2, 3.0, 1.0e13)
  net_mix.add_edge(2, 3, 3.0, 1.0)
  let res_mix = @lap.min_cost_max_flow(net_mix, 0, 3, flow_limit=Some(2.0))
  @lap.verify_flow_conservation(net_mix, res_mix)
  assert_true(@lap.approx_eq(res_mix.total_flow, 2.0, tol=1.0e-9))
  assert_true(@lap.approx_eq(res_mix.total_cost, 5.0, tol=1.0e-9))

  // 3. FlowSsp LAP with 1e12 sentinel/forbidden-like weights alongside unit costs
  let sent = @lap.CostMatrix::from_rows([
    [1.0, 1.0e12, 1.0e12],
    [1.0e12, 2.0, 1.0e12],
    [1.0e12, 1.0e12, 3.0],
  ])
  let j_sent = @lap.linear_sum_assignment(sent, solver=JonkerVolgenant)
  let f_sent = @lap.linear_sum_assignment(sent, solver=FlowSsp)
  assert_true(@lap.approx_eq(f_sent.total_cost, 6.0, tol=1.0e-9))
  assert_true(@lap.approx_eq(f_sent.total_cost, j_sent.total_cost, tol=1.0e-9))

  // 4. SPFA/Bellman-Ford zero-cost fractional cycle: 0->1 (+0.3), 1->2 (-0.1), 2->0 (-0.2)
  // Sums to ~ -2.775e-17 in float64; must NOT falsely raise a negative-cycle error.
  let net_zero = @lap.FlowNetwork::new(4)
  net_zero.add_edge(0, 1, 5.0, 0.3)
  net_zero.add_edge(1, 2, 5.0, -0.1)
  net_zero.add_edge(2, 0, 5.0, -0.2)
  net_zero.add_edge(2, 3, 4.0, 1.0)
  let res_zero = @lap.min_cost_max_flow(net_zero, 0, 3)
  @lap.verify_flow_conservation(net_zero, res_zero)
  assert_true(@lap.approx_eq(res_zero.total_flow, 4.0, tol=1.0e-9))
  assert_true(@lap.approx_eq(res_zero.total_cost, 4.8, tol=1.0e-9))
}

///|
test "Min-Cost Max-Flow catches subtle fractional negative-cost cycle in 5-node graph" {
  // Exact 5-node 13-edge reproducer containing negative cycle 0->2->4->1->0 (cost = 0.3 - 1.6 + 3.4 - 2.6 = -0.5).
  let net = @lap.FlowNetwork::new(5)
  net.add_edge(0, 1, 2.0, 2.7)
  net.add_edge(0, 2, 7.0, 0.3)
  net.add_edge(0, 3, 4.0, 2.9)
  net.add_edge(1, 0, 1.0, -2.6)
  net.add_edge(1, 4, 8.0, -3.4)
  net.add_edge(2, 0, 7.0, 0.2)
  net.add_edge(2, 1, 5.0, 2.9)
  net.add_edge(2, 4, 7.0, -1.6)
  net.add_edge(3, 1, 2.0, 0.1)
  net.add_edge(3, 2, 5.0, -0.5)
  net.add_edge(3, 4, 3.0, -2.1)
  net.add_edge(4, 1, 3.0, 3.4)
  net.add_edge(4, 2, 6.0, 1.6)
  let res : Result[@lap.MinCostFlowResult, @lap.LapError] = Ok(
    @lap.min_cost_max_flow(net, 0, 4),
  ) catch {
    e => Err(e)
  }
  assert_true(res is Err(NumericalError(_)))
}
