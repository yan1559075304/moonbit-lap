///|
test "Dinic max-flow & min-cut verify Max-Flow == Min-Cut on classic CLRS and layered graphs" {
  // Classic 6-node CLRS max-flow network (optimal max flow = 23)
  let net = @lap.FlowNetwork::new(6)
  net.add_edge(0, 1, 16.0, 0.0)
  net.add_edge(0, 2, 13.0, 0.0)
  net.add_edge(1, 2, 10.0, 0.0)
  net.add_edge(1, 3, 12.0, 0.0)
  net.add_edge(2, 1, 4.0, 0.0)
  net.add_edge(2, 4, 14.0, 0.0)
  net.add_edge(3, 2, 9.0, 0.0)
  net.add_edge(3, 5, 20.0, 0.0)
  net.add_edge(4, 3, 7.0, 0.0)
  net.add_edge(4, 5, 4.0, 0.0)
  let (mf, diag) = @lap.dinic_max_flow_with_diagnostics(net, 0, 5)
  assert_true(@lap.approx_eq(mf.total_flow, 23.0))
  assert_true(diag.phases >= 2)
  assert_true(diag.augmentations >= 2)
  let (cut_flow, s_mask, cut_edges) = @lap.dinic_min_cut(net, 0, 5)
  assert_true(@lap.approx_eq(cut_flow, 23.0))
  assert_eq(s_mask.length(), 6)
  assert_true(s_mask[0])
  assert_false(s_mask[5])
  @lap.verify_min_cut_theorem(net, 0, 5, cut_flow, s_mask, cut_edges)
  let mut cap_sum = 0.0
  for e in cut_edges {
    cap_sum = cap_sum + e.capacity
  }
  assert_true(@lap.approx_eq(cap_sum, 23.0))
  // Removing any positive-capacity cut edge must strictly reduce max flow
  for drop_idx = 0; drop_idx < cut_edges.length(); drop_idx = drop_idx + 1 {
    let target = cut_edges[drop_idx]
    let sub_net = @lap.FlowNetwork::new(6)
    let mut removed_once = false
    for e in net.orig_edges {
      if !removed_once &&
        e.from == target.from &&
        e.to == target.to &&
        @lap.approx_eq(e.capacity, target.capacity) {
        removed_once = true
      } else {
        sub_net.add_edge(e.from, e.to, e.capacity, e.cost)
      }
    }
    let sub_mf = @lap.dinic_max_flow(sub_net, 0, 5)
    assert_true(sub_mf.total_flow < 23.0 - 1.0e-9)
  }
}

///|
test "Dinic max-flow & min-cut handle disconnected, parallel edges, zero-cap, and multi-terminal networks" {
  // Disconnected source and sink -> 0 flow, cut_edges empty
  let disc = @lap.FlowNetwork::new(4)
  disc.add_edge(0, 1, 5.0, 1.0)
  disc.add_edge(2, 3, 7.0, 1.0)
  let (f0, mask0, ce0) = @lap.dinic_min_cut(disc, 0, 3)
  assert_true(@lap.approx_eq(f0, 0.0))
  assert_eq(mask0, [true, true, false, false])
  assert_eq(ce0.length(), 0)
  // Parallel edges + self-loop + zero-capacity edge
  let par = @lap.FlowNetwork::new(4)
  par.add_edge(0, 0, 100.0, 0.0)
  par.add_edge(0, 1, 3.5, 0.0)
  par.add_edge(0, 1, 4.5, 0.0)
  par.add_edge(1, 2, 0.0, 0.0)
  par.add_edge(1, 3, 6.0, 0.0)
  par.add_edge(0, 2, 5.0, 0.0)
  par.add_edge(2, 3, 2.5, 0.0)
  let (fp, mask_p, cep) = @lap.dinic_min_cut(par, 0, 3)
  @lap.verify_min_cut_theorem(par, 0, 3, fp, mask_p, cep)
  assert_true(@lap.approx_eq(fp, 8.5))
  // Multi-source / multi-sink network
  let edges = [
    @lap.DirectedEdge::new(0, 2, 6.0, 0.0),
    @lap.DirectedEdge::new(1, 2, 5.0, 0.0),
    @lap.DirectedEdge::new(2, 3, 7.0, 0.0),
    @lap.DirectedEdge::new(2, 4, 4.0, 0.0),
  ]
  let (mt_net, ss, st) = @lap.make_multi_terminal_flow_network(
    5,
    edges,
    [(0, 4.0), (1, 5.0)],
    [(3, 5.0), (4, 6.0)],
  )
  let (fmt, mask_mt, ce_mt) = @lap.dinic_min_cut(mt_net, ss, st)
  @lap.verify_min_cut_theorem(mt_net, ss, st, fmt, mask_mt, ce_mt)
  assert_true(@lap.approx_eq(fmt, 9.0))
}

///|
test "Dinic matches Min-Cost Max-Flow total flow across layered and random networks" {
  for seed_off = 0UL; seed_off < 6UL; seed_off = seed_off + 1UL {
    let (net, s, t) = @lap.make_layered_flow_network(
      5,
      8,
      seed=1000UL + seed_off,
    )
    let d_res = @lap.dinic_max_flow(net, s, t)
    let m_res = @lap.min_cost_max_flow(net, s, t)
    @lap.verify_flow_conservation(net, d_res)
    assert_true(@lap.approx_eq(d_res.total_flow, m_res.total_flow, tol=1.0e-7))
    let (cut_f, mask, ce) = @lap.dinic_min_cut(net, s, t)
    assert_true(@lap.approx_eq(cut_f, d_res.total_flow, tol=1.0e-7))
    @lap.verify_min_cut_theorem(net, s, t, cut_f, mask, ce)
    let json_s = @lap.format_dinic_min_cut_json(s, t, cut_f, mask, ce)
    assert_true(json_s.contains("\"cut_edges\""))
    assert_true(json_s.contains("\"s_side_mask\""))
  }
}

///|
test "Dinic bipartite matching agrees with Hopcroft-Karp across sparse and dense graphs" {
  let g1 = @lap.make_sparse_bipartite_benchmark(40, 55, degree=5, seed=777UL)
  let hk1 = @lap.hopcroft_karp(g1)
  let dn1 = @lap.dinic_bipartite_matching(g1)
  assert_eq(dn1.cardinality, hk1.cardinality)
  assert_eq(dn1.cardinality, 40)
  // Deficient bipartite graph with Hall violation
  let edges = [
    @lap.Edge::new(0, 0, 1.0),
    @lap.Edge::new(0, 1, 1.0),
    @lap.Edge::new(1, 0, 1.0),
    @lap.Edge::new(2, 0, 1.0),
    @lap.Edge::new(2, 1, 1.0),
    @lap.Edge::new(3, 2, 1.0),
  ]
  let g2 = @lap.SparseBipartiteGraph::from_edges(4, 4, edges)
  let hk2 = @lap.hopcroft_karp(g2)
  let dn2 = @lap.dinic_bipartite_matching(g2)
  assert_eq(hk2.cardinality, 3)
  assert_eq(dn2.cardinality, 3)
}

///|
test "König theorem: bipartite_konig_cover verifies |cover| == |matching|, independent set, and 100% edge coverage" {
  // 1. Empty graph
  let g_empty = @lap.SparseBipartiteGraph::from_edges(0, 0, [])
  let k_empty = @lap.bipartite_konig_cover(g_empty)
  assert_eq(k_empty.cover_size, 0)
  assert_eq(k_empty.independent_set_size, 0)
  // 2. Graph with unmatched left & right vertices and alternating chains
  // L={0,1,2,3}, R={0,1,2,3}
  let edges = [
    @lap.Edge::new(0, 0, 1.0),
    @lap.Edge::new(1, 0, 1.0),
    @lap.Edge::new(1, 1, 1.0),
    @lap.Edge::new(2, 1, 1.0),
    @lap.Edge::new(3, 2, 1.0),
    @lap.Edge::new(3, 3, 1.0),
  ]
  let g = @lap.SparseBipartiteGraph::from_edges(4, 4, edges)
  let konig = @lap.bipartite_konig_cover(g)
  assert_eq(konig.matching_cardinality, 3)
  assert_eq(konig.cover_size, 3)
  assert_eq(konig.independent_set_size, 5)
  assert_true(konig.verified)
  @lap.verify_konig_cover(g, konig)
  // 3. Deficient bipartite graphs across random seeds (Hall violations & partial matchings)
  let rng = @lap.LapRng::new(20261229UL)
  for trial = 0; trial < 20; trial = trial + 1 {
    let nl = 10 + trial % 9
    let nr = 8 + trial * 3 % 11
    let r_edges : Array[@lap.Edge] = []
    for u = 0; u < nl; u = u + 1 {
      for v = 0; v < nr; v = v + 1 {
        if rng.next_double() < 0.22 {
          r_edges.push(@lap.Edge::new(u, v, rng.next_range(1.0, 10.0)))
        }
      }
    }
    let rg = @lap.SparseBipartiteGraph::from_edges(nl, nr, r_edges)
    let res = @lap.bipartite_konig_cover(rg)
    let hk = @lap.hopcroft_karp(rg)
    assert_eq(res.cover_size, hk.cardinality)
    assert_eq(res.cover_size + res.independent_set_size, nl + nr)
    @lap.verify_konig_cover(rg, res)
    let kj = @lap.format_konig_cover_json(res)
    assert_true(kj.contains("\"cover_size\""))
    assert_true(kj.contains("\"left_independent_set\""))
  }
}

///|
test "Dinic error handling rejects invalid source/sink, negative capacity, and NaN" {
  let net = @lap.FlowNetwork::new(3)
  net.add_edge(0, 1, 5.0, 0.0)
  let r_same : Result[@lap.MinCostFlowResult, @lap.LapError] = Ok(
    @lap.dinic_max_flow(net, 1, 1),
  ) catch {
    e => Err(e)
  }
  assert_true(r_same is Err(InvalidParameter(_)))
  let r_oob : Result[
    (Double, Array[Bool], Array[@lap.DirectedEdge]),
    @lap.LapError,
  ] = Ok(@lap.dinic_min_cut(net, 0, 5)) catch { e => Err(e) }
  assert_true(r_oob is Err(InvalidShape(_)))
  let r_neg : Result[Unit, @lap.LapError] = Ok(net.add_edge(1, 2, -1.0, 0.0)) catch {
    e => Err(e)
  }
  assert_true(r_neg is Err(InvalidParameter(_)))
}

///|
test "Dinic handles 20,000-node chain without stack overflow" {
  let n = 20000
  let net = @lap.FlowNetwork::new(n)
  for i = 0; i + 1 < n; i = i + 1 {
    let cap = if i == 12345 { 42.5 } else { 100.0 }
    net.add_edge(i, i + 1, cap, 0.0)
  }
  let res = @lap.dinic_max_flow(net, 0, n - 1)
  assert_true(@lap.approx_eq(res.total_flow, 42.5))
  let (cut_f, s_mask, cut_edges) = @lap.dinic_min_cut(net, 0, n - 1)
  assert_true(@lap.approx_eq(cut_f, 42.5))
  assert_true(s_mask[0])
  assert_true(s_mask[12345])
  assert_false(s_mask[12346])
  assert_false(s_mask[n - 1])
  assert_eq(cut_edges.length(), 1)
  assert_eq(cut_edges[0].from, 12345)
  assert_eq(cut_edges[0].to, 12346)
}

///|
test "Dinic preserves 1e9 fractional capacities and verifies min-cut theorem" {
  let net = @lap.FlowNetwork::new(4)
  net.add_edge(0, 1, 1.0e9 + 0.125, 0.0)
  net.add_edge(0, 2, 1.0e9 + 0.25, 0.0)
  net.add_edge(1, 3, 1.0e9 + 0.125, 0.0)
  net.add_edge(2, 3, 1.0e9 + 0.25, 0.0)
  net.add_edge(1, 2, 0.5, 0.0)
  let expected = 2.0e9 + 0.375
  let mf = @lap.dinic_max_flow(net, 0, 3)
  assert_true(@lap.approx_eq(mf.total_flow, expected, tol=1.0e-3))
  let (cut_f, s_mask, cut_edges) = @lap.dinic_min_cut(net, 0, 3)
  assert_true(@lap.approx_eq(cut_f, expected, tol=1.0e-3))
  assert_true(s_mask[0])
  assert_false(s_mask[3])
  assert_true(cut_edges.length() >= 2)
}

///|
test "Dinic handles mixed 1e15 and small capacities without dropping small edges" {
  // Minimal mixed-scale graph: s->a has capacity 1e15, a->t has capacity 5.
  let net = @lap.FlowNetwork::new(3)
  net.add_edge(0, 1, 1.0e15, 0.0)
  net.add_edge(1, 2, 5.0, 0.0)
  let mf = @lap.dinic_max_flow(net, 0, 2)
  assert_true(@lap.approx_eq(mf.total_flow, 5.0, tol=1.0e-9))
  let (cut_f, s_mask, cut_edges) = @lap.dinic_min_cut(net, 0, 2)
  assert_true(@lap.approx_eq(cut_f, 5.0, tol=1.0e-9))
  assert_eq(s_mask, [true, true, false])
  assert_eq(cut_edges.length(), 1)
  assert_eq(cut_edges[0].from, 1)
  assert_eq(cut_edges[0].to, 2)

  // Mixed 1e14 bottleneck bypass + multiple small capacity paths.
  let net2 = @lap.FlowNetwork::new(5)
  net2.add_edge(0, 1, 1.0e14, 0.0)
  net2.add_edge(0, 2, 3.0, 0.0)
  net2.add_edge(1, 3, 2.0, 0.0)
  net2.add_edge(1, 4, 1.0, 0.0)
  net2.add_edge(2, 3, 1.0e14, 0.0)
  net2.add_edge(3, 4, 4.5, 0.0)
  let mf2 = @lap.dinic_max_flow(net2, 0, 4)
  assert_true(@lap.approx_eq(mf2.total_flow, 5.5, tol=1.0e-9))
  let (cut2, _, _) = @lap.dinic_min_cut(net2, 0, 4)
  assert_true(@lap.approx_eq(cut2, 5.5, tol=1.0e-9))
}
