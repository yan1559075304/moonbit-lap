///|
test "CSV and NumPy .npy C/Fortran 2D & 1D round-trips including Inf" {
  let csv = "r0,r1,r2\n1.5,inf,-2.25\n0.0,3.5,4.0\n"
  let mat = @lap.parse_cost_csv(csv, has_header=true)
  assert_eq(mat.rows, 2)
  assert_eq(mat.cols, 3)
  assert_eq(mat.get(0, 1), @lap.pos_inf())
  assert_eq(mat.get(0, 2), -2.25)
  let csv_out = @lap.format_cost_csv(mat)
  let mat2 = @lap.parse_cost_csv(csv_out)
  assert_eq(mat2, mat)
  let npy_c = @lap.serialize_npy_2d(mat, fortran_order=false)
  let mat_c = @lap.parse_npy_2d(npy_c)
  assert_eq(mat_c, mat)
  let npy_f = @lap.serialize_npy_2d(mat, fortran_order=true)
  let mat_f = @lap.parse_npy_2d(npy_f)
  assert_eq(mat_f, mat)
  let vec = [0.25, 0.5, 0.25]
  let npy_v = @lap.serialize_npy_1d(vec)
  let vec2 = @lap.parse_npy_1d(npy_v)
  assert_eq(vec2, vec)
}

///|
test "DIMACS edge, bipartite, and flow parsers + SVG exports" {
  let dimacs_g = "c Triangle\np edge 3 3\ne 1 2 4.5\ne 2 3 7.0\ne 1 3 6.0\n"
  let (n, edges) = @lap.parse_dimacs_edges(dimacs_g)
  assert_eq(n, 3)
  assert_eq(edges.length(), 3)
  let res_b = @lap.blossom_max_weight_matching(n, edges)
  let svg_b = @lap.export_graph_matching_svg(n, edges, res_b)
  assert_true(svg_b.contains("<svg"))
  assert_true(svg_b.contains("</svg>"))
  let dimacs_f = "p min 4 4\nn 1 s\nn 4 t\na 1 2 5 2.0\na 1 3 5 4.0\na 2 4 5 1.0\na 3 4 5 1.0\n"
  let (net, s, t) = @lap.parse_dimacs_flow(dimacs_f)
  let flow_res = @lap.min_cost_max_flow(net, s, t)
  assert_true(@lap.approx_eq(flow_res.total_flow, 10.0))
  assert_true(@lap.approx_eq(flow_res.total_cost, 40.0))
  let cost = @lap.CostMatrix::from_rows([[1.0, 4.0], [2.0, 3.0]])
  let jv = @lap.jv_solve(cost)
  let svg_a = @lap.export_assignment_svg(cost, jv)
  assert_true(svg_a.contains("<svg"))
  assert_true(svg_a.contains("total_cost=4"))
  let bip = @lap.SparseBipartiteGraph::from_cost_matrix(cost)
  let bm = @lap.sparse_min_cost_assignment(bip)
  let svg_bip = @lap.export_bipartite_svg(bip, bm)
  assert_true(svg_bip.contains("<svg"))
}
