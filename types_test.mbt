///|
test "CostMatrix construction, transpose, submatrix, and NaN rejection" {
  let m = @lap.CostMatrix::from_rows([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
  assert_eq(m.rows, 2)
  assert_eq(m.cols, 3)
  assert_eq(m.get(1, 2), 6.0)
  let t = m.transpose()
  assert_eq(t.rows, 3)
  assert_eq(t.cols, 2)
  assert_eq(t.get(2, 1), 6.0)
  let sub = m.submatrix([1], [0, 2])
  assert_eq(sub.rows, 1)
  assert_eq(sub.cols, 2)
  assert_eq(sub.get(0, 0), 4.0)
  assert_eq(sub.get(0, 1), 6.0)
  let nan_val = 0.0 / 0.0
  let res : Result[@lap.CostMatrix, @lap.LapError] = Ok(
    @lap.CostMatrix::from_rows([[nan_val]]),
  ) catch {
    e => Err(e)
  }
  assert_true(res is Err(NumericalError(_)))
  let ragged : Result[@lap.CostMatrix, @lap.LapError] = Ok(
    @lap.CostMatrix::from_rows([[1.0, 2.0], [3.0]]),
  ) catch {
    e => Err(e)
  }
  assert_true(ragged is Err(InvalidShape(_)))
}

///|
test "SparseBipartiteGraph CSR deduplication and dense roundtrip" {
  let edges = [
    @lap.Edge::new(0, 1, 5.0),
    @lap.Edge::new(0, 1, 2.5),
    @lap.Edge::new(0, 0, 4.0),
    @lap.Edge::new(1, 2, 3.0),
  ]
  let g = @lap.SparseBipartiteGraph::from_edges(2, 3, edges)
  assert_eq(g.num_edges(), 3)
  assert_eq(g.degree_left(0), 2)
  assert_eq(g.degree_left(1), 1)
  let mat = g.to_cost_matrix()
  assert_eq(mat.get(0, 0), 4.0)
  assert_eq(mat.get(0, 1), 2.5)
  assert_eq(mat.get(0, 2), @lap.pos_inf())
  assert_eq(mat.get(1, 2), 3.0)
  let g2 = @lap.SparseBipartiteGraph::from_cost_matrix(mat)
  assert_eq(g2.num_edges(), 3)
}

///|
test "LapRng determinism, shuffle, and generic MinHeap ordering" {
  let r1 = @lap.LapRng::new(42UL)
  let r2 = @lap.LapRng::new(42UL)
  for _i = 0; _i < 16; _i = _i + 1 {
    assert_eq(r1.next_u64(), r2.next_u64())
  }
  let arr = [0, 1, 2, 3, 4, 5, 6, 7]
  @lap.shuffle_array(r1, arr)
  let mut sum = 0
  for v in arr {
    sum = sum + v
  }
  assert_eq(sum, 28)
  let heap : @lap.MinHeap[String] = @lap.make_min_heap()
  @lap.min_heap_push(heap, 5.0, "five")
  @lap.min_heap_push(heap, 1.5, "one_half")
  @lap.min_heap_push(heap, 3.0, "three")
  @lap.min_heap_push(heap, -2.0, "neg_two")
  assert_eq(@lap.min_heap_len(heap), 4)
  assert_eq(@lap.min_heap_pop(heap), Some((-2.0, "neg_two")))
  assert_eq(@lap.min_heap_pop(heap), Some((1.5, "one_half")))
  assert_eq(@lap.min_heap_pop(heap), Some((3.0, "three")))
  assert_eq(@lap.min_heap_pop(heap), Some((5.0, "five")))
  assert_eq(@lap.min_heap_pop(heap), None)
}
