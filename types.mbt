///|
/// Errors raised by linear assignment, graph matching, network flow, optimal transport, and I/O routines.
#derive(Eq, @debug.Debug)
pub(all) suberror LapError {
  InvalidShape(String)
  InvalidParameter(String)
  Infeasible(String)
  NumericalError(String)
  IoError(String)
  UnsupportedFormat(String)
}

///|
/// Formats a `LapError` into a human-readable diagnostic string.
pub fn format_error(err : LapError) -> String {
  match err {
    InvalidShape(msg) => "InvalidShape: \{msg}"
    InvalidParameter(msg) => "InvalidParameter: \{msg}"
    Infeasible(msg) => "Infeasible: \{msg}"
    NumericalError(msg) => "NumericalError: \{msg}"
    IoError(msg) => "IoError: \{msg}"
    UnsupportedFormat(msg) => "UnsupportedFormat: \{msg}"
  }
}

///|
/// Returns positive IEEE-754 infinity (`+Inf`).
pub fn pos_inf() -> Double {
  1.0 / 0.0
}

///|
/// Returns negative IEEE-754 infinity (`-Inf`).
pub fn neg_inf() -> Double {
  -1.0 / 0.0
}

///|
/// Returns `true` when `x` is NaN.
pub fn is_nan_f64(x : Double) -> Bool {
  x != x
}

///|
/// Returns `true` when `x` is finite (neither NaN nor +/-Inf).
pub fn is_finite_f64(x : Double) -> Bool {
  !is_nan_f64(x) && x != pos_inf() && x != neg_inf()
}

///|
/// Returns `|x|`.
pub fn abs_f64(x : Double) -> Double {
  if x < 0.0 {
    -x
  } else {
    x
  }
}

///|
/// Returns `min(a, b)`.
pub fn min_f64(a : Double, b : Double) -> Double {
  if a < b {
    a
  } else {
    b
  }
}

///|
/// Returns `max(a, b)`.
pub fn max_f64(a : Double, b : Double) -> Double {
  if a > b {
    a
  } else {
    b
  }
}

///|
/// Returns `true` when `|a - b| <= tol`.
pub fn approx_eq(a : Double, b : Double, tol~ : Double = 1.0e-9) -> Bool {
  if is_nan_f64(a) || is_nan_f64(b) {
    return false
  }
  if a == b {
    return true
  }
  abs_f64(a - b) <= tol
}

///|
/// Dense row-major 2D matrix of `Double` costs or weights (`rows x cols`).
///
/// `+Inf` entries represent forbidden edges in minimization problems (or `-Inf` in
/// maximization problems; `linear_sum_assignment` handles `+Inf` as forbidden
/// for both `maximize=false` and `maximize=true` when using the `CostMatrix`
/// forbidden convention, while finite negative weights are valid costs).
#derive(Eq, @debug.Debug)
pub(all) struct CostMatrix {
  rows : Int32
  cols : Int32
  data : Array[Double]
}

///|
/// Creates a `CostMatrix` from flat row-major data, validating dimensions and rejecting `NaN`.
pub fn CostMatrix::new(
  rows : Int32,
  cols : Int32,
  data : Array[Double],
) -> CostMatrix raise LapError {
  if rows < 0 || cols < 0 {
    raise LapError::InvalidShape(
      "CostMatrix dimensions must be non-negative, got (\{rows}, \{cols})",
    )
  }
  if data.length() != rows * cols {
    raise LapError::InvalidShape(
      "Expected \{rows * cols} elements for (\{rows}, \{cols}) CostMatrix, got \{data.length()}",
    )
  }
  let m : CostMatrix = { rows, cols, data, }
  m.validate_no_nan()
  m
}

///|
/// Creates a zero-filled `CostMatrix` of shape `(rows, cols)`.
pub fn CostMatrix::zeros(
  rows : Int32,
  cols : Int32,
) -> CostMatrix raise LapError {
  CostMatrix::filled(rows, cols, 0.0)
}

///|
/// Creates a constant-filled `CostMatrix` of shape `(rows, cols)`.
pub fn CostMatrix::filled(
  rows : Int32,
  cols : Int32,
  value : Double,
) -> CostMatrix raise LapError {
  if rows < 0 || cols < 0 {
    raise LapError::InvalidShape(
      "CostMatrix dimensions must be non-negative, got (\{rows}, \{cols})",
    )
  }
  if is_nan_f64(value) {
    raise LapError::NumericalError("CostMatrix fill value cannot be NaN")
  }
  { rows, cols, data: Array::make(rows * cols, value), }
}

///|
/// Creates a `CostMatrix` from a list of rows, rejecting ragged arrays and `NaN`.
pub fn CostMatrix::from_rows(
  rows_data : Array[Array[Double]],
) -> CostMatrix raise LapError {
  let rows = rows_data.length()
  if rows == 0 {
    return { rows: 0, cols: 0, data: [], }
  }
  let cols = rows_data[0].length()
  let data : Array[Double] = Array(capacity=rows * cols)
  for r = 0; r < rows; r = r + 1 {
    if rows_data[r].length() != cols {
      raise LapError::InvalidShape(
        "Ragged input at row \{r}: expected \{cols} columns, got \{rows_data[r].length()}",
      )
    }
    for c = 0; c < cols; c = c + 1 {
      let v = rows_data[r][c]
      if is_nan_f64(v) {
        raise LapError::NumericalError(
          "NaN entry in CostMatrix at (\{r}, \{c})",
        )
      }
      data.push(v)
    }
  }
  { rows, cols, data, }
}

///|
/// Creates a `CostMatrix` by copying a flat row-major slice.
pub fn CostMatrix::from_flat(
  rows : Int32,
  cols : Int32,
  flat : Array[Double],
) -> CostMatrix raise LapError {
  CostMatrix::new(rows, cols, flat.copy())
}

///|
/// Creates a square matrix with `diag` on the main diagonal and `off_diag` elsewhere.
pub fn CostMatrix::identity(
  n : Int32,
  diag~ : Double = 0.0,
  off_diag~ : Double = 1.0,
) -> CostMatrix raise LapError {
  if n < 0 {
    raise LapError::InvalidShape("Dimension must be non-negative, got \{n}")
  }
  if is_nan_f64(diag) || is_nan_f64(off_diag) {
    raise LapError::NumericalError("Matrix values cannot be NaN")
  }
  let data = Array::make(n * n, off_diag)
  for i = 0; i < n; i = i + 1 {
    data[i * n + i] = diag
  }
  { rows: n, cols: n, data, }
}

///|
/// Validates that no entry is `NaN`.
pub fn CostMatrix::validate_no_nan(self : CostMatrix) -> Unit raise LapError {
  for i = 0; i < self.data.length(); i = i + 1 {
    if is_nan_f64(self.data[i]) {
      let r = if self.cols > 0 { i / self.cols } else { 0 }
      let c = if self.cols > 0 { i % self.cols } else { 0 }
      raise LapError::NumericalError("NaN entry in CostMatrix at (\{r}, \{c})")
    }
  }
}

///|
/// Validates that every entry is strictly finite (no `NaN`, `+Inf`, or `-Inf`).
pub fn CostMatrix::validate_finite(self : CostMatrix) -> Unit raise LapError {
  for i = 0; i < self.data.length(); i = i + 1 {
    if !is_finite_f64(self.data[i]) {
      let r = if self.cols > 0 { i / self.cols } else { 0 }
      let c = if self.cols > 0 { i % self.cols } else { 0 }
      raise LapError::NumericalError(
        "Non-finite entry in CostMatrix at (\{r}, \{c})",
      )
    }
  }
}

///|
/// Returns the element at `(r, c)`.
pub fn CostMatrix::get(self : CostMatrix, r : Int32, c : Int32) -> Double {
  self.data[r * self.cols + c]
}

///|
/// Sets the element at `(r, c)`.
pub fn CostMatrix::set(
  self : CostMatrix,
  r : Int32,
  c : Int32,
  value : Double,
) -> Unit {
  self.data[r * self.cols + c] = value
}

///|
/// Returns a deep copy of the matrix.
pub fn CostMatrix::clone(self : CostMatrix) -> CostMatrix {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
/// Returns the transposed `(cols x rows)` matrix.
pub fn CostMatrix::transpose(self : CostMatrix) -> CostMatrix {
  let out = Array::make(self.rows * self.cols, 0.0)
  for r = 0; r < self.rows; r = r + 1 {
    let base = r * self.cols
    for c = 0; c < self.cols; c = c + 1 {
      out[c * self.rows + r] = self.data[base + c]
    }
  }
  { rows: self.cols, cols: self.rows, data: out, }
}

///|
/// Extracts row `r` as a new `Array[Double]`.
pub fn CostMatrix::row_slice(self : CostMatrix, r : Int32) -> Array[Double] {
  let base = r * self.cols
  Array::makei(self.cols, fn(c) { self.data[base + c] })
}

///|
/// Extracts column `c` as a new `Array[Double]`.
pub fn CostMatrix::col_slice(self : CostMatrix, c : Int32) -> Array[Double] {
  Array::makei(self.rows, fn(r) { self.data[r * self.cols + c] })
}

///|
/// Extracts a submatrix corresponding to `row_indices` and `col_indices`.
pub fn CostMatrix::submatrix(
  self : CostMatrix,
  row_indices : Array[Int32],
  col_indices : Array[Int32],
) -> CostMatrix raise LapError {
  let nr = row_indices.length()
  let nc = col_indices.length()
  let out : Array[Double] = Array(capacity=nr * nc)
  for i = 0; i < nr; i = i + 1 {
    let r = row_indices[i]
    if r < 0 || r >= self.rows {
      raise LapError::InvalidShape(
        "Row index \{r} out of bounds [0, \{self.rows})",
      )
    }
    for j = 0; j < nc; j = j + 1 {
      let c = col_indices[j]
      if c < 0 || c >= self.cols {
        raise LapError::InvalidShape(
          "Col index \{c} out of bounds [0, \{self.cols})",
        )
      }
      out.push(self.get(r, c))
    }
  }
  { rows: nr, cols: nc, data: out, }
}

///|
/// Formats a compact readable text table of the matrix (useful for diagnostics).
pub fn CostMatrix::format_table(self : CostMatrix) -> String {
  let sb = StringBuilder()
  sb.write_string("CostMatrix(\{self.rows}x\{self.cols})\n")
  for r = 0; r < self.rows; r = r + 1 {
    sb.write_string("  [")
    for c = 0; c < self.cols; c = c + 1 {
      if c > 0 {
        sb.write_string(", ")
      }
      sb.write_string(self.get(r, c).to_string())
    }
    sb.write_string("]\n")
  }
  sb.to_string()
}

///|
/// Solution returned by dense linear assignment solvers (Jonker-Volgenant, Kuhn-Munkres).
#derive(Eq, @debug.Debug)
pub(all) struct AssignmentResult {
  row_ind : Array[Int32]
  col_ind : Array[Int32]
  total_cost : Double
  u : Array[Double]
  v : Array[Double]
  maximize : Bool
}

///|
/// Undirected or bipartite weighted edge `(u, v, weight)`.
#derive(Eq, @debug.Debug)
pub(all) struct Edge {
  u : Int32
  v : Int32
  weight : Double
}

///|
/// Creates a weighted edge `(u, v, weight)`.
pub fn Edge::new(u : Int32, v : Int32, weight : Double) -> Edge {
  { u, v, weight, }
}

///|
/// Directed capacitated network flow edge `(from, to, capacity, cost)`.
#derive(Eq, @debug.Debug)
pub(all) struct DirectedEdge {
  from : Int32
  to : Int32
  capacity : Double
  cost : Double
}

///|
/// Creates a directed flow edge `(from, to, capacity, cost)`.
pub fn DirectedEdge::new(
  from : Int32,
  to : Int32,
  capacity : Double,
  cost : Double,
) -> DirectedEdge {
  { from, to, capacity, cost, }
}

///|
/// Compressed Sparse Row (CSR) representation of a weighted bipartite graph.
#derive(Eq, @debug.Debug)
pub(all) struct SparseBipartiteGraph {
  n_left : Int32
  n_right : Int32
  row_ptr : Array[Int32]
  col_idx : Array[Int32]
  weights : Array[Double]
}

///|
/// Builds a CSR `SparseBipartiteGraph` from an edge list.
///
/// Duplicate `(u, v)` edges are deduplicated by keeping the minimum weight
/// (or maximum weight when `keep_min=false`).
pub fn SparseBipartiteGraph::from_edges(
  n_left : Int32,
  n_right : Int32,
  edges : Array[Edge],
  keep_min~ : Bool = true,
) -> SparseBipartiteGraph raise LapError {
  if n_left < 0 || n_right < 0 {
    raise LapError::InvalidShape(
      "Bipartite part sizes must be non-negative, got (\{n_left}, \{n_right})",
    )
  }
  let buckets : Array[Array[(Int32, Double)]] = Array::makei(n_left, fn(_) {
    []
  })
  for i = 0; i < edges.length(); i = i + 1 {
    let e = edges[i]
    if e.u < 0 || e.u >= n_left {
      raise LapError::InvalidShape(
        "Left vertex \{e.u} out of bounds [0, \{n_left})",
      )
    }
    if e.v < 0 || e.v >= n_right {
      raise LapError::InvalidShape(
        "Right vertex \{e.v} out of bounds [0, \{n_right})",
      )
    }
    if !is_finite_f64(e.weight) {
      raise LapError::NumericalError(
        "Non-finite edge weight at edge \{i} (\{e.u} -> \{e.v})",
      )
    }
    let bucket = buckets[e.u]
    let mut found = false
    for k = 0; k < bucket.length(); k = k + 1 {
      let (v0, w0) = bucket[k]
      if v0 == e.v {
        let best_w = if keep_min {
          min_f64(w0, e.weight)
        } else {
          max_f64(w0, e.weight)
        }
        bucket[k] = (v0, best_w)
        found = true
        break
      }
    }
    if !found {
      bucket.push((e.v, e.weight))
    }
  }
  let row_ptr : Array[Int32] = Array::make(n_left + 1, 0)
  let mut nnz = 0
  for u = 0; u < n_left; u = u + 1 {
    buckets[u].sort_by(fn(a, b) { a.0.compare(b.0) })
    nnz = nnz + buckets[u].length()
    row_ptr[u + 1] = nnz
  }
  let col_idx : Array[Int32] = Array(capacity=nnz)
  let weights : Array[Double] = Array(capacity=nnz)
  for u = 0; u < n_left; u = u + 1 {
    let bucket = buckets[u]
    for k = 0; k < bucket.length(); k = k + 1 {
      let (v, w) = bucket[k]
      col_idx.push(v)
      weights.push(w)
    }
  }
  { n_left, n_right, row_ptr, col_idx, weights, }
}

///|
/// Converts a dense `CostMatrix` into a `SparseBipartiteGraph`, omitting `+Inf` / `-Inf` forbidden entries.
pub fn SparseBipartiteGraph::from_cost_matrix(
  mat : CostMatrix,
) -> SparseBipartiteGraph raise LapError {
  mat.validate_no_nan()
  let row_ptr = Array::make(mat.rows + 1, 0)
  let col_idx : Array[Int32] = []
  let weights : Array[Double] = []
  for r = 0; r < mat.rows; r = r + 1 {
    for c = 0; c < mat.cols; c = c + 1 {
      let w = mat.get(r, c)
      if is_finite_f64(w) {
        col_idx.push(c)
        weights.push(w)
      }
    }
    row_ptr[r + 1] = col_idx.length()
  }
  { n_left: mat.rows, n_right: mat.cols, row_ptr, col_idx, weights, }
}

///|
/// Returns the number of stored edges in the sparse bipartite graph.
pub fn SparseBipartiteGraph::num_edges(self : SparseBipartiteGraph) -> Int32 {
  self.col_idx.length()
}

///|
/// Returns the degree of left vertex `u`.
pub fn SparseBipartiteGraph::degree_left(
  self : SparseBipartiteGraph,
  u : Int32,
) -> Int32 {
  self.row_ptr[u + 1] - self.row_ptr[u]
}

///|
/// Converts the sparse bipartite graph to a dense `CostMatrix`, filling absent edges with `absent_fill` (default `+Inf`).
pub fn SparseBipartiteGraph::to_cost_matrix(
  self : SparseBipartiteGraph,
  absent_fill~ : Double = 1.0 / 0.0,
) -> CostMatrix raise LapError {
  let mat = CostMatrix::filled(self.n_left, self.n_right, absent_fill)
  for u = 0; u < self.n_left; u = u + 1 {
    let start = self.row_ptr[u]
    let stop = self.row_ptr[u + 1]
    for p = start; p < stop; p = p + 1 {
      mat.set(u, self.col_idx[p], self.weights[p])
    }
  }
  mat
}

///|
/// Deterministic SplitMix64-seeded Xoroshiro-style 64-bit PRNG for reproducible tests and benchmarks.
pub struct LapRng {
  mut state : UInt64
}

///|
/// Creates a deterministic `LapRng` seeded with `seed` (avoiding degenerate zero state).
pub fn LapRng::new(seed : UInt64) -> LapRng {
  let s = if seed == 0UL { 0x9E3779B97F4A7C15UL } else { seed }
  { state: s, }
}

///|
/// Advances the generator and returns the next pseudo-random `UInt64`.
pub fn LapRng::next_u64(self : LapRng) -> UInt64 {
  self.state = self.state + 0x9E3779B97F4A7C15UL
  let mut z = self.state
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
  z ^ (z >> 31)
}

///|
/// Returns a uniform floating-point sample in `[0.0, 1.0)`.
pub fn LapRng::next_double(self : LapRng) -> Double {
  let top53 = self.next_u64() >> 11
  top53.to_double() / 9007199254740992.0
}

///|
/// Returns a uniform integer in `[0, bound)`.
pub fn LapRng::next_int(self : LapRng, bound : Int32) -> Int32 raise LapError {
  if bound <= 0 {
    raise LapError::InvalidParameter("PRNG bound must be > 0, got \{bound}")
  }
  let u = self.next_u64()
  (u % bound.to_uint64()).to_int()
}

///|
/// Returns a uniform floating-point sample in `[low, high)`.
pub fn LapRng::next_range(self : LapRng, low : Double, high : Double) -> Double {
  low + (high - low) * self.next_double()
}

///|
/// Returns an approximate standard-normal sample via Box-Muller transform.
pub fn LapRng::next_normal(
  self : LapRng,
  mean~ : Double = 0.0,
  std~ : Double = 1.0,
) -> Double {
  let mut u1 = self.next_double()
  if u1 < 1.0e-15 {
    u1 = 1.0e-15
  }
  let u2 = self.next_double()
  let r = (-2.0 * @math.ln(u1)).sqrt()
  let theta = 6.283185307179586 * u2
  mean + std * r * @math.cos(theta)
}

///|
/// In-place Fisher-Yates shuffle on an array using `self`.
pub fn[T] shuffle_array(rng : LapRng, arr : Array[T]) -> Unit {
  let n = arr.length()
  if n <= 1 {
    return
  }
  let mut i = n - 1
  while i > 0 {
    let j = (rng.next_u64() % (i + 1).to_uint64()).to_int()
    let tmp = arr[i]
    arr[i] = arr[j]
    arr[j] = tmp
    i = i - 1
  }
}

///|
/// Generic binary min-heap keyed by `Double` priority.
pub struct MinHeap[T] {
  keys : Array[Double]
  vals : Array[T]
}

///|
/// Creates an empty `MinHeap`.
pub fn[T] make_min_heap() -> MinHeap[T] {
  { keys: [], vals: [], }
}

///|
/// Returns `true` if the heap has no items.
pub fn[T] min_heap_is_empty(h : MinHeap[T]) -> Bool {
  h.keys.is_empty()
}

///|
/// Returns the number of elements in the heap.
pub fn[T] min_heap_len(h : MinHeap[T]) -> Int32 {
  h.keys.length()
}

///|
/// Pushes `(key, val)` onto the min-heap.
pub fn[T] min_heap_push(h : MinHeap[T], key : Double, val : T) -> Unit {
  h.keys.push(key)
  h.vals.push(val)
  let mut idx = h.keys.length() - 1
  while idx > 0 {
    let parent = (idx - 1) / 2
    if h.keys[parent] <= h.keys[idx] {
      break
    }
    let tk = h.keys[parent]
    h.keys[parent] = h.keys[idx]
    h.keys[idx] = tk
    let tv = h.vals[parent]
    h.vals[parent] = h.vals[idx]
    h.vals[idx] = tv
    idx = parent
  }
}

///|
/// Pops and returns the `(key, val)` pair with minimum `key`.
pub fn[T] min_heap_pop(h : MinHeap[T]) -> (Double, T)? {
  let n = h.keys.length()
  if n == 0 {
    return None
  }
  let top_k = h.keys[0]
  let top_v = h.vals[0]
  let last_k = match h.keys.pop() {
    Some(k) => k
    None => return None
  }
  let last_v = match h.vals.pop() {
    Some(v) => v
    None => return None
  }
  let new_n = h.keys.length()
  if new_n > 0 {
    h.keys[0] = last_k
    h.vals[0] = last_v
    let mut idx = 0
    while true {
      let left = idx * 2 + 1
      let right = left + 1
      if left >= new_n {
        break
      }
      let mut smallest = left
      if right < new_n && h.keys[right] < h.keys[left] {
        smallest = right
      }
      if h.keys[idx] <= h.keys[smallest] {
        break
      }
      let tk = h.keys[idx]
      h.keys[idx] = h.keys[smallest]
      h.keys[smallest] = tk
      let tv = h.vals[idx]
      h.vals[idx] = h.vals[smallest]
      h.vals[smallest] = tv
      idx = smallest
    }
  }
  Some((top_k, top_v))
}
