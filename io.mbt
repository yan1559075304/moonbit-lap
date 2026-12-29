///|
fn find_substr(s : String, pat : String, start : Int32) -> Int32 {
  let slen = s.length()
  let plen = pat.length()
  if plen == 0 || start < 0 || start + plen > slen {
    return -1
  }
  for i = start; i <= slen - plen; i = i + 1 {
    let mut ok = true
    for j = 0; j < plen; j = j + 1 {
      if s[i + j] != pat[j] {
        ok = false
        break
      }
    }
    if ok {
      return i
    }
  }
  -1
}

///|
fn parse_nonneg_int_str(tok : String) -> Int32 raise LapError {
  if tok.is_empty() {
    raise LapError::IoError("Empty integer token")
  }
  let mut acc = 0
  for i = 0; i < tok.length(); i = i + 1 {
    let ch = tok[i].to_int()
    if ch < 48 || ch > 57 {
      raise LapError::IoError("Invalid unsigned integer token: '\{tok}'")
    }
    acc = acc * 10 + (ch - 48)
  }
  acc
}

///|
fn parse_double_or_inf(tok : String) -> Double raise LapError {
  let low = tok.trim().to_lower()
  if low == "inf" || low == "+inf" || low == "infinity" || low == "+infinity" {
    return pos_inf()
  }
  if low == "-inf" || low == "-infinity" {
    return neg_inf()
  }
  let val = @string.parse_double(low) catch {
    _ => raise LapError::IoError("Invalid floating-point token: '\{tok}'")
  }
  if is_nan_f64(val) {
    raise LapError::IoError("NaN value is not permitted in CostMatrix")
  }
  val
}

///|
fn split_ws_tokens(line : String) -> Array[String] {
  let tokens : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == '\r' {
      let s = cur.to_string()
      if !s.is_empty() {
        tokens.push(s)
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  let tail = cur.to_string()
  if !tail.is_empty() {
    tokens.push(tail)
  }
  tokens
}

///|
/// Parses a 2D numeric CSV string into a `CostMatrix`.
/// Accepts `inf`/`+inf`/`-inf` for forbidden edges; rejects `NaN` and ragged rows.
pub fn parse_cost_csv(
  text : String,
  has_header~ : Bool = false,
) -> CostMatrix raise LapError {
  let lines : Array[String] = []
  for raw_line in text.split("\n") {
    let trimmed = raw_line.trim().to_owned()
    if !trimmed.is_empty() {
      lines.push(trimmed)
    }
  }
  let start_row = if has_header { 1 } else { 0 }
  if lines.length() <= start_row {
    return { rows: 0, cols: 0, data: [], }
  }
  let rows : Array[Array[Double]] = []
  for i = start_row; i < lines.length(); i = i + 1 {
    let row : Array[Double] = []
    for tok_view in lines[i].split(",") {
      let tok = tok_view.trim().to_owned()
      if tok.is_empty() {
        raise LapError::IoError("Empty CSV cell at line \{i + 1}")
      }
      row.push(parse_double_or_inf(tok))
    }
    rows.push(row)
  }
  CostMatrix::from_rows(rows)
}

///|
/// Formats a `CostMatrix` as CSV text, optionally prepending a header row.
pub fn format_cost_csv(
  mat : CostMatrix,
  header~ : Array[String]? = None,
) -> String raise LapError {
  let sb = StringBuilder()
  match header {
    Some(cols) => {
      if cols.length() != mat.cols {
        raise LapError::InvalidShape(
          "CSV header length \{cols.length()} != matrix cols \{mat.cols}",
        )
      }
      for c = 0; c < cols.length(); c = c + 1 {
        if c > 0 {
          sb.write_string(",")
        }
        sb.write_string(cols[c])
      }
      sb.write_string("\n")
    }
    None => ()
  }
  for r = 0; r < mat.rows; r = r + 1 {
    let base = r * mat.cols
    for c = 0; c < mat.cols; c = c + 1 {
      if c > 0 {
        sb.write_string(",")
      }
      let v = mat.data[base + c]
      if v == pos_inf() {
        sb.write_string("inf")
      } else if v == neg_inf() {
        sb.write_string("-inf")
      } else {
        sb.write_string(v.to_string())
      }
    }
    sb.write_string("\n")
  }
  sb.to_string()
}

///|
/// Parses a 1D vector of finite `Double` values from comma- or newline-separated text.
pub fn parse_vector_csv(text : String) -> Array[Double] raise LapError {
  let out : Array[Double] = []
  for raw_line in text.split("\n") {
    let trimmed = raw_line.trim().to_owned()
    if trimmed.is_empty() {
      continue
    }
    for tok_view in trimmed.split(",") {
      let tok = tok_view.trim().to_owned()
      if !tok.is_empty() {
        let v = parse_double_or_inf(tok)
        if !is_finite_f64(v) {
          raise LapError::IoError("Vector entries must be finite, got '\{tok}'")
        }
        out.push(v)
      }
    }
  }
  out
}

///|
/// Formats a 1D vector as comma-separated text.
pub fn format_vector_csv(vec : Array[Double]) -> String {
  let sb = StringBuilder()
  for i = 0; i < vec.length(); i = i + 1 {
    if i > 0 {
      sb.write_string(",")
    }
    sb.write_string(vec[i].to_string())
  }
  sb.write_string("\n")
  sb.to_string()
}

///|
fn read_u16_le(bytes : Bytes, off : Int32) -> Int32 {
  bytes[off].to_int() | (bytes[off + 1].to_int() << 8)
}

///|
fn read_u32_endian(bytes : Bytes, off : Int32, big_endian : Bool) -> UInt32 {
  if big_endian {
    (bytes[off].to_int().reinterpret_as_uint() << 24) |
    (bytes[off + 1].to_int().reinterpret_as_uint() << 16) |
    (bytes[off + 2].to_int().reinterpret_as_uint() << 8) |
    bytes[off + 3].to_int().reinterpret_as_uint()
  } else {
    bytes[off].to_int().reinterpret_as_uint() |
    (bytes[off + 1].to_int().reinterpret_as_uint() << 8) |
    (bytes[off + 2].to_int().reinterpret_as_uint() << 16) |
    (bytes[off + 3].to_int().reinterpret_as_uint() << 24)
  }
}

///|
fn read_u64_endian(bytes : Bytes, off : Int32, big_endian : Bool) -> UInt64 {
  if big_endian {
    (bytes[off].to_int().to_uint64() << 56) |
    (bytes[off + 1].to_int().to_uint64() << 48) |
    (bytes[off + 2].to_int().to_uint64() << 40) |
    (bytes[off + 3].to_int().to_uint64() << 32) |
    (bytes[off + 4].to_int().to_uint64() << 24) |
    (bytes[off + 5].to_int().to_uint64() << 16) |
    (bytes[off + 6].to_int().to_uint64() << 8) |
    bytes[off + 7].to_int().to_uint64()
  } else {
    bytes[off].to_int().to_uint64() |
    (bytes[off + 1].to_int().to_uint64() << 8) |
    (bytes[off + 2].to_int().to_uint64() << 16) |
    (bytes[off + 3].to_int().to_uint64() << 24) |
    (bytes[off + 4].to_int().to_uint64() << 32) |
    (bytes[off + 5].to_int().to_uint64() << 40) |
    (bytes[off + 6].to_int().to_uint64() << 48) |
    (bytes[off + 7].to_int().to_uint64() << 56)
  }
}

///|
fn parse_npy_header(
  header_text : String,
) -> (String, Bool, Array[Int32]) raise LapError {
  let d_idx = find_substr(header_text, "'descr'", 0)
  if d_idx < 0 {
    raise LapError::IoError("Missing 'descr' in .npy header")
  }
  let q1 = find_substr(header_text, "'", d_idx + 7)
  if q1 < 0 {
    raise LapError::IoError("Malformed 'descr' quote in .npy header")
  }
  let q2 = find_substr(header_text, "'", q1 + 1)
  if q2 < 0 {
    raise LapError::IoError("Unterminated 'descr' value in .npy header")
  }
  let descr = header_text[q1 + 1:q2].to_owned()
  let f_idx = find_substr(header_text, "'fortran_order'", 0)
  let fortran_order = if f_idx >= 0 {
    let t_idx = find_substr(header_text, "True", f_idx)
    let fl_idx = find_substr(header_text, "False", f_idx)
    t_idx >= 0 && (fl_idx < 0 || t_idx < fl_idx)
  } else {
    false
  }
  let s_idx = find_substr(header_text, "'shape'", 0)
  if s_idx < 0 {
    raise LapError::IoError("Missing 'shape' in .npy header")
  }
  let p1 = find_substr(header_text, "(", s_idx)
  let p2 = find_substr(header_text, ")", p1 + 1)
  if p1 < 0 || p2 < 0 {
    raise LapError::IoError("Malformed 'shape' tuple in .npy header")
  }
  let inner = header_text[p1 + 1:p2].to_owned()
  let dims : Array[Int32] = []
  let cur = StringBuilder()
  for i = 0; i < inner.length(); i = i + 1 {
    let ch = inner[i]
    if ch == ',' {
      let tok = cur.to_string().trim().to_owned()
      if !tok.is_empty() {
        dims.push(parse_nonneg_int_str(tok))
      }
      cur.reset()
    } else {
      cur.write_char(ch.to_int().unsafe_to_char())
    }
  }
  let tail = cur.to_string().trim().to_owned()
  if !tail.is_empty() {
    dims.push(parse_nonneg_int_str(tail))
  }
  (descr, fortran_order, dims)
}

///|
fn parse_npy_raw(
  bytes : Bytes,
) -> (String, Bool, Array[Int32], Int32) raise LapError {
  if bytes.length() < 10 {
    raise LapError::IoError(".npy buffer too short")
  }
  if bytes[0].to_int() != 0x93 ||
    bytes[1].to_int() != 0x4E ||
    bytes[2].to_int() != 0x55 ||
    bytes[3].to_int() != 0x4D ||
    bytes[4].to_int() != 0x50 ||
    bytes[5].to_int() != 0x59 {
    raise LapError::IoError("Invalid .npy magic header")
  }
  let major = bytes[6].to_int()
  let (hdr_len, hdr_start) = if major == 1 {
    (read_u16_le(bytes, 8), 10)
  } else if major == 2 || major == 3 {
    if bytes.length() < 12 {
      raise LapError::IoError("Truncated .npy v2/v3 header")
    }
    (read_u32_endian(bytes, 8, false).reinterpret_as_int(), 12)
  } else {
    raise LapError::UnsupportedFormat("Unsupported .npy version \{major}")
  }
  let data_off = hdr_start + hdr_len
  if data_off > bytes.length() {
    raise LapError::IoError("Truncated .npy header")
  }
  let hdr_sb = StringBuilder()
  for i = hdr_start; i < data_off; i = i + 1 {
    hdr_sb.write_char(bytes[i].to_int().unsafe_to_char())
  }
  let (descr, fortran_order, dims) = parse_npy_header(hdr_sb.to_string())
  (descr, fortran_order, dims, data_off)
}

///|
fn decode_npy_elements(
  bytes : Bytes,
  data_off : Int32,
  descr : String,
  count : Int32,
  allow_inf : Bool,
) -> Array[Double] raise LapError {
  let (elem_size, big_endian, kind) = match descr {
    "<f8" | "=f8" => (8, false, 0)
    ">f8" => (8, true, 0)
    "<f4" | "=f4" => (4, false, 1)
    ">f4" => (4, true, 1)
    "<i4" | "=i4" => (4, false, 2)
    ">i4" => (4, true, 2)
    "<i8" | "=i8" => (8, false, 3)
    ">i8" => (8, true, 3)
    _ => raise LapError::UnsupportedFormat("Unsupported .npy dtype '\{descr}'")
  }
  let expected_bytes = count * elem_size
  if bytes.length() - data_off < expected_bytes {
    raise LapError::IoError(
      "Truncated .npy payload: expected \{expected_bytes} bytes, got \{bytes.length() - data_off}",
    )
  }
  let out = Array::make(count, 0.0)
  for idx = 0; idx < count; idx = idx + 1 {
    let boff = data_off + idx * elem_size
    let val = match kind {
      0 => read_u64_endian(bytes, boff, big_endian).reinterpret_as_double()
      1 =>
        Float::reinterpret_from_uint(read_u32_endian(bytes, boff, big_endian)).to_double()
      2 =>
        read_u32_endian(bytes, boff, big_endian)
        .reinterpret_as_int()
        .to_double()
      _ =>
        read_u64_endian(bytes, boff, big_endian)
        .reinterpret_as_int64()
        .to_double()
    }
    if is_nan_f64(val) || (!allow_inf && !is_finite_f64(val)) {
      raise LapError::NumericalError(
        "Invalid non-finite/NaN value in .npy array at index \{idx}",
      )
    }
    out[idx] = val
  }
  out
}

///|
/// Parses a 2D NumPy `.npy` (v1/v2/v3) payload (`<f8`, `>f8`, `<f4`, `>f4`, `<i4`, `>i4`, `<i8`, `>i8`)
/// in either C-order or Fortran-order into a row-major `CostMatrix`.
pub fn parse_npy_2d(bytes : Bytes) -> CostMatrix raise LapError {
  let (descr, fortran_order, dims, data_off) = parse_npy_raw(bytes)
  if dims.length() != 2 {
    raise LapError::UnsupportedFormat(
      "parse_npy_2d expects a 2D array, got \{dims.length()}D",
    )
  }
  let rows = dims[0]
  let cols = dims[1]
  let count = rows * cols
  let flat = decode_npy_elements(bytes, data_off, descr, count, true)
  if fortran_order {
    let out = Array::make(count, 0.0)
    for idx = 0; idx < count; idx = idx + 1 {
      let r = idx % rows
      let c = idx / rows
      out[r * cols + c] = flat[idx]
    }
    { rows, cols, data: out, }
  } else {
    { rows, cols, data: flat, }
  }
}

///|
/// Parses a 1D NumPy `.npy` vector into an `Array[Double]`.
pub fn parse_npy_1d(bytes : Bytes) -> Array[Double] raise LapError {
  let (descr, _fortran, dims, data_off) = parse_npy_raw(bytes)
  if dims.length() != 1 {
    raise LapError::UnsupportedFormat(
      "parse_npy_1d expects a 1D array, got \{dims.length()}D",
    )
  }
  decode_npy_elements(bytes, data_off, descr, dims[0], false)
}

///|
/// Serializes a 2D `CostMatrix` as a standard NumPy `.npy` v1.0 `<f8` byte stream
/// in either C-order (`fortran_order=false`) or Fortran-order (`fortran_order=true`).
pub fn serialize_npy_2d(
  mat : CostMatrix,
  fortran_order~ : Bool = false,
) -> Bytes raise LapError {
  mat.validate_no_nan()
  let f_str = if fortran_order { "True" } else { "False" }
  let dict = "{'descr': '<f8', 'fortran_order': \{f_str}, 'shape': (\{mat.rows}, \{mat.cols}), }"
  let prefix_len = 10
  let unpadded = prefix_len + dict.length() + 1
  let rem = unpadded % 64
  let pad = if rem == 0 { 0 } else { 64 - rem }
  let hdr_len = dict.length() + pad + 1
  let out : Array[Byte] = Array(
    capacity=prefix_len + hdr_len + mat.rows * mat.cols * 8,
  )
  out.push(b'\x93')
  out.push(b'N')
  out.push(b'U')
  out.push(b'M')
  out.push(b'P')
  out.push(b'Y')
  out.push(b'\x01')
  out.push(b'\x00')
  out.push((hdr_len & 0xFF).to_byte())
  out.push(((hdr_len >> 8) & 0xFF).to_byte())
  for i = 0; i < dict.length(); i = i + 1 {
    out.push(dict[i].to_int().to_byte())
  }
  for _p = 0; _p < pad; _p = _p + 1 {
    out.push(b' ')
  }
  out.push(b'\n')
  if fortran_order {
    for c = 0; c < mat.cols; c = c + 1 {
      for r = 0; r < mat.rows; r = r + 1 {
        let bits = mat.data[r * mat.cols + c].reinterpret_as_uint64()
        for b = 0; b < 8; b = b + 1 {
          out.push(((bits >> (b * 8)) & 0xFFUL).to_int().to_byte())
        }
      }
    }
  } else {
    for v in mat.data {
      let bits = v.reinterpret_as_uint64()
      for b = 0; b < 8; b = b + 1 {
        out.push(((bits >> (b * 8)) & 0xFFUL).to_int().to_byte())
      }
    }
  }
  Bytes::from_array(out)
}

///|
/// Serializes a 1D `Array[Double]` as a NumPy `.npy` v1.0 `<f8` byte stream.
pub fn serialize_npy_1d(vec : Array[Double]) -> Bytes raise LapError {
  for v in vec {
    if is_nan_f64(v) {
      raise LapError::NumericalError("NaN in 1D vector")
    }
  }
  let dict = "{'descr': '<f8', 'fortran_order': False, 'shape': (\{vec.length()},), }"
  let prefix_len = 10
  let unpadded = prefix_len + dict.length() + 1
  let rem = unpadded % 64
  let pad = if rem == 0 { 0 } else { 64 - rem }
  let hdr_len = dict.length() + pad + 1
  let out : Array[Byte] = Array(
    capacity=prefix_len + hdr_len + vec.length() * 8,
  )
  out.push(b'\x93')
  out.push(b'N')
  out.push(b'U')
  out.push(b'M')
  out.push(b'P')
  out.push(b'Y')
  out.push(b'\x01')
  out.push(b'\x00')
  out.push((hdr_len & 0xFF).to_byte())
  out.push(((hdr_len >> 8) & 0xFF).to_byte())
  for i = 0; i < dict.length(); i = i + 1 {
    out.push(dict[i].to_int().to_byte())
  }
  for _p = 0; _p < pad; _p = _p + 1 {
    out.push(b' ')
  }
  out.push(b'\n')
  for v in vec {
    let bits = v.reinterpret_as_uint64()
    for b = 0; b < 8; b = b + 1 {
      out.push(((bits >> (b * 8)) & 0xFFUL).to_int().to_byte())
    }
  }
  Bytes::from_array(out)
}

///|
/// Parses a DIMACS-style undirected weighted graph (`p edge N M` + `e u v [w]`).
/// When `one_indexed=true`, converts 1-based vertex IDs to 0-based.
pub fn parse_dimacs_edges(
  text : String,
  one_indexed~ : Bool = true,
) -> (Int32, Array[Edge]) raise LapError {
  let offset = if one_indexed { 1 } else { 0 }
  let mut declared_n = -1
  let mut max_v = -1
  let edges : Array[Edge] = []
  for raw_line in text.split("\n") {
    let line = raw_line.trim().to_owned()
    if line.is_empty() {
      continue
    }
    let toks = split_ws_tokens(line)
    if toks.is_empty() || toks[0] == "c" {
      continue
    }
    if toks[0] == "p" {
      if toks.length() < 3 {
        raise LapError::IoError("Malformed DIMACS 'p' line: '\{line}'")
      }
      let idx = if toks.length() >= 4 { 2 } else { 1 }
      declared_n = parse_nonneg_int_str(toks[idx])
    } else if toks[0] == "e" {
      if toks.length() < 3 {
        raise LapError::IoError("Malformed DIMACS 'e' line: '\{line}'")
      }
      let u = parse_nonneg_int_str(toks[1]) - offset
      let v = parse_nonneg_int_str(toks[2]) - offset
      if u < 0 || v < 0 {
        raise LapError::IoError(
          "Negative 0-based vertex in DIMACS edge '\{line}'",
        )
      }
      let w = if toks.length() >= 4 {
        parse_double_or_inf(toks[3])
      } else {
        1.0
      }
      if !is_finite_f64(w) {
        raise LapError::IoError("Non-finite DIMACS edge weight in '\{line}'")
      }
      if u > max_v {
        max_v = u
      }
      if v > max_v {
        max_v = v
      }
      edges.push(Edge::new(u, v, w))
    } else {
      raise LapError::IoError("Unknown DIMACS record '\{toks[0]}'")
    }
  }
  let n = if declared_n >= 0 {
    declared_n
  } else if max_v >= 0 {
    max_v + 1
  } else {
    0
  }
  (n, edges)
}

///|
/// Parses a DIMACS-style bipartite weighted graph (`p bip NL NR M` + `e u v [w]`).
pub fn parse_dimacs_bipartite(
  text : String,
  one_indexed~ : Bool = true,
) -> SparseBipartiteGraph raise LapError {
  let offset = if one_indexed { 1 } else { 0 }
  let mut nl = -1
  let mut nr = -1
  let mut max_u = -1
  let mut max_v = -1
  let edges : Array[Edge] = []
  for raw_line in text.split("\n") {
    let line = raw_line.trim().to_owned()
    if line.is_empty() {
      continue
    }
    let toks = split_ws_tokens(line)
    if toks.is_empty() || toks[0] == "c" {
      continue
    }
    if toks[0] == "p" {
      if toks.length() >= 5 && toks[1] == "bip" {
        nl = parse_nonneg_int_str(toks[2])
        nr = parse_nonneg_int_str(toks[3])
      } else if toks.length() >= 4 {
        nl = parse_nonneg_int_str(toks[2])
        nr = nl
      } else {
        raise LapError::IoError(
          "Malformed DIMACS bipartite 'p' line: '\{line}'",
        )
      }
    } else if toks[0] == "e" {
      if toks.length() < 3 {
        raise LapError::IoError("Malformed DIMACS 'e' line: '\{line}'")
      }
      let u = parse_nonneg_int_str(toks[1]) - offset
      let v = parse_nonneg_int_str(toks[2]) - offset
      if u < 0 || v < 0 {
        raise LapError::IoError("Negative vertex index in '\{line}'")
      }
      let w = if toks.length() >= 4 {
        parse_double_or_inf(toks[3])
      } else {
        1.0
      }
      if u > max_u {
        max_u = u
      }
      if v > max_v {
        max_v = v
      }
      edges.push(Edge::new(u, v, w))
    } else {
      raise LapError::IoError("Unknown DIMACS bipartite record '\{toks[0]}'")
    }
  }
  let final_nl = if nl >= 0 { nl } else { max_u + 1 }
  let final_nr = if nr >= 0 { nr } else { max_v + 1 }
  SparseBipartiteGraph::from_edges(final_nl, final_nr, edges)
}

///|
/// Parses a DIMACS-style capacitated flow network (`p max|min N M`, `n ID s|t`, `a u v cap [cost]`).
/// Returns `(FlowNetwork, source, sink)`.
pub fn parse_dimacs_flow(
  text : String,
  one_indexed~ : Bool = true,
) -> (FlowNetwork, Int32, Int32) raise LapError {
  let offset = if one_indexed { 1 } else { 0 }
  let mut declared_n = -1
  let mut source = -1
  let mut sink = -1
  let mut max_v = -1
  let edges : Array[DirectedEdge] = []
  for raw_line in text.split("\n") {
    let line = raw_line.trim().to_owned()
    if line.is_empty() {
      continue
    }
    let toks = split_ws_tokens(line)
    if toks.is_empty() || toks[0] == "c" {
      continue
    }
    if toks[0] == "p" {
      if toks.length() < 4 {
        raise LapError::IoError("Malformed DIMACS flow 'p' line: '\{line}'")
      }
      declared_n = parse_nonneg_int_str(toks[2])
    } else if toks[0] == "n" {
      if toks.length() < 3 {
        raise LapError::IoError("Malformed DIMACS flow 'n' line: '\{line}'")
      }
      let vid = parse_nonneg_int_str(toks[1]) - offset
      let tag = toks[2].to_lower()
      if tag == "s" {
        source = vid
      } else if tag == "t" {
        sink = vid
      } else {
        raise LapError::IoError("Expected 's' or 't' on node line: '\{line}'")
      }
      if vid > max_v {
        max_v = vid
      }
    } else if toks[0] == "a" || toks[0] == "e" {
      if toks.length() < 4 {
        raise LapError::IoError("Malformed DIMACS arc line: '\{line}'")
      }
      let u = parse_nonneg_int_str(toks[1]) - offset
      let v = parse_nonneg_int_str(toks[2]) - offset
      let cap = parse_double_or_inf(toks[3])
      let cost = if toks.length() >= 5 {
        parse_double_or_inf(toks[4])
      } else {
        0.0
      }
      if u > max_v {
        max_v = u
      }
      if v > max_v {
        max_v = v
      }
      edges.push(DirectedEdge::new(u, v, cap, cost))
    } else {
      raise LapError::IoError("Unknown DIMACS flow record '\{toks[0]}'")
    }
  }
  let n = if declared_n >= 0 { declared_n } else { max_v + 1 }
  let s = if source >= 0 { source } else { 0 }
  let t = if sink >= 0 { sink } else { n - 1 }
  let net = FlowNetwork::from_edges(n, edges)
  (net, s, t)
}

///|
/// Formats an undirected graph in DIMACS `p edge` / `e` format.
pub fn format_dimacs_edges(
  n : Int32,
  edges : Array[Edge],
  one_indexed~ : Bool = true,
) -> String {
  let offset = if one_indexed { 1 } else { 0 }
  let sb = StringBuilder()
  sb.write_string("p edge \{n} \{edges.length()}\n")
  for e in edges {
    sb.write_string("e \{e.u + offset} \{e.v + offset} \{e.weight}\n")
  }
  sb.to_string()
}

///|
/// Formats a `FlowNetwork` in DIMACS `p min` / `n` / `a` format.
pub fn format_dimacs_flow(
  net : FlowNetwork,
  source : Int32,
  sink : Int32,
  one_indexed~ : Bool = true,
) -> String {
  let offset = if one_indexed { 1 } else { 0 }
  let sb = StringBuilder()
  sb.write_string("p min \{net.num_nodes} \{net.orig_edges.length()}\n")
  sb.write_string("n \{source + offset} s\n")
  sb.write_string("n \{sink + offset} t\n")
  for e in net.orig_edges {
    sb.write_string(
      "a \{e.from + offset} \{e.to + offset} \{e.capacity} \{e.cost}\n",
    )
  }
  sb.to_string()
}
