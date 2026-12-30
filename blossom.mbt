///|
/// Result of general (possibly non-bipartite) undirected graph matching via Edmonds' Blossom algorithm.
#derive(Eq, @debug.Debug)
pub(all) struct GeneralMatchingResult {
  mate : Array[Int32]
  matched_edges : Array[Edge]
  total_weight : Double
  cardinality : Int32
  max_cardinality : Bool
}

///|
/// Validates that `res` is a legal matching on `(n, edges)` and matches its reported weight & cardinality.
pub fn verify_general_matching(
  n : Int32,
  edges : Array[Edge],
  res : GeneralMatchingResult,
  tol~ : Double = 1.0e-9,
) -> Unit raise LapError {
  if res.mate.length() != n {
    raise LapError::InvalidShape(
      "Expected mate length \{n}, got \{res.mate.length()}",
    )
  }
  let mut card = 0
  for u = 0; u < n; u = u + 1 {
    let v = res.mate[u]
    if v != -1 {
      if v < 0 || v >= n || v == u {
        raise LapError::InvalidShape("Invalid mate \{v} for vertex \{u}")
      }
      if res.mate[v] != u {
        raise LapError::InvalidShape(
          "Asymmetric mate: mate[\{u}]=\{v} but mate[\{v}]=\{res.mate[v]}",
        )
      }
      if u < v {
        card = card + 1
      }
    }
  }
  if card != res.cardinality || res.matched_edges.length() != card {
    raise LapError::InvalidShape(
      "Cardinality mismatch: mate pairs=\{card}, reported=\{res.cardinality}, edges=\{res.matched_edges.length()}",
    )
  }
  let mut max_abs_w = 0.0
  for e in edges {
    let aw = abs_f64(e.weight)
    if is_finite_f64(aw) && aw > max_abs_w {
      max_abs_w = aw
    }
  }
  let eff_tol = max_f64(
    tol,
    1.0e-9 * max_abs_w * max_f64(1.0, card.to_double()),
  )
  let mut total = 0.0
  for me in res.matched_edges {
    if res.mate[me.u] != me.v {
      raise LapError::InvalidShape(
        "Matched edge (\{me.u}, \{me.v}) inconsistent with mate",
      )
    }
    let mut best_w = neg_inf()
    let mut found = false
    for e in edges {
      if (e.u == me.u && e.v == me.v) || (e.u == me.v && e.v == me.u) {
        if !found || e.weight > best_w {
          best_w = e.weight
          found = true
        }
      }
    }
    if !found || !approx_eq(best_w, me.weight, tol=eff_tol) {
      raise LapError::NumericalError(
        "Matched edge (\{me.u}, \{me.v}) weight \{me.weight} does not match input graph",
      )
    }
    total = total + me.weight
  }
  if !approx_eq(total, res.total_weight, tol=eff_tol) {
    raise LapError::NumericalError(
      "Total weight \{res.total_weight} != sum of matched edges \{total}",
    )
  }
}

///|
/// Computes a maximum-weight (or maximum-cardinality maximum-weight when
/// `max_cardinality=true`) matching in a general undirected graph using
/// Edmonds' primal-dual Blossom algorithm.
///
/// Mirrors `networkx.max_weight_matching(G, maxcardinality=max_cardinality)`:
/// - Ignores self-loops (`u == v`).
/// - Deduplicates parallel undirected edges by keeping the maximum weight.
/// - Supports negative weights cleanly (dropped when `max_cardinality=false`,
///   enforced via cardinality-priority shifting when `max_cardinality=true`).
pub fn blossom_max_weight_matching(
  n : Int32,
  edges : Array[Edge],
  max_cardinality~ : Bool = false,
) -> GeneralMatchingResult raise LapError {
  if n < 0 {
    raise LapError::InvalidShape("Vertex count must be non-negative, got \{n}")
  }
  if n == 0 || edges.is_empty() {
    return {
      mate: Array::make(n, -1),
      matched_edges: [],
      total_weight: 0.0,
      cardinality: 0,
      max_cardinality,
    }
  }
  // Deduplicate undirected edges, ignoring self-loops, keeping maximum weight per pair.
  let adj_tmp : Array[Array[(Int32, Double)]] = Array::makei(n, fn(_) { [] })
  for i = 0; i < edges.length(); i = i + 1 {
    let e = edges[i]
    if e.u < 0 || e.u >= n || e.v < 0 || e.v >= n {
      raise LapError::InvalidShape(
        "Edge \{i} (\{e.u}, \{e.v}) out of vertex bounds [0, \{n})",
      )
    }
    if !is_finite_f64(e.weight) {
      raise LapError::NumericalError(
        "Non-finite edge weight at edge \{i} (\{e.u}, \{e.v})",
      )
    }
    if e.u == e.v {
      continue
    }
    let a = if e.u < e.v { e.u } else { e.v }
    let b = if e.u < e.v { e.v } else { e.u }
    let bucket = adj_tmp[a]
    let mut found = false
    for k = 0; k < bucket.length(); k = k + 1 {
      if bucket[k].0 == b {
        if e.weight > bucket[k].1 {
          bucket[k] = (b, e.weight)
        }
        found = true
        break
      }
    }
    if !found {
      bucket.push((b, e.weight))
    }
  }
  let orig_u : Array[Int32] = []
  let orig_v : Array[Int32] = []
  let orig_w : Array[Double] = []
  for u = 0; u < n; u = u + 1 {
    adj_tmp[u].sort_by(fn(x, y) { x.0.compare(y.0) })
    for pair in adj_tmp[u] {
      orig_u.push(u)
      orig_v.push(pair.0)
      orig_w.push(pair.1)
    }
  }
  let nedge = orig_w.length()
  if nedge == 0 {
    return {
      mate: Array::make(n, -1),
      matched_edges: [],
      total_weight: 0.0,
      cardinality: 0,
      max_cardinality,
    }
  }
  // When max_cardinality is false, dualvar[v] >= 0 is enforced via delta1.
  // When max_cardinality is true, delta1 is disabled (NetworkX convention),
  // allowing dualvar to drop below zero so maximum cardinality always takes precedence.
  let work_w = orig_w
  let mut max_weight = 0.0
  for w in work_w {
    let aw = abs_f64(w)
    if aw > max_weight {
      max_weight = aw
    }
  }
  if max_weight == 0.0 && !max_cardinality {
    return {
      mate: Array::make(n, -1),
      matched_edges: [],
      total_weight: 0.0,
      cardinality: 0,
      max_cardinality,
    }
  }
  let eps = if max_weight > 0.0 {
    max_f64(1.0e-30, 1.0e-10 * max_weight)
  } else {
    1.0e-10
  }
  let n2 = 2 * n
  let endpoint : Array[Int32] = Array::make(2 * nedge, 0)
  let neighbend : Array[Array[Int32]] = Array::makei(n, fn(_) { [] })
  for k = 0; k < nedge; k = k + 1 {
    let u = orig_u[k]
    let v = orig_v[k]
    endpoint[2 * k] = u
    endpoint[2 * k + 1] = v
    neighbend[u].push(2 * k + 1)
    neighbend[v].push(2 * k)
  }
  let mate = Array::make(n, -1)
  let label = Array::make(n2, 0)
  let labelend = Array::make(n2, -1)
  let inblossom = Array::makei(n, fn(v) { v })
  let blossomparent = Array::make(n2, -1)
  let blossomchilds : Array[Array[Int32]] = Array::makei(n2, fn(_) { [] })
  let blossombase = Array::makei(n2, fn(i) { if i < n { i } else { -1 } })
  let blossomendps : Array[Array[Int32]] = Array::makei(n2, fn(_) { [] })
  let bestedge = Array::make(n2, -1)
  let blossombestedges : Array[Array[Int32]] = Array::makei(n2, fn(_) { [] })
  let unusedblossoms : Array[Int32] = Array::makei(n, fn(i) { n2 - 1 - i })
  let dualvar = Array::makei(n2, fn(i) { if i < n { max_weight } else { 0.0 } })
  let allowedge = Array::make(nedge, false)
  let queue : Array[Int32] = []
  fn slack(k : Int32) -> Double {
    dualvar[orig_u[k]] + dualvar[orig_v[k]] - 2.0 * work_w[k]
  }

  fn blossom_leaves(b : Int32) -> Array[Int32] {
    let out : Array[Int32] = []
    let stk = [b]
    while !stk.is_empty() {
      let cur = match stk.pop() {
        Some(v) => v
        None => break
      }
      if cur < n {
        out.push(cur)
      } else {
        let childs = blossomchilds[cur]
        let mut i = childs.length() - 1
        while i >= 0 {
          stk.push(childs[i])
          i = i - 1
        }
      }
    }
    out
  }

  fn assign_label(w : Int32, t : Int32, p : Int32) -> Unit {
    let b = inblossom[w]
    label[w] = t
    label[b] = t
    labelend[w] = p
    labelend[b] = p
    bestedge[w] = -1
    bestedge[b] = -1
    if t == 1 {
      for leaf in blossom_leaves(b) {
        queue.push(leaf)
      }
    } else if t == 2 {
      let base = blossombase[b]
      let m_endp = mate[base]
      assign_label(endpoint[m_endp], 1, m_endp ^ 1)
    }
  }

  fn scan_blossom(v0 : Int32, w0 : Int32) -> Int32 {
    let path : Array[Int32] = []
    let mut v = v0
    let mut w = w0
    let mut base = -1
    while v != -1 || w != -1 {
      let b = inblossom[v]
      if (label[b] & 4) != 0 {
        base = blossombase[b]
        break
      }
      path.push(b)
      label[b] = 5
      if labelend[b] == -1 {
        v = -1
      } else {
        v = endpoint[labelend[b]]
        let b2 = inblossom[v]
        v = endpoint[labelend[b2]]
      }
      if w != -1 {
        let tmp = v
        v = w
        w = tmp
      }
    }
    for b in path {
      label[b] = 1
    }
    base
  }

  fn add_blossom(base : Int32, k : Int32) -> Unit {
    let mut v = orig_u[k]
    let mut w = orig_v[k]
    let bb = inblossom[base]
    let mut bv = inblossom[v]
    let mut bw = inblossom[w]
    let b = match unusedblossoms.pop() {
      Some(id) => id
      None => -1
    }
    if b < 0 {
      return
    }
    blossombase[b] = base
    blossomparent[b] = -1
    blossomparent[bb] = b
    let path : Array[Int32] = []
    let endps : Array[Int32] = []
    while bv != bb {
      blossomparent[bv] = b
      path.push(bv)
      endps.push(labelend[bv])
      v = endpoint[labelend[bv]]
      bv = inblossom[v]
    }
    path.push(bb)
    // Reverse path and endps so path starts at bb.
    let path_len = path.length()
    for l = 0, r = path_len - 1; l < r; l = l + 1, r = r - 1 {
      let tmp = path[l]
      path[l] = path[r]
      path[r] = tmp
    }
    let endp_len = endps.length()
    for l = 0, r = endp_len - 1; l < r; l = l + 1, r = r - 1 {
      let tmp = endps[l]
      endps[l] = endps[r]
      endps[r] = tmp
    }
    endps.push(2 * k)
    while bw != bb {
      blossomparent[bw] = b
      path.push(bw)
      endps.push(labelend[bw] ^ 1)
      w = endpoint[labelend[bw]]
      bw = inblossom[w]
    }
    blossomchilds[b] = path
    blossomendps[b] = endps
    label[b] = 1
    labelend[b] = labelend[bb]
    dualvar[b] = 0.0
    let leaves = blossom_leaves(b)
    for leaf in leaves {
      if label[inblossom[leaf]] == 2 {
        queue.push(leaf)
      }
      inblossom[leaf] = b
    }
    let bestedgeto = Array::make(n2, -1)
    for sub in blossomchilds[b] {
      let nblist : Array[Int32] = if blossombestedges[sub].is_empty() {
        let tmp : Array[Int32] = []
        for leaf in blossom_leaves(sub) {
          for p in neighbend[leaf] {
            tmp.push(p / 2)
          }
        }
        tmp
      } else {
        blossombestedges[sub]
      }
      for e_idx in nblist {
        let mut ei = orig_u[e_idx]
        let mut ej = orig_v[e_idx]
        if inblossom[ej] == b {
          let tmp = ei
          ei = ej
          ej = tmp
        }
        let bj = inblossom[ej]
        if bj != b && label[bj] == 1 {
          if bestedgeto[bj] == -1 || slack(e_idx) < slack(bestedgeto[bj]) {
            bestedgeto[bj] = e_idx
          }
        }
      }
      blossombestedges[sub] = []
      bestedge[sub] = -1
    }
    let new_best_list : Array[Int32] = []
    let mut overall_best = -1
    for bj = 0; bj < n2; bj = bj + 1 {
      let e_idx = bestedgeto[bj]
      if e_idx != -1 {
        new_best_list.push(e_idx)
        if overall_best == -1 || slack(e_idx) < slack(overall_best) {
          overall_best = e_idx
        }
      }
    }
    blossombestedges[b] = new_best_list
    bestedge[b] = overall_best
  }

  fn expand_blossom(b : Int32, endstage : Bool) -> Unit {
    for s in blossomchilds[b] {
      blossomparent[s] = -1
      if s < n {
        inblossom[s] = s
      } else if endstage && abs_f64(dualvar[s]) <= eps {
        expand_blossom(s, endstage)
      } else {
        for leaf in blossom_leaves(s) {
          inblossom[leaf] = s
        }
      }
    }
    if !endstage && label[b] == 2 {
      let entrychild = inblossom[endpoint[labelend[b] ^ 1]]
      let childs = blossomchilds[b]
      let endps = blossomendps[b]
      let m = childs.length()
      let mut j = 0
      while j < m {
        if childs[j] == entrychild {
          break
        }
        j = j + 1
      }
      let (jstep, endptrick) = if (j & 1) != 0 { (1, 0) } else { (-1, 1) }
      let mut p = labelend[b]
      while j != 0 {
        label[endpoint[p ^ 1]] = 0
        let ep_idx1 = (j - endptrick + m) % m
        label[endpoint[endps[ep_idx1] ^ endptrick ^ 1]] = 0
        assign_label(endpoint[p ^ 1], 2, p)
        allowedge[endps[ep_idx1] / 2] = true
        j = (j + jstep + m) % m
        let ep_idx2 = (j - endptrick + m) % m
        p = endps[ep_idx2] ^ endptrick
        allowedge[p / 2] = true
        j = (j + jstep + m) % m
      }
      let bv = childs[j]
      label[endpoint[p ^ 1]] = 2
      label[bv] = 2
      labelend[endpoint[p ^ 1]] = p
      labelend[bv] = p
      bestedge[bv] = -1
      j = (j + jstep + m) % m
      while childs[j] != entrychild {
        let bv2 = childs[j]
        if label[bv2] == 1 {
          j = (j + jstep + m) % m
          continue
        }
        let mut found_v = -1
        for leaf in blossom_leaves(bv2) {
          if label[leaf] != 0 {
            found_v = leaf
            break
          }
        }
        if found_v != -1 {
          label[found_v] = 0
          label[endpoint[mate[blossombase[bv2]]]] = 0
          assign_label(found_v, 2, labelend[found_v])
        }
        j = (j + jstep + m) % m
      }
    }
    label[b] = -1
    labelend[b] = -1
    blossomchilds[b] = []
    blossomendps[b] = []
    blossombase[b] = -1
    blossombestedges[b] = []
    bestedge[b] = -1
    unusedblossoms.push(b)
  }

  fn augment_blossom(b : Int32, v : Int32) -> Unit {
    let mut t = v
    while blossomparent[t] != b {
      t = blossomparent[t]
    }
    if t >= n {
      augment_blossom(t, v)
    }
    let childs = blossomchilds[b]
    let endps = blossomendps[b]
    let m = childs.length()
    let mut i = 0
    while i < m {
      if childs[i] == t {
        break
      }
      i = i + 1
    }
    let j = i
    let (jstep, endptrick) = if (i & 1) != 0 { (1, 0) } else { (-1, 1) }
    let mut cur = j
    while cur != 0 {
      cur = (cur + jstep + m) % m
      t = childs[cur]
      let p = endps[(cur - endptrick + m) % m] ^ endptrick
      if t >= n {
        augment_blossom(t, endpoint[p])
      }
      cur = (cur + jstep + m) % m
      t = childs[cur]
      if t >= n {
        augment_blossom(t, endpoint[p ^ 1])
      }
      mate[endpoint[p]] = p ^ 1
      mate[endpoint[p ^ 1]] = p
    }
    // Rotate childs and endps by i positions so childs[0] == new base sub-blossom.
    let new_childs = Array::makei(m, fn(idx) { childs[(i + idx) % m] })
    let new_endps = Array::makei(m, fn(idx) { endps[(i + idx) % m] })
    blossomchilds[b] = new_childs
    blossomendps[b] = new_endps
    blossombase[b] = blossombase[new_childs[0]]
  }

  fn augment_path(k : Int32) -> Unit {
    for dir = 0; dir < 2; dir = dir + 1 {
      let mut s = if dir == 0 { orig_u[k] } else { orig_v[k] }
      let mut p = if dir == 0 { 2 * k + 1 } else { 2 * k }
      while true {
        let bs = inblossom[s]
        if bs >= n {
          augment_blossom(bs, s)
        }
        mate[s] = p
        if labelend[bs] == -1 {
          break
        }
        let t = endpoint[labelend[bs]]
        let bt = inblossom[t]
        s = endpoint[labelend[bt]]
        let j = endpoint[labelend[bt] ^ 1]
        if bt >= n {
          augment_blossom(bt, j)
        }
        mate[j] = labelend[bt]
        p = labelend[bt] ^ 1
      }
    }
  }

  for _t = 0; _t < n; _t = _t + 1 {
    for i = 0; i < n2; i = i + 1 {
      label[i] = 0
      bestedge[i] = -1
    }
    for i = n; i < n2; i = i + 1 {
      blossombestedges[i] = []
    }
    for i = 0; i < nedge; i = i + 1 {
      allowedge[i] = false
    }
    queue.clear()
    for v = 0; v < n; v = v + 1 {
      if mate[v] == -1 && label[inblossom[v]] == 0 {
        assign_label(v, 1, -1)
      }
    }
    let mut augmented = false
    while true {
      while !queue.is_empty() && !augmented {
        let v = match queue.pop() {
          Some(node) => node
          None => break
        }
        for p in neighbend[v] {
          let k = p / 2
          let w = endpoint[p]
          if inblossom[v] == inblossom[w] {
            continue
          }
          let mut kslack = 0.0
          if !allowedge[k] {
            kslack = slack(k)
            if kslack <= eps {
              allowedge[k] = true
            }
          }
          if allowedge[k] {
            if label[inblossom[w]] == 0 {
              assign_label(w, 2, p ^ 1)
            } else if label[inblossom[w]] == 1 {
              let base = scan_blossom(v, w)
              if base >= 0 {
                add_blossom(base, k)
              } else {
                augment_path(k)
                augmented = true
                break
              }
            } else if label[w] == 0 {
              label[w] = 2
              labelend[w] = p ^ 1
            }
          } else if label[inblossom[w]] == 1 {
            let b = inblossom[v]
            if bestedge[b] == -1 || kslack < slack(bestedge[b]) {
              bestedge[b] = k
            }
          } else if label[w] == 0 {
            if bestedge[w] == -1 || kslack < slack(bestedge[w]) {
              bestedge[w] = k
            }
          }
        }
      }
      if augmented {
        break
      }
      let mut deltatype = -1
      let mut delta = pos_inf()
      let mut deltaedge = -1
      let mut deltablossom = -1
      // delta1: minimum dual variable of any real vertex (only when !max_cardinality).
      if !max_cardinality {
        for v = 0; v < n; v = v + 1 {
          if dualvar[v] < delta {
            delta = dualvar[v]
            deltatype = 1
          }
        }
      }
      // delta2: minimum slack on edges between an S-blossom and an unlabeled vertex.
      for v = 0; v < n; v = v + 1 {
        if label[inblossom[v]] == 0 && bestedge[v] != -1 {
          let d = slack(bestedge[v])
          if d < delta {
            delta = d
            deltatype = 2
            deltaedge = bestedge[v]
          }
        }
      }
      // delta3: half minimum slack on edges between two distinct S-blossoms.
      for b = 0; b < n2; b = b + 1 {
        if blossomparent[b] == -1 && label[b] == 1 && bestedge[b] != -1 {
          let kslack = slack(bestedge[b])
          let d = kslack * 0.5
          if d < delta {
            delta = d
            deltatype = 3
            deltaedge = bestedge[b]
          }
        }
      }
      // delta4: half minimum dual variable of any top-level T-blossom.
      for b = n; b < n2; b = b + 1 {
        if blossombase[b] >= 0 && blossomparent[b] == -1 && label[b] == 2 {
          let d = dualvar[b] * 0.5
          if d < delta {
            delta = d
            deltatype = 4
            deltablossom = b
          }
        }
      }
      if deltatype == -1 {
        break
      }
      for v = 0; v < n; v = v + 1 {
        let lb = label[inblossom[v]]
        if lb == 1 {
          dualvar[v] = dualvar[v] - delta
        } else if lb == 2 {
          dualvar[v] = dualvar[v] + delta
        }
      }
      for b = n; b < n2; b = b + 1 {
        if blossombase[b] >= 0 && blossomparent[b] == -1 {
          if label[b] == 1 {
            dualvar[b] = dualvar[b] + 2.0 * delta
          } else if label[b] == 2 {
            dualvar[b] = dualvar[b] - 2.0 * delta
          }
        }
      }
      if deltatype == 1 {
        break
      } else if deltatype == 2 {
        allowedge[deltaedge] = true
        let mut ei = orig_u[deltaedge]
        let ej = orig_v[deltaedge]
        if label[inblossom[ei]] == 0 {
          ei = ej
        }
        queue.push(ei)
      } else if deltatype == 3 {
        allowedge[deltaedge] = true
        let ei = orig_u[deltaedge]
        queue.push(ei)
      } else if deltatype == 4 {
        expand_blossom(deltablossom, false)
      }
    }
    if !augmented {
      break
    }
    for b = n; b < n2; b = b + 1 {
      if blossomparent[b] == -1 &&
        blossombase[b] >= 0 &&
        label[b] == 1 &&
        dualvar[b] <= eps {
        expand_blossom(b, true)
      }
    }
  }
  let res_mate = Array::make(n, -1)
  let matched_edges : Array[Edge] = []
  let mut total_weight = 0.0
  let mut cardinality = 0
  for v = 0; v < n; v = v + 1 {
    if mate[v] != -1 {
      let u = endpoint[mate[v]]
      res_mate[v] = u
      if v < u {
        let k = mate[v] / 2
        let w = orig_w[k]
        matched_edges.push(Edge::new(v, u, w))
        total_weight = total_weight + w
        cardinality = cardinality + 1
      }
    }
  }
  { mate: res_mate, matched_edges, total_weight, cardinality, max_cardinality, }
}

///|
/// Computes an unweighted maximum-cardinality matching in a general undirected graph
/// using Edmonds' Blossom algorithm.
pub fn blossom_max_cardinality_matching(
  n : Int32,
  edges : Array[(Int32, Int32)],
) -> GeneralMatchingResult raise LapError {
  let unit_edges : Array[Edge] = Array::makei(edges.length(), fn(i) {
    Edge::new(edges[i].0, edges[i].1, 1.0)
  })
  blossom_max_weight_matching(n, unit_edges, max_cardinality=true)
}
