///|
priv suberror CliError {
  CliError(String)
}

///|
fn read_bytes_safe(path : String) -> Bytes raise {
  @fs.read_file_to_bytes(path) catch {
    @fs.IOError::IOError(msg) =>
      raise CliError("Cannot read file '\{path}': \{msg}")
  }
}

///|
fn read_text_safe(path : String) -> String raise {
  @fs.read_file_to_string(path) catch {
    @fs.IOError::IOError(msg) =>
      raise CliError("Cannot read file '\{path}': \{msg}")
  }
}

///|
fn write_bytes_safe(path : String, data : Bytes) -> Unit raise {
  @fs.write_bytes_to_file(path, data) catch {
    @fs.IOError::IOError(msg) =>
      raise CliError("Cannot write file '\{path}': \{msg}")
  }
}

///|
fn write_text_safe(path : String, text : String) -> Unit raise {
  @fs.write_string_to_file(path, text) catch {
    @fs.IOError::IOError(msg) =>
      raise CliError("Cannot write file '\{path}': \{msg}")
  }
}

///|
fn print_usage() -> Unit {
  println(
    "moonbit-lap CLI (Linear Assignment, Graph Matching, Network Flow & Optimal Transport)",
  )
  println("Usage:")
  println(
    "  lap lap       --in <cost.npy|csv> [--out <pairs.csv>] [--solver jv|hungarian|sparse|flow] [--maximize] [--report <res.json>]",
  )
  println(
    "  lap hungarian --in <cost.npy|csv> [--out <pairs.csv>] [--maximize] [--report <res.json>]",
  )
  println(
    "  lap kbest     --in <cost.npy|csv> --k N [--maximize] [--report <res.json>]",
  )
  println(
    "  lap sparse    --in <bip.dimacs> [--mode cardinality|min-cost] [--maximize] [--zero-indexed] [--report <res.json>]",
  )
  println(
    "  lap blossom   --in <graph.dimacs> [--max-cardinality] [--zero-indexed] [--report <res.json>]",
  )
  println(
    "  lap flow      --in <net.dimacs> [--source S] [--sink T] [--limit F] [--zero-indexed] [--report <res.json>]",
  )
  println(
    "  lap maxflow   --in <net.dimacs|adj.csv> [--source S] [--sink T] [--zero-indexed] [--has-header] [--out <res.json>] [--report <res.json>]",
  )
  println(
    "  lap mincut    --in <net.dimacs|adj.csv> [--source S] [--sink T] [--zero-indexed] [--has-header] [--out <res.json>] [--report <res.json>]",
  )
  println(
    "  lap konig     --in <bip.dimacs|mat.csv> [--zero-indexed] [--has-header] [--out <res.json>] [--report <res.json>]",
  )
  println(
    "  lap sinkhorn  --cost <c.npy|csv> --a <a.npy|csv> --b <b.npy|csv> [--reg 0.1] [--max-iter 1000] [--tol 1e-9] [--out <plan.npy|csv>] [--report <res.json>]",
  )
  println(
    "  lap emd       --cost <c.npy|csv> --a <a.npy|csv> --b <b.npy|csv> [--out <plan.npy|csv>] [--report <res.json>]",
  )
  println(
    "  lap wasserstein1d --u <u.npy|csv> --v <v.npy|csv> [--uw <uw.npy|csv>] [--vw <vw.npy|csv>] [--report <res.json>]",
  )
  println(
    "  lap npy-roundtrip --in <mat.npy|csv> --out <mat.npy|csv> [--has-header] [--fortran-order]",
  )
  println("  lap demo      [--seed U64] [--report <res.json>]")
  println("  lap benchmark [--seed U64] [--report <rep.json>]")
  println("Flags:")
  println(
    "  --has-header --fortran-order --zero-indexed --maximize --max-cardinality",
  )
}

///|
fn ends_with_ci(path : String, suffix : String) -> Bool {
  let lower = path.to_lower()
  lower.has_suffix(suffix)
}

///|
fn load_cost_auto(path : String, has_header : Bool) -> @lap.CostMatrix raise {
  if ends_with_ci(path, ".npy") {
    let raw = read_bytes_safe(path)
    @lap.parse_npy_2d(raw) catch {
      e => raise CliError(@lap.format_error(e))
    }
  } else {
    let text = read_text_safe(path)
    @lap.parse_cost_csv(text, has_header~) catch {
      e => raise CliError(@lap.format_error(e))
    }
  }
}

///|
fn save_cost_auto(
  path : String,
  mat : @lap.CostMatrix,
  fortran_order : Bool,
) -> Unit raise {
  if ends_with_ci(path, ".npy") {
    let bytes = @lap.serialize_npy_2d(mat, fortran_order~) catch {
      e => raise CliError(@lap.format_error(e))
    }
    write_bytes_safe(path, bytes)
  } else {
    let csv = @lap.format_cost_csv(mat) catch {
      e => raise CliError(@lap.format_error(e))
    }
    write_text_safe(path, csv)
  }
}

///|
fn load_vector_auto(path : String) -> Array[Double] raise {
  if ends_with_ci(path, ".npy") {
    let raw = read_bytes_safe(path)
    @lap.parse_npy_1d(raw) catch {
      e => raise CliError(@lap.format_error(e))
    }
  } else {
    let text = read_text_safe(path)
    @lap.parse_vector_csv(text) catch {
      e => raise CliError(@lap.format_error(e))
    }
  }
}

///|
fn save_assignment_pairs_csv(
  path : String,
  res : @lap.AssignmentResult,
) -> Unit raise {
  let sb = StringBuilder()
  sb.write_string("row,col\n")
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    sb.write_string("\{res.row_ind[k]},\{res.col_ind[k]}\n")
  }
  write_text_safe(path, sb.to_string())
}

///|
fn parse_solver(s : String) -> @lap.LapSolver raise {
  let low = s.trim().to_lower()
  if low == "jv" || low == "jonker-volgenant" {
    JonkerVolgenant
  } else if low == "hungarian" || low == "km" || low == "kuhn-munkres" {
    KuhnMunkres
  } else if low == "sparse" || low == "sap" {
    SparseSap
  } else if low == "flow" || low == "mcmf" {
    FlowSsp
  } else {
    raise CliError(
      "Unknown solver '\{s}' (expected jv, hungarian, sparse, or flow)",
    )
  }
}

///|
priv struct CliOpts {
  mut in_path : String
  mut out_path : String
  mut cost_path : String
  mut a_path : String
  mut b_path : String
  mut u_path : String
  mut v_path : String
  mut uw_path : String
  mut vw_path : String
  mut report_path : String
  mut solver_name : String
  mut mode_name : String
  mut maximize : Bool
  mut max_cardinality : Bool
  mut has_header : Bool
  mut fortran_order : Bool
  mut one_indexed : Bool
  mut k : Int32
  mut source : Int32?
  mut sink : Int32?
  mut limit : Double?
  mut reg : Double
  mut max_iter : Int32
  mut tol : Double
  mut seed : UInt64
  mut help : Bool
}

///|
fn default_cli_opts() -> CliOpts {
  {
    in_path: "",
    out_path: "",
    cost_path: "",
    a_path: "",
    b_path: "",
    u_path: "",
    v_path: "",
    uw_path: "",
    vw_path: "",
    report_path: "",
    solver_name: "jv",
    mode_name: "min-cost",
    maximize: false,
    max_cardinality: false,
    has_header: false,
    fortran_order: false,
    one_indexed: true,
    k: 5,
    source: None,
    sink: None,
    limit: None,
    reg: 0.1,
    max_iter: 1000,
    tol: 1.0e-9,
    seed: 20261229UL,
    help: false,
  }
}

///|
fn parse_u64_dec(s : String) -> UInt64 raise {
  let trimmed = s.trim()
  if trimmed.is_empty() {
    raise CliError("Empty integer flag")
  }
  let mut acc = 0UL
  for ch in trimmed {
    let code = ch.to_int()
    if code < 48 || code > 57 {
      raise CliError("Invalid unsigned integer '\{s}'")
    }
    acc = acc * 10UL + (code - 48).to_uint64()
  }
  acc
}

///|
fn next_val(args : Array[String], i : Int32, flag : String) -> String raise {
  if i + 1 >= args.length() {
    raise CliError("Missing value after flag \{flag}")
  }
  args[i + 1]
}

///|
fn parse_i32_flag(raw : String, flag : String) -> Int32 raise {
  @string.parse_int(raw.trim()) catch {
    _ => raise CliError("Invalid integer value for \{flag}: '\{raw}'")
  }
}

///|
fn parse_f64_flag(raw : String, flag : String) -> Double raise {
  let v = @string.parse_double(raw.trim()) catch {
    _ => raise CliError("Invalid numeric value for \{flag}: '\{raw}'")
  }
  if @lap.is_nan_f64(v) {
    raise CliError("NaN is not valid for \{flag}")
  }
  v
}

///|
fn parse_args(args : Array[String]) -> (String, CliOpts) raise {
  let opts = default_cli_opts()
  if args.length() <= 1 {
    opts.help = true
    return ("help", opts)
  }
  let cmd = args[1].trim().to_owned().to_lower()
  if cmd == "--help" || cmd == "-h" || cmd == "help" {
    opts.help = true
    return ("help", opts)
  }
  let mut i = 2
  while i < args.length() {
    let f = args[i]
    match f {
      "--help" | "-h" => {
        opts.help = true
        i = i + 1
      }
      "--in" => {
        opts.in_path = next_val(args, i, f)
        i = i + 2
      }
      "--out" => {
        opts.out_path = next_val(args, i, f)
        i = i + 2
      }
      "--cost" => {
        opts.cost_path = next_val(args, i, f)
        i = i + 2
      }
      "--a" => {
        opts.a_path = next_val(args, i, f)
        i = i + 2
      }
      "--b" => {
        opts.b_path = next_val(args, i, f)
        i = i + 2
      }
      "--u" => {
        opts.u_path = next_val(args, i, f)
        i = i + 2
      }
      "--v" => {
        opts.v_path = next_val(args, i, f)
        i = i + 2
      }
      "--uw" => {
        opts.uw_path = next_val(args, i, f)
        i = i + 2
      }
      "--vw" => {
        opts.vw_path = next_val(args, i, f)
        i = i + 2
      }
      "--report" => {
        opts.report_path = next_val(args, i, f)
        i = i + 2
      }
      "--solver" => {
        opts.solver_name = next_val(args, i, f)
        i = i + 2
      }
      "--mode" => {
        opts.mode_name = next_val(args, i, f)
        i = i + 2
      }
      "--maximize" => {
        opts.maximize = true
        i = i + 1
      }
      "--max-cardinality" => {
        opts.max_cardinality = true
        i = i + 1
      }
      "--has-header" => {
        opts.has_header = true
        i = i + 1
      }
      "--fortran-order" => {
        opts.fortran_order = true
        i = i + 1
      }
      "--zero-indexed" => {
        opts.one_indexed = false
        i = i + 1
      }
      "--k" => {
        opts.k = parse_i32_flag(next_val(args, i, f), f)
        i = i + 2
      }
      "--source" => {
        opts.source = Some(parse_i32_flag(next_val(args, i, f), f))
        i = i + 2
      }
      "--sink" => {
        opts.sink = Some(parse_i32_flag(next_val(args, i, f), f))
        i = i + 2
      }
      "--limit" => {
        opts.limit = Some(parse_f64_flag(next_val(args, i, f), f))
        i = i + 2
      }
      "--reg" => {
        opts.reg = parse_f64_flag(next_val(args, i, f), f)
        i = i + 2
      }
      "--max-iter" => {
        opts.max_iter = parse_i32_flag(next_val(args, i, f), f)
        i = i + 2
      }
      "--tol" => {
        opts.tol = parse_f64_flag(next_val(args, i, f), f)
        i = i + 2
      }
      "--seed" => {
        opts.seed = parse_u64_dec(next_val(args, i, f))
        i = i + 2
      }
      _ => raise CliError("Unknown flag: '\{f}'")
    }
  }
  (cmd, opts)
}

///|
fn run_cli(args : Array[String]) -> Unit raise {
  let (cmd, opts) = parse_args(args)
  if opts.help || cmd == "help" {
    print_usage()
    return
  }
  if cmd == "benchmark" {
    let report = @lap.run_benchmark_suite(seed=opts.seed) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println(@lap.format_benchmark_text(report))
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, @lap.format_benchmark_json(report))
    }
    if !report.all_verified {
      raise CliError("One or more benchmark invariants failed")
    }
    return
  }
  if cmd == "demo" {
    let mat = @lap.make_metric_assignment_problem(6, dim=2, seed=opts.seed) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let jv = @lap.linear_sum_assignment(mat) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let km = @lap.hungarian_solve(mat) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let cert = @lap.verify_duality(mat, km) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let kb = @lap.murty_k_best(mat, 3) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println(
      "demo 6x6 metric assignment: jv_cost=\{jv.total_cost}, hungarian_cost=\{km.total_cost}, certified=\{cert.certified}, 2nd_best=\{kb[1].assignment.total_cost}, 3rd_best=\{kb[2].assignment.total_cost}",
    )
    if !opts.report_path.is_empty() {
      write_text_safe(
        opts.report_path,
        @lap.format_assignment_json(km, cert=Some(cert)),
      )
    }
    return
  }
  if cmd == "npy-roundtrip" {
    if opts.in_path.is_empty() || opts.out_path.is_empty() {
      raise CliError("npy-roundtrip requires --in and --out")
    }
    let mat = load_cost_auto(opts.in_path, opts.has_header)
    save_cost_auto(opts.out_path, mat, opts.fortran_order)
    println("npy-roundtrip: (\{mat.rows}x\{mat.cols}) -> \{opts.out_path}")
    return
  }
  if cmd == "lap" || cmd == "jv" || cmd == "hungarian" {
    if opts.in_path.is_empty() {
      raise CliError("\{cmd} requires --in <cost.npy|csv>")
    }
    let mat = load_cost_auto(opts.in_path, opts.has_header)
    let solver = if cmd == "hungarian" {
      @lap.LapSolver::KuhnMunkres
    } else if cmd == "jv" {
      @lap.LapSolver::JonkerVolgenant
    } else {
      parse_solver(opts.solver_name)
    }
    let res = @lap.linear_sum_assignment(mat, maximize=opts.maximize, solver~) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let cert : @lap.DualCertificate? = if res.u.length() == mat.rows &&
      res.v.length() == mat.cols {
      let c = @lap.verify_duality(mat, res) catch {
        e => raise CliError(@lap.format_error(e))
      }
      Some(c)
    } else {
      None
    }
    println(
      "\{cmd}: shape=(\{mat.rows}x\{mat.cols}) pairs=\{res.row_ind.length()} total_cost=\{res.total_cost}",
    )
    if !opts.out_path.is_empty() {
      save_assignment_pairs_csv(opts.out_path, res)
    }
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, @lap.format_assignment_json(res, cert~))
    }
    return
  }
  if cmd == "kbest" {
    if opts.in_path.is_empty() {
      raise CliError("kbest requires --in <cost.npy|csv>")
    }
    let mat = load_cost_auto(opts.in_path, opts.has_header)
    let results = @lap.murty_k_best(mat, opts.k, maximize=opts.maximize) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println("kbest: count=\{results.length()}")
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, @lap.format_kbest_json(results))
    }
    return
  }
  if cmd == "sparse" {
    if opts.in_path.is_empty() {
      raise CliError("sparse requires --in <bipartite.dimacs>")
    }
    let text = read_text_safe(opts.in_path)
    let g = @lap.parse_dimacs_bipartite(text, one_indexed=opts.one_indexed) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let res = if opts.mode_name == "cardinality" || opts.mode_name == "hk" {
      @lap.hopcroft_karp(g)
    } else {
      @lap.sparse_min_cost_assignment(g, maximize=opts.maximize) catch {
        e => raise CliError(@lap.format_error(e))
      }
    }
    println(
      "sparse (\{opts.mode_name}): cardinality=\{res.cardinality} total_weight=\{res.total_weight}",
    )
    if !opts.report_path.is_empty() {
      write_text_safe(
        opts.report_path,
        @lap.format_bipartite_matching_json(res),
      )
    }
    return
  }
  if cmd == "blossom" {
    if opts.in_path.is_empty() {
      raise CliError("blossom requires --in <graph.dimacs>")
    }
    let text = read_text_safe(opts.in_path)
    let (n, edges) = @lap.parse_dimacs_edges(text, one_indexed=opts.one_indexed) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let res = @lap.blossom_max_weight_matching(
      n,
      edges,
      max_cardinality=opts.max_cardinality,
    ) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println(
      "blossom: vertices=\{n} cardinality=\{res.cardinality} total_weight=\{res.total_weight}",
    )
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, @lap.format_general_matching_json(res))
    }
    return
  }
  if cmd == "flow" {
    if opts.in_path.is_empty() {
      raise CliError("flow requires --in <net.dimacs>")
    }
    let text = read_text_safe(opts.in_path)
    let (net, def_s, def_t) = @lap.parse_dimacs_flow(
      text,
      one_indexed=opts.one_indexed,
    ) catch {
      e => raise CliError(@lap.format_error(e))
    }
    let s = match opts.source {
      Some(v) => v
      None => def_s
    }
    let t = match opts.sink {
      Some(v) => v
      None => def_t
    }
    let res = @lap.min_cost_max_flow(net, s, t, flow_limit=opts.limit) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println(
      "flow: source=\{s} sink=\{t} total_flow=\{res.total_flow} total_cost=\{res.total_cost}",
    )
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, @lap.format_flow_json(res))
    }
    return
  }
  if cmd == "maxflow" || cmd == "mincut" {
    if opts.in_path.is_empty() {
      raise CliError("\{cmd} requires --in <net.dimacs|adj.csv>")
    }
    let text = read_text_safe(opts.in_path)
    let (net, def_s, def_t) = if ends_with_ci(opts.in_path, ".csv") {
      let mat = @lap.parse_cost_csv(text, has_header=opts.has_header) catch {
        e => raise CliError(@lap.format_error(e))
      }
      if mat.rows != mat.cols || mat.rows < 2 {
        raise CliError(
          "CSV capacity matrix for \{cmd} must be square with >= 2 vertices, got (\{mat.rows}x\{mat.cols})",
        )
      }
      let net = @lap.FlowNetwork::new(mat.rows) catch {
        e => raise CliError(@lap.format_error(e))
      }
      for r = 0; r < mat.rows; r = r + 1 {
        for c = 0; c < mat.cols; c = c + 1 {
          let cap = mat.get(r, c)
          if @lap.is_finite_f64(cap) && cap > 0.0 {
            net.add_edge(r, c, cap, 0.0) catch {
              e => raise CliError(@lap.format_error(e))
            }
          }
        }
      }
      (net, 0, mat.rows - 1)
    } else {
      @lap.parse_dimacs_flow(text, one_indexed=opts.one_indexed) catch {
        e => raise CliError(@lap.format_error(e))
      }
    }
    let s = match opts.source {
      Some(v) => v
      None => def_s
    }
    let t = match opts.sink {
      Some(v) => v
      None => def_t
    }
    let json_str = if cmd == "maxflow" {
      let res = @lap.dinic_max_flow(net, s, t) catch {
        e => raise CliError(@lap.format_error(e))
      }
      println("maxflow: source=\{s} sink=\{t} total_flow=\{res.total_flow}")
      @lap.format_flow_json(res)
    } else {
      let (mf, mask, cut_edges) = @lap.dinic_min_cut(net, s, t) catch {
        e => raise CliError(@lap.format_error(e))
      }
      println(
        "mincut: source=\{s} sink=\{t} max_flow=\{mf} cut_edges=\{cut_edges.length()}",
      )
      @lap.format_dinic_min_cut_json(s, t, mf, mask, cut_edges)
    }
    if !opts.out_path.is_empty() {
      write_text_safe(opts.out_path, json_str)
    }
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, json_str)
    }
    return
  }
  if cmd == "konig" {
    if opts.in_path.is_empty() {
      raise CliError("konig requires --in <bip.dimacs|mat.csv>")
    }
    let text = read_text_safe(opts.in_path)
    let g = if ends_with_ci(opts.in_path, ".csv") {
      let mat = @lap.parse_cost_csv(text, has_header=opts.has_header) catch {
        e => raise CliError(@lap.format_error(e))
      }
      let mut has_inf = false
      for v in mat.data {
        if !@lap.is_finite_f64(v) {
          has_inf = true
          break
        }
      }
      if has_inf {
        @lap.SparseBipartiteGraph::from_cost_matrix(mat) catch {
          e => raise CliError(@lap.format_error(e))
        }
      } else {
        let edges : Array[@lap.Edge] = []
        for r = 0; r < mat.rows; r = r + 1 {
          for c = 0; c < mat.cols; c = c + 1 {
            let w = mat.get(r, c)
            if w != 0.0 {
              edges.push(@lap.Edge::new(r, c, w))
            }
          }
        }
        @lap.SparseBipartiteGraph::from_edges(mat.rows, mat.cols, edges) catch {
          e => raise CliError(@lap.format_error(e))
        }
      }
    } else {
      @lap.parse_dimacs_bipartite(text, one_indexed=opts.one_indexed) catch {
        e => raise CliError(@lap.format_error(e))
      }
    }
    let res = @lap.bipartite_konig_cover(g) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println(
      "konig: cover_size=\{res.cover_size} independent_set_size=\{res.independent_set_size} matching_cardinality=\{res.matching_cardinality} verified=\{res.verified}",
    )
    let json_str = @lap.format_konig_cover_json(res)
    if !opts.out_path.is_empty() {
      write_text_safe(opts.out_path, json_str)
    }
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, json_str)
    }
    return
  }
  if cmd == "sinkhorn" || cmd == "emd" {
    let c_path = if !opts.cost_path.is_empty() {
      opts.cost_path
    } else {
      opts.in_path
    }
    if c_path.is_empty() || opts.a_path.is_empty() || opts.b_path.is_empty() {
      raise CliError(
        "\{cmd} requires --cost <c.npy|csv> --a <a.npy|csv> --b <b.npy|csv>",
      )
    }
    let cost = load_cost_auto(c_path, opts.has_header)
    let a = load_vector_auto(opts.a_path)
    let b = load_vector_auto(opts.b_path)
    if cmd == "sinkhorn" {
      let res = @lap.sinkhorn_knopp(
        a,
        b,
        cost,
        reg=opts.reg,
        max_iter=opts.max_iter,
        tol=opts.tol,
      ) catch {
        e => raise CliError(@lap.format_error(e))
      }
      println(
        "sinkhorn: transport_cost=\{res.transport_cost} marginal_error=\{res.marginal_error} converged=\{res.converged}",
      )
      if !opts.out_path.is_empty() {
        save_cost_auto(opts.out_path, res.plan, opts.fortran_order)
      }
      if !opts.report_path.is_empty() {
        write_text_safe(opts.report_path, @lap.format_sinkhorn_json(res))
      }
    } else {
      let res = @lap.earth_movers_distance(a, b, cost) catch {
        e => raise CliError(@lap.format_error(e))
      }
      println("emd: total_cost=\{res.total_cost} total_mass=\{res.total_mass}")
      if !opts.out_path.is_empty() {
        save_cost_auto(opts.out_path, res.plan, opts.fortran_order)
      }
      if !opts.report_path.is_empty() {
        write_text_safe(opts.report_path, @lap.format_emd_json(res))
      }
    }
    return
  }
  if cmd == "wasserstein1d" {
    if opts.u_path.is_empty() || opts.v_path.is_empty() {
      raise CliError("wasserstein1d requires --u <u.npy|csv> --v <v.npy|csv>")
    }
    let u = load_vector_auto(opts.u_path)
    let v = load_vector_auto(opts.v_path)
    let uw = if opts.uw_path.is_empty() {
      None
    } else {
      Some(load_vector_auto(opts.uw_path))
    }
    let vw = if opts.vw_path.is_empty() {
      None
    } else {
      Some(load_vector_auto(opts.vw_path))
    }
    let d = @lap.wasserstein_1d(u, v, u_weights=uw, v_weights=vw) catch {
      e => raise CliError(@lap.format_error(e))
    }
    println("wasserstein1d: distance=\{d}")
    if !opts.report_path.is_empty() {
      write_text_safe(opts.report_path, "{\"distance\": \{d}}\n")
    }
    return
  }
  raise CliError("Unknown command '\{cmd}'")
}

///|
fn one_line_error(err : Error) -> String {
  let raw = match err {
    @lap.LapError::InvalidShape(m) => "InvalidShape: \{m}"
    @lap.LapError::InvalidParameter(m) => "InvalidParameter: \{m}"
    @lap.LapError::Infeasible(m) => "Infeasible: \{m}"
    @lap.LapError::NumericalError(m) => "NumericalError: \{m}"
    @lap.LapError::IoError(m) => "IoError: \{m}"
    @lap.LapError::UnsupportedFormat(m) => "UnsupportedFormat: \{m}"
    CliError(m) => m
    Failure::Failure(m) => m
    _ => "\{err}"
  }
  let sb = StringBuilder()
  for ch in raw {
    if ch == '\n' || ch == '\r' {
      sb.write_char(' ')
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string().trim().to_owned()
}

///|
fn main {
  let args = @env.args()
  run_cli(args) catch {
    e => {
      println("Error: \{one_line_error(e)}")
      @env.exit(1)
    }
  }
}
