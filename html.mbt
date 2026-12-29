///|
/// Escapes `&`, `<`, `>`, `"`, and `'` for XSS-safe HTML5 text and attribute rendering.
pub fn html_escape(s : String) -> String {
  let sb = StringBuilder()
  for ch in s {
    if ch == '&' {
      sb.write_string("&amp;")
    } else if ch == '<' {
      sb.write_string("&lt;")
    } else if ch == '>' {
      sb.write_string("&gt;")
    } else if ch == '"' {
      sb.write_string("&quot;")
    } else if ch == '\'' {
      sb.write_string("&#39;")
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
/// Escapes JSON strings for safe inline `<script>` embedding (neutralizing `</script>`, `<`, `>`, `&`).
fn json_script_escape(s : String) -> String {
  let sb = StringBuilder()
  for ch in s {
    if ch == '"' {
      sb.write_string("\\\"")
    } else if ch == '\\' {
      sb.write_string("\\\\")
    } else if ch == '\n' {
      sb.write_string("\\n")
    } else if ch == '\r' {
      sb.write_string("\\r")
    } else if ch == '\t' {
      sb.write_string("\\t")
    } else if ch == '<' {
      sb.write_string("\\u003c")
    } else if ch == '>' {
      sb.write_string("\\u003e")
    } else if ch == '&' {
      sb.write_string("\\u0026")
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
fn html_num_or_null(x : Double) -> String {
  if is_finite_f64(x) {
    x.to_string()
  } else {
    "null"
  }
}

///|
fn html_cost_label(x : Double) -> String {
  if x == pos_inf() {
    "+Inf"
  } else if x == neg_inf() {
    "-Inf"
  } else if is_nan_f64(x) {
    "NaN"
  } else {
    round2(x).to_string()
  }
}

///|
fn build_assignment_explorer_json(
  cost : CostMatrix,
  res : AssignmentResult,
  title : String,
  resolved_cert : DualCertificate?,
) -> String {
  let mut finite_cnt = 0
  let mut forbidden_cnt = 0
  let mut min_v = pos_inf()
  let mut max_v = neg_inf()
  let mut sum_v = 0.0
  for v in cost.data {
    if is_finite_f64(v) {
      finite_cnt = finite_cnt + 1
      sum_v = sum_v + v
      if v < min_v {
        min_v = v
      }
      if v > max_v {
        max_v = v
      }
    } else {
      forbidden_cnt = forbidden_cnt + 1
    }
  }
  let mean_v = if finite_cnt > 0 { sum_v / finite_cnt.to_double() } else { 0.0 }
  let sb = StringBuilder()
  sb.write_string("{\n")
  sb.write_string("  \"title\": \"\{json_script_escape(title)}\",\n")
  sb.write_string("  \"rows\": \{cost.rows},\n")
  sb.write_string("  \"cols\": \{cost.cols},\n")
  sb.write_string("  \"maximize\": \{res.maximize},\n")
  sb.write_string("  \"total_cost\": \{html_num_or_null(res.total_cost)},\n")
  sb.write_string("  \"row_ind\": ")
  write_int_array_json(sb, res.row_ind)
  sb.write_string(",\n  \"col_ind\": ")
  write_int_array_json(sb, res.col_ind)
  sb.write_string(",\n  \"pairs\": [")
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    let r = res.row_ind[k]
    let c = res.col_ind[k]
    if k > 0 {
      sb.write_string(", ")
    }
    sb.write_string(
      "{\"row\": \{r}, \"col\": \{c}, \"cost\": \{html_num_or_null(cost.get(r, c))}}",
    )
  }
  sb.write_string("],\n  \"matrix\": [")
  for r = 0; r < cost.rows; r = r + 1 {
    if r > 0 {
      sb.write_string(", ")
    }
    sb.write_string("[")
    for c = 0; c < cost.cols; c = c + 1 {
      if c > 0 {
        sb.write_string(", ")
      }
      sb.write_string(html_num_or_null(cost.get(r, c)))
    }
    sb.write_string("]")
  }
  sb.write_string("],\n  \"matrix_labels\": [")
  for r = 0; r < cost.rows; r = r + 1 {
    if r > 0 {
      sb.write_string(", ")
    }
    sb.write_string("[")
    for c = 0; c < cost.cols; c = c + 1 {
      if c > 0 {
        sb.write_string(", ")
      }
      sb.write_string(
        "\"\{json_script_escape(html_cost_label(cost.get(r, c)))}\"",
      )
    }
    sb.write_string("]")
  }
  sb.write_string("],\n  \"u\": ")
  write_double_array_json(sb, res.u)
  sb.write_string(",\n  \"v\": ")
  write_double_array_json(sb, res.v)
  let min_str = if finite_cnt > 0 { html_num_or_null(min_v) } else { "null" }
  let max_str = if finite_cnt > 0 { html_num_or_null(max_v) } else { "null" }
  sb.write_string(",\n  \"telemetry\": {\n")
  sb.write_string(
    "    \"primal_objective\": \{html_num_or_null(res.total_cost)},\n",
  )
  sb.write_string("    \"finite_edges\": \{finite_cnt},\n")
  sb.write_string("    \"forbidden_edges\": \{forbidden_cnt},\n")
  sb.write_string("    \"min_finite_cost\": \{min_str},\n")
  sb.write_string("    \"max_finite_cost\": \{max_str},\n")
  sb.write_string("    \"mean_finite_cost\": \{html_num_or_null(mean_v)},\n")
  match resolved_cert {
    Some(c) => {
      sb.write_string("    \"duals_available\": true,\n")
      sb.write_string("    \"certified\": \{c.certified},\n")
      sb.write_string(
        "    \"dual_objective\": \{html_num_or_null(c.dual_objective)},\n",
      )
      sb.write_string(
        "    \"duality_gap\": \{html_num_or_null(c.duality_gap)},\n",
      )
      sb.write_string(
        "    \"max_dual_violation\": \{html_num_or_null(c.max_dual_violation)},\n",
      )
      sb.write_string(
        "    \"max_complementary_gap\": \{html_num_or_null(c.max_complementary_gap)}\n",
      )
    }
    None => {
      sb.write_string("    \"duals_available\": false,\n")
      sb.write_string("    \"certified\": false,\n")
      sb.write_string("    \"dual_objective\": null,\n")
      sb.write_string("    \"duality_gap\": null,\n")
      sb.write_string("    \"max_dual_violation\": null,\n")
      sb.write_string("    \"max_complementary_gap\": null\n")
    }
  }
  sb.write_string("  }\n}")
  sb.to_string()
}

///|
fn write_explorer_css(sb : StringBuilder) -> Unit {
  sb.write_string(
    "<style>\n:root{--bg:#0f172a;--panel:#111c34;--card:#172542;--border:#293a5f;--ink:#e2e8f0;--muted:#94a3b8;--accent:#38bdf8;--opt:#f59e0b;--ok:#10b981;--warn:#ef4444;}\n",
  )
  sb.write_string(
    "*{box-sizing:border-box;}body{margin:0;padding:24px;font-family:ui-sans-serif,system-ui,-apple-system,Segoe UI,Roboto,sans-serif;background:radial-gradient(circle at top right,#1e293b,var(--bg));color:var(--ink);line-height:1.45;}\n",
  )
  sb.write_string(
    ".wrap{max-width:1320px;margin:0 auto;display:flex;flex-direction:column;gap:18px;}\n",
  )
  sb.write_string(
    ".header{display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:14px;background:var(--panel);border:1px solid var(--border);border-radius:14px;padding:18px 22px;}\n",
  )
  sb.write_string(
    ".header h1{margin:0;font-size:1.35rem;letter-spacing:-0.01em;}.sub{color:var(--muted);font-size:0.86rem;margin-top:4px;}\n",
  )
  sb.write_string(
    ".controls{display:flex;flex-wrap:wrap;gap:10px;align-items:center;}\n",
  )
  sb.write_string(
    ".btn{appearance:none;border:1px solid var(--border);background:var(--card);color:var(--ink);padding:8px 14px;border-radius:9px;font-size:0.85rem;font-weight:600;cursor:pointer;transition:all .15s ease;}\n",
  )
  sb.write_string(
    ".btn:hover{border-color:var(--accent);color:#fff;}.btn.active{background:rgba(245,158,11,.18);border-color:var(--opt);color:#fde68a;}\n",
  )
  sb.write_string(
    ".kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:12px;}\n",
  )
  sb.write_string(
    ".kpi{background:var(--panel);border:1px solid var(--border);border-radius:12px;padding:14px 16px;}\n",
  )
  sb.write_string(
    ".kpi-label{font-size:0.75rem;text-transform:uppercase;letter-spacing:0.06em;color:var(--muted);}\n",
  )
  sb.write_string(
    ".kpi-val{font-size:1.25rem;font-weight:700;margin-top:4px;font-variant-numeric:tabular-nums;}\n",
  )
  sb.write_string(
    ".badge{display:inline-block;padding:2px 8px;border-radius:999px;font-size:0.75rem;font-weight:700;}\n",
  )
  sb.write_string(
    ".badge-ok{background:rgba(16,185,129,.18);color:#6ee7b7;border:1px solid rgba(16,185,129,.45);}\n",
  )
  sb.write_string(
    ".badge-na{background:rgba(148,163,184,.16);color:#cbd5e1;border:1px solid rgba(148,163,184,.35);}\n",
  )
  sb.write_string(
    ".grid-main{display:grid;grid-template-columns:minmax(360px,1.25fr) minmax(320px,1fr);gap:16px;align-items:start;}\n",
  )
  sb.write_string(
    "@media(max-width:960px){.grid-main{grid-template-columns:1fr;}}\n",
  )
  sb.write_string(
    ".panel{background:var(--panel);border:1px solid var(--border);border-radius:14px;padding:16px;overflow:auto;}\n",
  )
  sb.write_string(
    ".panel h2{margin:0 0 10px 0;font-size:1rem;color:#f8fafc;display:flex;justify-content:space-between;align-items:center;}\n",
  )
  sb.write_string(
    "table.heatmap{border-collapse:separate;border-spacing:4px;margin:4px 0;}\n",
  )
  sb.write_string(
    "table.heatmap th{font-size:0.76rem;color:var(--muted);font-family:ui-monospace,monospace;padding:4px 6px;font-weight:600;}\n",
  )
  sb.write_string(
    "td.cell{min-width:54px;height:42px;text-align:center;border-radius:7px;font-family:ui-monospace,monospace;font-size:0.8rem;border:1px solid rgba(148,163,184,.25);cursor:pointer;transition:transform .1s ease,box-shadow .1s ease;padding:2px 6px;user-select:none;}\n",
  )
  sb.write_string(
    "td.cell:hover,td.cell.hovered{transform:scale(1.05);box-shadow:0 0 0 2px var(--accent);z-index:2;position:relative;}\n",
  )
  sb.write_string(
    "td.cell.forbidden{background:repeating-linear-gradient(45deg,#1e293b,#1e293b 5px,#0f172a 5px,#0f172a 10px);color:#64748b;}\n",
  )
  sb.write_string(
    "body.show-optimal td.cell.assigned{box-shadow:inset 0 0 0 2.5px var(--opt),0 0 12px rgba(245,158,11,.32);font-weight:800;}\n",
  )
  sb.write_string(
    ".inspector{background:var(--card);border:1px solid var(--border);border-radius:11px;padding:12px 14px;margin-top:12px;font-size:0.86rem;display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:8px;}\n",
  )
  sb.write_string(
    ".insp-item span{display:block;font-size:0.72rem;color:var(--muted);text-transform:uppercase;}.insp-item strong{font-family:ui-monospace,monospace;font-size:0.9rem;}\n",
  )
  sb.write_string(
    "#bipartite-svg{width:100%;min-height:360px;display:block;background:#0b1325;border-radius:10px;border:1px solid var(--border);}\n",
  )
  sb.write_string(
    ".bip-edge{stroke:#64748b;stroke-opacity:0.28;stroke-width:1.3;transition:all .15s ease;}\n",
  )
  sb.write_string(
    "body.show-optimal .bip-edge.assigned{stroke:var(--opt);stroke-opacity:0.95;stroke-width:3.4;}\n",
  )
  sb.write_string(
    ".bip-edge.hovered{stroke:var(--accent)!important;stroke-opacity:1!important;stroke-width:4!important;}\n",
  )
  sb.write_string(
    ".pairs-table{width:100%;border-collapse:collapse;font-size:0.84rem;font-family:ui-monospace,monospace;}\n",
  )
  sb.write_string(
    ".pairs-table th,.pairs-table td{padding:7px 10px;border-bottom:1px solid var(--border);text-align:left;}\n",
  )
  sb.write_string(
    ".pairs-table th{color:var(--muted);font-weight:600;}</style>\n",
  )
}

///|
fn write_explorer_script(sb : StringBuilder) -> Unit {
  sb.write_string("<script>\n(function(){\n")
  sb.write_string(
    "const raw=document.getElementById('lap-explorer-data').textContent;\n",
  )
  sb.write_string("const DATA=JSON.parse(raw);\n")
  sb.write_string("const cells=document.querySelectorAll('td.cell');\n")
  sb.write_string("const edges=document.querySelectorAll('.bip-edge');\n")
  sb.write_string("const btnOpt=document.getElementById('toggle-optimal');\n")
  sb.write_string("const btnRed=document.getElementById('toggle-reduced');\n")
  sb.write_string("let showReduced=false;\n")
  sb.write_string(
    "function fmt(v){if(v===null||v===undefined)return '+Inf';return Number(v.toFixed(4)).toString();}\n",
  )
  sb.write_string(
    "function updateCellLabels(){cells.forEach(td=>{const r=+td.dataset.row,c=+td.dataset.col;const val=DATA.matrix[r][c];if(showReduced&&DATA.telemetry.duals_available&&val!==null){const rc=val-DATA.u[r]-DATA.v[c];td.textContent=fmt(rc);}else{td.textContent=DATA.matrix_labels[r][c];}});}\n",
  )
  sb.write_string(
    "function inspect(r,c){const val=DATA.matrix[r][c];const isOpt=cells[r*DATA.cols+c].dataset.assigned==='1';const u=DATA.u.length>r?DATA.u[r]:null;const v=DATA.v.length>c?DATA.v[c]:null;const rc=(val!==null&&u!==null&&v!==null)?(val-u-v):null;\n",
  )
  sb.write_string(
    "document.getElementById('insp-pos').textContent='(' + r + ', ' + c + ')';\n",
  )
  sb.write_string(
    "document.getElementById('insp-cost').textContent=DATA.matrix_labels[r][c];\n",
  )
  sb.write_string(
    "document.getElementById('insp-status').textContent=isOpt?'Optimal Match':'Non-selected';\n",
  )
  sb.write_string(
    "document.getElementById('insp-duals').textContent=(u!==null&&v!==null)?(fmt(u)+' / '+fmt(v)):'N/A';\n",
  )
  sb.write_string(
    "document.getElementById('insp-rc').textContent=(rc!==null)?fmt(rc):'N/A';\n",
  )
  sb.write_string(
    "cells.forEach(el=>el.classList.toggle('hovered',+el.dataset.row===r&&+el.dataset.col===c));\n",
  )
  sb.write_string(
    "edges.forEach(el=>el.classList.toggle('hovered',+el.dataset.row===r&&+el.dataset.col===c));\n",
  )
  sb.write_string("}\n")
  sb.write_string(
    "cells.forEach(td=>{td.addEventListener('mouseenter',()=>inspect(+td.dataset.row,+td.dataset.col));td.addEventListener('click',()=>inspect(+td.dataset.row,+td.dataset.col));});\n",
  )
  sb.write_string(
    "edges.forEach(el=>{el.addEventListener('mouseenter',()=>inspect(+el.dataset.row,+el.dataset.col));el.addEventListener('click',()=>inspect(+el.dataset.row,+el.dataset.col));});\n",
  )
  sb.write_string(
    "btnOpt.addEventListener('click',()=>{const on=document.body.classList.toggle('show-optimal');btnOpt.classList.toggle('active',on);btnOpt.setAttribute('aria-pressed',on?'true':'false');});\n",
  )
  sb.write_string(
    "if(btnRed){btnRed.addEventListener('click',()=>{if(!DATA.telemetry.duals_available)return;showReduced=!showReduced;btnRed.classList.toggle('active',showReduced);btnRed.setAttribute('aria-pressed',showReduced?'true':'false');updateCellLabels();});}\n",
  )
  sb.write_string(
    "if(DATA.pairs.length>0){inspect(DATA.pairs[0].row,DATA.pairs[0].col);}\n",
  )
  sb.write_string("})();\n</script>\n")
}

///|
fn explorer_cell_bg(t : Double) -> String {
  let cl = if t < 0.0 { 0.0 } else if t > 1.0 { 1.0 } else { t }
  // Deep slate-teal to bright cyan gradient suited for dark explorer theme.
  let r = (22.0 + cl * 18.0).to_int()
  let g = (48.0 + cl * 102.0).to_int()
  let b = (82.0 + cl * 124.0).to_int()
  "rgb(\{r},\{g},\{b})"
}

///|
/// Exports a zero-dependency interactive HTML5 Assignment Matrix & Bipartite Matching Explorer.
///
/// Embeds the full cost matrix, assigned/matched pairs, optimal total cost, and
/// primal-dual optimality telemetry (`duality_gap`, `max_dual_violation`, `max_complementary_gap`),
/// and renders an interactive cost heatmap paired with a bipartite chord/link SVG view,
/// hover cell inspection, and optimal-path highlight toggle. All user-provided strings
/// are escaped via `html_escape` / JSON script escaping to prevent XSS.
pub fn export_assignment_html(
  cost : CostMatrix,
  res : AssignmentResult,
  title~ : String = "moonbit-lap Assignment & Bipartite Explorer",
  cert~ : DualCertificate? = None,
) -> String raise LapError {
  verify_assignment_valid(cost, res)
  let resolved_cert : DualCertificate? = match cert {
    Some(c) => Some(c)
    None =>
      if res.u.length() == cost.rows && res.v.length() == cost.cols {
        let c = verify_duality(cost, res)
        Some(c)
      } else {
        None
      }
  }
  let selected = Array::make(cost.rows * cost.cols, false)
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    selected[res.row_ind[k] * cost.cols + res.col_ind[k]] = true
  }
  let mut min_v = pos_inf()
  let mut max_v = neg_inf()
  for v in cost.data {
    if is_finite_f64(v) {
      if v < min_v {
        min_v = v
      }
      if v > max_v {
        max_v = v
      }
    }
  }
  let span = if max_v > min_v { max_v - min_v } else { 1.0 }
  let safe_title = html_escape(title)
  let json_payload = build_assignment_explorer_json(
    cost, res, title, resolved_cert,
  )
  let mode_str = if res.maximize { "Maximize" } else { "Minimize" }
  let sb = StringBuilder()
  sb.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  sb.write_string("<meta charset=\"utf-8\">\n")
  sb.write_string(
    "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n",
  )
  sb.write_string("<title>\{safe_title}</title>\n")
  write_explorer_css(sb)
  sb.write_string("</head>\n<body class=\"show-optimal\">\n")
  sb.write_string("<div class=\"wrap\">\n")
  // Header + controls
  sb.write_string("<header class=\"header\">\n<div>\n")
  sb.write_string("<h1>\{safe_title}</h1>\n")
  sb.write_string(
    "<div class=\"sub\">Interactive Assignment Matrix Heatmap &amp; Bipartite Link Explorer &middot; moonbit-lap v\{library_version()}</div>\n",
  )
  sb.write_string("</div>\n<div class=\"controls\">\n")
  sb.write_string(
    "<button id=\"toggle-optimal\" class=\"btn active\" type=\"button\" aria-pressed=\"true\">Toggle Optimal Path</button>\n",
  )
  let duals_ok = match resolved_cert {
    Some(_) => true
    None => false
  }
  if duals_ok {
    sb.write_string(
      "<button id=\"toggle-reduced\" class=\"btn\" type=\"button\" aria-pressed=\"false\">Reduced Costs (c - u - v)</button>\n",
    )
  }
  sb.write_string("</div>\n</header>\n")
  // Telemetry KPIs
  sb.write_string("<section class=\"kpis\">\n")
  sb.write_string(
    "<div class=\"kpi\"><div class=\"kpi-label\">Optimal Total Cost</div><div class=\"kpi-val\" id=\"kpi-total-cost\">\{round2(res.total_cost)}</div></div>\n",
  )
  sb.write_string(
    "<div class=\"kpi\"><div class=\"kpi-label\">Shape &amp; Mode</div><div class=\"kpi-val\">\{cost.rows}&times;\{cost.cols} &middot; \{mode_str}</div></div>\n",
  )
  sb.write_string(
    "<div class=\"kpi\"><div class=\"kpi-label\">Matched Pairs</div><div class=\"kpi-val\">\{res.row_ind.length()}</div></div>\n",
  )
  match resolved_cert {
    Some(c) => {
      let badge = if c.certified {
        "<span class=\"badge badge-ok\">CERTIFIED</span>"
      } else {
        "<span class=\"badge badge-na\">UNVERIFIED</span>"
      }
      sb.write_string(
        "<div class=\"kpi\"><div class=\"kpi-label\">Duality Gap &amp; Status</div><div class=\"kpi-val\">\{c.duality_gap} \{badge}</div></div>\n",
      )
    }
    None =>
      sb.write_string(
        "<div class=\"kpi\"><div class=\"kpi-label\">Duality Telemetry</div><div class=\"kpi-val\"><span class=\"badge badge-na\">Primal Only</span></div></div>\n",
      )
  }
  sb.write_string("</section>\n")
  // Main 2-column grid: Heatmap + Bipartite SVG
  sb.write_string("<div class=\"grid-main\">\n")
  // Left: Heatmap + Cell Inspector
  sb.write_string("<section class=\"panel\">\n")
  sb.write_string(
    "<h2><span>Cost Matrix Heatmap</span><span class=\"sub\">Hover or click any cell</span></h2>\n",
  )
  sb.write_string(
    "<table class=\"heatmap\" id=\"heatmap-grid\">\n<thead><tr><th></th>",
  )
  for c = 0; c < cost.cols; c = c + 1 {
    sb.write_string("<th>C\{c}</th>")
  }
  sb.write_string("</tr></thead>\n<tbody>\n")
  for r = 0; r < cost.rows; r = r + 1 {
    sb.write_string("<tr><th>R\{r}</th>")
    for c = 0; c < cost.cols; c = c + 1 {
      let val = cost.get(r, c)
      let is_sel = selected[r * cost.cols + c]
      let fin = is_finite_f64(val)
      let mut cls = "cell"
      if is_sel {
        cls = cls + " assigned"
      }
      if !fin {
        cls = cls + " forbidden"
      }
      let style_attr = if fin {
        let bg = explorer_cell_bg((val - min_v) / span)
        " style=\"background:\{bg};color:#f8fafc;\""
      } else {
        ""
      }
      let asg_flag = if is_sel { "1" } else { "0" }
      sb.write_string(
        "<td class=\"\{cls}\" data-row=\"\{r}\" data-col=\"\{c}\" data-assigned=\"\{asg_flag}\"\{style_attr}>\{html_escape(html_cost_label(val))}</td>",
      )
    }
    sb.write_string("</tr>\n")
  }
  sb.write_string("</tbody></table>\n")
  sb.write_string("<div class=\"inspector\" id=\"cell-inspector\">\n")
  sb.write_string(
    "<div class=\"insp-item\"><span>Cell</span><strong id=\"insp-pos\">-</strong></div>\n",
  )
  sb.write_string(
    "<div class=\"insp-item\"><span>Cost</span><strong id=\"insp-cost\">-</strong></div>\n",
  )
  sb.write_string(
    "<div class=\"insp-item\"><span>Status</span><strong id=\"insp-status\">-</strong></div>\n",
  )
  sb.write_string(
    "<div class=\"insp-item\"><span>Duals (u / v)</span><strong id=\"insp-duals\">-</strong></div>\n",
  )
  sb.write_string(
    "<div class=\"insp-item\"><span>Reduced Cost</span><strong id=\"insp-rc\">-</strong></div>\n",
  )
  sb.write_string("</div>\n</section>\n")
  // Right: Bipartite Chord/Link SVG View
  sb.write_string("<section class=\"panel\">\n")
  sb.write_string(
    "<h2><span>Bipartite Matching View</span><span class=\"sub\">Rows &harr; Columns</span></h2>\n",
  )
  let max_dim = if cost.rows > cost.cols { cost.rows } else { cost.cols }
  let svg_h = if max_dim * 42 + 60 > 360 { max_dim * 42 + 60 } else { 360 }
  let svg_w = 540
  let lx = 95.0
  let rx = 445.0
  let top = 36.0
  let usable = svg_h.to_double() - 72.0
  fn node_y(idx : Int32, total : Int32) -> Double {
    if total <= 1 {
      top + usable * 0.5
    } else {
      top + idx.to_double() * usable / (total - 1).to_double()
    }
  }

  sb.write_string(
    "<svg id=\"bipartite-svg\" viewBox=\"0 0 \{svg_w} \{svg_h}\" xmlns=\"http://www.w3.org/2000/svg\">\n",
  )
  // Draw non-assigned finite edges first (limit dense clutter if huge, always draw all for <= 30x30)
  for r = 0; r < cost.rows; r = r + 1 {
    let yr = node_y(r, cost.rows)
    for c = 0; c < cost.cols; c = c + 1 {
      let val = cost.get(r, c)
      if is_finite_f64(val) && !selected[r * cost.cols + c] {
        if cost.rows * cost.cols <= 400 {
          let yc = node_y(c, cost.cols)
          let mx = (lx + rx) * 0.5
          sb.write_string(
            "<path class=\"bip-edge\" data-row=\"\{r}\" data-col=\"\{c}\" d=\"M \{round2(lx)} \{round2(yr)} C \{round2(mx)} \{round2(yr)}, \{round2(mx)} \{round2(yc)}, \{round2(rx)} \{round2(yc)}\" fill=\"none\"/>\n",
          )
        }
      }
    }
  }
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    let r = res.row_ind[k]
    let c = res.col_ind[k]
    let yr = node_y(r, cost.rows)
    let yc = node_y(c, cost.cols)
    let mx = (lx + rx) * 0.5
    sb.write_string(
      "<path class=\"bip-edge assigned\" data-row=\"\{r}\" data-col=\"\{c}\" d=\"M \{round2(lx)} \{round2(yr)} C \{round2(mx)} \{round2(yr)}, \{round2(mx)} \{round2(yc)}, \{round2(rx)} \{round2(yc)}\" fill=\"none\"/>\n",
    )
  }
  let matched_r = Array::make(cost.rows, false)
  let matched_c = Array::make(cost.cols, false)
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    matched_r[res.row_ind[k]] = true
    matched_c[res.col_ind[k]] = true
  }
  for r = 0; r < cost.rows; r = r + 1 {
    let yr = node_y(r, cost.rows)
    let fill = if matched_r[r] { "#38bdf8" } else { "#475569" }
    sb.write_string(
      "<circle cx=\"\{round2(lx)}\" cy=\"\{round2(yr)}\" r=\"13\" fill=\"\{fill}\" stroke=\"#0f172a\" stroke-width=\"1.5\"/>\n",
    )
    sb.write_string(
      "<text x=\"\{round2(lx - 22.0)}\" y=\"\{round2(yr + 4.0)}\" text-anchor=\"end\" font-family=\"monospace\" font-size=\"12\" fill=\"#cbd5e1\">R\{r}</text>\n",
    )
  }
  for c = 0; c < cost.cols; c = c + 1 {
    let yc = node_y(c, cost.cols)
    let fill = if matched_c[c] { "#10b981" } else { "#475569" }
    sb.write_string(
      "<circle cx=\"\{round2(rx)}\" cy=\"\{round2(yc)}\" r=\"13\" fill=\"\{fill}\" stroke=\"#0f172a\" stroke-width=\"1.5\"/>\n",
    )
    sb.write_string(
      "<text x=\"\{round2(rx + 22.0)}\" y=\"\{round2(yc + 4.0)}\" text-anchor=\"start\" font-family=\"monospace\" font-size=\"12\" fill=\"#cbd5e1\">C\{c}</text>\n",
    )
  }
  sb.write_string("</svg>\n</section>\n</div>\n")
  // Optimal pairs table
  sb.write_string("<section class=\"panel\">\n")
  sb.write_string(
    "<h2><span>Optimal Assignment Pairs</span><span class=\"sub\">\{res.row_ind.length()} pairs</span></h2>\n",
  )
  sb.write_string(
    "<table class=\"pairs-table\"><thead><tr><th>Row</th><th>Column</th><th>Cost</th><th>Dual u[r]</th><th>Dual v[c]</th><th>Reduced Cost</th></tr></thead><tbody>\n",
  )
  for k = 0; k < res.row_ind.length(); k = k + 1 {
    let r = res.row_ind[k]
    let c = res.col_ind[k]
    let w = cost.get(r, c)
    let u_s = if res.u.length() > r { res.u[r].to_string() } else { "N/A" }
    let v_s = if res.v.length() > c { res.v[c].to_string() } else { "N/A" }
    let rc_s = if res.u.length() > r && res.v.length() > c {
      round2(w - res.u[r] - res.v[c]).to_string()
    } else {
      "N/A"
    }
    sb.write_string(
      "<tr><td>R\{r}</td><td>C\{c}</td><td>\{w}</td><td>\{u_s}</td><td>\{v_s}</td><td>\{rc_s}</td></tr>\n",
    )
  }
  sb.write_string("</tbody></table>\n</section>\n")
  sb.write_string("</div>\n")
  sb.write_string(
    "<script id=\"lap-explorer-data\" type=\"application/json\">\n\{json_payload}\n</script>\n",
  )
  write_explorer_script(sb)
  sb.write_string("</body>\n</html>\n")
  sb.to_string()
}
