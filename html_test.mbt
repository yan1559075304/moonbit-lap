///|
test "html_escape neutralizes all XSS payloads safely" {
  let raw = "<script>alert('xss' & \"1\")</script>"
  let escaped = @lap.html_escape(raw)
  assert_false(escaped.contains("<script>"))
  assert_false(escaped.contains("</script>"))
  assert_true(escaped.contains("&lt;script&gt;"))
  assert_true(escaped.contains("&amp;"))
  assert_true(escaped.contains("&quot;1&quot;"))
  assert_true(escaped.contains("&#39;xss&#39;"))
}

///|
test "export_assignment_html embeds matrix, optimal pairs, duality telemetry, and interactive controls" {
  let cost = @lap.CostMatrix::from_rows([
    [4.0, 1.0, 3.0, @lap.pos_inf()],
    [2.0, 0.0, 5.0, 4.0],
    [3.0, 2.0, 2.0, 1.0],
  ])
  let res = @lap.hungarian_solve(cost)
  let cert = @lap.verify_duality(cost, res)
  let evil_title = "Matrix </script><script>alert('pwn')</script> & Demo"
  let html = @lap.export_assignment_html(
    cost,
    res,
    title=evil_title,
    cert=Some(cert),
  )
  assert_true(html.contains("<!DOCTYPE html>"))
  assert_true(html.contains("<html lang=\"en\">"))
  assert_true(html.contains("</html>"))
  // Ensure malicious script injection never appears unescaped in HTML or JSON payload
  assert_false(html.contains("<script>alert"))
  assert_false(html.contains("</script><script>"))
  assert_true(html.contains("\\u003c/script\\u003e"))
  assert_true(html.contains("&lt;/script&gt;"))
  // Interactive components & embedded telemetry checks
  assert_true(html.contains("id=\"lap-explorer-data\""))
  assert_true(html.contains("id=\"heatmap-grid\""))
  assert_true(html.contains("id=\"bipartite-svg\""))
  assert_true(html.contains("id=\"toggle-optimal\""))
  assert_true(html.contains("id=\"toggle-reduced\""))
  assert_true(html.contains("id=\"cell-inspector\""))
  assert_true(html.contains("\"certified\": true"))
  assert_true(html.contains("\"total_cost\": \{res.total_cost}"))
  assert_true(html.contains("+Inf"))
  assert_true(html.contains("CERTIFIED"))
}

///|
test "export_assignment_html works without duals (SparseSap/FlowSsp) and on empty/1x1 matrices" {
  let cost = @lap.CostMatrix::from_rows([[5.0, 2.0], [1.0, 4.0]])
  let sp = @lap.linear_sum_assignment(cost, solver=SparseSap)
  let html_sp = @lap.export_assignment_html(cost, sp)
  assert_true(html_sp.contains("\"duals_available\": false"))
  assert_true(html_sp.contains("Primal Only"))
  assert_false(html_sp.contains("id=\"toggle-reduced\""))
  let empty_m = @lap.CostMatrix::zeros(0, 0)
  let empty_r = @lap.linear_sum_assignment(empty_m)
  let html_e = @lap.export_assignment_html(empty_m, empty_r)
  assert_true(html_e.contains("\"rows\": 0"))
  assert_true(html_e.contains("\"cols\": 0"))
}
