///|
test "Benchmark generators and full verified suite pass deterministically" {
  let r1 = @lap.run_benchmark_suite(seed=12345UL)
  let r2 = @lap.run_benchmark_suite(seed=12345UL)
  assert_true(r1.all_verified)
  assert_eq(r1.cases.length(), 8)
  assert_eq(r1, r2)
  let json = @lap.format_benchmark_json(r1)
  assert_true(json.contains("\"all_verified\": true"))
  assert_true(json.contains("\"jv_square_100x100\""))
  assert_true(json.contains("\"blossom_general_50v\""))
  let txt = @lap.format_benchmark_text(r1)
  assert_true(txt.contains("[PASS]"))
}
