///|
fn main {
  try {
    let cost = @lap.CostMatrix::from_rows([
      [4.0, 1.0, 3.0, 9.0],
      [2.0, 0.0, 5.0, 4.0],
      [3.0, 2.0, 2.0, 1.0],
    ])
    let res = @lap.linear_sum_assignment(cost)
    let cert = @lap.verify_duality(cost, res)
    if !cert.certified {
      abort("Expected certified optimal assignment")
    }
    let kbest = @lap.murty_k_best(cost, 3)
    let a = [0.5, 0.5]
    let b = [0.4, 0.6]
    let ot_c = @lap.CostMatrix::from_rows([[0.0, 2.0], [2.0, 0.0]])
    let emd = @lap.earth_movers_distance(a, b, ot_c)
    let net = @lap.FlowNetwork::new(3)
    net.add_edge(0, 1, 1.0e15, 0.0)
    net.add_edge(1, 2, 5.0, 0.0)
    let mf = @lap.dinic_max_flow(net, 0, 2)
    println(
      "PUBLIC_CONSUMER_OK lap=\{res.total_cost} certified=\{cert.certified} kbest=\{kbest.length()} emd=\{emd.total_cost} dinic=\{mf.total_flow}",
    )
  } catch {
    e => abort("Public consumer error: " + @lap.format_error(e))
  }
}
