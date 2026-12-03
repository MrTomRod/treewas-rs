//! Rough timing of the null simulation (run with
//! `cargo test --release -p treewas --test simulate_bench -- --ignored --nocapture`).

use std::time::Instant;
use treewas::newick;
use treewas::rng::RRng;
use treewas::simulate::{NSubs, NullSimulation, SimOptions};

/// Random binary tree by repeated random joining (Newick string).
fn random_newick(n: usize, seed: i32) -> String {
    let mut rng = RRng::new(seed);
    let mut pool: Vec<String> = (0..n)
        .map(|i| format!("t{i}:{:.6}", 0.01 + rng.unif_rand()))
        .collect();
    loop {
        let a = pool.swap_remove((rng.unif_rand() * pool.len() as f64) as usize);
        let b = pool.swap_remove((rng.unif_rand() * pool.len() as f64) as usize);
        if pool.is_empty() {
            return format!("({a},{b});");
        }
        pool.push(format!("({a},{b}):{:.6}", 0.01 + rng.unif_rand() * 0.5));
    }
}

#[test]
#[ignore]
fn bench_1000_tips_1e6_loci() {
    let nw = random_newick(1000, 1);
    let tree = newick::parse(&nw).unwrap();
    let n_snps = 1_000_000;
    let ns = NSubs::from_counts(vec![700.0, 200.0, 70.0, 20.0, 8.0, 2.0]);
    let t = Instant::now();
    let sim = NullSimulation::plan(&tree, n_snps, &ns, Some(1), &SimOptions::default()).unwrap();
    let plan = t.elapsed();
    let t = Instant::now();
    let m = sim.to_matrix(None).unwrap();
    let expand = t.elapsed();
    eprintln!(
        "tips={} edges={} loci={} | plan {:.2?} (redraw iterations {}) | to_matrix {:.2?} | cells {}",
        sim.n_tips(),
        sim.n_edges(),
        n_snps,
        plan,
        sim.redraws().len(),
        expand,
        m.as_slice().len()
    );
}
