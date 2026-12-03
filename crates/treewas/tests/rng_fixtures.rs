//! Bit-exact comparison of `RRng` with R 4.5 (`validation/gen_rng_fixtures.R`).

use serde_json::Value;
use treewas::rng::{Poisson, RRng};

fn load() -> Value {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/rng/cases.json");
    serde_json::from_str(&std::fs::read_to_string(path).expect("fixture")).expect("json")
}

fn as_vec<T>(v: &Value, f: impl Fn(&Value) -> T) -> Vec<T> {
    match v.as_array() {
        Some(a) => a.iter().map(f).collect(),
        None => vec![f(v)], // jsonlite unboxes length-1 vectors
    }
}

fn dbls(v: &Value) -> Vec<f64> {
    as_vec(v, |x| x.as_str().unwrap().parse::<f64>().unwrap())
}
fn ints(v: &Value) -> Vec<usize> {
    as_vec(v, |x| x.as_u64().unwrap() as usize)
}

#[test]
fn streams_match_r() {
    let fx = load();
    let mut n_ops = 0;
    for case in fx["cases"].as_array().unwrap() {
        let seed = case["seed"].as_i64().unwrap() as i32;
        let mut rng = RRng::new(seed);
        for (k, op) in case["ops"].as_array().unwrap().iter().enumerate() {
            let name = op["op"].as_str().unwrap();
            let ctx = format!("seed {seed} op #{k} {name}");
            n_ops += 1;
            match name {
                "runif" => {
                    let n = op["n"].as_u64().unwrap() as usize;
                    let got = rng.runif(n);
                    let want = dbls(&op["dbl"]);
                    assert_eq!(got.len(), want.len());
                    for (a, b) in got.iter().zip(&want) {
                        assert_eq!(a.to_bits(), b.to_bits(), "{ctx}");
                    }
                }
                "rnorm" => {
                    let want = dbls(&op["dbl"]);
                    for w in want {
                        assert_eq!(rng.norm_rand().to_bits(), w.to_bits(), "{ctx}");
                    }
                }
                "rexp" => {
                    let want = dbls(&op["dbl"]);
                    for w in want {
                        assert_eq!(rng.exp_rand().to_bits(), w.to_bits(), "{ctx}");
                    }
                }
                "sample_int" => {
                    let n = op["n"].as_f64().unwrap() as usize;
                    let kk = op["k"].as_f64().unwrap() as usize;
                    let got: Vec<usize> = rng
                        .sample_int(n, kk)
                        .unwrap()
                        .iter()
                        .map(|x| x + 1)
                        .collect();
                    assert_eq!(got, ints(&op["int"]), "{ctx}");
                }
                "sample_int_replace" => {
                    let n = op["n"].as_f64().unwrap() as usize;
                    let kk = op["k"].as_f64().unwrap() as usize;
                    let got: Vec<usize> = rng
                        .sample_int_replace(n, kk)
                        .unwrap()
                        .iter()
                        .map(|x| x + 1)
                        .collect();
                    assert_eq!(got, ints(&op["int"]), "{ctx}");
                }
                "sample_bool" => {
                    let kk = op["k"].as_u64().unwrap() as usize;
                    let got = rng.sample_bool_replace(kk);
                    let want = as_vec(&op["bool"], |x| x.as_bool().unwrap());
                    assert_eq!(got, want, "{ctx}");
                }
                "sample_prob" => {
                    let kk = op["k"].as_u64().unwrap() as usize;
                    let w = dbls(&op["prob"]);
                    let replace = op["replace"].as_bool().unwrap();
                    let got = if replace {
                        rng.sample_prob_replace(&w, kk).unwrap()
                    } else {
                        rng.sample_prob_no_replace(&w, kk).unwrap()
                    };
                    let got: Vec<usize> = got.iter().map(|x| x + 1).collect();
                    assert_eq!(got, ints(&op["int"]), "{ctx} (n = {})", w.len());
                }
                "rpois" => {
                    let n = op["n"].as_u64().unwrap() as usize;
                    let mu = op["mu"].as_f64().unwrap();
                    let mut p = Poisson::new(mu).unwrap();
                    let got: Vec<usize> = (0..n).map(|_| p.sample(&mut rng) as usize).collect();
                    assert_eq!(got, ints(&op["int"]), "{ctx} mu={mu}");
                }
                "rpois_alt" => {
                    let mus = dbls_plain(&op["mus"]);
                    let got: Vec<usize> = mus
                        .iter()
                        .map(|&m| rng.rpois(m).unwrap() as usize)
                        .collect();
                    assert_eq!(got, ints(&op["int"]), "{ctx}");
                }
                other => panic!("unknown op {other}"),
            }
        }
    }
    eprintln!("verified {n_ops} RNG operations bit-exactly");
}

fn dbls_plain(v: &Value) -> Vec<f64> {
    as_vec(v, |x| x.as_f64().unwrap())
}

#[test]
fn snpsim_pattern_matches_r() {
    let fx = load();
    let p = &fx["snpsim_pattern"];
    let mut rng = RRng::new(p["seed"].as_i64().unwrap() as i32);
    let g = rng.sample_bool_replace(2000);
    assert_eq!(g, as_vec(&p["bool"], |x| x.as_bool().unwrap()));
    let mut pois = Poisson::new(1.0).unwrap();
    let n: Vec<usize> = (0..500).map(|_| pois.sample(&mut rng) as usize).collect();
    assert_eq!(n, ints(&p["rpois"]));
}
