//! Timing harness for the tree algorithms on large/deep trees.
//!
//! `bench_tree <case> <n_tips>` with case one of `pruningwise` (caterpillar),
//! `midpoint-cat` (unrooted caterpillar), `midpoint-labels` (unrooted balanced
//! tree with bootstrap node labels) and `drop` (drop 50 % of the tips of a
//! caterpillar).  Run under `/usr/bin/time -v` for peak RSS.
use std::time::Instant;
use treewas::newick;
use treewas::tree::Order;

fn caterpillar(n: usize, unrooted: bool, labels: bool) -> String {
    // ((((t0,t1)l,t2)l,t3)l,...); unrooted: the top level has three children
    let mut s = String::new();
    for _ in 1..n - 1 {
        s.push('(');
    }
    s.push_str("t0:1");
    for i in 1..n - 1 {
        s.push_str(&format!(",t{i}:1)"));
        if labels {
            s.push_str(&format!("{}", 50 + i % 50));
        }
        s.push_str(":1");
    }
    if unrooted {
        format!("({s},t{}:1,x:1);", n - 1)
    } else {
        format!("({s},t{}:1);", n - 1)
    }
}

fn balanced(n: usize, labels: bool) -> String {
    fn rec(lo: usize, hi: usize, labels: bool, out: &mut String, c: &mut usize) {
        if hi - lo == 1 {
            out.push_str(&format!("t{lo}:1"));
            return;
        }
        let mid = (lo + hi) / 2;
        out.push('(');
        rec(lo, mid, labels, out, c);
        out.push(',');
        rec(mid, hi, labels, out, c);
        out.push(')');
        if labels {
            *c += 1;
            out.push_str(&format!("{}", 50 + *c % 50));
        }
        out.push_str(":1");
    }
    let mut out = String::from("(");
    let third = n / 3;
    let mut c = 0;
    rec(0, third, labels, &mut out, &mut c);
    out.push(',');
    rec(third, 2 * third, labels, &mut out, &mut c);
    out.push(',');
    rec(2 * third, n, labels, &mut out, &mut c);
    out.push_str(");");
    out
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let case = a[1].as_str();
    let n: usize = a[2].parse().unwrap();
    let text = match case {
        "pruningwise" => caterpillar(n, false, false),
        "midpoint-cat" => caterpillar(n, true, false),
        "midpoint-labels" => balanced(n, true),
        "drop" => caterpillar(n, false, false),
        _ => panic!("unknown case"),
    };
    let t0 = Instant::now();
    let mut tree = newick::parse(&text).unwrap();
    eprintln!("parse: {:?} ({} tips)", t0.elapsed(), tree.n_tips);
    let t0 = Instant::now();
    match case {
        "pruningwise" => {
            tree.reorder(Order::Pruningwise).unwrap();
        }
        "midpoint-cat" | "midpoint-labels" => {
            let m = tree.midpoint().unwrap();
            eprintln!("labels: {}", m.node_label.is_some());
        }
        "drop" => {
            let drop: Vec<String> = (0..n).step_by(2).map(|i| format!("t{i}")).collect();
            let d = tree.drop_tips(&drop).unwrap();
            eprintln!("kept {}", d.n_tips);
        }
        _ => unreachable!(),
    }
    println!("{case} n={n}: {:?}", t0.elapsed());
}
