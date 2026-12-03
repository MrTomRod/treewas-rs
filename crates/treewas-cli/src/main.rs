//! `treewas` command line interface (skeleton).

use clap::Parser;

/// Phylogenetic GWAS for microbial genomes: a Rust port of treeWAS.
#[derive(Parser, Debug)]
#[command(name = "treewas", version = treewas::VERSION, about)]
struct Cli {}

fn main() {
    let _cli = Cli::parse();
}
