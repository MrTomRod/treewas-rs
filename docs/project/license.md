# License

`treewas-rs` is free software under the **GNU General Public License, version 3 or (at your option)
any later version** (SPDX `GPL-3.0-or-later`). The full licence text is in
[`LICENSE`](https://github.com/MrTomRod/treewas-rs/blob/master/LICENSE).

It is a modified, ported work derived from **treeWAS** (Copyright (C) 2017 Caitlin Collins, with
Xavier Didelot; GPL >= 2 upstream) and incorporates algorithms ported from **phangorn**, **ape**,
**phytools** and **R** itself; ported and modified in 2026 by the `treewas-rs` authors.
[`NOTICE`](https://github.com/MrTomRod/treewas-rs/blob/master/NOTICE) lists the upstream works,
copyright holders and licences:

| Upstream work | Version | Authors | Upstream licence |
|---|---|---|---|
| treeWAS | commit `f44fe94` | Caitlin Collins, Xavier Didelot | GPL (>= 2) |
| phangorn | 2.12.1 | Klaus Schliep, Emmanuel Paradis and others | GPL (>= 2) |
| ape | 5.8-1 | Emmanuel Paradis, Simon Blomberg, Ben Bolker, Joseph Brown and others | GPL-2 \| GPL-3 |
| phytools | 2.5-2 | Liam J. Revell | GPL (>= 2) |
| R | 4.5.2 | R Core Team and contributors | GPL-2 \| GPL-3 |

All of these licences permit redistribution under `GPL-3.0-or-later`.

- This project is not affiliated with, sponsored by, or endorsed by the authors of treeWAS. It is
  distributed without warranty (see sections 15 and 16 of
  [`LICENSE`](https://github.com/MrTomRod/treewas-rs/blob/master/LICENSE)).
- Patches in
  [`validation/patches/`](https://github.com/MrTomRod/treewas-rs/tree/master/validation/patches)
  are modifications of treeWAS and phangorn and remain under their licences.
- The `example` dataset (`validation/datasets/example`) and test fixtures under
  `crates/treewas/tests/fixtures/` are derived from the data bundled with treeWAS and from the
  output of treeWAS, phangorn, ape and phytools, and are distributed under the same licences.
- The git submodules in `vendor/` keep their own licences and copyright notices.
- Rust and Python dependencies keep their own licences (see `Cargo.lock` and `crates/treewas-py/uv.lock`).
