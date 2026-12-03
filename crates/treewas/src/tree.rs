//! `ape`-compatible phylogenetic tree (`phylo`) representation.
//!
//! The R treeWAS code relies on `ape`'s conventions everywhere: the **row
//! order** of `tree$edge` decides which edge a random draw hits in the null
//! simulation, and the **node numbering** decides the row order of ancestral
//! reconstructions.  Everything in this module therefore replicates `ape`
//! (and, for [`Tree::midpoint`], `phangorn`) exactly, including their quirks.
//! These algorithms are ported rather than taken from a crate because exact
//! agreement with R's edge order and node numbering is required and no Rust
//! phylogenetics crate reproduces it.
//!
//! # Indexing convention (important)
//!
//! The public API is **0-based**:
//!
//! * tips are nodes `0..n_tips`, in the order they appear in the Newick string
//!   (R: `1..=n`);
//! * the root is node `n_tips` (R: `n + 1`);
//! * internal nodes are `n_tips..n_tips + n_node` (R: `n+1..=n+Nnode`);
//! * `edge[i] = [parent, child]` is row `i` of `tree$edge` (R: row `i + 1`).
//!
//! Use [`Tree::edge_r`] to obtain R's 1-based matrix for comparing against
//! fixtures.
//!
//! # `order` attribute
//!
//! `ape` stores `attr(tree, "order")`; `reorder.phylo` is a no-op when the
//! attribute already equals the requested order.  [`Tree::order`] mirrors the
//! attribute so that the same no-op behaviour (and therefore the same row
//! orders) is reproduced.

use crate::error::{Error, Result};

mod midpoint;

#[cfg(test)]
mod equiv_tests;
#[cfg(test)]
mod legacy;

/// Marker for "node has no parent" in [`Tree::parents`].
pub const NO_PARENT: u32 = u32::MAX;

/// Value of `attr(tree, "order")` in `ape`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Order {
    /// Attribute is `NULL`.
    #[default]
    Unspecified,
    /// `"cladewise"` (preorder; what `read.tree` produces).
    Cladewise,
    /// `"postorder"`.
    Postorder,
    /// `"pruningwise"` (what treeWAS works with).
    Pruningwise,
}

/// An `ape::phylo`-compatible rooted tree with branch lengths.
///
/// See the [module documentation](self) for the indexing convention.
#[derive(Clone, Debug, PartialEq)]
pub struct Tree {
    /// Number of tips (`Ntip`).
    pub n_tips: usize,
    /// Number of internal nodes including the root (`Nnode`).
    pub n_node: usize,
    /// `[parent, child]` per edge, 0-based node ids, in `ape` row order.
    pub edge: Vec<[u32; 2]>,
    /// Branch length of each edge (same order as `edge`).
    pub edge_length: Vec<f64>,
    /// Tip labels, indexed by tip id.
    pub tip_label: Vec<String>,
    /// Internal node labels, indexed by `node - n_tips` (`tree$node.label`).
    pub node_label: Option<Vec<String>>,
    /// `tree$root.edge`.  Note that `ape::is.rooted` returns `TRUE` whenever
    /// this is present.
    pub root_edge: Option<f64>,
    /// Mirror of `attr(tree, "order")`.
    pub order: Order,
}

impl Tree {
    /// Build a validated tree.
    ///
    /// Checks edge/length/label counts, node id ranges, that the root is node
    /// `n_tips`, that every other node has exactly one parent and that the
    /// graph is connected.  Singleton (one-child) nodes are allowed here
    /// because intermediate results of ape algorithms contain them.
    ///
    /// The `order` tag is **not** verified against the edge matrix: it must
    /// be truthful (e.g. `Order::Cladewise` only for edges in cladewise
    /// order); algorithms rely on it.
    pub fn new(
        n_tips: usize,
        edge: Vec<[u32; 2]>,
        edge_length: Vec<f64>,
        tip_label: Vec<String>,
        node_label: Option<Vec<String>>,
        root_edge: Option<f64>,
        order: Order,
    ) -> Result<Tree> {
        if n_tips == 0 {
            return Err(Error::InvalidTree("tree has no tips".into()));
        }
        if edge.is_empty() {
            return Err(Error::InvalidTree("tree has no edges".into()));
        }
        let n_node = (edge.len() + 1)
            .checked_sub(n_tips)
            .filter(|&k| k >= 1)
            .ok_or_else(|| {
                Error::InvalidTree(format!(
                    "{} edges are too few for {} tips",
                    edge.len(),
                    n_tips
                ))
            })?;
        let t = Tree {
            n_tips,
            n_node,
            edge,
            edge_length,
            tip_label,
            node_label,
            root_edge,
            order,
        };
        t.validate()?;
        Ok(t)
    }

    /// Re-run the structural checks of [`Tree::new`].
    pub fn validate(&self) -> Result<()> {
        let n = self.n_tips;
        let total = self.n_nodes();
        if self.edge.len() + 1 != total {
            return Err(Error::InvalidTree(format!(
                "{} edges inconsistent with {} nodes",
                self.edge.len(),
                total
            )));
        }
        if self.edge_length.len() != self.edge.len() {
            return Err(Error::InvalidTree(
                "edge_length has a different length than edge".into(),
            ));
        }
        if self.tip_label.len() != n {
            return Err(Error::InvalidTree("tip_label has the wrong length".into()));
        }
        if let Some(nl) = &self.node_label
            && nl.len() != self.n_node
        {
            return Err(Error::InvalidTree("node_label has the wrong length".into()));
        }
        let mut has_parent = vec![false; total];
        for &[p, c] in &self.edge {
            let (p, c) = (p as usize, c as usize);
            if p >= total || c >= total {
                return Err(Error::InvalidTree("node id out of range".into()));
            }
            if p < n {
                return Err(Error::InvalidTree("a tip has a child".into()));
            }
            if c == n {
                return Err(Error::InvalidTree(
                    "the root (node n_tips) must not have a parent".into(),
                ));
            }
            if std::mem::replace(&mut has_parent[c], true) {
                return Err(Error::InvalidTree(format!("node {c} has two parents")));
            }
        }
        // connectivity: every node except the root has a parent (n_edges ==
        // n_nodes - 1 and unique parents), so only cycles remain to exclude.
        let mut seen = 0usize;
        for _ in self.preorder_checked()? {
            seen += 1;
        }
        if seen != total {
            return Err(Error::InvalidTree("tree is not connected".into()));
        }
        Ok(())
    }

    fn preorder_checked(&self) -> Result<std::vec::IntoIter<u32>> {
        let total = self.n_nodes();
        let ch = self.child_edges();
        let mut out = Vec::with_capacity(total);
        let mut stack = vec![self.n_tips as u32];
        while let Some(v) = stack.pop() {
            out.push(v);
            if out.len() > total {
                return Err(Error::InvalidTree("cycle detected".into()));
            }
            for &e in ch[v as usize].iter().rev() {
                stack.push(self.edge[e as usize][1]);
            }
        }
        Ok(out.into_iter())
    }

    /// Total number of nodes (`tips + internal`).
    pub fn n_nodes(&self) -> usize {
        self.n_tips + self.n_node
    }

    /// Number of edges (`nrow(tree$edge)`).
    pub fn n_edges(&self) -> usize {
        self.edge.len()
    }

    /// Id of the root node (`n_tips`).
    pub fn root(&self) -> u32 {
        self.n_tips as u32
    }

    /// `true` if `node` is a tip.
    pub fn is_tip(&self, node: u32) -> bool {
        (node as usize) < self.n_tips
    }

    /// R-style 1-based edge matrix, row-major `[parent, child]`.
    pub fn edge_r(&self) -> Vec<[u32; 2]> {
        self.edge.iter().map(|&[p, c]| [p + 1, c + 1]).collect()
    }

    /// Parent of each node ([`NO_PARENT`] for the root).
    pub fn parents(&self) -> Vec<u32> {
        let mut p = vec![NO_PARENT; self.n_nodes()];
        for &[a, b] in &self.edge {
            p[b as usize] = a;
        }
        p
    }

    /// For each node, the row indices of the edges leaving it, in row order.
    pub fn child_edges(&self) -> Vec<Vec<u32>> {
        let mut ch: Vec<Vec<u32>> = vec![Vec::new(); self.n_nodes()];
        for (i, &[p, _]) in self.edge.iter().enumerate() {
            ch[p as usize].push(i as u32);
        }
        ch
    }

    /// For each node, its child nodes, in edge-row order.
    pub fn children(&self) -> Vec<Vec<u32>> {
        let mut ch: Vec<Vec<u32>> = vec![Vec::new(); self.n_nodes()];
        for &[p, c] in &self.edge {
            ch[p as usize].push(c);
        }
        ch
    }

    /// Number of children of each node (`tabulate(edge[,1])`).
    pub fn out_degree(&self) -> Vec<u32> {
        let mut d = vec![0u32; self.n_nodes()];
        for &[p, _] in &self.edge {
            d[p as usize] += 1;
        }
        d
    }

    /// Nodes in preorder (parents before children), children visited in
    /// edge-row order.  Independent of `order`.
    pub fn preorder(&self) -> impl Iterator<Item = u32> + use<> {
        let ch = self.children();
        let mut out = Vec::with_capacity(ch.len());
        let mut stack = vec![self.root()];
        while let Some(v) = stack.pop() {
            out.push(v);
            stack.extend(ch[v as usize].iter().rev().copied());
        }
        out.into_iter()
    }

    /// Nodes in postorder (children before parents), children visited in
    /// edge-row order.  Independent of `order`.
    pub fn postorder(&self) -> impl Iterator<Item = u32> + use<> {
        let ch = self.children();
        let mut out = Vec::with_capacity(ch.len());
        // (node, next child index)
        let mut stack: Vec<(u32, usize)> = vec![(self.root(), 0)];
        while let Some(top) = stack.last_mut() {
            let (v, j) = *top;
            let kids = &ch[v as usize];
            if j < kids.len() {
                top.1 += 1;
                stack.push((kids[j], 0));
            } else {
                out.push(v);
                stack.pop();
            }
        }
        out.into_iter()
    }

    /// `ape::is.rooted`: `TRUE` if `root.edge` is present or the root has at
    /// most two children.
    pub fn is_rooted(&self) -> bool {
        self.root_edge.is_some() || self.out_degree()[self.n_tips] <= 2
    }

    /// Number of tips below each node (tips count 1).
    pub fn n_descendant_tips(&self) -> Vec<u32> {
        let mut cnt = vec![0u32; self.n_nodes()];
        for c in cnt.iter_mut().take(self.n_tips) {
            *c = 1;
        }
        let parent = self.parents();
        for v in self.postorder() {
            let p = parent[v as usize];
            if p != NO_PARENT {
                cnt[p as usize] += cnt[v as usize];
            }
        }
        cnt
    }

    /// Distance from the root to every node (`node2root` in
    /// `phangorn::midpoint`), computed as `el[child] + dist[parent]`.
    pub fn root_distances(&self) -> Vec<f64> {
        let mut d = vec![0.0; self.n_nodes()];
        let ch = self.child_edges();
        for v in self.preorder() {
            for &e in &ch[v as usize] {
                let [p, c] = self.edge[e as usize];
                d[c as usize] = self.edge_length[e as usize] + d[p as usize];
            }
        }
        d
    }

    /// Set negative branch lengths to zero (as the treeWAS driver does) and
    /// return how many were changed.
    pub fn zero_negative_lengths(&mut self) -> usize {
        let mut k = 0;
        for l in &mut self.edge_length {
            if *l < 0.0 {
                *l = 0.0;
                k += 1;
            }
        }
        k
    }

    /// Assign default node labels as treeWAS does when `node.label` is
    /// `NULL`: `paste("NODE", (n+1):max(edge), sep = "_")` (R's 1-based node
    /// numbers).  Does nothing if labels exist.
    pub fn ensure_node_labels(&mut self) {
        if self.node_label.is_none() {
            let n = self.n_tips;
            self.node_label = Some(
                (0..self.n_node)
                    .map(|i| format!("NODE_{}", n + i + 1))
                    .collect(),
            );
        }
    }

    /// The vector `x` of `snp.sim` / `treeWAS`:
    ///
    /// ```r
    /// ix <- min(tree$edge[,1]):max(tree$edge[,1])
    /// x  <- unlist(sapply(1:length(ix), function(e) which(tree$edge[,1] == ix[e])))
    /// ```
    ///
    /// Returns the 0-based edge rows grouped by parent node id ascending
    /// (root first), rows ascending within a group.  Note that R indexes
    /// `ix[e]` with the *position* `e`, so despite appearances there is no
    /// indexing quirk: the result is exactly "edges sorted by parent id".
    /// That is a valid root-to-tip propagation order **only if parents have
    /// smaller ids than their children**, which holds for trees straight from
    /// [`crate::newick::parse`] (preorder numbering) and for `drop.tip`
    /// results, but not necessarily after [`Tree::midpoint`]; see
    /// [`Tree::parent_ids_precede_children`].
    pub fn edges_by_parent(&self) -> Vec<u32> {
        let mut idx: Vec<u32> = (0..self.edge.len() as u32).collect();
        idx.sort_by_key(|&i| (self.edge[i as usize][0], i));
        idx
    }

    /// A **valid** top-down edge order (every edge appears after the edge
    /// leading into its parent): the fixed version of [`Tree::edges_by_parent`].
    ///
    /// Identical to `edges_by_parent()` whenever
    /// [`Tree::parent_ids_precede_children`] holds (so R-compatible
    /// simulation is unaffected for such trees); otherwise parents are
    /// released smallest-id first once their own in-edge has been emitted.
    pub fn edges_top_down(&self) -> Vec<u32> {
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;
        let ch = self.child_edges();
        let mut heap = BinaryHeap::new();
        heap.push(Reverse(self.root()));
        let mut out = Vec::with_capacity(self.edge.len());
        while let Some(Reverse(v)) = heap.pop() {
            for &e in &ch[v as usize] {
                out.push(e);
                let c = self.edge[e as usize][1];
                if !self.is_tip(c) {
                    heap.push(Reverse(c));
                }
            }
        }
        out
    }

    /// `true` if every edge has `parent < child` (so that
    /// [`Tree::edges_by_parent`] is a valid top-down propagation order for
    /// internal nodes).
    pub fn parent_ids_precede_children(&self) -> bool {
        self.edge.iter().all(|&[p, c]| p < c || c < self.root())
    }

    // ------------------------------------------------------------------
    // reorder.phylo
    // ------------------------------------------------------------------

    /// Port of `ape::reorder.phylo(tree, order)` (in place).
    ///
    /// Replicates the no-op conditions of `.reorder_ape`: nothing happens if
    /// the tree has fewer than two tips, a single internal node, or if
    /// `self.order` already equals `order`.  `Order::Unspecified` is not a
    /// valid target.
    pub fn reorder(&mut self, order: Order) -> Result<()> {
        if order == Order::Unspecified {
            return Err(Error::InvalidArgument(
                "cannot reorder to Unspecified".into(),
            ));
        }
        if self.n_tips < 2 || self.order == order || self.n_node == 1 {
            return Ok(());
        }
        let idx = match order {
            Order::Cladewise => reorder_rcpp(&self.edge, self.n_tips, self.n_tips, true),
            Order::Postorder => reorder_rcpp(&self.edge, self.n_tips, self.n_tips, false),
            Order::Pruningwise => {
                // `x <- reorder(x)` (cladewise) happens first inside ape.
                self.reorder(Order::Cladewise)?;
                neworder_pruningwise(&self.edge, self.n_tips, self.n_node)
            }
            Order::Unspecified => unreachable!(),
        };
        self.apply_row_order(&idx);
        self.order = order;
        Ok(())
    }

    fn apply_row_order(&mut self, idx: &[usize]) {
        self.edge = idx.iter().map(|&i| self.edge[i]).collect();
        self.edge_length = idx.iter().map(|&i| self.edge_length[i]).collect();
    }

    /// Port of `ape::collapse.singles(tree)` with `root.edge = FALSE`
    /// (in place).  Contains the initial cladewise `reorder`.
    pub fn collapse_singles(&mut self) -> Result<()> {
        let n = self.n_tips;
        self.reorder(Order::Cladewise)?;
        let total = self.n_nodes();
        let mut e1: Vec<usize> = self.edge.iter().map(|e| e[0] as usize).collect();
        let mut e2: Vec<usize> = self.edge.iter().map(|e| e[1] as usize).collect();
        let mut el = self.edge_length.clone();

        let mut tab = vec![0usize; total];
        for &p in &e1 {
            tab[p] += 1;
        }
        if tab[n..].iter().all(|&t| t > 1) {
            return Ok(());
        }
        // strip single-child nodes from the top (the first remaining row
        // with parent `root` is the first original row with that parent,
        // since removed rows all have earlier roots as parents)
        let mut first_row = vec![usize::MAX; total];
        for (i, &p) in e1.iter().enumerate().rev() {
            first_row[p] = i;
        }
        let mut root = n;
        let mut removed = vec![false; e1.len()];
        let mut any_removed = false;
        while tab[root] == 1 {
            let i = first_row[root];
            if i == usize::MAX {
                return Err(Error::InvalidTree("inconsistent root".into()));
            }
            root = e2[i];
            removed[i] = true;
            any_removed = true;
        }
        if any_removed {
            retain_rows(&mut e1, &mut e2, &mut el, &removed);
        }
        let mut tab2 = vec![0usize; total];
        for &p in &e1 {
            tab2[p] += 1;
        }
        let singles: Vec<usize> = (0..total).filter(|&v| tab2[v] == 1).collect();
        if !singles.is_empty() {
            let mut first_row = vec![usize::MAX; total];
            for (i, &p) in e1.iter().enumerate().rev() {
                first_row[p] = i;
            }
            let mut row_of_child = vec![usize::MAX; total];
            for (i, &c) in e2.iter().enumerate() {
                row_of_child[c] = i;
            }
            let mut ii: Vec<usize> = singles.iter().map(|&s| first_row[s]).collect();
            ii.sort_unstable_by(|a, b| b.cmp(a));
            let mut jj = Vec::with_capacity(ii.len());
            for &i in &ii {
                let node = e1[i];
                let j = row_of_child[node];
                if j == usize::MAX {
                    return Err(Error::InvalidTree("singleton without parent".into()));
                }
                jj.push(j);
            }
            for k in 0..singles.len() {
                e2[jj[k]] = e2[ii[k]];
                el[jj[k]] += el[ii[k]];
            }
            // remove rows ii
            let mut removed = vec![false; e1.len()];
            for &i in &ii {
                removed[i] = true;
            }
            retain_rows(&mut e1, &mut e2, &mut el, &removed);
        }
        let n_node = e1.len() + 1 - n;
        // `oldnodes <- unique(e1)`
        let mut oldnodes: Vec<usize> = Vec::new();
        {
            let mut seen = vec![false; total];
            for &p in &e1 {
                if !seen[p] {
                    seen[p] = true;
                    oldnodes.push(p);
                }
            }
        }
        if let Some(nl) = &self.node_label {
            let mut out = Vec::with_capacity(oldnodes.len());
            for &o in &oldnodes {
                out.push(nl.get(o - n).cloned().unwrap_or_default());
            }
            self.node_label = Some(out);
        }
        let mut new_nb = vec![0usize; total];
        new_nb[root] = n;
        let mut next = n + 1;
        for c in e2.iter_mut() {
            if *c >= n {
                new_nb[*c] = next;
                *c = next;
                next += 1;
            }
        }
        for p in e1.iter_mut() {
            *p = new_nb[*p];
        }
        self.edge = e1
            .iter()
            .zip(&e2)
            .map(|(&a, &b)| [a as u32, b as u32])
            .collect();
        self.edge_length = el;
        self.n_node = n_node;
        Ok(())
    }

    // ------------------------------------------------------------------
    // drop.tip
    // ------------------------------------------------------------------

    /// Port of `ape::drop.tip(tree, labels)` with default arguments
    /// (`trim.internal = TRUE`, `subtree = FALSE`, `root.edge = 0`,
    /// `collapse.singles = TRUE`).
    ///
    /// Labels that are not tips are ignored (as in R's `%in%`).  The result
    /// is in cladewise order with tips renumbered by rank and internal nodes
    /// renumbered by ascending old id, exactly as `ape` does.  Dropping all
    /// tips, or all but one (where ape returns `NULL` or a degenerate
    /// one-tip tree), is an error here.
    pub fn drop_tips<S: AsRef<str>>(&self, labels: &[S]) -> Result<Tree> {
        let n = self.n_tips;
        let drop: std::collections::HashSet<&str> = labels.iter().map(|s| s.as_ref()).collect();
        let tip: Vec<usize> = (0..n)
            .filter(|&i| drop.contains(self.tip_label[i].as_str()))
            .collect();
        if tip.is_empty() {
            return Ok(self.clone());
        }
        if tip.len() + 1 >= n {
            return Err(Error::InvalidTree(format!(
                "dropping {} of {} tips would leave fewer than two",
                tip.len(),
                n
            )));
        }
        let mut phy = self.clone();
        if !self.is_rooted() {
            phy.root_edge = None;
        }
        phy.reorder(Order::Cladewise)?;
        let old_total = phy.n_nodes();
        let nedge = phy.edge.len();
        let e1: Vec<usize> = phy.edge.iter().map(|e| e[0] as usize).collect();
        let e2: Vec<usize> = phy.edge.iter().map(|e| e[1] as usize).collect();
        let mut keep = vec![true; nedge];
        let mut row_of_child = vec![usize::MAX; old_total];
        for (i, &c) in e2.iter().enumerate() {
            row_of_child[c] = i;
        }
        // `keep[match(tip, edge2)] <- FALSE`
        for &t in &tip {
            let i = row_of_child[t];
            if i != usize::MAX {
                keep[i] = false;
            }
        }
        // trim.internal: drop internal edges without remaining descendants
        // (fixpoint of "internal child that is not a parent of a kept edge",
        // computed with a worklist instead of repeated full scans)
        let mut kept_children = vec![0u32; old_total];
        for i in 0..nedge {
            if keep[i] {
                kept_children[e1[i]] += 1;
            }
        }
        let mut work: Vec<usize> = (0..nedge)
            .filter(|&i| keep[i] && e2[i] >= n && kept_children[e2[i]] == 0)
            .collect();
        while let Some(i) = work.pop() {
            if !keep[i] {
                continue;
            }
            keep[i] = false;
            let p = e1[i];
            kept_children[p] -= 1;
            if kept_children[p] == 0 && p >= n && p != n {
                let r = row_of_child[p];
                if r != usize::MAX && keep[r] {
                    work.push(r);
                }
            }
        }
        let mut edge: Vec<[usize; 2]> = Vec::new();
        let mut el: Vec<f64> = Vec::new();
        for i in 0..nedge {
            if keep[i] {
                edge.push([e1[i], e2[i]]);
                el.push(phy.edge_length[i]);
            }
        }
        // new terminal edges: child never a parent
        let mut is_parent = vec![false; old_total];
        for e in &edge {
            is_parent[e[0]] = true;
        }
        // rank() of the surviving old tip ids
        let mut surviving: Vec<usize> = edge
            .iter()
            .filter(|e| !is_parent[e[1]])
            .map(|e| e[1])
            .collect();
        surviving.sort_unstable();
        let new_n = surviving.len();
        let mut rank = vec![usize::MAX; old_total];
        for (r, &t) in surviving.iter().enumerate() {
            rank[t] = r;
        }
        let tip_label: Vec<String> = surviving
            .iter()
            .map(|&t| phy.tip_label[t].clone())
            .collect();
        // renumber
        let new_node = edge.len() + 1 - new_n;
        let old_root = n;
        let mut new_nb = vec![0usize; old_total];
        new_nb[old_root] = new_n;
        let mut internal_children: Vec<usize> = edge
            .iter()
            .filter(|e| is_parent[e[1]])
            .map(|e| e[1])
            .collect();
        internal_children.sort_unstable();
        for (k, &c) in internal_children.iter().enumerate() {
            new_nb[c] = new_n + 1 + k;
        }
        let mut node_label = None;
        if let Some(nl) = &phy.node_label {
            let mut out = Vec::new();
            for v in n..old_total {
                if new_nb[v] > 0 {
                    out.push(nl[v - n].clone());
                }
            }
            node_label = Some(out);
        }
        let new_edge: Vec<[u32; 2]> = edge
            .iter()
            .map(|e| {
                let c = if is_parent[e[1]] {
                    new_nb[e[1]]
                } else {
                    rank[e[1]]
                };
                [new_nb[e[0]] as u32, c as u32]
            })
            .collect();
        let mut out = Tree {
            n_tips: new_n,
            n_node: new_node,
            edge: new_edge,
            edge_length: el,
            tip_label,
            node_label,
            root_edge: phy.root_edge,
            order: phy.order,
        };
        out.validate_allow_singletons()?;
        out.collapse_singles()?;
        Ok(out)
    }

    fn validate_allow_singletons(&self) -> Result<()> {
        self.validate()
    }

    // ------------------------------------------------------------------
    // midpoint
    // ------------------------------------------------------------------

    /// Port of `phangorn::midpoint(tree)` (`node.labels = "support"`) for
    /// **unrooted** input (root with three or more children and no
    /// `root.edge`) — the only case in which treeWAS calls it.  For such
    /// input the initial `unroot()` of `midpoint.phylo` is a no-op, and the
    /// `ape::root(node=)` call never has to fuse root edges, so those parts
    /// are not implemented.
    ///
    /// The result is in *cladewise* order (not pruningwise!) and, because
    /// `root()`/`reroot()` renumber nodes, its internal ids are generally
    /// **not** in preorder: parents may have larger ids than their children
    /// (see [`Tree::parent_ids_precede_children`]).  Internal node labels
    /// follow `phangorn`'s `addConfidences` semantics (see `tree/midpoint.rs`).
    pub fn midpoint(&self) -> Result<Tree> {
        midpoint::midpoint(self)
    }

    /// The preprocessing performed by the treeWAS driver:
    /// `reorder.phylo(tree, "pruningwise"); if (!is.rooted(tree)) tree <- midpoint(tree)`.
    ///
    /// For a rooted tree the result is in pruningwise order; for an unrooted
    /// tree it is the (cladewise-ordered) midpoint-rooted tree, exactly as in
    /// R, where downstream functions re-run `reorder.phylo(, "pruningwise")`.
    pub fn prepare_like_treewas(&self) -> Result<Tree> {
        let mut t = self.clone();
        t.reorder(Order::Pruningwise)?;
        if !t.is_rooted() {
            t = t.midpoint()?;
        }
        Ok(t)
    }
}

/// Port of `reorderRcpp` from ape (`cladewise` = `order 1`, `postorder` =
/// `order 2`).  Returns 0-based row indices.  `root` is the node where the
/// traversal starts.
pub(crate) fn reorder_rcpp(
    edge: &[[u32; 2]],
    n_tips: usize,
    root: usize,
    cladewise: bool,
) -> Vec<usize> {
    let n = edge.len();
    let m = edge.iter().map(|e| e[0] as usize).max().unwrap_or(0);
    let nnode = m + 1 - n_tips;
    let mut xj = vec![0usize; nnode];
    for e in edge {
        xj[e[0] as usize - n_tips] += 1;
    }
    let mut xi = vec![0usize; nnode];
    for i in 1..nnode {
        xi[i] = xi[i - 1] + xj[i - 1];
    }
    let mut pos = vec![0usize; nnode];
    let mut l = vec![0usize; n];
    for (i, e) in edge.iter().enumerate() {
        let k = e[0] as usize - n_tips;
        l[xi[k] + pos[k]] = i;
        pos[k] += 1;
    }
    let mut out = vec![0usize; n];
    let mut stack: Vec<(usize, usize)> = Vec::new();
    if cladewise {
        let mut w = 0usize;
        stack.push((root - n_tips, 0));
        while let Some(top) = stack.last_mut() {
            let (i, j) = *top;
            if j >= xj[i] {
                stack.pop();
                continue;
            }
            top.1 += 1;
            let k = l[xi[i] + j];
            out[w] = k;
            w += 1;
            let c = edge[k][1] as usize;
            if c > n_tips - 1 {
                stack.push((c - n_tips, 0));
            }
        }
    } else {
        // iii counts down from n - 1; stored as the next free slot + 1
        let mut iii = n;
        let write_block = |i: usize, out: &mut Vec<usize>, iii: &mut usize| {
            for j in (0..xj[i]).rev() {
                *iii -= 1;
                out[*iii] = l[xi[i] + j];
            }
        };
        write_block(root - n_tips, &mut out, &mut iii);
        stack.push((root - n_tips, 0));
        while let Some(top) = stack.last_mut() {
            let (i, j) = *top;
            if j >= xj[i] {
                stack.pop();
                continue;
            }
            top.1 += 1;
            let c = edge[l[xi[i] + j]][1] as usize;
            if c > n_tips - 1 {
                write_block(c - n_tips, &mut out, &mut iii);
                stack.push((c - n_tips, 0));
            }
        }
    }
    out
}

/// Remove the rows flagged in `removed` from the three parallel vectors
/// (stable, `O(len)`).
fn retain_rows(e1: &mut Vec<usize>, e2: &mut Vec<usize>, el: &mut Vec<f64>, removed: &[bool]) {
    let mut w = 0;
    for r in 0..e1.len() {
        if !removed[r] {
            e1[w] = e1[r];
            e2[w] = e2[r];
            el[w] = el[r];
            w += 1;
        }
    }
    e1.truncate(w);
    e2.truncate(w);
    el.truncate(w);
}

#[cfg(test)]
static PRUNINGWISE_FALLBACKS: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// `neworder_pruningwise` (ape `reorder_phylo.c`) in `O(N log N)`.
/// Expects `edge` in cladewise order.  Returns 0-based row indices.
///
/// The C code repeatedly sweeps all rows; a sweep handles every node whose
/// child edges are all "ready" and form one consecutive run among the ready
/// rows (for a valid cladewise tree they always do, because the rows between
/// two child edges of a node belong to already finished subtrees).  This
/// implementation processes exactly those nodes sweep by sweep, in the order
/// of their last child row, without rescanning.  The C code also carries its
/// run counter across sweeps, which would matter only if the first ready row
/// of a sweep had the same parent as the last, incomplete, run of the previous
/// sweep; that situation (and any stall) is detected and handed to
/// [`neworder_pruningwise_literal`], so the result is identical in all cases.
pub(crate) fn neworder_pruningwise(edge: &[[u32; 2]], ntip: usize, nnode: usize) -> Vec<usize> {
    use std::collections::BTreeSet;
    let fallback = || {
        #[cfg(test)]
        PRUNINGWISE_FALLBACKS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        neworder_pruningwise_literal(edge, ntip, nnode)
    };
    let nedge = edge.len();
    let total = ntip + nnode;
    let mut deg = vec![0usize; total];
    for e in edge {
        deg[e[0] as usize] += 1;
    }
    // child-edge rows per parent (CSR), ascending; in-edge row per node
    let mut start = vec![0usize; total + 1];
    for v in 0..total {
        start[v + 1] = start[v] + deg[v];
    }
    let mut fill = start.clone();
    let mut kids = vec![0usize; nedge];
    let mut in_row = vec![usize::MAX; total];
    for (i, e) in edge.iter().enumerate() {
        let p = e[0] as usize;
        kids[fill[p]] = i;
        fill[p] += 1;
        in_row[e[1] as usize] = i;
    }
    let mut ready = vec![false; nedge];
    let mut ready_set: BTreeSet<usize> = BTreeSet::new();
    let mut cnt = vec![0usize; total];
    for (i, e) in edge.iter().enumerate() {
        if (e[1] as usize) < ntip {
            ready[i] = true;
            ready_set.insert(i);
            cnt[e[0] as usize] += 1;
        }
    }
    let mut cands: Vec<usize> = (ntip..total)
        .filter(|&v| deg[v] > 0 && cnt[v] == deg[v])
        .collect();
    let mut neworder = vec![0usize; nedge];
    let mut next_i = 0usize;
    let limit = nedge as isize - deg[ntip] as isize;
    // carried (node, n) of the C code after the previous sweep
    let mut carry: Option<(usize, usize)> = None;
    while (next_i as isize) < limit {
        if cands.is_empty() {
            return fallback();
        }
        let (Some(&first), Some(&last)) = (ready_set.first(), ready_set.last()) else {
            return fallback();
        };
        // leading run of the sweep: the C code would continue counting the
        // carried run of the previous sweep if it belongs to the same node
        let fp = edge[first][0] as usize;
        let lead = ready_set
            .iter()
            .take_while(|&&r| edge[r][0] as usize == fp)
            .count();
        let carried = match carry {
            Some((v, k)) if v == fp => {
                if k + lead >= deg[v] {
                    return fallback();
                }
                k
            }
            _ => 0,
        };
        // trailing run of the sweep (carried to the next sweep unless complete)
        let lp = edge[last][0] as usize;
        let mut run = 0usize;
        for &r in ready_set.iter().rev() {
            if edge[r][0] as usize != lp {
                break;
            }
            run += 1;
        }
        if lead == ready_set.len() {
            run += carried; // a single run spans the whole sweep
        }
        carry = if run == deg[lp] {
            None
        } else {
            Some((lp, run))
        };
        // nodes completing in this sweep, in order of their last child row
        cands.sort_unstable_by_key(|&v| kids[start[v + 1] - 1]);
        let this_sweep = std::mem::take(&mut cands);
        for v in this_sweep {
            for &j in &kids[start[v]..start[v + 1]] {
                neworder[next_i] = j;
                next_i += 1;
                ready[j] = false;
                ready_set.remove(&j);
            }
            let r = in_row[v];
            if r != usize::MAX {
                ready[r] = true;
                ready_set.insert(r);
                let p = edge[r][0] as usize;
                cnt[p] += 1;
                if cnt[p] == deg[p] {
                    cands.push(p);
                }
            }
        }
    }
    for (i, _) in ready.iter().enumerate().filter(|(_, r)| **r) {
        neworder[next_i] = i;
        next_i += 1;
    }
    neworder
}

/// Literal port of `neworder_pruningwise` (ape `reorder_phylo.c`), `O(N^2)`
/// on deep trees.  Kept as the fallback of [`neworder_pruningwise`] and as the
/// reference implementation for its tests.
pub(crate) fn neworder_pruningwise_literal(
    edge: &[[u32; 2]],
    ntip: usize,
    nnode: usize,
) -> Vec<usize> {
    let nedge = edge.len();
    let edge1: Vec<usize> = edge.iter().map(|e| e[0] as usize).collect();
    let edge2: Vec<usize> = edge.iter().map(|e| e[1] as usize).collect();
    let mut ndegr = vec![0usize; ntip + nnode];
    for &p in &edge1 {
        ndegr[p] += 1;
    }
    let mut ready: Vec<bool> = edge2.iter().map(|&c| c < ntip).collect();
    let mut neworder = vec![0usize; nedge];
    let mut next_i = 0usize;
    let mut n = 0usize;
    let mut node = 0usize;

    // DO_NODE_PRUNING
    let do_node = |node: usize,
                   i: usize,
                   ready: &mut Vec<bool>,
                   neworder: &mut Vec<usize>,
                   next_i: &mut usize| {
        for j in 0..=i {
            if edge2[j] == node {
                ready[j] = true;
            }
            if edge1[j] != node {
                continue;
            }
            neworder[*next_i] = j;
            ready[j] = false;
            *next_i += 1;
        }
    };

    let limit = nedge as isize - ndegr[ntip] as isize;
    while (next_i as isize) < limit {
        for i in 0..nedge {
            if !ready[i] {
                continue;
            }
            if n == 0 {
                node = edge1[i];
                n = 1;
            } else if edge1[i] == node {
                n += 1;
            } else {
                if n == ndegr[node] {
                    do_node(node, i, &mut ready, &mut neworder, &mut next_i);
                }
                node = edge1[i];
                n = 1;
            }
            if n == ndegr[node] {
                do_node(node, i, &mut ready, &mut neworder, &mut next_i);
                n = 0;
            }
        }
    }
    for (i, _) in ready.iter().enumerate().filter(|(_, r)| **r) {
        neworder[next_i] = i;
        next_i += 1;
    }
    neworder
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse;

    fn t(s: &str) -> Tree {
        parse(s).unwrap()
    }

    #[test]
    fn cladewise_numbering() {
        let tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        assert_eq!(tr.n_tips, 4);
        assert_eq!(tr.n_node, 3);
        // R: edge = (5,6),(6,1),(6,2),(5,7),(7,3),(7,4)
        assert_eq!(
            tr.edge_r(),
            vec![[5, 6], [6, 1], [6, 2], [5, 7], [7, 3], [7, 4]]
        );
        assert_eq!(tr.edge_length, vec![3.0, 1.0, 2.0, 6.0, 4.0, 5.0]);
        assert_eq!(tr.order, Order::Cladewise);
    }

    #[test]
    fn pruningwise_small() {
        let mut tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        tr.reorder(Order::Pruningwise).unwrap();
        // ape: terminal-first, cherries contiguous, root edges last
        assert_eq!(
            tr.edge_r(),
            vec![[6, 1], [6, 2], [7, 3], [7, 4], [5, 6], [5, 7]]
        );
        tr.reorder(Order::Pruningwise).unwrap(); // no-op
        assert_eq!(tr.order, Order::Pruningwise);
    }

    #[test]
    fn postorder_small() {
        let mut tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        tr.reorder(Order::Postorder).unwrap();
        let r = tr.edge_r();
        // children before parents; root's edges last
        assert_eq!(r.last().unwrap()[0], 5);
    }

    #[test]
    fn rooted_detection() {
        assert!(t("((a:1,b:1):1,(c:1,d:1):1);").is_rooted());
        assert!(!t("(a:1,b:1,(c:1,d:1):1);").is_rooted());
        assert!(t("(a:1,b:1,(c:1,d:1):1):0.5;").is_rooted()); // root.edge
    }

    #[test]
    fn drop_tip_collapses() {
        let tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        let d = tr.drop_tips(&["a"]).unwrap();
        assert_eq!(d.tip_label, vec!["b", "c", "d"]);
        assert_eq!(d.n_node, 2);
        // b gets edge 2+3=5; cladewise
        assert_eq!(d.edge_r(), vec![[4, 1], [4, 5], [5, 2], [5, 3]]);
        assert_eq!(d.edge_length, vec![5.0, 6.0, 4.0, 5.0]);
    }

    #[test]
    fn drop_tip_root_singleton() {
        let tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        let d = tr.drop_tips(&["c", "d"]).unwrap();
        assert_eq!(d.tip_label, vec!["a", "b"]);
        assert_eq!(d.edge_r(), vec![[3, 1], [3, 2]]);
    }

    #[test]
    fn edges_by_parent_groups() {
        let mut tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        tr.reorder(Order::Pruningwise).unwrap();
        // rows: 0:(6,1) 1:(6,2) 2:(7,3) 3:(7,4) 4:(5,6) 5:(5,7)
        assert_eq!(tr.edges_by_parent(), vec![4, 5, 0, 1, 2, 3]);
        assert!(tr.parent_ids_precede_children());
    }

    #[test]
    fn top_down_order_valid_and_equal_when_possible() {
        let mut tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        tr.reorder(Order::Pruningwise).unwrap();
        assert_eq!(tr.edges_top_down(), tr.edges_by_parent());
        let m = t("(a:1,b:1,((c:1,d:3):1,(e:1,f:2):1):1);")
            .prepare_like_treewas()
            .unwrap();
        let order = m.edges_top_down();
        let mut seen_child = vec![false; m.n_nodes()];
        seen_child[m.n_tips] = true;
        for &e in &order {
            let [p, c] = m.edge[e as usize];
            assert!(
                seen_child[p as usize],
                "edge emitted before its parent edge"
            );
            seen_child[c as usize] = true;
        }
        assert_eq!(order.len(), m.n_edges());
        // the R vector x is NOT valid for this midpoint-rooted tree
        assert!(!m.parent_ids_precede_children());
    }

    #[test]
    fn midpoint_runs() {
        let tr = t("(a:1,b:1,(c:1,d:3):1);");
        let m = tr.prepare_like_treewas().unwrap();
        assert!(m.is_rooted());
        assert_eq!(m.n_tips, 4);
        let total: f64 = m.edge_length.iter().sum();
        assert!((total - 7.0).abs() < 1e-12);
    }

    #[test]
    fn default_labels() {
        let mut tr = t("((a:1,b:2):3,(c:4,d:5):6);");
        tr.ensure_node_labels();
        assert_eq!(tr.node_label.unwrap(), vec!["NODE_5", "NODE_6", "NODE_7"]);
    }

    #[test]
    fn negative_lengths() {
        let mut tr = t("(a:-1,b:2);");
        assert_eq!(tr.zero_negative_lengths(), 1);
        assert_eq!(tr.edge_length, vec![0.0, 2.0]);
    }
}
