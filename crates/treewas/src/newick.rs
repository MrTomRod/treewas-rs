//! Newick reading and writing with `ape::read.tree` semantics.
//!
//! A hand-written parser is used because the node numbering and edge order
//! of `ape` (tips numbered by appearance, internal nodes by preorder, edges
//! in cladewise row order) must be reproduced exactly; the Newick crates on
//! crates.io (`newick`: `f32` lengths, no quoting/comments; `phylotree`:
//! heavyweight, double quotes only) neither provide that numbering nor
//! preserve `f64` branch lengths.
//!
//! Behaviour relative to `read.tree`:
//!
//! * comments `[...]` are removed; whitespace outside quotes is removed
//!   (also inside unquoted labels, as `ape` does); underscores are kept;
//! * single-quoted labels may contain any character; `''` is an escaped
//!   quote.  **Deviation:** `ape` keeps the surrounding quotes in the label,
//!   we strip them;
//! * multifurcations, internal node labels and a root edge (`...):0.1;`) are
//!   supported; unlabeled trees get `node_label = None` (as in `ape`, when
//!   all labels are empty);
//! * **Errors** (where `ape` would silently produce `NA`, empty labels or a
//!   singleton): missing branch lengths on any non-root edge, empty tip
//!   labels, duplicated tip labels, single-child nodes, unbalanced
//!   parentheses;
//! * only the first tree of the input is read.

use crate::error::{Error, Result};
use crate::tree::{Order, Tree};

fn err<T>(msg: impl Into<String>) -> Result<T> {
    Err(Error::Newick(msg.into()))
}

struct Frame {
    /// Provisional internal id (0 = root, in order of '(' occurrence).
    id: usize,
    /// Edge row leading into this node (`None` for the root).
    edge_row: Option<usize>,
    children: usize,
}

struct Cursor<'a> {
    s: &'a [u8],
    i: usize,
}

impl Cursor<'_> {
    /// Skip whitespace and `[comments]`.
    fn skip(&mut self) -> Result<()> {
        while self.i < self.s.len() {
            match self.s[self.i] {
                b' ' | b'\t' | b'\n' | b'\r' => self.i += 1,
                b'[' => {
                    match self.s[self.i..].iter().position(|&c| c == b']') {
                        Some(k) => self.i += k + 1,
                        None => return err("unterminated comment '['"),
                    }
                }
                _ => break,
            }
        }
        Ok(())
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    /// Read a label (quoted or not); returns the text (possibly empty).
    fn label(&mut self) -> Result<String> {
        self.skip()?;
        if self.peek() == Some(b'\'') {
            self.i += 1;
            let mut out = Vec::new();
            loop {
                match self.s.get(self.i) {
                    None => return err("wrong number of single quotes around labels"),
                    Some(b'\'') => {
                        if self.s.get(self.i + 1) == Some(&b'\'') {
                            out.push(b'\'');
                            self.i += 2;
                        } else {
                            self.i += 1;
                            break;
                        }
                    }
                    Some(&c) => {
                        out.push(c);
                        self.i += 1;
                    }
                }
            }
            return String::from_utf8(out).map_err(|_| Error::Newick("invalid UTF-8".into()));
        }
        let mut out = Vec::new();
        while let Some(c) = self.peek() {
            match c {
                b'(' | b')' | b',' | b':' | b';' => break,
                b'[' => self.skip()?,
                b' ' | b'\t' | b'\n' | b'\r' => self.i += 1,
                _ => {
                    out.push(c);
                    self.i += 1;
                }
            }
        }
        String::from_utf8(out).map_err(|_| Error::Newick("invalid UTF-8".into()))
    }

    /// If the next token is `:`, read a branch length.
    fn length(&mut self) -> Result<Option<f64>> {
        self.skip()?;
        if self.peek() != Some(b':') {
            return Ok(None);
        }
        self.i += 1;
        let mut txt = String::new();
        loop {
            self.skip()?;
            match self.peek() {
                Some(b'(' | b')' | b',' | b';' | b':') | None => break,
                Some(c) => {
                    txt.push(c as char);
                    self.i += 1;
                }
            }
        }
        match txt.parse::<f64>() {
            Ok(v) if v.is_finite() => Ok(Some(v)),
            _ => err(format!("invalid branch length '{txt}'")),
        }
    }
}

/// Parse the first tree of a Newick string like `ape::read.tree(text = s)`.
///
/// The result is in cladewise order with `ape` numbering (see
/// [`crate::tree`]).  See the [module documentation](self) for the supported
/// syntax and the intentional differences.
pub fn parse(text: &str) -> Result<Tree> {
    let mut c = Cursor {
        s: text.as_bytes(),
        i: 0,
    };
    c.skip()?;
    if c.peek() != Some(b'(') {
        return err("tree must start with '(' (single-tip trees are not supported)");
    }
    // provisional ids: tips 0..; internal nodes encoded as TIP_LIMIT + k
    const INTERNAL: usize = 1 << 40;
    let mut edge: Vec<[usize; 2]> = Vec::new();
    let mut len: Vec<Option<f64>> = Vec::new();
    let mut tip_label: Vec<String> = Vec::new();
    let mut node_label: Vec<String> = Vec::new();
    let mut root_edge: Option<f64> = None;
    let mut stack: Vec<Frame> = Vec::new();
    let mut n_internal = 0usize;
    // `expect_node`: true when a node (tip or '(') must come next.
    let mut expect_node = true;
    let mut done = false;

    while !done {
        c.skip()?;
        if expect_node {
            match c.peek() {
                Some(b'(') => {
                    c.i += 1;
                    let id = n_internal;
                    n_internal += 1;
                    node_label.push(String::new());
                    let edge_row = stack.last_mut().map(|f| {
                        f.children += 1;
                        let row = edge.len();
                        edge.push([INTERNAL + f.id, INTERNAL + id]);
                        len.push(None);
                        row
                    });
                    stack.push(Frame {
                        id,
                        edge_row,
                        children: 0,
                    });
                }
                Some(_) => {
                    // a tip
                    let lab = c.label()?;
                    if lab.is_empty() {
                        return err(format!("empty tip label at position {}", c.i));
                    }
                    let l = c.length()?;
                    let Some(f) = stack.last_mut() else {
                        return err("unexpected tip outside parentheses");
                    };
                    f.children += 1;
                    let tip = tip_label.len();
                    tip_label.push(lab);
                    edge.push([INTERNAL + f.id, tip]);
                    len.push(l);
                    expect_node = false;
                }
                None => return err("unexpected end of input (missing ';' or ')')"),
            }
        } else {
            match c.peek() {
                Some(b',') => {
                    c.i += 1;
                    expect_node = true;
                }
                Some(b')') => {
                    c.i += 1;
                    let f = stack.pop().ok_or_else(|| {
                        Error::Newick("unbalanced parentheses".into())
                    })?;
                    if f.children < 2 {
                        return err(
                            "singleton (one-child) internal nodes are not supported",
                        );
                    }
                    let lab = c.label()?;
                    let l = c.length()?;
                    node_label[f.id] = lab;
                    match f.edge_row {
                        Some(row) => len[row] = l,
                        None => root_edge = l,
                    }
                    if stack.is_empty() {
                        c.skip()?;
                        if c.peek() != Some(b';') {
                            return err("missing ';' after the tree");
                        }
                        done = true;
                    }
                }
                Some(b';') => return err("unbalanced parentheses"),
                Some(ch) => {
                    return err(format!(
                        "unexpected character '{}' at position {}",
                        ch as char, c.i
                    ));
                }
                None => return err("unexpected end of input (missing ';' or ')')"),
            }
        }
    }

    let n_tips = tip_label.len();
    {
        let mut seen = std::collections::HashSet::new();
        for l in &tip_label {
            if !seen.insert(l.as_str()) {
                return err(format!("duplicated tip label '{l}'"));
            }
        }
    }
    let mut edge_length = Vec::with_capacity(len.len());
    for (k, l) in len.iter().enumerate() {
        match l {
            Some(v) => edge_length.push(*v),
            None => {
                return err(format!(
                    "missing branch length (edge {k}); treeWAS needs branch lengths"
                ));
            }
        }
    }
    let edge: Vec<[u32; 2]> = edge
        .iter()
        .map(|&[p, ch]| {
            let map = |x: usize| {
                if x >= INTERNAL {
                    (n_tips + (x - INTERNAL)) as u32
                } else {
                    x as u32
                }
            };
            [map(p), map(ch)]
        })
        .collect();
    let node_label = if node_label.iter().all(|l| l.is_empty()) {
        None
    } else {
        Some(node_label)
    };
    Tree::new(
        n_tips,
        edge,
        edge_length,
        tip_label,
        node_label,
        root_edge,
        Order::Cladewise,
    )
}

fn quote(label: &str) -> String {
    if label
        .chars()
        .any(|c| matches!(c, '(' | ')' | '[' | ']' | '\'' | ':' | ';' | ',') || c.is_whitespace())
    {
        format!("'{}'", label.replace('\'', "''"))
    } else {
        label.to_string()
    }
}

/// Serialise a tree to Newick (children in edge-row order, branch lengths
/// with shortest round-trip precision).  Intended for tests and debugging.
pub fn to_newick(tree: &Tree) -> String {
    let ch = tree.child_edges();
    let mut out = String::new();
    // iterative: (node, next child index, edge row into node)
    let mut stack: Vec<(u32, usize)> = vec![(tree.root(), 0)];
    let mut in_edge: Vec<Option<usize>> = vec![None];
    while let Some(top) = stack.last_mut() {
        let (v, j) = *top;
        let kids = &ch[v as usize];
        if j == 0 && !tree.is_tip(v) {
            out.push('(');
        }
        if tree.is_tip(v) {
            out.push_str(&quote(&tree.tip_label[v as usize]));
            if let Some(Some(e)) = in_edge.last() {
                out.push_str(&format!(":{}", tree.edge_length[*e]));
            }
            stack.pop();
            in_edge.pop();
            continue;
        }
        if j < kids.len() {
            if j > 0 {
                out.push(',');
            }
            top.1 += 1;
            let e = kids[j] as usize;
            stack.push((tree.edge[e][1], 0));
            in_edge.push(Some(e));
        } else {
            out.push(')');
            if let Some(nl) = &tree.node_label {
                out.push_str(&quote(&nl[v as usize - tree.n_tips]));
            }
            match in_edge.last() {
                Some(Some(e)) => out.push_str(&format!(":{}", tree.edge_length[*e])),
                _ => {
                    if let Some(r) = tree.root_edge {
                        out.push_str(&format!(":{r}"));
                    }
                }
            }
            stack.pop();
            in_edge.pop();
        }
    }
    out.push(';');
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_numbering() {
        let t = parse("((a:1,b:2)x:3,(c:4,d:5)y:6)root;").unwrap();
        assert_eq!(t.tip_label, vec!["a", "b", "c", "d"]);
        assert_eq!(
            t.node_label.as_ref().unwrap(),
            &vec!["root", "x", "y"]
        );
        assert_eq!(t.root_edge, None);
    }

    #[test]
    fn quoted_comments_whitespace() {
        let t = parse("( 'a b':1 , c_d:2[note], ( 'e''f':1, g :1 )n1:0.5 );").unwrap();
        assert_eq!(t.tip_label, vec!["a b", "c_d", "e'f", "g"]);
        assert_eq!(t.node_label.as_ref().unwrap(), &vec!["", "n1"]);
    }

    #[test]
    fn root_edge_and_exponent() {
        let t = parse("(a:1e-3,b:+2,c:3):0.3;").unwrap();
        assert_eq!(t.root_edge, Some(0.3));
        assert_eq!(t.edge_length, vec![0.001, 2.0, 3.0]);
        assert!(t.is_rooted());
    }

    #[test]
    fn errors() {
        assert!(parse("(a,b);").is_err()); // no lengths
        assert!(parse("(a:1,(b:1):1);").is_err()); // singleton
        assert!(parse("(a:1,a:1);").is_err()); // duplicate
        assert!(parse("(a:1,b:1;").is_err());
        assert!(parse("(a:1,b:1)").is_err());
        assert!(parse("(a:1,:1);").is_err());
        assert!(parse("(a:1,'b:1);").is_err());
        assert!(parse("").is_err());
    }

    #[test]
    fn roundtrip() {
        let s = "((a:1,b:2.5)x:3,(c:4,'d e':5)y:6)root:0.25;";
        let t = parse(s).unwrap();
        assert_eq!(to_newick(&t), s);
    }

    #[test]
    fn deep_caterpillar_does_not_overflow() {
        let n = 50_000;
        let mut s = String::new();
        for _ in 0..n {
            s.push('(');
        }
        s.push_str("t0:1");
        for i in 1..=n {
            s.push_str(&format!(",t{i}:1):1"));
        }
        s.push(';');
        let t = parse(&s).unwrap();
        assert_eq!(t.n_tips, n + 1);
        assert_eq!(t.preorder().count(), t.n_nodes());
    }
}
