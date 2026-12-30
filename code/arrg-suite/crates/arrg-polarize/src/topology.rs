use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

/// A node in an unrooted phylogenetic tree relating focal taxon `F` and `M >= 1` outgroups.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeNode {
    pub id: usize,
    pub name: Option<String>,
    pub is_leaf: bool,
    /// Neighboring `(neighbor_node_id, branch_id)` pairs in the unrooted graph.
    pub neighbors: Vec<(usize, usize)>,
}

/// An undirected branch in `OutgroupTree`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TreeBranch {
    pub id: usize,
    pub node_a: usize,
    pub node_b: usize,
    pub default_length: f64,
    pub label: String,
}

/// Precomputed directed pruning step from child -> parent toward a chosen root.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PruningEdge {
    pub parent: usize,
    pub child: usize,
    pub branch_id: usize,
}

/// Phylogenetic topology relating focal taxon `F` and `M >= 1` outgroups `O_1 .. O_M`.
///
/// Supports both:
/// - Arbitrary unrooted (or rooted-binary, automatically unrooted) Newick trees `(F, O1, ..., OM)`
/// - Automatic unrooted ladderized topology `(((F, O1), O2), ..., OM)` for any `M >= 1`
///   (`M=1` -> 1 branch, `M=2` -> 3 branches, `M=3` -> 5 branches, `M>=4` -> `2M - 1` branches).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OutgroupTree {
    pub focal_name: String,
    pub outgroup_names: Vec<String>,
    pub focal_node: usize,
    pub outgroup_nodes: Vec<usize>,
    pub root_node: usize,
    pub nodes: Vec<TreeNode>,
    pub branches: Vec<TreeBranch>,
    /// Post-order list of `(parent, child, branch_id)` edges directed from `root_node` to leaves.
    /// Evaluating in reverse order (or iterating `post_order` bottom-up) visits children before parents.
    pub post_order_edges: Vec<PruningEdge>,
    /// Children per node in the rooted traversal view from `root_node`.
    pub children_of: Vec<Vec<(usize, usize)>>,
    /// Post-order node traversal sequence (children before parents, ending with `root_node`).
    pub post_order_nodes: Vec<usize>,
}

impl OutgroupTree {
    /// Builds the canonical unrooted ladderized topology `(((F, O1), O2), ..., OM)` for `M >= 1`.
    ///
    /// Branch counts match `2M - 1`:
    /// - `M=1`: 1 branch `d_0 = (F, O_1)`
    /// - `M=2`: 3 branches `d_0 = (N_1, F), d_1 = (N_1, O_1), d_2 = (N_1, O_2)`
    /// - `M=3`: 5 branches `d_0 = (N_1, F), d_1 = (N_1, O_1), d_2 = (N_2, N_1), d_3 = (N_2, O_2), d_4 = (N_2, O_3)`
    /// - `M>=4`: `2M - 1` branches.
    pub fn ladderized(focal_name: impl Into<String>, outgroups: Vec<String>) -> Result<Self> {
        let focal_name = focal_name.into();
        let m = outgroups.len();
        if m == 0 {
            bail!("OutgroupTree::ladderized requires at least 1 outgroup");
        }
        let mut seen = HashSet::new();
        seen.insert(focal_name.clone());
        for o in &outgroups {
            if !seen.insert(o.clone()) {
                bail!("duplicate taxon name '{}' in OutgroupTree", o);
            }
        }

        let mut nodes = Vec::new();
        let mut branches = Vec::new();

        let add_node = |nodes: &mut Vec<TreeNode>, name: Option<String>, is_leaf: bool| -> usize {
            let id = nodes.len();
            nodes.push(TreeNode {
                id,
                name,
                is_leaf,
                neighbors: Vec::new(),
            });
            id
        };

        let add_branch =
            |nodes: &mut Vec<TreeNode>, branches: &mut Vec<TreeBranch>, u: usize, v: usize, len: f64, label: String| {
                let id = branches.len();
                branches.push(TreeBranch {
                    id,
                    node_a: u,
                    node_b: v,
                    default_length: len,
                    label,
                });
                nodes[u].neighbors.push((v, id));
                nodes[v].neighbors.push((u, id));
            };

        let focal_node = add_node(&mut nodes, Some(focal_name.clone()), true);
        let mut outgroup_nodes = Vec::with_capacity(m);
        for name in &outgroups {
            outgroup_nodes.push(add_node(&mut nodes, Some(name.clone()), true));
        }

        if m == 1 {
            add_branch(
                &mut nodes,
                &mut branches,
                focal_node,
                outgroup_nodes[0],
                0.05,
                "d0".to_string(),
            );
            return Self::finalize(
                focal_name,
                outgroups,
                focal_node,
                outgroup_nodes,
                focal_node,
                nodes,
                branches,
            );
        }

        // Internal nodes N_1 .. N_{M-1}
        let mut internal_nodes = Vec::with_capacity(m - 1);
        for k in 1..m {
            internal_nodes.push(add_node(&mut nodes, Some(format!("N{}", k)), false));
        }

        // N_1 connects to F (d_0) and O_1 (d_1)
        let n1 = internal_nodes[0];
        add_branch(&mut nodes, &mut branches, n1, focal_node, 0.05, "d0".to_string());
        add_branch(
            &mut nodes,
            &mut branches,
            n1,
            outgroup_nodes[0],
            0.05,
            "d1".to_string(),
        );

        // For M >= 3, chain N_k -- N_{k-1} and N_k -- O_k for k = 2..M-1 (1-based)
        for k in 2..m {
            let n_curr = internal_nodes[k - 1];
            let n_prev = internal_nodes[k - 2];
            let b_internal = branches.len();
            add_branch(
                &mut nodes,
                &mut branches,
                n_curr,
                n_prev,
                0.05,
                format!("d{}", b_internal),
            );
            let b_leaf = branches.len();
            add_branch(
                &mut nodes,
                &mut branches,
                n_curr,
                outgroup_nodes[k - 1],
                0.05,
                format!("d{}", b_leaf),
            );
        }

        // Finally, attach O_M to N_{M-1}
        let n_last = internal_nodes[m - 2];
        let b_last = branches.len();
        add_branch(
            &mut nodes,
            &mut branches,
            n_last,
            outgroup_nodes[m - 1],
            0.05,
            format!("d{}", b_last),
        );

        Self::finalize(
            focal_name,
            outgroups,
            focal_node,
            outgroup_nodes,
            n_last,
            nodes,
            branches,
        )
    }

    /// Convenience constructor for ladderized `O1 .. OM` outgroups named `"O1", ..., "OM"`.
    pub fn ladderized_count(num_outgroups: usize) -> Result<Self> {
        let outgroups = (1..=num_outgroups).map(|i| format!("O{}", i)).collect();
        Self::ladderized("F", outgroups)
    }

    /// Parses an arbitrary Newick tree string into an unrooted `OutgroupTree`.
    ///
    /// - `focal_name`: leaf name of the focal taxon (e.g. `"F"`).
    /// - `outgroup_order`: optional explicit order of outgroup leaf names. If `None`, uses leaf
    ///   encounter order from the Newick string (excluding `focal_name`).
    /// - If the parsed Newick has a degree-2 root (standard rooted binary format like
    ///   `(((F,O1),O2),O3);` or `(F,O1);`), it is automatically unrooted by contracting the degree-2
    ///   root and summing its two incident branch lengths, yielding `2M - 1` branches for binary trees.
    pub fn from_newick(
        newick: &str,
        focal_name: &str,
        outgroup_order: Option<&[String]>,
    ) -> Result<Self> {
        let parsed = parse_newick_ast(newick)?;
        let mut raw_nodes: Vec<RawNode> = Vec::new();
        let root_idx = flatten_raw_ast(&parsed, None, &mut raw_nodes);

        // Contract degree-2 root if present so binary Newick trees become properly unrooted.
        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); raw_nodes.len()];
        for (idx, rn) in raw_nodes.iter().enumerate() {
            if let Some((parent, len)) = rn.parent {
                let d = len.unwrap_or(0.05).max(1e-7);
                adj[idx].push((parent, d));
                adj[parent].push((idx, d));
            }
        }

        let mut active: Vec<bool> = vec![true; raw_nodes.len()];
        if adj[root_idx].len() == 2 {
            let (c1, d1) = adj[root_idx][0];
            let (c2, d2) = adj[root_idx][1];
            let combined = (d1 + d2).max(1e-7);
            adj[c1].retain(|&(n, _)| n != root_idx);
            adj[c2].retain(|&(n, _)| n != root_idx);
            adj[c1].push((c2, combined));
            adj[c2].push((c1, combined));
            adj[root_idx].clear();
            active[root_idx] = false;
        }

        // Contract any remaining degree-2 internal nodes (e.g. unlabelled unary wrappers).
        for idx in 0..raw_nodes.len() {
            if active[idx] && !raw_nodes[idx].is_leaf && adj[idx].len() == 2 {
                let (c1, d1) = adj[idx][0];
                let (c2, d2) = adj[idx][1];
                let combined = (d1 + d2).max(1e-7);
                adj[c1].retain(|&(n, _)| n != idx);
                adj[c2].retain(|&(n, _)| n != idx);
                adj[c1].push((c2, combined));
                adj[c2].push((c1, combined));
                adj[idx].clear();
                active[idx] = false;
            }
        }

        // Compact active nodes into TreeNode / TreeBranch
        let mut old_to_new = vec![usize::MAX; raw_nodes.len()];
        let mut nodes = Vec::new();
        let mut leaf_map: HashMap<String, usize> = HashMap::new();
        let mut discovered_leaves = Vec::new();

        for (old_id, rn) in raw_nodes.iter().enumerate() {
            if !active[old_id] {
                continue;
            }
            let new_id = nodes.len();
            old_to_new[old_id] = new_id;
            if rn.is_leaf {
                let name = rn
                    .name
                    .clone()
                    .with_context(|| "leaf node in Newick tree is missing a name")?;
                if leaf_map.insert(name.clone(), new_id).is_some() {
                    bail!("duplicate leaf '{}' in Newick tree", name);
                }
                discovered_leaves.push(name);
            }
            nodes.push(TreeNode {
                id: new_id,
                name: rn.name.clone(),
                is_leaf: rn.is_leaf,
                neighbors: Vec::new(),
            });
        }

        let mut branches = Vec::new();
        for (old_u, nbrs) in adj.iter().enumerate() {
            if !active[old_u] {
                continue;
            }
            let u = old_to_new[old_u];
            for &(old_v, len) in nbrs {
                if !active[old_v] || old_u >= old_v {
                    continue;
                }
                let v = old_to_new[old_v];
                let bid = branches.len();
                branches.push(TreeBranch {
                    id: bid,
                    node_a: u,
                    node_b: v,
                    default_length: len,
                    label: format!("d{}", bid),
                });
                nodes[u].neighbors.push((v, bid));
                nodes[v].neighbors.push((u, bid));
            }
        }

        let focal_node = *leaf_map
            .get(focal_name)
            .with_context(|| format!("focal taxon '{}' not found in Newick tree", focal_name))?;

        let outgroup_names: Vec<String> = match outgroup_order {
            Some(order) => order.to_vec(),
            None => discovered_leaves
                .into_iter()
                .filter(|n| n != focal_name)
                .collect(),
        };

        if outgroup_names.is_empty() {
            bail!("Newick tree must contain at least one outgroup leaf besides '{}'", focal_name);
        }

        let mut outgroup_nodes = Vec::with_capacity(outgroup_names.len());
        for oname in &outgroup_names {
            let nid = *leaf_map
                .get(oname)
                .with_context(|| format!("outgroup taxon '{}' not found in Newick tree", oname))?;
            outgroup_nodes.push(nid);
        }

        // Choose an internal node as root if available, else focal_node (M=1).
        let root_node = nodes
            .iter()
            .rev()
            .find(|n| !n.is_leaf)
            .map(|n| n.id)
            .unwrap_or(focal_node);

        Self::finalize(
            focal_name.to_string(),
            outgroup_names,
            focal_node,
            outgroup_nodes,
            root_node,
            nodes,
            branches,
        )
    }

    fn finalize(
        focal_name: String,
        outgroup_names: Vec<String>,
        focal_node: usize,
        outgroup_nodes: Vec<usize>,
        root_node: usize,
        nodes: Vec<TreeNode>,
        branches: Vec<TreeBranch>,
    ) -> Result<Self> {
        let n_nodes = nodes.len();
        let mut children_of = vec![Vec::new(); n_nodes];
        let mut post_order_edges = Vec::new();
        let mut post_order_nodes = Vec::new();
        let mut visited = vec![false; n_nodes];

        fn dfs(
            u: usize,
            parent: Option<(usize, usize)>,
            nodes: &[TreeNode],
            visited: &mut [bool],
            children_of: &mut [Vec<(usize, usize)>],
            post_order_edges: &mut Vec<PruningEdge>,
            post_order_nodes: &mut Vec<usize>,
        ) -> Result<()> {
            if visited[u] {
                bail!("cycle detected in OutgroupTree at node {}", u);
            }
            visited[u] = true;
            for &(v, branch_id) in &nodes[u].neighbors {
                if parent.map(|(p, _)| p) == Some(v) {
                    continue;
                }
                children_of[u].push((v, branch_id));
                dfs(
                    v,
                    Some((u, branch_id)),
                    nodes,
                    visited,
                    children_of,
                    post_order_edges,
                    post_order_nodes,
                )?;
                post_order_edges.push(PruningEdge {
                    parent: u,
                    child: v,
                    branch_id,
                });
            }
            post_order_nodes.push(u);
            Ok(())
        }

        dfs(
            root_node,
            None,
            &nodes,
            &mut visited,
            &mut children_of,
            &mut post_order_edges,
            &mut post_order_nodes,
        )?;

        if visited.iter().any(|&v| !v) {
            bail!("disconnected components in OutgroupTree");
        }

        Ok(Self {
            focal_name,
            outgroup_names,
            focal_node,
            outgroup_nodes,
            root_node,
            nodes,
            branches,
            post_order_edges,
            children_of,
            post_order_nodes,
        })
    }

    pub fn num_outgroups(&self) -> usize {
        self.outgroup_nodes.len()
    }

    pub fn num_branches(&self) -> usize {
        self.branches.len()
    }

    pub fn default_branch_lengths(&self) -> Vec<f64> {
        self.branches.iter().map(|b| b.default_length).collect()
    }
}

#[derive(Debug)]
struct AstNode {
    name: Option<String>,
    length: Option<f64>,
    children: Vec<AstNode>,
}

struct RawNode {
    name: Option<String>,
    is_leaf: bool,
    parent: Option<(usize, Option<f64>)>,
}

fn flatten_raw_ast(
    ast: &AstNode,
    parent: Option<(usize, Option<f64>)>,
    out: &mut Vec<RawNode>,
) -> usize {
    let idx = out.len();
    let is_leaf = ast.children.is_empty();
    out.push(RawNode {
        name: ast.name.clone(),
        is_leaf,
        parent,
    });
    for child in &ast.children {
        flatten_raw_ast(child, Some((idx, child.length)), out);
    }
    idx
}

fn parse_newick_ast(input: &str) -> Result<AstNode> {
    let s = input.trim();
    let s = s.strip_suffix(';').unwrap_or(s).trim();
    if s.is_empty() {
        bail!("empty Newick string");
    }
    let bytes = s.as_bytes();
    let mut pos = 0;
    let node = parse_subtree(bytes, &mut pos)?;
    skip_ws(bytes, &mut pos);
    if pos != bytes.len() {
        bail!(
            "unexpected trailing characters in Newick at byte {}: '{}'",
            pos,
            &s[pos..]
        );
    }
    Ok(node)
}

fn skip_ws(bytes: &[u8], pos: &mut usize) {
    while *pos < bytes.len() && bytes[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn parse_subtree(bytes: &[u8], pos: &mut usize) -> Result<AstNode> {
    skip_ws(bytes, pos);
    let mut children = Vec::new();
    if *pos < bytes.len() && bytes[*pos] == b'(' {
        *pos += 1;
        loop {
            children.push(parse_subtree(bytes, pos)?);
            skip_ws(bytes, pos);
            if *pos >= bytes.len() {
                bail!("unterminated '(' in Newick string");
            }
            if bytes[*pos] == b',' {
                *pos += 1;
            } else if bytes[*pos] == b')' {
                *pos += 1;
                break;
            } else {
                bail!(
                    "expected ',' or ')' in Newick at byte {}, found '{}'",
                    *pos,
                    bytes[*pos] as char
                );
            }
        }
    }
    skip_ws(bytes, pos);
    let name = parse_label(bytes, pos)?;
    skip_ws(bytes, pos);
    let length = if *pos < bytes.len() && bytes[*pos] == b':' {
        *pos += 1;
        skip_ws(bytes, pos);
        Some(parse_number(bytes, pos)?)
    } else {
        None
    };
    Ok(AstNode {
        name,
        length,
        children,
    })
}

fn parse_label(bytes: &[u8], pos: &mut usize) -> Result<Option<String>> {
    if *pos >= bytes.len() {
        return Ok(None);
    }
    if bytes[*pos] == b'\'' || bytes[*pos] == b'"' {
        let quote = bytes[*pos];
        *pos += 1;
        let start = *pos;
        while *pos < bytes.len() && bytes[*pos] != quote {
            *pos += 1;
        }
        if *pos >= bytes.len() {
            bail!("unterminated quoted label in Newick");
        }
        let s = std::str::from_utf8(&bytes[start..*pos])?.to_string();
        *pos += 1;
        return Ok(Some(s));
    }
    let start = *pos;
    while *pos < bytes.len() {
        let ch = bytes[*pos];
        if ch == b':' || ch == b',' || ch == b')' || ch == b'(' || ch == b';' || ch.is_ascii_whitespace() {
            break;
        }
        *pos += 1;
    }
    if *pos == start {
        Ok(None)
    } else {
        let s = std::str::from_utf8(&bytes[start..*pos])?.to_string();
        Ok(Some(s))
    }
}

fn parse_number(bytes: &[u8], pos: &mut usize) -> Result<f64> {
    let start = *pos;
    while *pos < bytes.len() {
        let ch = bytes[*pos];
        if ch == b',' || ch == b')' || ch == b';' || ch.is_ascii_whitespace() {
            break;
        }
        *pos += 1;
    }
    let s = std::str::from_utf8(&bytes[start..*pos])?;
    let val: f64 = s
        .parse()
        .with_context(|| format!("invalid branch length '{}' in Newick", s))?;
    if !val.is_finite() || val < 0.0 {
        bail!("invalid branch length '{}' in Newick", s);
    }
    Ok(val)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ladderized_branch_counts() {
        for (m, expected_branches) in [(1, 1), (2, 3), (3, 5), (4, 7), (5, 9)] {
            let tree = OutgroupTree::ladderized_count(m).unwrap();
            assert_eq!(tree.num_outgroups(), m);
            assert_eq!(tree.num_branches(), expected_branches);
            assert_eq!(tree.post_order_edges.len(), tree.nodes.len() - 1);
        }
    }

    #[test]
    fn test_newick_parsing_unrooting_and_branch_lengths() {
        let t3 = OutgroupTree::from_newick(
            "(((F:0.01, O1:0.03):0.05, O2:0.12):0.02, O3:0.25);",
            "F",
            Some(&["O1".into(), "O2".into(), "O3".into()]),
        )
        .unwrap();
        assert_eq!(t3.num_outgroups(), 3);
        assert_eq!(t3.num_branches(), 5);
        // O3 branch was merged across degree-2 root: 0.02 + 0.25 = 0.27
        let total: f64 = t3.default_branch_lengths().iter().sum();
        assert!((total - (0.01 + 0.03 + 0.05 + 0.12 + 0.27)).abs() < 1e-12);

        // Star / trifurcating Newick
        let t_star = OutgroupTree::from_newick("(F:0.1, O1:0.2, O2:0.3);", "F", None).unwrap();
        assert_eq!(t_star.num_outgroups(), 2);
        assert_eq!(t_star.num_branches(), 3);

        // 1 outgroup Newick
        let t1 = OutgroupTree::from_newick("(F:0.04, O1:0.06);", "F", None).unwrap();
        assert_eq!(t1.num_outgroups(), 1);
        assert_eq!(t1.num_branches(), 1);
        assert!((t1.default_branch_lengths()[0] - 0.10).abs() < 1e-12);
    }
}
