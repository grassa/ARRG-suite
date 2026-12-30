use anyhow::{bail, ensure, Context, Result};
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_double, c_int, c_void};
use std::path::Path;
use std::ptr::{self, NonNull};

pub const TSK_NULL: i32 = -1;
pub const TSK_NODE_IS_SAMPLE: u32 = 1;

const TSK_CHECK_EDGE_ORDERING: u32 = 1 << 0;
const TSK_CHECK_SITE_ORDERING: u32 = 1 << 1;
const TSK_CHECK_SITE_DUPLICATES: u32 = 1 << 2;
const TSK_CHECK_MUTATION_ORDERING: u32 = 1 << 3;
const TSK_CHECK_INDIVIDUAL_ORDERING: u32 = 1 << 4;
const TSK_CHECK_MIGRATION_ORDERING: u32 = 1 << 5;
const TSK_CHECK_TREES: u32 = 1 << 7;

#[repr(C)]
struct OpaqueTskTableCollection {
    _private: [u8; 0],
}

extern "C" {
    fn arrg_tsk_tables_new(
        sequence_length: c_double,
        out: *mut *mut OpaqueTskTableCollection,
    ) -> c_int;
    fn arrg_tsk_tables_free(self_: *mut OpaqueTskTableCollection);
    fn arrg_tsk_tables_sort(self_: *mut OpaqueTskTableCollection) -> c_int;
    fn arrg_tsk_tables_build_index(self_: *mut OpaqueTskTableCollection) -> c_int;
    fn arrg_tsk_tables_has_index(self_: *const OpaqueTskTableCollection) -> bool;
    fn arrg_tsk_tables_check_integrity(
        self_: *const OpaqueTskTableCollection,
        options: u32,
    ) -> i32;
    fn arrg_tsk_tables_dump(
        self_: *const OpaqueTskTableCollection,
        filename: *const c_char,
    ) -> c_int;
    fn arrg_tsk_tables_load(
        filename: *const c_char,
        out: *mut *mut OpaqueTskTableCollection,
    ) -> c_int;
    fn arrg_tsk_tables_set_time_units(
        self_: *mut OpaqueTskTableCollection,
        units: *const c_char,
        len: usize,
    ) -> c_int;
    fn arrg_tsk_tables_add_population(
        self_: *mut OpaqueTskTableCollection,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_add_individual(
        self_: *mut OpaqueTskTableCollection,
        flags: u32,
        location: *const c_double,
        location_len: usize,
        parents: *const i32,
        parents_len: usize,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_add_node(
        self_: *mut OpaqueTskTableCollection,
        flags: u32,
        time: c_double,
        population: i32,
        individual: i32,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_add_edge(
        self_: *mut OpaqueTskTableCollection,
        left: c_double,
        right: c_double,
        parent: i32,
        child: i32,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_add_site(
        self_: *mut OpaqueTskTableCollection,
        position: c_double,
        ancestral_state: *const c_char,
        anc_len: usize,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_add_mutation(
        self_: *mut OpaqueTskTableCollection,
        site: i32,
        node: i32,
        parent: i32,
        time: c_double,
        derived_state: *const c_char,
        der_len: usize,
        metadata: *const c_char,
        metadata_len: usize,
    ) -> i32;
    fn arrg_tsk_tables_compute_mutation_parents(self_: *mut OpaqueTskTableCollection) -> c_int;
    fn arrg_tsk_tables_sequence_length(self_: *const OpaqueTskTableCollection) -> c_double;
    fn arrg_tsk_tables_num_nodes(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_num_edges(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_num_sites(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_num_mutations(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_num_individuals(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_num_populations(self_: *const OpaqueTskTableCollection) -> usize;
    fn arrg_tsk_tables_node_at(
        self_: *const OpaqueTskTableCollection,
        idx: usize,
        flags: *mut u32,
        time: *mut c_double,
        population: *mut i32,
        individual: *mut i32,
        metadata: *mut *const c_char,
        metadata_len: *mut usize,
    ) -> c_int;
    fn arrg_tsk_tables_edge_at(
        self_: *const OpaqueTskTableCollection,
        idx: usize,
        left: *mut c_double,
        right: *mut c_double,
        parent: *mut i32,
        child: *mut i32,
    ) -> c_int;
    fn arrg_tsk_unknown_time() -> c_double;
    fn arrg_tsk_strerror(err: c_int) -> *const c_char;
}

fn tsk_err_msg(code: i32) -> String {
    unsafe {
        let ptr = arrg_tsk_strerror(code);
        if ptr.is_null() {
            format!("unknown tskit error ({})", code)
        } else {
            CStr::from_ptr(ptr).to_string_lossy().into_owned()
        }
    }
}

fn check_tsk_ret(code: i32, op: &str) -> Result<()> {
    if code < 0 {
        bail!("tskit {} failed ({}): {}", op, code, tsk_err_msg(code));
    }
    Ok(())
}

fn path_to_cstring(path: &Path) -> Result<CString> {
    let s = path
        .to_str()
        .with_context(|| format!("path is not valid UTF-8: {}", path.display()))?;
    CString::new(s).with_context(|| format!("path contains interior NUL byte: {}", path.display()))
}

#[derive(Debug, Clone, PartialEq)]
pub struct TskitNode {
    pub id: i32,
    pub flags: u32,
    pub time: f64,
    pub population: i32,
    pub individual: i32,
    pub metadata: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TskitEdge {
    pub id: i32,
    pub left: f64,
    pub right: f64,
    pub parent: i32,
    pub child: i32,
}

/// Safe RAII wrapper around C `tsk_table_collection_t`.
pub struct TskitTables {
    ptr: NonNull<OpaqueTskTableCollection>,
}

unsafe impl Send for TskitTables {}

impl Drop for TskitTables {
    fn drop(&mut self) {
        unsafe {
            arrg_tsk_tables_free(self.ptr.as_ptr());
        }
    }
}

impl TskitTables {
    pub fn new(sequence_length: f64) -> Result<Self> {
        ensure!(
            sequence_length.is_finite() && sequence_length > 0.0,
            "sequence_length must be finite and > 0, got {}",
            sequence_length
        );
        let mut raw: *mut OpaqueTskTableCollection = ptr::null_mut();
        let ret = unsafe { arrg_tsk_tables_new(sequence_length, &mut raw) };
        check_tsk_ret(ret, "table_collection_init")?;
        let ptr = NonNull::new(raw).context("tskit returned null table collection")?;
        Ok(Self { ptr })
    }

    pub fn set_time_units(&mut self, units: &str) -> Result<()> {
        let bytes = units.as_bytes();
        let ret = unsafe {
            arrg_tsk_tables_set_time_units(
                self.ptr.as_ptr(),
                bytes.as_ptr() as *const c_char,
                bytes.len(),
            )
        };
        check_tsk_ret(ret, "set_time_units")
    }

    pub fn add_population(&mut self, metadata: &[u8]) -> Result<i32> {
        let id = unsafe {
            arrg_tsk_tables_add_population(
                self.ptr.as_ptr(),
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_population")?;
        Ok(id)
    }

    pub fn add_individual(
        &mut self,
        flags: u32,
        location: &[f64],
        parents: &[i32],
        metadata: &[u8],
    ) -> Result<i32> {
        let id = unsafe {
            arrg_tsk_tables_add_individual(
                self.ptr.as_ptr(),
                flags,
                location.as_ptr(),
                location.len(),
                parents.as_ptr(),
                parents.len(),
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_individual")?;
        Ok(id)
    }

    pub fn add_node(
        &mut self,
        flags: u32,
        time: f64,
        population: i32,
        individual: i32,
        metadata: &[u8],
    ) -> Result<i32> {
        ensure!(
            time.is_finite() && time >= 0.0,
            "heterochronous node time must be finite and >= 0.0, got {}",
            time
        );
        let id = unsafe {
            arrg_tsk_tables_add_node(
                self.ptr.as_ptr(),
                flags,
                time,
                population,
                individual,
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_node")?;
        Ok(id)
    }

    pub fn add_edge(&mut self, left: f64, right: f64, parent: i32, child: i32) -> Result<i32> {
        self.add_edge_with_metadata(left, right, parent, child, &[])
    }

    pub fn add_edge_with_metadata(
        &mut self,
        left: f64,
        right: f64,
        parent: i32,
        child: i32,
        metadata: &[u8],
    ) -> Result<i32> {
        let seq_len = self.sequence_length();
        ensure!(
            left.is_finite() && right.is_finite() && left >= 0.0 && left < right && right <= seq_len,
            "invalid edge interval [{}, {}) for sequence_length {}",
            left,
            right,
            seq_len
        );
        let id = unsafe {
            arrg_tsk_tables_add_edge(
                self.ptr.as_ptr(),
                left,
                right,
                parent,
                child,
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_edge")?;
        Ok(id)
    }

    pub fn add_site(
        &mut self,
        position: f64,
        ancestral_state: &[u8],
        metadata: &[u8],
    ) -> Result<i32> {
        let seq_len = self.sequence_length();
        ensure!(
            position.is_finite() && position >= 0.0 && position < seq_len,
            "invalid site position {} for sequence_length {}",
            position,
            seq_len
        );
        let id = unsafe {
            arrg_tsk_tables_add_site(
                self.ptr.as_ptr(),
                position,
                ancestral_state.as_ptr() as *const c_char,
                ancestral_state.len(),
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_site")?;
        Ok(id)
    }

    pub fn add_mutation(
        &mut self,
        site: i32,
        node: i32,
        parent: i32,
        time: Option<f64>,
        derived_state: &[u8],
        metadata: &[u8],
    ) -> Result<i32> {
        let mut_time = match time {
            Some(t) => {
                ensure!(
                    t.is_finite() && t >= 0.0,
                    "mutation time must be finite and >= 0.0, got {}",
                    t
                );
                t
            }
            None => unsafe { arrg_tsk_unknown_time() },
        };
        let id = unsafe {
            arrg_tsk_tables_add_mutation(
                self.ptr.as_ptr(),
                site,
                node,
                parent,
                mut_time,
                derived_state.as_ptr() as *const c_char,
                derived_state.len(),
                metadata.as_ptr() as *const c_char,
                metadata.len(),
            )
        };
        check_tsk_ret(id, "add_mutation")?;
        Ok(id)
    }

    pub fn compute_mutation_parents(&mut self) -> Result<()> {
        let ret = unsafe { arrg_tsk_tables_compute_mutation_parents(self.ptr.as_ptr()) };
        check_tsk_ret(ret, "compute_mutation_parents")
    }

    pub fn sort(&mut self) -> Result<()> {
        let ret = unsafe { arrg_tsk_tables_sort(self.ptr.as_ptr()) };
        check_tsk_ret(ret, "sort_and_build_index")
    }

    pub fn build_index(&mut self) -> Result<()> {
        let ret = unsafe { arrg_tsk_tables_build_index(self.ptr.as_ptr()) };
        check_tsk_ret(ret, "build_index")
    }

    pub fn has_index(&self) -> bool {
        unsafe { arrg_tsk_tables_has_index(self.ptr.as_ptr()) }
    }

    pub fn check_integrity(&self) -> Result<()> {
        let flags = if self.has_index() {
            TSK_CHECK_TREES | TSK_CHECK_INDIVIDUAL_ORDERING
        } else {
            TSK_CHECK_EDGE_ORDERING
                | TSK_CHECK_SITE_ORDERING
                | TSK_CHECK_SITE_DUPLICATES
                | TSK_CHECK_MUTATION_ORDERING
                | TSK_CHECK_INDIVIDUAL_ORDERING
                | TSK_CHECK_MIGRATION_ORDERING
        };
        let ret = unsafe { arrg_tsk_tables_check_integrity(self.ptr.as_ptr(), flags) };
        check_tsk_ret(ret, "check_integrity")
    }

    pub fn dump(&self, path: impl AsRef<Path>) -> Result<()> {
        let path = path.as_ref();
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let c_path = path_to_cstring(path)?;
        let ret = unsafe { arrg_tsk_tables_dump(self.ptr.as_ptr(), c_path.as_ptr()) };
        check_tsk_ret(ret, "dump")
    }

    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let c_path = path_to_cstring(path.as_ref())?;
        let mut raw: *mut OpaqueTskTableCollection = ptr::null_mut();
        let ret = unsafe { arrg_tsk_tables_load(c_path.as_ptr(), &mut raw) };
        check_tsk_ret(ret, "load")?;
        let ptr = NonNull::new(raw).context("tskit load returned null pointer")?;
        Ok(Self { ptr })
    }

    pub fn sequence_length(&self) -> f64 {
        unsafe { arrg_tsk_tables_sequence_length(self.ptr.as_ptr()) }
    }

    pub fn num_nodes(&self) -> usize {
        unsafe { arrg_tsk_tables_num_nodes(self.ptr.as_ptr()) }
    }

    pub fn num_edges(&self) -> usize {
        unsafe { arrg_tsk_tables_num_edges(self.ptr.as_ptr()) }
    }

    pub fn num_sites(&self) -> usize {
        unsafe { arrg_tsk_tables_num_sites(self.ptr.as_ptr()) }
    }

    pub fn num_mutations(&self) -> usize {
        unsafe { arrg_tsk_tables_num_mutations(self.ptr.as_ptr()) }
    }

    pub fn num_individuals(&self) -> usize {
        unsafe { arrg_tsk_tables_num_individuals(self.ptr.as_ptr()) }
    }

    pub fn num_populations(&self) -> usize {
        unsafe { arrg_tsk_tables_num_populations(self.ptr.as_ptr()) }
    }

    pub fn node_at(&self, idx: usize) -> Result<TskitNode> {
        let mut flags: u32 = 0;
        let mut time: f64 = 0.0;
        let mut population: i32 = TSK_NULL;
        let mut individual: i32 = TSK_NULL;
        let mut meta_ptr: *const c_char = ptr::null();
        let mut meta_len: usize = 0;
        let ret = unsafe {
            arrg_tsk_tables_node_at(
                self.ptr.as_ptr(),
                idx,
                &mut flags,
                &mut time,
                &mut population,
                &mut individual,
                &mut meta_ptr,
                &mut meta_len,
            )
        };
        check_tsk_ret(ret, "node_at")?;
        let metadata = if meta_len == 0 || meta_ptr.is_null() {
            Vec::new()
        } else {
            unsafe { std::slice::from_raw_parts(meta_ptr as *const u8, meta_len).to_vec() }
        };
        Ok(TskitNode {
            id: idx as i32,
            flags,
            time,
            population,
            individual,
            metadata,
        })
    }

    pub fn nodes(&self) -> Vec<TskitNode> {
        (0..self.num_nodes())
            .filter_map(|i| self.node_at(i).ok())
            .collect()
    }

    pub fn node_times(&self) -> Vec<f64> {
        self.nodes().into_iter().map(|n| n.time).collect()
    }

    pub fn node_flags(&self) -> Vec<u32> {
        self.nodes().into_iter().map(|n| n.flags).collect()
    }

    pub fn sample_ids(&self) -> Vec<i32> {
        self.nodes()
            .into_iter()
            .filter(|n| (n.flags & TSK_NODE_IS_SAMPLE) != 0)
            .map(|n| n.id)
            .collect()
    }

    pub fn num_samples(&self) -> usize {
        self.sample_ids().len()
    }

    pub fn edges(&self) -> Vec<TskitEdge> {
        let n = self.num_edges();
        let mut out = Vec::with_capacity(n);
        for idx in 0..n {
            let mut left = 0.0;
            let mut right = 0.0;
            let mut parent = TSK_NULL;
            let mut child = TSK_NULL;
            let ret = unsafe {
                arrg_tsk_tables_edge_at(
                    self.ptr.as_ptr(),
                    idx,
                    &mut left,
                    &mut right,
                    &mut parent,
                    &mut child,
                )
            };
            if ret == 0 {
                out.push(TskitEdge {
                    id: idx as i32,
                    left,
                    right,
                    parent,
                    child,
                });
            }
        }
        out
    }

    /// Returns true if `node_id` participates in zero edges overlapping `(left, right)`.
    pub fn is_node_isolated_on_interval(&self, node_id: i32, left: f64, right: f64) -> Result<bool> {
        ensure!(
            node_id >= 0 && (node_id as usize) < self.num_nodes(),
            "node_id {} out of range (num_nodes={})",
            node_id,
            self.num_nodes()
        );
        ensure!(
            left.is_finite() && right.is_finite() && left < right,
            "invalid interval [{}, {})",
            left,
            right
        );
        for edge in self.edges() {
            if (edge.parent == node_id || edge.child == node_id)
                && edge.left < right
                && edge.right > left
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Returns all sample node IDs that have no edges anywhere in the table collection.
    pub fn isolated_samples(&self) -> Vec<i32> {
        let edges = self.edges();
        self.sample_ids()
            .into_iter()
            .filter(|&sid| !edges.iter().any(|e| e.parent == sid || e.child == sid))
            .collect()
    }
}

/// Extracts a haplotype_id from node metadata (supports JSON `{"haplotype_id": "..."}` or raw UTF-8).
pub fn parse_node_haplotype_id(metadata: &[u8]) -> Option<String> {
    if metadata.is_empty() {
        return None;
    }
    if let Ok(val) = serde_json::from_slice::<serde_json::Value>(metadata) {
        if let Some(h) = val.get("haplotype_id").and_then(|v| v.as_str()) {
            return Some(h.to_string());
        }
    }
    std::str::from_utf8(metadata)
        .ok()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToString::to_string)
}

#[allow(dead_code)]
fn _assert_c_void(_p: *const c_void) {}

#[cfg(test)]
mod tests {
    use super::*;
    use std::process::Command;
    use tempfile::tempdir;

    #[test]
    fn test_tskit_roundtrip_and_heterochronous_isolated_samples() {
        let dir = tempdir().unwrap();
        let trees_path = dir.path().join("test.trees");

        let mut tables = TskitTables::new(1000.0).unwrap();
        tables.set_time_units("generations").unwrap();
        let pop0 = tables.add_population(b"{\"name\":\"pop0\"}").unwrap();
        let ind0 = tables.add_individual(0, &[10.0, 20.0], &[], b"ind0").unwrap();
        let ind1 = tables.add_individual(0, &[11.0, 21.0], &[], b"ind1").unwrap();

        // Two modern samples at time 0.0, one herbarium sample at time 50.0, one isolated Z=0 sample
        let n0 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, pop0, ind0, br#"{"haplotype_id":"h0"}"#)
            .unwrap();
        let n1 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, pop0, ind0, br#"{"haplotype_id":"h1"}"#)
            .unwrap();
        let n2 = tables
            .add_node(TSK_NODE_IS_SAMPLE, 50.0, pop0, ind1, br#"{"haplotype_id":"h_herb"}"#)
            .unwrap();
        let n_iso = tables
            .add_node(TSK_NODE_IS_SAMPLE, 0.0, pop0, ind1, br#"{"haplotype_id":"h_iso"}"#)
            .unwrap();

        let n_anc0 = tables.add_node(0, 120.0, pop0, TSK_NULL, &[]).unwrap();
        let n_root = tables.add_node(0, 250.0, pop0, TSK_NULL, &[]).unwrap();

        // Add edges unsorted to verify sort()
        tables.add_edge(0.0, 1000.0, n_root, n_anc0).unwrap();
        tables.add_edge(0.0, 1000.0, n_root, n2).unwrap();
        tables.add_edge(0.0, 1000.0, n_anc0, n1).unwrap();
        tables.add_edge(0.0, 1000.0, n_anc0, n0).unwrap();

        let s0 = tables.add_site(250.0, b"A", &[]).unwrap();
        let _m0 = tables.add_mutation(s0, n_anc0, TSK_NULL, Some(150.0), b"G", &[]).unwrap();

        tables.sort().unwrap();
        tables.check_integrity().unwrap();
        tables.dump(&trees_path).unwrap();

        let loaded = TskitTables::load(&trees_path).unwrap();
        loaded.check_integrity().unwrap();
        assert_eq!(loaded.sequence_length(), 1000.0);
        assert_eq!(loaded.num_nodes(), 6);
        assert_eq!(loaded.num_edges(), 4);
        assert_eq!(loaded.num_samples(), 4);
        assert_eq!(loaded.num_sites(), 1);
        assert_eq!(loaded.num_mutations(), 1);
        assert_eq!(loaded.num_individuals(), 2);
        assert_eq!(loaded.num_populations(), 1);
        assert_eq!(loaded.node_times()[2], 50.0);
        assert_eq!(loaded.isolated_samples(), vec![n_iso]);
        assert!(loaded.is_node_isolated_on_interval(n_iso, 0.0, 1000.0).unwrap());
        assert!(!loaded.is_node_isolated_on_interval(n0, 0.0, 1000.0).unwrap());

        // Optional verification with Python tskit if available
        let py = Path::new("/Users/cg/cannabaceae/ARRG/code/arrg_refs/.venv/bin/python");
        if py.exists() {
            let out = Command::new(py)
                .arg("-c")
                .arg(format!(
                    "import tskit; ts = tskit.load('{}'); assert ts.num_samples == 4; assert ts.num_edges == 4; assert ts.sequence_length == 1000.0; print('OK')",
                    trees_path.display()
                ))
                .output();
            if let Ok(out) = out {
                assert!(
                    out.status.success(),
                    "python tskit verification failed: {}",
                    String::from_utf8_lossy(&out.stderr)
                );
            }
        }
    }
}
