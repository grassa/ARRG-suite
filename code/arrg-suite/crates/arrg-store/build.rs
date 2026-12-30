use std::env;
use std::fs;
use std::path::PathBuf;

const SHIM_C: &str = r#"
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <tskit/core.h>
#include <tskit/tables.h>

int arrg_tsk_tables_new(double sequence_length, tsk_table_collection_t **out) {
    tsk_table_collection_t *tc = (tsk_table_collection_t *)calloc(1, sizeof(tsk_table_collection_t));
    if (tc == NULL) {
        return TSK_ERR_NO_MEMORY;
    }
    int ret = tsk_table_collection_init(tc, 0);
    if (ret != 0) {
        tsk_table_collection_free(tc);
        free(tc);
        return ret;
    }
    tc->sequence_length = sequence_length;
    *out = tc;
    return 0;
}

void arrg_tsk_tables_free(tsk_table_collection_t *self) {
    if (self != NULL) {
        tsk_table_collection_free(self);
        free(self);
    }
}

int arrg_tsk_tables_sort(tsk_table_collection_t *self) {
    int ret = tsk_table_collection_sort(self, NULL, 0);
    if (ret != 0) {
        return ret;
    }
    return tsk_table_collection_build_index(self, 0);
}

int arrg_tsk_tables_build_index(tsk_table_collection_t *self) {
    return tsk_table_collection_build_index(self, 0);
}

bool arrg_tsk_tables_has_index(const tsk_table_collection_t *self) {
    return tsk_table_collection_has_index(self, 0);
}

int32_t arrg_tsk_tables_check_integrity(const tsk_table_collection_t *self, uint32_t options) {
    return (int32_t)tsk_table_collection_check_integrity(self, (tsk_flags_t)options);
}

int arrg_tsk_tables_dump(const tsk_table_collection_t *self, const char *filename) {
    return tsk_table_collection_dump(self, filename, 0);
}

int arrg_tsk_tables_load(const char *filename, tsk_table_collection_t **out) {
    tsk_table_collection_t *tc = (tsk_table_collection_t *)calloc(1, sizeof(tsk_table_collection_t));
    if (tc == NULL) {
        return TSK_ERR_NO_MEMORY;
    }
    int ret = tsk_table_collection_load(tc, filename, 0);
    if (ret != 0) {
        tsk_table_collection_free(tc);
        free(tc);
        return ret;
    }
    *out = tc;
    return 0;
}

int arrg_tsk_tables_set_time_units(tsk_table_collection_t *self, const char *units, size_t len) {
    const char *safe_units = (len > 0 && units != NULL) ? units : "";
    return tsk_table_collection_set_time_units(self, safe_units, (tsk_size_t)len);
}

int32_t arrg_tsk_tables_add_population(
    tsk_table_collection_t *self,
    const char *metadata,
    size_t metadata_len
) {
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_population_table_add_row(&self->populations, safe_meta, (tsk_size_t)metadata_len);
}

int32_t arrg_tsk_tables_add_individual(
    tsk_table_collection_t *self,
    uint32_t flags,
    const double *location,
    size_t location_len,
    const int32_t *parents,
    size_t parents_len,
    const char *metadata,
    size_t metadata_len
) {
    const double dummy_loc = 0.0;
    const tsk_id_t dummy_parent = TSK_NULL;
    const double *safe_loc = (location_len > 0 && location != NULL) ? location : &dummy_loc;
    const tsk_id_t *safe_parents = (parents_len > 0 && parents != NULL) ? (const tsk_id_t *)parents : &dummy_parent;
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_individual_table_add_row(
        &self->individuals,
        (tsk_flags_t)flags,
        safe_loc,
        (tsk_size_t)location_len,
        safe_parents,
        (tsk_size_t)parents_len,
        safe_meta,
        (tsk_size_t)metadata_len
    );
}

int32_t arrg_tsk_tables_add_node(
    tsk_table_collection_t *self,
    uint32_t flags,
    double time,
    int32_t population,
    int32_t individual,
    const char *metadata,
    size_t metadata_len
) {
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_node_table_add_row(
        &self->nodes,
        (tsk_flags_t)flags,
        time,
        (tsk_id_t)population,
        (tsk_id_t)individual,
        safe_meta,
        (tsk_size_t)metadata_len
    );
}

int32_t arrg_tsk_tables_add_edge(
    tsk_table_collection_t *self,
    double left,
    double right,
    int32_t parent,
    int32_t child,
    const char *metadata,
    size_t metadata_len
) {
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_edge_table_add_row(
        &self->edges,
        left,
        right,
        (tsk_id_t)parent,
        (tsk_id_t)child,
        safe_meta,
        (tsk_size_t)metadata_len
    );
}

int32_t arrg_tsk_tables_add_site(
    tsk_table_collection_t *self,
    double position,
    const char *ancestral_state,
    size_t anc_len,
    const char *metadata,
    size_t metadata_len
) {
    const char *safe_anc = (anc_len > 0 && ancestral_state != NULL) ? ancestral_state : "";
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_site_table_add_row(
        &self->sites,
        position,
        safe_anc,
        (tsk_size_t)anc_len,
        safe_meta,
        (tsk_size_t)metadata_len
    );
}

int32_t arrg_tsk_tables_add_mutation(
    tsk_table_collection_t *self,
    int32_t site,
    int32_t node,
    int32_t parent,
    double time,
    const char *derived_state,
    size_t der_len,
    const char *metadata,
    size_t metadata_len
) {
    const char *safe_der = (der_len > 0 && derived_state != NULL) ? derived_state : "";
    const char *safe_meta = (metadata_len > 0 && metadata != NULL) ? metadata : "";
    return (int32_t)tsk_mutation_table_add_row(
        &self->mutations,
        (tsk_id_t)site,
        (tsk_id_t)node,
        (tsk_id_t)parent,
        time,
        safe_der,
        (tsk_size_t)der_len,
        safe_meta,
        (tsk_size_t)metadata_len
    );
}

int arrg_tsk_tables_compute_mutation_parents(tsk_table_collection_t *self) {
    return tsk_table_collection_compute_mutation_parents(self, 0);
}

double arrg_tsk_tables_sequence_length(const tsk_table_collection_t *self) {
    return self->sequence_length;
}

size_t arrg_tsk_tables_num_nodes(const tsk_table_collection_t *self) {
    return (size_t)self->nodes.num_rows;
}

size_t arrg_tsk_tables_num_edges(const tsk_table_collection_t *self) {
    return (size_t)self->edges.num_rows;
}

size_t arrg_tsk_tables_num_sites(const tsk_table_collection_t *self) {
    return (size_t)self->sites.num_rows;
}

size_t arrg_tsk_tables_num_mutations(const tsk_table_collection_t *self) {
    return (size_t)self->mutations.num_rows;
}

size_t arrg_tsk_tables_num_individuals(const tsk_table_collection_t *self) {
    return (size_t)self->individuals.num_rows;
}

size_t arrg_tsk_tables_num_populations(const tsk_table_collection_t *self) {
    return (size_t)self->populations.num_rows;
}

int arrg_tsk_tables_node_at(
    const tsk_table_collection_t *self,
    size_t idx,
    uint32_t *flags,
    double *time,
    int32_t *population,
    int32_t *individual,
    const char **metadata,
    size_t *metadata_len
) {
    if (idx >= self->nodes.num_rows) {
        return TSK_ERR_NODE_OUT_OF_BOUNDS;
    }
    *flags = (uint32_t)self->nodes.flags[idx];
    *time = self->nodes.time[idx];
    *population = (int32_t)self->nodes.population[idx];
    *individual = (int32_t)self->nodes.individual[idx];
    tsk_size_t start = self->nodes.metadata_offset[idx];
    tsk_size_t end = self->nodes.metadata_offset[idx + 1];
    *metadata = self->nodes.metadata + start;
    *metadata_len = (size_t)(end - start);
    return 0;
}

int arrg_tsk_tables_edge_at(
    const tsk_table_collection_t *self,
    size_t idx,
    double *left,
    double *right,
    int32_t *parent,
    int32_t *child
) {
    if (idx >= self->edges.num_rows) {
        return TSK_ERR_EDGE_OUT_OF_BOUNDS;
    }
    *left = self->edges.left[idx];
    *right = self->edges.right[idx];
    *parent = (int32_t)self->edges.parent[idx];
    *child = (int32_t)self->edges.child[idx];
    return 0;
}

double arrg_tsk_unknown_time(void) {
    return TSK_UNKNOWN_TIME;
}

const char *arrg_tsk_strerror(int err) {
    return tsk_strerror(err);
}
"#;

fn main() {
    let manifest_dir = PathBuf::from(env::var("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR"));
    let env_tskit_c = env::var_os("ARRG_TSKIT_C_DIR").map(PathBuf::from);
    let vendored_tskit_c = manifest_dir.join("../../vendor/tskit-c");
    let refs_tskit_c = manifest_dir.join("../../../arrg_refs/01_arg_tree/tskit/c");
    let tskit_c_dir = if let Some(ref p) = env_tskit_c {
        if p.exists() {
            p.clone()
        } else {
            panic!("ARRG_TSKIT_C_DIR '{}' does not exist", p.display());
        }
    } else if vendored_tskit_c.exists() {
        vendored_tskit_c
    } else if refs_tskit_c.exists() {
        refs_tskit_c
    } else {
        panic!(
            "Could not locate tskit C sources (checked ARRG_TSKIT_C_DIR, {}, {})",
            vendored_tskit_c.display(),
            refs_tskit_c.display()
        );
    };
    let kastore_dir = tskit_c_dir.join("subprojects/kastore");
    let tskit_src_dir = tskit_c_dir.join("tskit");

    let out_dir = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR"));
    let shim_path = out_dir.join("tskit_shim.c");
    fs::write(&shim_path, SHIM_C).expect("write tskit_shim.c");

    let c_files = [
        tskit_src_dir.join("core.c"),
        tskit_src_dir.join("tables.c"),
        tskit_src_dir.join("trees.c"),
        tskit_src_dir.join("genotypes.c"),
        tskit_src_dir.join("stats.c"),
        tskit_src_dir.join("convert.c"),
        kastore_dir.join("kastore.c"),
        shim_path,
    ];

    for file in &c_files {
        println!("cargo:rerun-if-changed={}", file.display());
    }
    println!("cargo:rerun-if-changed=build.rs");

    let mut build = cc::Build::new();
    build
        .std("c99")
        .opt_level(3)
        .warnings(false)
        .include(&tskit_c_dir)
        .include(&kastore_dir);

    for file in &c_files {
        build.file(file);
    }

    build.compile("tskit");
}
