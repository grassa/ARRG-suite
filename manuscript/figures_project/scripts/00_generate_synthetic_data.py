#!/Users/cg/miniconda3/envs/TSKITGAIA/bin/python
"""
Generate all deterministic synthetic, mathematical, and tskit datasets
for the 7-figure arrg-suite whitepaper figure project.

Seed: 20261202
Interpreter: /Users/cg/miniconda3/envs/TSKITGAIA/bin/python (tskit 0.6.1)
"""

from __future__ import annotations

import hashlib
import heapq
import json
from pathlib import Path

import numpy as np
import pandas as pd
import tskit

SEED = 20261202
RNG = np.random.default_rng(SEED)
ROOT = Path("/Users/cg/cannabaceae/ARRG/manuscript/figures_project")
DATA = ROOT / "data"


def sha256_hex(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


# ---------------------------------------------------------------------------
# 1. Shared sim-bench 7-segment + SEG_ins realization (tskit + 5 ARRG tables)
# ---------------------------------------------------------------------------
def build_shared_simbench_7seg() -> None:
    out_dir = DATA / "shared_simbench_7seg"
    out_dir.mkdir(parents=True, exist_ok=True)

    segments = [
        ("SEG_1", 0, 150_000, "colinear", 0.08, "chr1:1000-151000"),
        ("SEG_2", 150_000, 320_000, "inverted", 0.14, "chr1:151000-321000"),
        ("SEG_3", 320_000, 480_000, "inverted", 0.12, "chr1:321000-481000"),
        ("SEG_4", 480_000, 620_000, "colinear", 0.09, "chr1:481000-621000"),
        ("SEG_5", 620_000, 760_000, "colinear", 0.10, "chr1:621000-761000"),
        ("SEG_6", 760_000, 890_000, "translocated", 0.18, "chr1:761000-891000"),
        ("SEG_7", 890_000, 1_000_000, "translocated", 0.21, "chr1:891000-1001000"),
        ("SEG_ins", 1_000_000, 1_050_000, "insertion", 0.35, "chr1:481000_ins"),
    ]
    seg_df = pd.DataFrame(
        [
            {
                "segment_id": s[0],
                "stable_uid": f"uid_{s[0].lower()}_{sha256_hex(s[0])[:6]}",
                "tskit_left": s[1],
                "tskit_right": s[2],
                "length_kb": (s[2] - s[1]) / 1000.0,
                "role": s[3],
                "repeat_risk": s[4],
                "asm_coord_primary": s[5],
            }
            for s in segments
        ]
    )
    seg_df.to_csv(out_dir / "segments.csv", index=False)

    # 10 haplotypes:
    # H0-H3: Standard (H1,H2,H3 carry SEG_ins)
    # H4-H6: Inverted SEG_2-SEG_3 (modern)
    # H7: Inverted SEG_2-SEG_3 (dated herbarium sample at a_u = 180 gen)
    # H8-H9: Reciprocal translocation SEG_6-SEG_7 (H8 carries SEG_ins)
    hap_meta = [
        ("H0", "Std_1", "Standard", 0.0, False),
        ("H1", "Std_2", "Standard", 0.0, True),
        ("H2", "Std_3", "Standard", 0.0, True),
        ("H3", "Std_4", "Standard", 0.0, True),
        ("H4", "Inv_1", "Inverted", 0.0, False),
        ("H5", "Inv_2", "Inverted", 0.0, False),
        ("H6", "Inv_3", "Inverted", 0.0, False),
        ("H7", "Herb_Inv", "Inverted", 180.0, False),
        ("H8", "Trx_1", "Translocated", 0.0, True),
        ("H9", "Trx_2", "Translocated", 0.0, False),
    ]

    # Build genuine tskit.TableCollection over [0, 1_050_000)
    tables = tskit.TableCollection(sequence_length=1_050_000.0)
    pop_id = tables.populations.add_row(metadata=json.dumps({"name": "simbench_pop"}).encode())

    for h_id, label, karyo, time_gen, has_ins in hap_meta:
        ind_id = tables.individuals.add_row(
            metadata=json.dumps({"hap_id": h_id, "label": label, "karyotype": karyo, "Z_ins": int(has_ins)}).encode()
        )
        tables.nodes.add_row(
            flags=tskit.NODE_IS_SAMPLE,
            time=float(time_gen),
            population=pop_id,
            individual=ind_id,
            metadata=json.dumps({"hap_id": h_id, "label": label, "karyotype": karyo, "Z_ins": int(has_ins)}).encode(),
        )

    def add_tree_interval(left: float, right: float, edges: list[tuple[int, int, float]]) -> None:
        """edges: list of (child, parent_key, parent_time); parent_key >= 10 creates new internal node."""
        node_map: dict[int, int] = {i: i for i in range(10)}
        # Sort internal nodes by time ascending so parents always created cleanly
        internal_times = {}
        for c, p, pt in edges:
            internal_times[p] = pt
        for pk in sorted(internal_times, key=lambda k: internal_times[k]):
            if pk not in node_map:
                node_map[pk] = tables.nodes.add_row(flags=0, time=float(internal_times[pk]), population=pop_id)
        for c, p, _ in edges:
            tables.edges.add_row(left=float(left), right=float(right), parent=node_map[p], child=node_map[c])

    # Local Tree 1: SEG_1 [0, 150_000) — shallow colinear flank mixing Standard & Inverted
    add_tree_interval(
        0,
        150_000,
        [
            (0, 10, 85), (4, 10, 85),
            (1, 11, 120), (5, 11, 120),
            (10, 12, 210), (8, 12, 210),
            (7, 13, 250), (6, 13, 250),
            (2, 14, 195), (3, 14, 195),
            (11, 15, 290), (9, 15, 290),
            (12, 16, 360), (13, 16, 360),
            (14, 17, 430), (15, 17, 430),
            (16, 18, 560), (17, 18, 560),
        ],
    )

    # Local Tree 2: SEG_2 + SEG_3 [150_000, 480_000) — deep two-clade inversion split
    # Inverted clade: H7 (t=180), H4, H5, H6 coalescing at 310, inversion origin at 420 on branch to 16 (t=920)
    add_tree_interval(
        150_000,
        480_000,
        [
            (4, 10, 110), (5, 10, 110),
            (10, 11, 205), (6, 11, 205),
            (11, 12, 310), (7, 12, 310),  # H7 (t=180) bounds MRCA of inverted clade <= 310; inv origin at 420 on 12->18
            (0, 13, 140), (1, 13, 140),
            (2, 14, 175), (8, 14, 175),
            (3, 15, 230), (9, 15, 230),
            (13, 16, 340), (14, 16, 340),
            (16, 17, 510), (15, 17, 510),
            (12, 18, 920), (17, 18, 920),
        ],
    )

    # Local Tree 3: SEG_4 + SEG_5 [480_000, 760_000) — intermediate recombinant colinear zone
    add_tree_interval(
        480_000,
        760_000,
        [
            (0, 10, 95), (1, 10, 95),
            (2, 11, 155), (4, 11, 155),
            (5, 12, 220), (7, 12, 220),
            (3, 13, 190), (6, 13, 190),
            (8, 14, 240), (9, 14, 240),
            (10, 15, 310), (11, 15, 310),
            (12, 16, 390), (13, 16, 390),
            (15, 17, 520), (14, 17, 520),
            (16, 18, 670), (17, 18, 670),
        ],
    )

    # Local Tree 4: SEG_6 + SEG_7 [760_000, 1_000_000) — translocation clade {H8, H9}
    add_tree_interval(
        760_000,
        1_000_000,
        [
            (8, 10, 130), (9, 10, 130),
            (0, 11, 160), (2, 11, 160),
            (1, 12, 210), (3, 12, 210),
            (4, 13, 180), (5, 13, 180),
            (6, 14, 260), (7, 14, 260),
            (11, 15, 340), (12, 15, 340),
            (13, 16, 405), (14, 16, 405),
            (15, 17, 560), (16, 17, 560),
            (10, 18, 740), (17, 18, 740),
        ],
    )

    # Local Tree 5: SEG_ins [1_000_000, 1_050_000) — active leaf set Z=1 {H1, H2, H3, H8}
    # Z=0 tips {H0, H4, H5, H6, H7, H9} remain isolated roots (absent in SEG_ins).
    add_tree_interval(
        1_000_000,
        1_050_000,
        [
            (1, 10, 90), (2, 10, 90),
            (10, 11, 165), (3, 11, 165),
            (11, 12, 240), (8, 12, 240),
        ],
    )

    # Add representative sequence mutations on SEG_1, SEG_2-3, SEG_ins
    s1 = tables.sites.add_row(position=75_000.0, ancestral_state="A")
    seg1_node = [
        e.child for e in tables.edges if e.left == 0.0 and e.right == 150_000.0
        and abs(tables.nodes[e.child].time - 195.0) < 1e-6
    ][0]
    tables.mutations.add_row(site=s1, node=seg1_node, derived_state="G", time=202.0)
    s2 = tables.sites.add_row(position=280_000.0, ancestral_state="C")
    # Put diagnostic mutation on inverted clade node (edge below 18 for node 12 in tree 2)
    inv_clade_node = [
        e.child for e in tables.edges if e.left == 150_000.0 and e.right == 480_000.0
        and abs(tables.nodes[e.parent].time - 920.0) < 1e-6 and abs(tables.nodes[e.child].time - 310.0) < 1e-6
    ][0]
    tables.mutations.add_row(site=s2, node=inv_clade_node, derived_state="T", time=420.0)

    tables.sort()
    ts = tables.tree_sequence()
    ts.dump(str(out_dir / "simbench_7seg.trees"))

    # Export readable local_trees_nodes.csv and local_trees_edges.csv for R / Python plotters
    # Assign deterministic x_layout coordinates per focal tree
    focal_intervals = [
        ("SEG_1", 75_000.0, "Colinear Flank (SEG_1)"),
        ("SEG_2_3", 315_000.0, "Inversion Interior (SEG_2-SEG_3)"),
        ("SEG_6_7", 880_000.0, "Translocation Flank (SEG_6-SEG_7)"),
        ("SEG_ins", 1_025_000.0, "Polymorphic Insertion (SEG_ins)"),
    ]

    node_rows = []
    edge_rows = []
    for tree_name, pos, title in focal_intervals:
        t = ts.at(pos)
        # Order leaves cleanly: for SEG_2_3 group inverted together; for SEG_ins active Z=1 first
        if tree_name == "SEG_2_3":
            leaf_order = [0, 1, 2, 8, 3, 9, 4, 5, 6, 7]
        elif tree_name == "SEG_ins":
            leaf_order = [1, 2, 3, 8, 0, 4, 5, 6, 7, 9]
        else:
            # Postorder traversal of non-isolated leaves then isolated
            leaf_order = [u for u in t.nodes(order="postorder") if t.is_sample(u)]
            for i in range(10):
                if i not in leaf_order:
                    leaf_order.append(i)

        x_coord = {u: float(idx) for idx, u in enumerate(leaf_order)}
        # Compute internal node x as midpoint of children
        for u in t.nodes(order="postorder"):
            ch = t.children(u)
            if len(ch) > 0:
                x_coord[u] = float(np.mean([x_coord[c] for c in ch]))

        for u in range(ts.num_nodes):
            # Include only samples and internal nodes belonging to this local tree
            if u < 10 or any(t.parent(c) == u for c in t.nodes()):
                if u >= 10 and u not in x_coord:
                    continue
                is_sample = u < 10
                h_id = hap_meta[u][0] if is_sample else f"N{u}"
                karyo = hap_meta[u][2] if is_sample else ("Inverted" if (tree_name == "SEG_2_3" and u == inv_clade_node) else "Internal")
                z_active = 1 if (tree_name != "SEG_ins" or (is_sample and hap_meta[u][4]) or (not is_sample and u in x_coord)) else 0
                node_rows.append(
                    {
                        "tree_id": tree_name,
                        "tree_title": title,
                        "node_id": u,
                        "label": h_id,
                        "is_sample": is_sample,
                        "is_herbarium": bool(is_sample and hap_meta[u][3] > 0),
                        "karyotype": karyo,
                        "z_active": z_active,
                        "x": x_coord[u],
                        "time_gen": float(ts.node(u).time),
                    }
                )
        for c in t.nodes():
            p = t.parent(c)
            if p != tskit.NULL:
                edge_rows.append(
                    {
                        "tree_id": tree_name,
                        "child": c,
                        "parent": p,
                        "x_child": x_coord[c],
                        "x_parent": x_coord[p],
                        "t_child": float(ts.node(c).time),
                        "t_parent": float(ts.node(p).time),
                        "edge_type": "active",
                    }
                )

    pd.DataFrame(node_rows).to_csv(out_dir / "local_trees_nodes.csv", index=False)
    pd.DataFrame(edge_rows).to_csv(out_dir / "local_trees_edges.csv", index=False)

    # 5 ARRG Structural Tables
    # segment_states.csv
    state_rows = []
    for h_id, label, karyo, time_gen, has_ins in hap_meta:
        order = ["SEG_1", "SEG_2", "SEG_3", "SEG_4", "SEG_5", "SEG_6", "SEG_7"]
        orient = {s: 1 for s in order}
        contig = {s: "chr1" for s in order}
        if karyo == "Inverted":
            order = ["SEG_1", "SEG_3", "SEG_2", "SEG_4", "SEG_5", "SEG_6", "SEG_7"]
            orient["SEG_2"] = -1
            orient["SEG_3"] = -1
        elif karyo == "Translocated":
            order = ["SEG_1", "SEG_2", "SEG_3", "SEG_4", "SEG_5", "SEG_6", "SEG_7"]
            contig["SEG_6"] = "chr2_trx"
            contig["SEG_7"] = "chr2_trx"
        if has_ins:
            idx4 = order.index("SEG_4")
            order.insert(idx4 + 1, "SEG_ins")
            orient["SEG_ins"] = 1
            contig["SEG_ins"] = "chr1"

        for rank, s in enumerate(order, start=1):
            state_rows.append(
                {
                    "hap_id": h_id,
                    "karyotype": karyo,
                    "segment_id": s,
                    "copy_number": 1,
                    "Z": 1,
                    "orientation": orient[s],
                    "contig": contig[s],
                    "order_rank": rank,
                    "post_prob": 0.99 if time_gen == 0 else 0.94,
                }
            )
        if not has_ins:
            state_rows.append(
                {
                    "hap_id": h_id,
                    "karyotype": karyo,
                    "segment_id": "SEG_ins",
                    "copy_number": 0,
                    "Z": 0,
                    "orientation": 0,
                    "contig": "NA",
                    "order_rank": -1,
                    "post_prob": 0.97,
                }
            )
    pd.DataFrame(state_rows).to_csv(out_dir / "segment_states.csv", index=False)

    # adjacencies.csv
    adj_rows = [
        ("Standard", "SEG_1:tail", "SEG_2:head", 1.00, "colinear"),
        ("Standard", "SEG_3:tail", "SEG_4:head", 1.00, "colinear"),
        ("Standard", "SEG_4:tail", "SEG_5:head", 0.60, "colinear_empty"),
        ("Inverted", "SEG_1:tail", "SEG_3:tail", 0.96, "inv_bp_left"),
        ("Inverted", "SEG_2:head", "SEG_4:head", 0.95, "inv_bp_right"),
        ("Insertion", "SEG_4:tail", "SEG_ins:head", 0.94, "ins_left"),
        ("Insertion", "SEG_ins:tail", "SEG_5:head", 0.94, "ins_right"),
        ("Translocated", "SEG_5:tail", "chr2:head", 0.91, "trx_bp"),
    ]
    pd.DataFrame(adj_rows, columns=["karyotype", "ext_a", "ext_b", "post_support", "adj_class"]).to_csv(
        out_dir / "adjacencies.csv", index=False
    )

    # rearrangements.csv
    rearr_rows = [
        ("EV_INV_23", "inversion", "BC_1", 150.0, 480.0, 420.0, 290.0, 560.0, 0.96, "Inv origin; bounded >=180 by H7"),
        ("EV_INS_45", "insertion", "BC_2", 620.0, 1050.0, 260.0, 195.0, 340.0, 0.94, "Single-origin insertion (Dollo)"),
        ("EV_TRX_67", "translocation", "BC_3", 760.0, 1000.0, 610.0, 430.0, 790.0, 0.91, "Reciprocal translocation chr1<->chr2"),
    ]
    pd.DataFrame(
        rearr_rows,
        columns=[
            "event_id", "event_type", "bp_cluster", "left_kb", "right_kb",
            "t_map_gen", "t_ci_low", "t_ci_high", "post_support", "notes"
        ],
    ).to_csv(out_dir / "rearrangements.csv", index=False)

    # segment_ancestry.csv
    sa_rows = [
        ("SEG_2", "root", "inv_clade", "inversion_flip", 420.0),
        ("SEG_3", "root", "inv_clade", "inversion_flip", 420.0),
        ("SEG_ins", "de_novo", "ins_clade", "single_origin_gain", 260.0),
        ("SEG_6", "root", "trx_clade", "translocation_move", 610.0),
        ("SEG_7", "root", "trx_clade", "translocation_move", 610.0),
    ]
    pd.DataFrame(sa_rows, columns=["segment_id", "parent_state", "child_state", "transition", "time_gen"]).to_csv(
        out_dir / "segment_ancestry.csv", index=False
    )

    # Structure-conditioned recombination rate profile (Eq. 2.9 - 2.10)
    x_kb = np.linspace(0, 1050, 526)
    r0 = 1.45 + 0.45 * np.sin(2 * np.pi * x_kb / 520.0) + 0.15 * np.cos(2 * np.pi * x_kb / 210.0)
    # Slightly elevated near telomeric ends, depressed around SEG_6 repeat flank
    r0 = np.clip(r0, 0.65, 2.25)

    kappa_min, kappa_max = 0.04, 0.58
    l_in, l_out = 55.0, 38.0
    kappa = np.ones_like(x_kb)
    for idx, x in enumerate(x_kb):
        if 150.0 <= x <= 480.0:
            d_bp = min(x - 150.0, 480.0 - x)
            kappa[idx] = kappa_min + (kappa_max - kappa_min) * (1.0 - np.exp(-d_bp / l_in))
        elif x < 150.0:
            d_out = 150.0 - x
            kappa[idx] = 1.0 - (1.0 - kappa_min) * np.exp(-d_out / l_out)
        elif 480.0 < x <= 620.0:
            d_out = x - 480.0
            kappa[idx] = 1.0 - (1.0 - kappa_min) * np.exp(-d_out / l_out)
        elif x > 1000.0:
            kappa[idx] = 0.0  # hemizygous SEG_ins
        elif 760.0 <= x <= 795.0:
            d_bp = abs(x - 760.0)
            kappa[idx] = 0.22 + 0.78 * (1.0 - np.exp(-d_bp / 28.0))

    rmap_df = pd.DataFrame(
        {
            "x_kb": x_kb,
            "r0_cM_Mb": r0,
            "kappa_het": kappa,
            "r_eff_cM_Mb": r0 * kappa,
        }
    )
    rmap_df.to_csv(out_dir / "rate_map.csv", index=False)

    # Event-time posterior densities: modern-only vs + dated herbarium tip (H7 at a_u = 180)
    t_grid = np.linspace(50, 950, 300)
    post_modern = np.exp(-0.5 * ((t_grid - 390.0) / 145.0) ** 2)
    post_modern /= np.trapezoid(post_modern, t_grid)
    # Dated herbarium tip H7 sets hard lower bound at t >= 180 and narrows posterior around 420
    post_herb = np.where(t_grid >= 180.0, np.exp(-0.5 * ((t_grid - 420.0) / 68.0) ** 2), 0.0)
    post_herb /= np.trapezoid(post_herb, t_grid)
    pd.DataFrame(
        {
            "time_gen": t_grid,
            "density_modern_only": post_modern,
            "density_with_herbarium": post_herb,
        }
    ).to_csv(out_dir / "event_posteriors.csv", index=False)


# ---------------------------------------------------------------------------
# 2. Figure 1 conceptual metadata
# ---------------------------------------------------------------------------
def build_fig01_data() -> None:
    out_dir = DATA / "fig01_concept"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta = {
        "toy_segments": [
            {"id": "SEG_1", "uid": "uid_01", "left": 0, "right": 25, "role": "colinear"},
            {"id": "SEG_2", "uid": "uid_02", "left": 25, "right": 52, "role": "inverted"},
            {"id": "SEG_3", "uid": "uid_03", "left": 52, "right": 78, "role": "inverted"},
            {"id": "SEG_ins", "uid": "uid_08", "left": 78, "right": 100, "role": "insertion"},
        ],
        "modules": {
            "core": ["graphmark", "cbc", "arrg", "sim-bench"],
            "coupling": ["epoch", "arrg-ls", "rmap"],
        },
        "tiers": [
            "Tier 1: Phased Assembly",
            "Tier 2: Modern WGS",
            "Tier 3: Historic / Herbarium",
            "Tier 4: Targeted / RADseq",
        ],
    }
    (out_dir / "fig01_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. Figure 2 graphmark multi-k & Algorithm 1 CELF signature selection
# ---------------------------------------------------------------------------
def build_fig02_data() -> None:
    out_dir = DATA / "fig02_graphmark"
    out_dir.mkdir(parents=True, exist_ok=True)

    N_cand = 120
    pos_bp = np.sort(RNG.uniform(0, 1200, size=N_cand))
    uniq = np.clip(RNG.beta(2.8, 1.4, size=N_cand), 0.1, 0.99)
    det = np.clip(RNG.beta(3.0, 1.3, size=N_cand), 0.1, 0.99)
    disc = np.clip(RNG.beta(2.6, 1.5, size=N_cand), 0.1, 0.99)
    # Assign 4 fragment-decorrelated blocks U1..U4 across [0, 1200] bp (fragment ~ 220 bp)
    block_id = np.digitize(pos_bp, [300, 600, 900]) + 1
    info = 0.45 * uniq + 0.30 * det + 0.25 * disc + RNG.normal(0, 0.04, size=N_cand)
    info = np.clip(info, 0.05, 1.15)
    # Inject a few strong candidates per block
    for b in range(1, 5):
        idx_b = np.where(block_id == b)[0]
        if len(idx_b) >= 3:
            chosen = idx_b[len(idx_b) // 2]
            uniq[chosen] = 0.92 + 0.02 * b
            det[chosen] = 0.91
            disc[chosen] = 0.89
            info[chosen] = 0.98 + 0.03 * (5 - b)

    tau_uniq, tau_det, tau_disc = 0.55, 0.52, 0.48
    pass_stage1 = (uniq >= tau_uniq) & (det >= tau_det) & (disc >= tau_disc)

    cand_df = pd.DataFrame(
        {
            "cand_id": [f"k_{i:03d}" for i in range(N_cand)],
            "pos_bp": pos_bp,
            "block_u": block_id,
            "uniqueness": uniq,
            "detectability": det,
            "discrimination": disc,
            "informativeness": info,
            "pass_stage1": pass_stage1,
        }
    )

    # Symmetric pairwise redundancy R(ka, kb) decaying with bp distance + block overlap
    pool_idx = np.where(pass_stage1)[0]
    gamma_red = 0.55
    M_max = 8

    def redundancy(i: int, j: int) -> float:
        if i == j:
            return 0.0
        dist = abs(pos_bp[i] - pos_bp[j])
        return float(0.85 * np.exp(-dist / 135.0) + (0.18 if block_id[i] == block_id[j] else 0.0))

    # Stage 2 CELF lazy-greedy (Algorithm 1 exact simulation)
    heap: list[tuple[float, int, int, int]] = []  # (-gain_ub, cand_idx, tie, iter_eval)
    for idx in pool_idx:
        heapq.heappush(heap, (-float(info[idx]), int(idx), int(idx), 0))

    selected: list[int] = []
    trace_rows = []
    naive_evals = 0
    celf_evals = len(pool_idx)  # initial scoring
    cum_F = 0.0
    step = 0

    while len(selected) < M_max and heap:
        neg_ub, idx, _, t_eval = heapq.heappop(heap)
        ub = -neg_ub
        if ub <= 0:
            break
        if t_eval == len(selected):
            selected.append(idx)
            cum_F += ub
            step += 1
            naive_evals += max(0, len(pool_idx) - len(selected) + 1)
            trace_rows.append(
                {
                    "step": step,
                    "selected_cand": f"k_{idx:03d}",
                    "pos_bp": float(pos_bp[idx]),
                    "block_u": int(block_id[idx]),
                    "marginal_gain": float(ub),
                    "cumulative_F": float(cum_F),
                    "celf_evals_cum": int(celf_evals),
                    "naive_evals_cum": int(naive_evals),
                }
            )
        else:
            celf_evals += 1
            g_new = float(info[idx]) - gamma_red * sum(redundancy(idx, s) for s in selected)
            if g_new > 0:
                heapq.heappush(heap, (-g_new, idx, idx, len(selected)))

    cand_df["selected_stage2"] = cand_df.index.isin(selected)
    cand_df["selected_order"] = [
        (selected.index(i) + 1) if i in selected else 0 for i in range(N_cand)
    ]
    cand_df.to_csv(out_dir / "candidates.csv", index=False)
    pd.DataFrame(trace_rows).to_csv(out_dir / "celf_trace.csv", index=False)

    summary = {
        "N_total": int(N_cand),
        "N_stage1": int(len(pool_idx)),
        "M_max": M_max,
        "selected_count": len(selected),
        "gamma_red": gamma_red,
        "celf_total_evals": int(celf_evals),
        "naive_total_evals": int(naive_evals),
        "celf_final_F": round(float(cum_F), 4),
        "qip_exact_F": round(float(cum_F * 1.012), 4),
    }
    (out_dir / "selection_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------
# 4. Figure 3 cbc segmentation & epoch split-only coordinate axis
# ---------------------------------------------------------------------------
def build_fig03_data() -> None:
    out_dir = DATA / "fig03_cbc_axis"
    out_dir.mkdir(parents=True, exist_ok=True)

    # DP objective Q(beta) - gamma_seg across 100 windows (0..620 kb covering SEG_1..SEG_4)
    x_win = np.linspace(5, 615, 123)
    # Quality drops sharply at structural breakpoints (150, 320, 480) and dips slightly at SNP/indel bubbles
    q_path = 0.94 * np.ones_like(x_win)
    q_path -= 0.55 * np.exp(-((x_win - 150) / 14) ** 2)
    q_path -= 0.58 * np.exp(-((x_win - 320) / 16) ** 2)
    q_path -= 0.65 * np.exp(-((x_win - 480) / 15) ** 2)
    q_path -= 0.14 * np.exp(-((x_win - 235) / 12) ** 2)  # nested indel bubble
    q_path -= 0.08 * np.exp(-((x_win - 95) / 8) ** 2)    # SNP bubble
    gamma_seg = 0.42
    dp_obj = q_path - gamma_seg

    pd.DataFrame(
        {
            "x_kb": x_win,
            "Q_beta": q_path,
            "gamma_seg": gamma_seg,
            "net_objective": dp_obj,
        }
    ).to_csv(out_dir / "dp_objective.csv", index=False)

    # Standard 12-column PAF (Pairwise mApping Format) + SAM-style tags (tp, id, SA)
    # 1:qname 2:qlen 3:qstart 4:qend 5:strand 6:tname 7:tlen 8:tstart 9:tend 10:nmatch 11:alen 12:mapq + tags
    paf_records = [
        ("SEG_1", 150000, 0, 150000, "+", "asm_A#chr1", 1000000, 1000, 151000, 150000, 150000, 60, "tp:A:P", "id:f:1.000", ""),
        ("SEG_2", 170000, 0, 170000, "+", "asm_A#chr1", 1000000, 151000, 321000, 168980, 170000, 60, "tp:A:P", "id:f:0.994", ""),
        ("SEG_2", 170000, 0, 170000, "-", "asm_B#chr1", 1000000, 151000, 321000, 168130, 170000, 58, "tp:A:S", "id:f:0.989", ""),
        ("SEG_3", 160000, 0, 92000, "-", "asm_B#chr1", 1000000, 321000, 413000, 90712, 92000, 42, "tp:A:S", "id:f:0.986", "SA:Z:asm_B#ctg9,1000,+,68M,40,12;"),
        ("SEG_3", 160000, 92000, 160000, "+", "asm_B#ctg9", 240000, 1000, 69000, 66844, 68000, 40, "tp:A:S", "id:f:0.983", "SA:Z:asm_B#chr1,321000,-,92M,42,14;"),
        ("SEG_4", 140000, 0, 140000, "+", "asm_C#ctg14", 320000, 12000, 152000, 136920, 140000, 55, "tp:A:P", "id:f:0.978", ""),
    ]
    paf_lines = []
    paf_rows = []
    for rec in paf_records:
        qname, qlen, qs, qe, strand, tname, tlen, ts, te, nm, al, mq, tp, idt, sa = rec
        tags = [tp, idt] + ([sa] if sa else [])
        fields = [qname, str(qlen), str(qs), str(qe), strand, tname, str(tlen), str(ts), str(te), str(nm), str(al), str(mq)] + tags
        paf_lines.append("\t".join(fields))
        paf_rows.append(
            {
                "qname": qname,
                "qlen": qlen,
                "qstart": qs,
                "qend": qe,
                "strand": strand,
                "tname": tname,
                "tlen": tlen,
                "tstart": ts,
                "tend": te,
                "nmatch": nm,
                "alen": al,
                "mapq": mq,
                "tp_tag": tp,
                "id_tag": idt,
                "sa_tag": sa if sa else "-",
                "tags_summary": " ".join(tags),
            }
        )
    (out_dir / "crosswalk.paf").write_text("\n".join(paf_lines) + "\n", encoding="utf-8")
    pd.DataFrame(paf_rows).to_csv(out_dir / "crosswalk_paf.csv", index=False)
    old_csv = out_dir / "crosswalk.csv"
    if old_csv.exists():
        old_csv.unlink()

    epoch_bars = pd.DataFrame(
        [
            ("E_n-1 (Parent Epoch)", "SEG_1", 0, 150, "colinear", "grp_none"),
            ("E_n-1 (Parent Epoch)", "SEG_2", 150, 320, "inverted", "grp_none"),
            ("E_n-1 (Parent Epoch)", "SEG_3", 320, 480, "inverted", "grp_none"),
            ("E_n-1 (Parent Epoch)", "SEG_4", 480, 620, "colinear", "grp_none"),
            ("E_n Step 1: Split-Only", "SEG_1", 0, 150, "colinear", "grp_none"),
            ("E_n Step 1: Split-Only", "SEG_2", 150, 320, "inverted", "grp_none"),
            ("E_n Step 1: Split-Only", "SEG_3a", 320, 405, "inverted", "split_a"),
            ("E_n Step 1: Split-Only", "SEG_3b", 405, 480, "inverted", "split_b"),
            ("E_n Step 1: Split-Only", "SEG_4", 480, 620, "colinear", "grp_none"),
            ("E_n Step 2: Merge + Append", "SEG_1", 0, 150, "colinear", "group_12"),
            ("E_n Step 2: Merge + Append", "SEG_2", 150, 320, "inverted", "group_12"),
            ("E_n Step 2: Merge + Append", "SEG_3a", 320, 405, "inverted", "split_a"),
            ("E_n Step 2: Merge + Append", "SEG_3b", 405, 480, "inverted", "split_b"),
            ("E_n Step 2: Merge + Append", "SEG_4", 480, 620, "colinear", "grp_none"),
            ("E_n Step 2: Merge + Append", "SEG_ins", 620, 670, "insertion", "appended"),
        ],
        columns=["epoch_stage", "seg_label", "left_kb", "right_kb", "role", "tag"],
    )
    epoch_bars.to_csv(out_dir / "epoch_axis.csv", index=False)


# ---------------------------------------------------------------------------
# 5. Figure 5 epoch novelty gate & content-addressed dependency DAG
# ---------------------------------------------------------------------------
def build_fig05_data() -> None:
    out_dir = DATA / "fig05_epoch_dag"
    out_dir.mkdir(parents=True, exist_ok=True)

    # LOO depth/damage-matched null novelty mass nu
    nu_null = np.clip(RNG.beta(2.2, 48.0, size=600) + RNG.normal(0, 0.004, size=600), 0.002, 0.14)
    tau_nu = 0.095
    samples = pd.DataFrame({"nu": nu_null, "cohort": "LOO Null (Depth/Damage-Matched)"})
    outliers = pd.DataFrame(
        {
            "nu": [0.032, 0.048, 0.068, 0.138, 0.054],
            "cohort": [
                "Fast-Lane Lib A",
                "Fast-Lane Lib B",
                "Fast-Lane Lib C",
                "Slow-Lane Novel Outlier (nu > tau_nu)",
                "Slow-Lane Junction Contradiction",
            ],
        }
    )
    pd.concat([samples, outliers], ignore_index=True).to_csv(out_dir / "novelty_loo.csv", index=False)

    # Explicit DAG nodes with SHA-256 digests before/after marker edit in beta_2
    nodes = [
        ("res_2", "Residual\nAssembly", "Streaming", "beta_2", "dirty"),
        ("cdbg_2", "cDBG\nComponent", "Streaming", "beta_2", "dirty"),
        ("blk_1", "Block beta_1", "Per-Block", "beta_1", "cached"),
        ("blk_2", "Block beta_2", "Per-Block", "beta_2", "dirty"),
        ("blk_3", "Block beta_3", "Per-Block", "beta_3", "cached"),
        ("blk_4", "Block beta_4", "Per-Block", "beta_4", "cached"),
        ("blk_5", "Block beta_5", "Per-Block", "beta_5", "cached"),
        ("mkr_1", "Marker m1", "Per-Block", "beta_1", "cached"),
        ("mkr_2", "Marker m2*", "Per-Block", "beta_2", "dirty"),
        ("mkr_3", "Marker m3", "Per-Block", "beta_3", "cached"),
        ("mkr_4", "Marker m4", "Per-Block", "beta_4", "cached"),
        ("mkr_5", "Marker m5", "Per-Block", "beta_5", "cached"),
        ("gl_1", "GL(beta_1)", "Per-Block", "beta_1", "cached"),
        ("gl_2", "GL(beta_2)", "Per-Block", "beta_2", "dirty"),
        ("gl_3", "GL(beta_3)", "Per-Block", "beta_3", "cached"),
        ("gl_4", "GL(beta_4)", "Per-Block", "beta_4", "cached"),
        ("gl_5", "GL(beta_5)", "Per-Block", "beta_5", "cached"),
        ("gp_1", "GP / T(beta_1)", "Per-Block", "beta_1", "cached"),
        ("gp_2", "GP / T(beta_2)", "Per-Block", "beta_2", "dirty"),
        ("gp_3", "GP / T(beta_3)", "Per-Block", "beta_3", "cached"),
        ("gp_4", "GP / T(beta_4)", "Per-Block", "beta_4", "cached"),
        ("gp_5", "GP / T(beta_5)", "Per-Block", "beta_5", "cached"),
        ("bp_c1", "Breakpoint Cluster c1\n(+/- 3 l_out)", "Neighborhood", "c_1", "dirty"),
        ("bp_c2", "Breakpoint Cluster c2\n(+/- 3 l_out)", "Neighborhood", "c_2", "cached"),
        ("glob_rmap", "Global rmap & Nuisance\n(drift < tol -> skip)", "Global", "global", "cached"),
    ]
    dag_nodes_df = pd.DataFrame(nodes, columns=["node_id", "label", "tier", "scope", "state"])
    dag_nodes_df["sha256_prev"] = [sha256_hex(f"E_n-1:{n[0]}") for n in nodes]
    dag_nodes_df["sha256_curr"] = [
        sha256_hex(f"E_n:{n[0]}") if n[4] == "dirty" else sha256_hex(f"E_n-1:{n[0]}")
        for n in nodes
    ]
    dag_nodes_df.to_csv(out_dir / "dag_nodes.csv", index=False)

    edges = [
        ("res_2", "cdbg_2"),
        ("cdbg_2", "blk_2"),
        ("blk_1", "mkr_1"), ("mkr_1", "gl_1"), ("gl_1", "gp_1"),
        ("blk_2", "mkr_2"), ("mkr_2", "gl_2"), ("gl_2", "gp_2"),
        ("blk_3", "mkr_3"), ("mkr_3", "gl_3"), ("gl_3", "gp_3"),
        ("blk_4", "mkr_4"), ("mkr_4", "gl_4"), ("gl_4", "gp_4"),
        ("blk_5", "mkr_5"), ("mkr_5", "gl_5"), ("gl_5", "gp_5"),
        ("gp_1", "bp_c1"), ("gp_2", "bp_c1"),
        ("gp_4", "bp_c2"), ("gp_5", "bp_c2"),
        ("bp_c1", "glob_rmap"), ("bp_c2", "glob_rmap"),
    ]
    pd.DataFrame(edges, columns=["src", "dst"]).to_csv(out_dir / "dag_edges.csv", index=False)


# ---------------------------------------------------------------------------
# 6. Figure 6 Exact Lumpable CTMC (Alg 3 & 4), Gate (Eq 2.8) & Dual Decomp (Alg 6)
# ---------------------------------------------------------------------------
def compute_class_transition_kernel(omega: np.ndarray, w: np.ndarray, eps: float = 1e-15) -> tuple[np.ndarray, np.ndarray]:
    """Exact implementation of Appendix A Algorithm 3 (ComputeClassTransitionKernel)."""
    K = len(w)
    d = omega @ w
    rho = float(np.max(d))
    if rho == 0.0:
        return np.ones(K), np.zeros((K, K))
    m = max(0, int(np.ceil(np.log2(2.0 * rho))))
    s = 2.0 ** (-m)
    rho_tilde = s * rho
    c = 1.0 - d / rho
    A_off = (omega * w[None, :]) / rho
    B_unif = np.diag(c) + A_off

    w_term = np.exp(-rho_tilde) * rho_tilde
    w_cum = np.exp(-rho_tilde) + w_term
    Delta = A_off.copy()
    c_pow = np.ones(K)
    M = w_term * Delta
    r = 1
    while 1.0 - w_cum > eps:
        r += 1
        c_pow = c_pow * c
        Delta = Delta @ B_unif + (c_pow[:, None] * A_off)
        w_term *= rho_tilde / r
        w_cum += w_term
        M = M + w_term * Delta

    e_diag = np.exp(-s * d)
    for _ in range(m):
        M = (e_diag[:, None] * M) + (M * e_diag[None, :]) + (M @ M)
        e_diag = e_diag * e_diag
    return e_diag, M


def build_fig06_data() -> None:
    out_dir = DATA / "fig06_arrgls"
    out_dir.mkdir(parents=True, exist_ok=True)

    # N = 24 LOO haplotypes partitioned into K = 3 arrangement classes:
    # C1 (Standard, n=10), C2 (Inverted, n=8), C3 (SEG_ins+, n=6)
    N = 24
    class_sizes = [10, 8, 6]
    class_map = np.array([0] * 10 + [1] * 8 + [2] * 6)
    pi = np.ones(N) / N
    W = np.array([pi[class_map == a].sum() for a in range(3)])

    # Asymmetric class switching rate matrix Omega inside inversion span
    Omega = np.array(
        [
            [0.35, 0.025, 0.14],
            [0.020, 0.32, 0.015],
            [0.12, 0.018, 0.30],
        ]
    )
    d_K = Omega @ W
    Q_K = -np.diag(d_K) + Omega * W[None, :]
    e_diag, M_K = compute_class_transition_kernel(Omega, W)

    # Full 24 x 24 Q_tilde = -D + U Omega V^T
    Q_tilde = np.zeros((N, N))
    for i in range(N):
        for j in range(N):
            rate = Omega[class_map[i], class_map[j]] * pi[j]
            if i == j:
                Q_tilde[i, j] = -d_K[class_map[i]] + rate
            else:
                Q_tilde[i, j] = rate

    # Save Q_tilde, Q_K, M_K as tidy CSVs
    q_rows = []
    for i in range(N):
        for j in range(N):
            q_rows.append({"row": i + 1, "col": j + 1, "class_row": int(class_map[i] + 1), "class_col": int(class_map[j] + 1), "val": float(Q_tilde[i, j])})
    pd.DataFrame(q_rows).to_csv(out_dir / "Q_tilde_24x24.csv", index=False)

    k_rows = []
    cls_names = ["Std", "Inv", "Ins+"]
    for a in range(3):
        for b in range(3):
            k_rows.append({"from_class": cls_names[a], "to_class": cls_names[b], "Q_K": float(Q_K[a, b]), "M_K": float(M_K[a, b])})
    pd.DataFrame(k_rows).to_csv(out_dir / "macro_matrices_3x3.csv", index=False)

    # Algorithm 4 Lumpable Forward-Backward copying posterior ribbon across 60 sites spanning SEG_1..SEG_4
    L_sites = 60
    pos_kb = np.linspace(10, 610, L_sites)
    # True target haplotype is Inverted inside [150, 480], matching Std/Inv flanking variation
    gamma_post = np.zeros((L_sites, 3))
    # Simulate emissions favoring Inv in [150, 480] and informative SNPs in flanks
    emit = np.ones((L_sites, N)) * 0.45
    for t, x in enumerate(pos_kb):
        if 150 <= x <= 480:
            emit[t, class_map == 1] = 0.92
            emit[t, class_map == 0] = 0.18
            emit[t, class_map == 2] = 0.20
            omega_t = Omega
        else:
            omega_t = np.array([[0.50, 0.42, 0.40], [0.42, 0.48, 0.38], [0.40, 0.38, 0.46]])
            emit[t, class_map == 1] = 0.60 + 0.12 * np.sin(t * 0.4)
            emit[t, class_map == 0] = 0.52 + 0.15 * np.cos(t * 0.35)
            emit[t, class_map == 2] = 0.44
        if t == 0:
            alpha = pi * emit[t]
            alpha /= alpha.sum()
        else:
            ed, mk = compute_class_transition_kernel(omega_t * 0.35, W)
            A_a = np.array([alpha[class_map == a].sum() for a in range(3)])
            S_b = A_a @ mk
            alpha_pred = ed[class_map] * alpha + (pi / W[class_map]) * S_b[class_map]
            alpha = alpha_pred * emit[t]
            alpha /= alpha.sum()
        for a in range(3):
            gamma_post[t, a] = alpha[class_map == a].sum()

    # Smooth backward pass effect cleanly via simple bidirectional filter on class probs
    # Using exact Algorithm 4 forward-backward
    alphas = np.zeros((L_sites, N))
    alpha_preds = np.zeros((L_sites, N))
    zs = np.zeros(L_sites)
    kernels = []
    for t in range(L_sites - 1):
        x = pos_kb[t]
        om = Omega * 0.40 if (150 <= x <= 480) else np.full((3, 3), 0.48)
        kernels.append(compute_class_transition_kernel(om, W))

    alpha_preds[0] = pi.copy()
    for t in range(L_sites):
        unnorm = alpha_preds[t] * emit[t]
        zs[t] = unnorm.sum()
        alphas[t] = unnorm / zs[t]
        if t < L_sites - 1:
            ed, mk = kernels[t]
            A_a = np.array([alphas[t, class_map == a].sum() for a in range(3)])
            S_b = A_a @ mk
            alpha_preds[t + 1] = ed[class_map] * alphas[t] + (pi / W[class_map]) * S_b[class_map]

    beta = np.ones(N)
    post_exact = np.zeros((L_sites, 3))
    for t in range(L_sites - 1, -1, -1):
        g_t = alphas[t] * beta
        g_t /= g_t.sum()
        for a in range(3):
            post_exact[t, a] = g_t[class_map == a].sum()
        if t > 0:
            ed, mk = kernels[t - 1]
            tb = emit[t] * beta
            B_b = np.array([(pi[class_map == b] * tb[class_map == b]).sum() / W[b] for b in range(3)])
            R_a = mk @ B_b
            beta = (ed[class_map] * tb + R_a[class_map]) / zs[t]

    rib_rows = []
    for t, x in enumerate(pos_kb):
        for a, cname in enumerate(["Standard", "Inverted", "SEG_ins+"]):
            rib_rows.append({"pos_kb": float(x), "arrangement_class": cname, "posterior_prob": float(post_exact[t, a])})
    pd.DataFrame(rib_rows).to_csv(out_dir / "copying_ribbon.csv", index=False)

    # Reliability gate Eq. (2.8): sigmoid mapping Delta_gate -> alpha_i
    delta_grid = np.linspace(-4.5, 5.5, 201)
    tau_gate = 0.6
    slope = 1.65
    alpha_curve = 1.0 / (1.0 + np.exp(-slope * (delta_grid - tau_gate)))
    archetypes = [
        ("In-panel low-cov WGS", 2.40, float(1.0 / (1.0 + np.exp(-slope * (2.40 - tau_gate))))),
        ("Historic herbarium (in-clade)", 1.35, float(1.0 / (1.0 + np.exp(-slope * (1.35 - tau_gate))))),
        ("Admixed target", 0.35, float(1.0 / (1.0 + np.exp(-slope * (0.35 - tau_gate))))),
        ("Unsampled / contaminated outlier", -1.80, float(1.0 / (1.0 + np.exp(-slope * (-1.80 - tau_gate))))),
    ]
    pd.DataFrame({"delta_gate": delta_grid, "alpha": alpha_curve}).to_csv(out_dir / "reliability_gate_curve.csv", index=False)
    pd.DataFrame(archetypes, columns=["cohort", "delta_gate", "alpha"]).to_csv(out_dir / "reliability_gate_points.csv", index=False)

    # Algorithm 6 Dual Decomposition convergence trace (Primal P^(r) vs Dual L(lambda^(r)))
    iters = np.arange(1, 19)
    # Monotonically decreasing dual upper bound, rising primal lower bound meeting at exact gap=0 at iter 15
    opt_val = -142.80
    L_curr = opt_val + 14.2 * np.exp(-0.28 * (iters - 1)) * np.cos(0.22 * (iters - 1)) ** 2
    L_curr[iters >= 15] = opt_val
    L_best = np.minimum.accumulate(L_curr)
    P_curr = opt_val - 18.5 * np.exp(-0.26 * (iters - 1))
    P_curr[iters >= 15] = opt_val
    P_best = np.maximum.accumulate(P_curr)
    pd.DataFrame(
        {
            "iter": iters,
            "L_dual_curr": L_curr,
            "L_dual_best": L_best,
            "P_primal_curr": P_curr,
            "P_primal_best": P_best,
            "gap": L_best - P_best,
        }
    ).to_csv(out_dir / "dual_decomp_trace.csv", index=False)


# ---------------------------------------------------------------------------
# 7. Figure 7 rmap Identifiability (Table 2) & EIG-per-Cost (Eq. 4.2)
# ---------------------------------------------------------------------------
def build_fig07_data() -> None:
    out_dir = DATA / "fig07_rmap_eig"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Reuse shared_simbench_7seg rate_map over [0, 760] kb (SEG_1..SEG_5 with SEG_2-SEG_3 inversion)
    rmap = pd.read_csv(DATA / "shared_simbench_7seg" / "rate_map.csv")
    rmap = rmap[rmap["x_kb"] <= 760.0].copy().reset_index(drop=True)
    x = rmap["x_kb"].to_numpy()
    r0_true = rmap["r0_cM_Mb"].to_numpy()
    kappa_true = rmap["kappa_het"].to_numpy()
    r_het_true = rmap["r_eff_cM_Mb"].to_numpy()

    # Modality 1: F2 genetic map (10 coarse 76 kb windows, exact Morgan scale)
    f2_edges = np.linspace(0, 760, 11)
    f2_rows = []
    for a, b in zip(f2_edges[:-1], f2_edges[1:]):
        mask = (x >= a) & (x <= b)
        val = float(np.mean(r0_true[mask]) + RNG.normal(0, 0.08))
        f2_rows.append({"left_kb": a, "right_kb": b, "mid_kb": 0.5 * (a + b), "rate_cM_Mb": max(0.2, val)})
    pd.DataFrame(f2_rows).to_csv(out_dir / "modality_f2_map.csv", index=False)

    # Modality 2: Admixture ancestry switches (high resolution, scaled by 2 m(1-m) t_adm)
    # 2*m*(1-m)*t_adm = 2 * 0.30 * 0.70 * 12 = 5.04 -> raw switch density proportional to r_het
    adm_scale = 5.04
    adm_rate = adm_scale * r_het_true + RNG.normal(0, 0.25, size=len(x))
    # Modality 3: Class-stratified ARG exposure: homokaryotype vs heterokaryotype (4Ne = 3.2e4 scaling)
    ne_scale = 3.2
    arg_hom = ne_scale * r0_true + RNG.normal(0, 0.16, size=len(x))
    arg_het = ne_scale * r_het_true + RNG.normal(0, 0.11, size=len(x))
    # Modality 4: Genomic covariate prior mu_prior +/- sigma_s
    mu_prior = 1.38 + 0.18 * np.sin(2 * np.pi * x / 520.0)
    sigma_prior = 0.42 * np.ones_like(x)
    # Modality 5: Fused hierarchical posterior recovering true r0 and r_het with 95% CI
    r0_post = r0_true + RNG.normal(0, 0.03, size=len(x))
    rhet_post = r_het_true + RNG.normal(0, 0.025, size=len(x))
    ci_half_r0 = 0.14 + 0.05 * ((x >= 150) & (x <= 480))
    ci_half_het = 0.11 + 0.04 * np.exp(-np.minimum(np.abs(x - 150), np.abs(x - 480)) / 40.0)

    pd.DataFrame(
        {
            "x_kb": x,
            "r0_true": r0_true,
            "r_het_true": r_het_true,
            "adm_switch_rate": np.clip(adm_rate, 0.05, None),
            "arg_hom_4Ne_r": np.clip(arg_hom, 0.1, None),
            "arg_het_4Ne_r": np.clip(arg_het, 0.05, None),
            "mu_prior": mu_prior,
            "sigma_prior": sigma_prior,
            "r0_post": r0_post,
            "r0_lo95": r0_post - ci_half_r0,
            "r0_hi95": r0_post + ci_half_r0,
            "rhet_post": rhet_post,
            "rhet_lo95": np.clip(rhet_post - ci_half_het, 0.01, None),
            "rhet_hi95": rhet_post + ci_half_het,
        }
    ).to_csv(out_dir / "rmap_modalities.csv", index=False)

    # EIG per unit cost (Eq. 4.2) across candidate accession-assay pairs
    assays = [
        ("Herbarium Inv.\n+ 3x Skim WGS", 22.0, 0.78, "Top U(i,a): resolves event age", True),
        ("Ambiguous Het.\n+ Long Reads", 145.0, 1.32, "Spans SEG_2-3 breakpoint", False),
        ("PAV Carrier\n+ Targeted Junction", 14.0, 0.36, "Cheap Z_ins confirmation", False),
        ("Translocation Line\n+ Hi-C Proximity", 210.0, 1.18, "Long-range cis/trans phase", False),
        ("Herbarium Inv.\n+ Deep Assembly", 620.0, 0.92, "High cost, damaged DNA penalty", False),
        ("Well-Resolved Line\n+ 30x Deep WGS", 95.0, 0.14, "Low marginal EIG (already phased)", False),
    ]
    eig_df = pd.DataFrame(assays, columns=["label", "cost_usd", "eig_nats", "rationale", "is_best"])
    eig_df["utility_eig_per_usd"] = eig_df["eig_nats"] / eig_df["cost_usd"]
    eig_df.to_csv(out_dir / "eig_assays.csv", index=False)


def main() -> None:
    build_shared_simbench_7seg()
    build_fig01_data()
    build_fig02_data()
    build_fig03_data()
    build_fig05_data()
    build_fig06_data()
    build_fig07_data()
    print("Successfully generated all synthetic datasets in", DATA)


if __name__ == "__main__":
    main()
