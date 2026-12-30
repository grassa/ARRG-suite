# Multi-Outgroup Polarization (`arrg polarize`)

Ancestral state orientation is critical for unfolded site-frequency spectra (SFS), derived allele age estimates, and structural rearrangement polarity. Relying on a single outgroup risks polarization errors from substitution saturation, GC bias, or incomplete lineage sorting. `arrg polarize` (`arrg-polarize`) uses **$1 \dots M$ outgroups** jointly.

## Method Summary

1. **Synteny-chained allele scoring:** Maps each outgroup FASTA (or precomputed `--paf`) to canonical segments and scores allele observations with ambiguity bitmasks.
2. **Phylogenetic CTMC pruning:** Evaluates Felsenstein pruning over either a ladder topology (default) or a supplied Newick tree (`--tree`), supporting closed-form `hky85` (default), `k80`, and `jc69` substitution models.
3. **ML branch lengths & EM Empirical Bayes SFS:** Estimates branch lengths via Nelder–Mead optimization and fits an unfolded SFS prior via EM.
4. **Structural SV polarity:** Extends polarization across segment presence/absence and macro-adjacency states.

## Command Usage

```bash
# Multiple outgroups with repeatable --outgroup flag
arrg polarize --workspace ./cohort.arrg \
  --outgroup outgroup1.fa.gz \
  --outgroup outgroup2.fa.gz \
  --outgroup outgroup3.fa.gz \
  --model hky85 \
  --tree outgroups.nwk \
  --threads 8
```

Alternatively, pass `--outgroups og1.fa,og2.fa,og3.fa` or precomputed `--paf` alignments matching your outgroups.

## Known Precision Caveat

During Phase 0–6 live testing on a 156 bp synthetic sequence, `arrg-polarize` produced an `ancestral_prob_json` entry of `1.0000000000000002` ($\sim 2 \times 10^{-16}$ above `1.0`), which fails strict `[0.0, 1.0]` validation in `arrg-store`. This rounding defect is documented transparently in [Known Limitations](../validation/limitations.md) for a future patch.
