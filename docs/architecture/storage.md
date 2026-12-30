# Storage & Formats

ARRG-suite uses a **hybrid storage engine (`arrg-store`)** rather than chaining plain-text flat files between pipeline stages. Each storage layer matches the access pattern of its data:

| Layer | Technology | What It Stores | Why |
|---|---|---|---|
| **Provenance Registry** | SQLite (WAL mode, bundled) | Individuals, samples, libraries, pedigree/relatedness, graph versions, epoch metadata, foreign keys | ACID integrity, concurrent reads, explicit relational constraints |
| **Columnar Tables** | Apache Arrow / Parquet (ZSTD level 3) | Segments, markers, alleles, signatures, evidence-only GLs, posteriors, reliability gates, rate maps | High compression, vectorized scans, direct `pyarrow`/`pandas` access |
| **Tree Sequences** | Vendored C99 `tskit` + `kastore` | Local genealogies, heterochronous node ages, isolated $Z=0$ nodes (`ancestry.trees`) | Binary compatibility with the broader `tskit` Python ecosystem |
| **Static Index** | Binary MPHF (`catalog.mphf`) | Frozen catalog $k$-mers + organellar/contaminant sidecars | Fast single-pass streaming read mapping |
| **Crosswalk** | Compressed PAF (`crosswalk.paf.gz`) | Many-to-many interval projections between assemblies and homology axis | Standard bioinformatics alignment/liftover interchange |
| **Manifests** | JSON (`epoch_manifest.json`, `catalog_meta.json`) | Run provenance, EM convergence history, artifact digests | Human- and machine-readable snapshot metadata |

## Content-Addressed Integrity

Every committed epoch computes SHA-256 digests across its workspace artifacts (reported by `arrg status --json`). Downstream tools—including `arrg_py.open_epoch`—can verify exact reproducibility by comparing digests rather than relying on file modification timestamps.
