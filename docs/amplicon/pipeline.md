# Pipeline Stages

## Stage A: Preprocessing and DADA2

| Step | Process | Tool | Description |
|------|---------|------|-------------|
| 1 | `DEMULTIPLEX` | Mr_Demuxy | Optional inner-barcode demultiplexing |
| 2 | `REMOVE_PRIMERS` | cutadapt | Primer trimming (auto-selects by 16S/18S/ITS prefix), then a second pass that cuts reads at the opposite primer when the amplicon is shorter than the reads |
| 3 | `FILTER_TRIM` | papa2 | Per-sample quality filtering (maxEE, truncQ, PhiX) |
| 4 | `LEARN_ERRORS` | papa2 | Per-plate error model learning (LOESS) |
| 5 | `DENOISE` | papa2 | Denoising, pair merging, per-plate chimera removal |
| 6 | `MERGE_SEQTABS` | papa2 | Merge per-plate tables (long-format) |
| 7 | `REMOVE_CHIMERAS` | papa2 | Chimera removal on merged data (pooled by default; `--chimera_method`) |
| 8 | `FILTER_SEQTAB` | `filter_seqtab.py` | Length, prevalence, abundance, and depth filtering |

!!! note "Amplicons shorter than the reads"
    On short amplicons such as 18S V9 (~128 bp on 2x250), every read runs on
    through the opposite primer, the adapter, the index and poly-G.
    `REMOVE_PRIMERS` trims that tail as a 3' adapter (the reverse complement of
    the other end's primer, at least `--readthrough_min_overlap` bases) before
    filtering. Left on, it makes nearly every read unique, and denoising
    collapses those samples to a handful of ASVs; `trimOverhang` at merging
    only clips the tail after that has happened. An end whose reads mostly ran
    through is then not truncated (`untruncated_ends` in
    `quality_check/*_trunc_policy.tsv`), since its reads already end at the
    amplicon and a fixed truncation would drop the shorter ones. The share of
    reads trimmed per end is in `trimmed/*_cutadapt_3prime.log`.

!!! note "Per-plate processing"
    Steps 3–5 run independently per plate (samples sharing PCR history).
    This allows per-plate error learning while scaling to hundreds of plates.

---

## Stage B: Taxonomy, Phylogeny, and Normalization

| Step | Process | Tool | Description |
|------|---------|------|-------------|
| 9 | `ASSIGN_TAXONOMY` | papa2 | Naive Bayesian classification (parallel per ref DB) |
| 10 | `BUILD_PHYLOGENY` | `build_phylogeny.py` + MAFFT + FastTree | MSA + FastTree tree (optional, `--run_phylogeny`) |
| 11 | `RENORMALIZE` | `renormalize.py` | Group ASVs by taxonomy, normalize within groups |

!!! tip "Multiple databases"
    Supply multiple reference databases with `--ref_databases` and taxonomy
    is assigned against each in parallel. Results are merged in the output.

---

## Stage C: Ordination, Networks, and Visualization

| Step | Process | Tool | Description |
|------|---------|------|-------------|
| 12 | `LOAD_METADATA` | `load_metadata.py` | Sample metadata integration (MIMARKS) |
| 13 | `CLUSTER_TSNE` | `cluster_tsne.py` | Bray-Curtis + t-SNE ordination (samples and ASVs) |
| 14 | `NETWORK_SPARCC` | `network_sparcc.py` | CLR + Pearson co-occurrence network (not the SparCC algorithm) |
| 15 | `BUILD_VIZ` | `build_viz.py` | JSON export for Svelte web viewer |

---

## Data Flow

The pipeline uses **long-format DataFrames** as its canonical representation
from the merge step onward:

```
sample          sequence            count
plate1_A01      TACGGAGGATGCGA...   1523
plate1_A01      TACGGAGGATCCGA...   847
plate1_A02      TACGGAGGATGCGA...   2041
```

This avoids materializing a dense matrix (samples × ASVs), which can exceed
memory for large datasets (4K+ samples, 100K+ ASVs).

---

## Profiles

| Profile | Description |
|---------|-------------|
| `standard` | Local executor (default) |
| `slurm` | Submit each task as a Slurm job |
| `test` | Reduced resources for CI/testing |

Conda environments (`envs/python.yml`) are created automatically; there is no
`conda` profile. Container execution goes through `run-illumina-amplicon.sh`
(see [Container](container.md)); there are no `docker`/`singularity` profiles.
