# MAG Analysis Pipeline

Technology-agnostic downstream analysis for metagenome-assembled genomes (MAGs). Accepts a pre-computed assembly + depth table from any assembler ([nanopore_assembly](../nanopore_assembly/), [illumina_assembly](../illumina_assembly/), or external) and runs binning, annotation, taxonomy, metabolic profiling, mobile genetic element detection, eukaryotic analysis, ecosystem services mapping, phylogenetics, and interactive visualization.

## Quick Start

```bash
cd nextflow
./install.sh && ./install.sh --check

# Basic run
./run-mag-analysis.sh \
    --assembly /path/to/assembly.fasta \
    --depths /path/to/depths.txt \
    --outdir /path/to/output \
    --annotator bakta --db_dir /path/to/databases

# Kitchen sink (all modules)
./run-mag-analysis.sh \
    --assembly /path/to/assembly.fasta \
    --depths /path/to/depths.txt \
    --bam_dir /path/to/mapping/ \
    --outdir /path/to/output \
    --all --db_dir /path/to/databases \
    --sendsketch_address http://host:3068/sketch

# Apptainer (HPC)
./run-mag-analysis.sh --apptainer \
    --assembly /path/to/assembly.fasta \
    --depths /path/to/depths.txt \
    --outdir /path/to/output \
    --all --db_dir /path/to/databases
```

## Required Inputs

| Flag | Format | Source |
|------|--------|--------|
| `--assembly` | FASTA | Any assembler output |
| `--depths` | MetaBAT2-format TSV | CoverM or jgi_summarize_bam_contig_depths |
| `--bam_dir` (optional) | Dir with `*.sorted.bam` + `.bai` | For BAM-based binners (SemiBin2, LorBin, COMEBin) |

## Databases

Download all databases:
```bash
./download-databases.sh --all --dir /path/to/databases
```

Or use `--db_dir` to auto-resolve paths from a standard layout:
```bash
./run-mag-analysis.sh --db_dir /path/to/databases ...
```

See `./download-databases.sh --help` for individual database options and sizes.

## Output

```
results/
├── assembly/                   Staged inputs (assembly_info, gc.tsv, depths)
├── annotation/                 Prokka or Bakta gene annotation
├── binning/
│   ├── binner_status.tsv       One row per binner and consensus step: its end state (see below)
│   ├── metabat/                MetaBAT2 bins
│   ├── semibin/                SemiBin2 bins (optional)
│   ├── maxbin/                 MaxBin2 bins (optional)
│   ├── lorbin/                 LorBin bins (optional)
│   ├── comebin/                COMEBin bins (optional)
│   ├── vamb/                   VAMB bins (optional)
│   ├── dastool/                DAS Tool consensus bins
│   ├── binette/                Binette consensus (optional)
│   ├── magscot/                MAGScoT consensus (optional)
│   └── checkm2/               Bin quality assessment
├── taxonomy/
│   ├── kaiju/                  Protein-level taxonomy
│   ├── kraken2/                K-mer taxonomy
│   ├── sendsketch/             GTDB MinHash taxonomy
│   └── rrna/                   rRNA + tRNA gene classification
├── eukaryotic/
│   ├── tiara/                  Deep learning eukaryotic classification
│   └── whokaryote/             Gene structure classification
├── mge/
│   ├── genomad/                Virus + plasmid detection
│   ├── checkv/                 Viral quality assessment
│   ├── integrons/              IntegronFinder
│   ├── islandpath/             Genomic islands
│   ├── macsyfinder/            Secretion/conjugation systems
│   └── defensefinder/          Anti-phage defense systems
├── metabolism/
│   ├── kofamscan/              KEGG Orthology
│   ├── emapper/                eggNOG annotations
│   ├── dbcan/                  CAZyme annotations
│   ├── protein_dbs/<name>/     Protein reference DB hits (--protein_db_dir: CANT-HYD, PGAP, ...)
│   ├── merged/                 Unified annotation table
│   ├── per_mag/                Per-bin annotation tables
│   ├── modules/                KEGG module completeness
│   ├── minpath/                MinPath pathway reconstruction
│   ├── kegg_decoder/           Biogeochemical function scoring
│   └── ecossdb/                Ecosystem services (CICES 5.2 + SDG)
├── mapping/
│   └── gene_depths.tsv         Per-gene depth profiles
├── viz/
│   ├── data/                   Dashboard JSON files
│   └── site/                   Static Svelte dashboard
└── pipeline_info/
```

### Caching of the consensus steps

DAS Tool, Binette and MAGScoT do not use `--store_dir`. A stored consensus was never checked
against its inputs, so after a binner that had failed was rerun, `-resume` kept the consensus
built without it. These three steps use Nextflow's `-resume` with content hashing
(`cache 'deep'`). They rerun when a binner's assignment table, the assembly, the CheckM2
DIAMOND database (Binette) or a MAGScoT marker file changes, even if size and modification time
are unchanged. They also rerun when the process script or container changes. What this costs:

- runs that relied on a store holding these results (including `seed-store-dir.sh`, which no
  longer links DAS Tool) recompute them once;
- each `-resume` reads the CheckM2 database and every bin FASTA given to Binette in full, to hash them;
- on a full run, a requested MAGScoT or Binette whose database is missing now stops the run at the
  start, naming the path, instead of failing its task later. `--binners_only` never looks them up.

### Caching of the binners and CheckM2

The binners (SemiBin2, MetaBAT2, MaxBin2, LorBin, COMEBin, VAMB, taxVAMB) and CheckM2 keep their
results in `--store_dir`. Each stored result carries `store_key.txt`, a SHA-256 over what it was
built from. At the start of a run (CheckM2 and taxVAMB: once their inputs exist) the key is
recomputed; a stored result with a different key, or with none, is moved to
`<store>/binning/<tool>.stale` (an earlier `.stale` is deleted, with a warning naming it) and the step reruns. The key covers:

| Step | Inputs in the key |
|------|-------------------|
| all | the process definition in `modules/binning.nf`; the conda spec of its environment (`envs/merged/binning.yml`, `envs/comebin.yml`, `envs/vamb.yml` or `envs/merged/quality.yml`) |
| MetaBAT2 | assembly bytes, depth table bytes, `--metabat_min_cls` |
| MaxBin2, VAMB | assembly bytes, depth table bytes |
| taxVAMB | assembly bytes, depth table bytes, SendSketch per-contig taxonomy bytes |
| SemiBin2, COMEBin | assembly bytes, the BAMs |
| LorBin | assembly bytes, the BAMs, `--lorbin_min_length` |
| CheckM2 | the bytes of every file in every bin directory it scores, `--checkm2_max_bin_bp`, the one DIAMOND file it uses (`--checkm2_db`, or the first `.dmnd` under it by path), keyed like a BAM |

The BAMs and the CheckM2 database are keyed on each file's name, size and first and last MiB,
not their full content: reading them in full on each run would take too long. A remapped BAM differs in size or in those
blocks in practice, but a rewrite that keeps both is not detected. Neither the GPU/CPU choice
nor the thread count is in the key. A tool whose version changes inside the container without a
change to its conda spec is not detected either.

The key is also a task input, so without `--store_dir`, `-resume` reruns these steps on the same
changes. A stored result also counts as stale when it is incomplete: CheckM2 without its report,
or a binner whose assignment table names a bin with no FASTA in `bins/` (VAMB and taxVAMB may
store clusters with no FASTA at all). Stores are moved aside only after every check that can stop
the run has passed, and never under `-preview`. Costs: each run reads the assembly and depth table
in full to hash them, and a run that reaches CheckM2 reads every bin FASTA. Results stored before keys were
introduced, and results linked in by `seed-store-dir.sh`, have no key, so the first run that uses
the store moves them aside and recomputes them. A COMEBin result moved aside is recomputed only
where COMEBin is allowed to run (a GPU, or `--comebin_on_cpu`).

### binning/binner_status.tsv

Every binner and consensus step ends the run in one state:

| state | meaning |
|---|---|
| `disabled` | not requested |
| `skipped` | requested but a prerequisite is missing; `detail` says which |
| `not_run` | consensus step under `--binners_only` |
| `ok` | finished with bin assignments |
| `no_bins`, `no_input_bins`, `insufficient_data` | finished and recorded why it has no bins (`status.tsv` of COMEBin, taxVAMB, MAGScoT) |
| `completed_empty` | finished with no assignments and no recorded reason |
| `no_result` | launched but emitted nothing although the run finished: its task failed (failed tasks are retried once, then ignored) or its inputs never arrived; the Nextflow log says which |
| `not_completed` | the run itself stopped before this step finished |

The first line names the run (`run_name`, `session_id`, start time, success). A table left by an earlier run is removed when a run starts. The state comes from what this run's tasks emitted (a cached `--store_dir` or `-resume` result counts), never from files left in the output folder. The table is written when the run ends, under a temporary name, and then moved into place.

MAGScoT and taxVAMB now always write a `status.tsv`. Results stored in a `--store_dir` before that change lack it, so both steps recompute once on the first run that uses the store.

## Modules

All modules are optional and controlled via `--run_*` flags. Use `--all` to enable everything.

| Category | Modules | Key flags |
|----------|---------|-----------|
| **Annotation** | Prokka, Bakta (+Extra) | `--annotator bakta` |
| **Binning** | SemiBin2, MetaBAT2, MaxBin2, LorBin, COMEBin, VAMB, VAMB-tax | `--run_semibin`, etc. |
| **Consensus** | DAS Tool (always), Binette, MAGScoT | `--run_binette`, `--run_magscot` |
| **Taxonomy** | Kaiju, Kraken2, Sendsketch, rRNA (SILVA) | `--run_kaiju`, etc. |
| **Eukaryotic** | Tiara, Whokaryote, MetaEuk, MarFERReT | `--run_eukaryotic` |
| **MGE** | geNomad, CheckV, IntegronFinder, IslandPath, MacSyFinder, DefenseFinder | `--run_genomad`, etc. |
| **Metabolism** | KofamScan, eggNOG, dbCAN, protein reference DBs (hmmsearch/DIAMOND), KEGG modules, MinPath, KEGG-Decoder, antiSMASH | `--run_metabolism`, `--protein_db_dir` |
| **Ecosystem** | ECOSSDB (CICES 5.2 + UN SDG targets) | `--run_ecossdb` |
| **Quality** | CheckM2 | `--checkm2_db` |
| **Dereplication** | galah + skani (species-level, CheckM2-ranked) | `--run_derep` |
| **Phylogenetics** | GTDB-Tk | `--run_gtdbtk` |
| **Visualization** | Interactive Svelte dashboard | `--run_viz` |

## Pipeline

```
assembly.fasta + depths.txt + BAMs (optional)
     │
     ├── Annotation (Prokka/Bakta)
     ├── Taxonomy (Kaiju, Kraken2, Sendsketch, rRNA)
     ├── Eukaryotic (Tiara, Whokaryote)
     ├── MGE (geNomad, CheckV, IntegronFinder, IslandPath, MacSyFinder, DefenseFinder)
     ├── Metabolism (KofamScan, eggNOG, dbCAN, protein DBs → merge → per-MAG → KEGG/MinPath/Decoder)
     │
     ├── Binning (7 binners → DAS Tool + Binette + MAGScoT → CheckM2)
     ├── Phylogenetics (GTDB-Tk)
     ├── Ecosystem services (ECOSSDB → CICES 5.2 → UN SDG)
     └── Visualization (4-stage incremental Svelte dashboard)
```

40+ processes, 14+ conda environments.
