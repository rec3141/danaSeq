#!/usr/bin/env bash
set -euo pipefail

# ============================================================================
# danaSeq - Database Downloader
# ============================================================================
#
# Downloads reference databases required by the mag_analysis, nanopore_assembly, and illumina_assembly
# pipelines. Databases are large (1-10 GB each) and are NOT included in the
# conda environments. Run this script once before using the tools that need them.
#
# Usage:
#   ./download-databases.sh                    # Interactive: choose databases
#   ./download-databases.sh --all              # Download all databases
#   ./download-databases.sh --human            # Download BBTools human reference (~4 GB, for illumina_assembly)
#   ./download-databases.sh --genomad          # Download geNomad database only
#   ./download-databases.sh --checkv           # Download CheckV database only
#   ./download-databases.sh --checkm            # Download CheckM v1 data (needed by COMEBin)
#   ./download-databases.sh --checkm2          # Download CheckM2 database only
#   ./download-databases.sh --kaiju            # Download Kaiju RefSeq database only
#   ./download-databases.sh --macsyfinder      # Download MacSyFinder models (TXSScan + CONJScan)
#   ./download-databases.sh --defensefinder    # Download DefenseFinder models (~100 MB)
#   ./download-databases.sh --bakta            # Download Bakta annotation database (~37 GB)
#   ./download-databases.sh --bakta-light      # Download Bakta light database (~1.4 GB)
#   ./download-databases.sh --kofam            # Download KOfam profiles (~4 GB)
#   ./download-databases.sh --eggnog           # Download eggNOG diamond database (~12 GB)
#   ./download-databases.sh --dbcan            # Download dbCAN databases (~5 GB)
#   ./download-databases.sh --metaeuk          # Download MetaEuk OrthoDB v11 Eukaryota (~8.5 GB)
#   ./download-databases.sh --kraken2         # Download Kraken2 PlusPFP-8 (~8 GB)
#   ./download-databases.sh --silva           # Download SILVA SSU + LSU NR99 (~900 MB)
#   ./download-databases.sh --pr2             # Download PR2 SSU (eukaryotic rRNA, ~350 MB)
#   ./download-databases.sh --silva132        # Download SILVA 132 train set (pre-2021 names, ~60 MB)
#   ./download-databases.sh --earthdna        # Download EarthDNA globe + placement models (~1.3 GB, ~2 GB extracted)
#   ./download-databases.sh --marferret       # Download MarFERReT marine eukaryotic database (~9 GB)
#   ./download-databases.sh --gtdbtk          # Download GTDB-Tk r232 reference data (~61 GB, ~98 GB extracted)
#   ./download-databases.sh --antismash      # Download antiSMASH databases (~7 GB, more once indexed)
#   ./download-databases.sh --pgap           # Download NCBI PGAP HMMs (TIGRFAM + NCBIfam + PRK, ~2.7 GB)
#   ./download-databases.sh --funfam         # Download CATH FunFam HMMs v4.3.0 (212,872 models, ~1.4 GB gz)
#   ./download-databases.sh --funfam --funfam-superfamilies 3.40.50.300,1.10.10
#                                             # Only these CATH superfamilies (or code prefixes)
#   ./download-databases.sh --metacyc-refs   # Open references for MetaCyc pathways (Rhea, UniProt DIAMOND, GTDB; ~5.5 GB kept)
#   ./download-databases.sh --metacyc-refs --threads 8   # ... with 8 threads (default: all cores, at most 16)
#   ./download-databases.sh --metacyc SRC    # Install licensed MetaCyc from SRC: BioCyc flat-file tarball or dir,
#                                             # Pathway Tools installer, or Pathway Tools .sif (not in --all)
#   ./download-databases.sh --metacyc SRC --metacyc-runtime RT
#                                             # Installer on an Apptainer-only host: RT = MetaPathways image
#                                             # (.sif of quay.io/hallamlab/metapathways) or its ptools-base sandbox
#   ./download-databases.sh --docker            # Use Docker to run tool CLIs
#   ./download-databases.sh --apptainer         # Use Apptainer/Singularity (auto-pulls SIF)
#   ./download-databases.sh --container         # Auto-detect: apptainer > singularity > docker
#   ./download-databases.sh --docker --image IMG # Use a custom Docker/Apptainer image
#   ./download-databases.sh --db_dir /custom/path # Custom database directory
#   ./download-databases.sh --list             # Show available databases
#
# Default directory: ./databases/
# ============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DB_DIR="${SCRIPT_DIR}/databases"
# Each pipeline's install.sh prefix-installs its envs under its own conda-envs/.
# Every tool this script feeds a database to (geNomad, CheckV, CheckM2, Bakta,
# eggNOG, dbCAN, MetaEuk, antiSMASH, MacSyFinder, GTDB-Tk) comes from the
# dana-mag-* envs, which mag_analysis and nanopore_assembly both build. Prefer
# mag_analysis; fall back so a host that only installed the nanopore side still
# resolves.
ENV_DIR="${SCRIPT_DIR}/mag_analysis/conda-envs"
if [ ! -d "${ENV_DIR}" ] && [ -d "${SCRIPT_DIR}/nanopore_assembly/conda-envs" ]; then
    ENV_DIR="${SCRIPT_DIR}/nanopore_assembly/conda-envs"
fi
# EarthDNA (github.com/rec3141/earthdna): a spherical t-SNE map of every SILVA
# SSU NR99 reference, plus per-region models that place a run's ASVs on it.
# Each Zenodo version is pinned by record and checksum; the concept DOI
# 10.5281/zenodo.23936866 always resolves to the newest.
EARTHDNA_RELEASE="silva144-2"
EARTHDNA_URL="https://zenodo.org/records/23941986/files/earthdna_silva144-2.tar.gz"
EARTHDNA_SHA256="9a6d78d97365746a680c4d73356929e1d67cbf3c71d9867acb04bf7721208a78"

USE_CONTAINER=false
CONTAINER_RUNTIME=""   # docker, apptainer, or singularity (set by --docker/--apptainer/--container)
CONTAINER_IMAGE="ghcr.io/rec3141/danaseq-mag-analysis:latest"

SIF_PATH=""            # resolved path to .sif file (apptainer/singularity only)

# Usable memory in whole GB — the smaller of physical RAM and any cgroup cap.
# HPC login nodes advertise hundreds of GB via `free` but cap each user far
# lower via cgroups, which is what silently OOM-kills a naive bbmap build.
_avail_mem_gb() {
    local phys=0 cap=999999 v
    v=$(awk '/MemTotal/{print $2}' /proc/meminfo 2>/dev/null)   # KB
    [ -n "$v" ] && phys=$(( v / 1024 / 1024 ))
    for f in "/sys/fs/cgroup/memory.max" \
             "/sys/fs/cgroup/user.slice/user-$(id -u 2>/dev/null).slice/memory.max" \
             "/sys/fs/cgroup/memory/memory.limit_in_bytes"; do
        [ -r "$f" ] || continue
        v=$(cat "$f" 2>/dev/null)
        [[ "$v" =~ ^[0-9]+$ ]] && { local g=$(( v / 1024 / 1024 / 1024 )); [ "$g" -lt "$cap" ] && cap=$g; }
    done
    local m=$phys; [ "$cap" -lt "$m" ] && m=$cap
    echo "$m"
}

# Container helper — runs a command inside Docker or Apptainer with DB_DIR mounted at /data/db
container_run() {
    case "$CONTAINER_RUNTIME" in
        docker)
            docker run --rm --user "$(id -u):$(id -g)" --entrypoint "" \
                -v "${DB_DIR}:/data/db" "${CONTAINER_IMAGE}" "$@"
            ;;
        apptainer|singularity)
            # Ensure SIF image exists
            if [[ -z "$SIF_PATH" ]]; then
                # The SIF omc-pickup keeps current, when there is one.
                SIF_PATH="${SCRIPT_DIR}/mag_analysis/.danaseq-mag-analysis.sif"
                [[ -e "$SIF_PATH" ]] || SIF_PATH="${SCRIPT_DIR}/.danaseq-mag.sif"
                if [[ ! -f "$SIF_PATH" ]]; then
                    echo "[INFO] Pulling container image (one-time download)..."
                    echo "  Source: docker://${CONTAINER_IMAGE}"
                    echo "  Destination: ${SIF_PATH}"
                    "$CONTAINER_RUNTIME" pull "$SIF_PATH" "docker://${CONTAINER_IMAGE}"
                fi
            fi
            # Override host SSL env vars (RHEL sets REQUESTS_CA_BUNDLE to paths
            # that don't exist inside the Debian-based container) — point to the
            # container's own CA bundle so Python requests/urllib and wget all work
            local container_ca="/etc/ssl/certs/ca-certificates.crt"
            "$CONTAINER_RUNTIME" exec \
                --writable-tmpfs \
                --env "REQUESTS_CA_BUNDLE=${container_ca}" \
                --env "SSL_CERT_FILE=${container_ca}" \
                --env "CURL_CA_BUNDLE=${container_ca}" \
                --bind "${DB_DIR}:/data/db" "$SIF_PATH" "$@"
            ;;
    esac
}

# Detect conda/mamba — prefer pre-built envs, fall back to PATH (warning deferred to after arg parsing)
if [ -x "${ENV_DIR}/dana-mag-assembly/bin/mamba" ]; then
    CONDA_CMD="${ENV_DIR}/dana-mag-assembly/bin/mamba"
elif [ -x "${ENV_DIR}/dana-mag-assembly/bin/conda" ]; then
    CONDA_CMD="${ENV_DIR}/dana-mag-assembly/bin/conda"
elif command -v mamba &>/dev/null; then
    CONDA_CMD="mamba"
elif command -v conda &>/dev/null; then
    CONDA_CMD="conda"
else
    CONDA_CMD=""
fi

# Parse arguments
DOWNLOAD_HUMAN=false
DOWNLOAD_GENOMAD=false
DOWNLOAD_CHECKV=false
DOWNLOAD_CHECKM=false
DOWNLOAD_CHECKM2=false
DOWNLOAD_KAIJU=false
DOWNLOAD_MACSYFINDER=false
DOWNLOAD_DEFENSEFINDER=false
DOWNLOAD_BAKTA=false
DOWNLOAD_BAKTA_LIGHT=false
DOWNLOAD_KOFAM=false
DOWNLOAD_EGGNOG=false
DOWNLOAD_DBCAN=false
DOWNLOAD_METAEUK=false
DOWNLOAD_KRAKEN2=false
DOWNLOAD_SILVA=false
DOWNLOAD_PR2=false
DOWNLOAD_SILVA132=false
DOWNLOAD_EARTHDNA=false
DOWNLOAD_MARFERRET=false
DOWNLOAD_GTDBTK=false
DOWNLOAD_ANTISMASH=false
DOWNLOAD_MAGSCOT=false
DOWNLOAD_PGAP=false
DOWNLOAD_FUNFAM=false
FUNFAM_SUPERFAMILIES=""
DOWNLOAD_METACYC_REFS=false
METACYC_SRC=""
METACYC_RUNTIME=""
METACYC_THREADS=""
DOWNLOAD_ALL=false
LIST_ONLY=false
INTERACTIVE=true

while (( $# )); do
    case "$1" in
        --docker)    USE_CONTAINER=true; CONTAINER_RUNTIME=docker; shift ;;
        --apptainer|--singularity)
                     USE_CONTAINER=true; CONTAINER_RUNTIME="${1#--}"; shift ;;
        --container) USE_CONTAINER=true; CONTAINER_RUNTIME=auto; shift ;;
        --image)     CONTAINER_IMAGE="$2"; shift 2 ;;
        --sif)       SIF_PATH="$2"; shift 2 ;;
        --db_dir|--dir) DB_DIR="$2"; shift 2 ;;
        --all)       DOWNLOAD_ALL=true; INTERACTIVE=false; shift ;;
        --human)     DOWNLOAD_HUMAN=true; INTERACTIVE=false; shift ;;
        --genomad)   DOWNLOAD_GENOMAD=true; INTERACTIVE=false; shift ;;
        --checkv)    DOWNLOAD_CHECKV=true; INTERACTIVE=false; shift ;;
        --checkm)    DOWNLOAD_CHECKM=true; INTERACTIVE=false; shift ;;
        --checkm2)   DOWNLOAD_CHECKM2=true; INTERACTIVE=false; shift ;;
        --kaiju)     DOWNLOAD_KAIJU=true; INTERACTIVE=false; shift ;;
        --macsyfinder) DOWNLOAD_MACSYFINDER=true; INTERACTIVE=false; shift ;;
        --defensefinder) DOWNLOAD_DEFENSEFINDER=true; INTERACTIVE=false; shift ;;
        --bakta)       DOWNLOAD_BAKTA=true; INTERACTIVE=false; shift ;;
        --bakta-light) DOWNLOAD_BAKTA_LIGHT=true; INTERACTIVE=false; shift ;;
        --kofam)     DOWNLOAD_KOFAM=true; INTERACTIVE=false; shift ;;
        --eggnog)    DOWNLOAD_EGGNOG=true; INTERACTIVE=false; shift ;;
        --dbcan)     DOWNLOAD_DBCAN=true; INTERACTIVE=false; shift ;;
        --metaeuk)   DOWNLOAD_METAEUK=true; INTERACTIVE=false; shift ;;
        --kraken2)   DOWNLOAD_KRAKEN2=true; INTERACTIVE=false; shift ;;
        --silva)     DOWNLOAD_SILVA=true; INTERACTIVE=false; shift ;;
        --pr2)       DOWNLOAD_PR2=true; INTERACTIVE=false; shift ;;
        --silva132)  DOWNLOAD_SILVA132=true; INTERACTIVE=false; shift ;;
        --earthdna)  DOWNLOAD_EARTHDNA=true; INTERACTIVE=false; shift ;;
        --marferret) DOWNLOAD_MARFERRET=true; INTERACTIVE=false; shift ;;
        --gtdbtk)    DOWNLOAD_GTDBTK=true; INTERACTIVE=false; shift ;;
        --antismash) DOWNLOAD_ANTISMASH=true; INTERACTIVE=false; shift ;;
        --magscot)   DOWNLOAD_MAGSCOT=true; INTERACTIVE=false; shift ;;
        --pgap)      DOWNLOAD_PGAP=true; INTERACTIVE=false; shift ;;
        --funfam)    DOWNLOAD_FUNFAM=true; INTERACTIVE=false; shift ;;
        --funfam-superfamilies) FUNFAM_SUPERFAMILIES="$2"; shift 2 ;;
        --metacyc-refs) DOWNLOAD_METACYC_REFS=true; INTERACTIVE=false; shift ;;
        --metacyc)   METACYC_SRC="$2"; INTERACTIVE=false; shift 2 ;;
        --metacyc-runtime) METACYC_RUNTIME="$2"; shift 2 ;;
        --threads)   METACYC_THREADS="$2"; shift 2 ;;
        --list)      LIST_ONLY=true; INTERACTIVE=false; shift ;;
        -h|--help)
            sed -n '/^# Usage:/,/^# ====/p' "$0" | head -n -1 | sed 's/^# //'
            exit 0 ;;
        *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
    esac
done

if $DOWNLOAD_ALL; then
    DOWNLOAD_HUMAN=true
    DOWNLOAD_GENOMAD=true
    DOWNLOAD_CHECKV=true
    DOWNLOAD_CHECKM=true
    DOWNLOAD_CHECKM2=true
    DOWNLOAD_KAIJU=true
    DOWNLOAD_MACSYFINDER=true
    DOWNLOAD_DEFENSEFINDER=true
    DOWNLOAD_BAKTA=true
    DOWNLOAD_BAKTA_LIGHT=true
    DOWNLOAD_KOFAM=true
    DOWNLOAD_EGGNOG=true
    DOWNLOAD_DBCAN=true
    DOWNLOAD_METAEUK=true
    DOWNLOAD_KRAKEN2=true
    DOWNLOAD_SILVA=true
    DOWNLOAD_PR2=true
    DOWNLOAD_SILVA132=true
    DOWNLOAD_EARTHDNA=true
    DOWNLOAD_MARFERRET=true
    DOWNLOAD_GTDBTK=true
    DOWNLOAD_ANTISMASH=true
    DOWNLOAD_MAGSCOT=true
    DOWNLOAD_PGAP=true
    DOWNLOAD_METACYC_REFS=true
fi

# Auto-detect container runtime if --container was used
if [[ "$CONTAINER_RUNTIME" == "auto" ]]; then
    if command -v apptainer &>/dev/null; then
        CONTAINER_RUNTIME=apptainer
    elif command -v singularity &>/dev/null; then
        CONTAINER_RUNTIME=singularity
    elif command -v docker &>/dev/null; then
        CONTAINER_RUNTIME=docker
    else
        echo "[ERROR] --container requires docker, apptainer, or singularity on PATH" >&2
        exit 1
    fi
    echo "[INFO] Auto-detected container runtime: ${CONTAINER_RUNTIME}"
fi

# Validate chosen runtime is available
if $USE_CONTAINER && [[ "$CONTAINER_RUNTIME" != "auto" ]]; then
    if ! command -v "$CONTAINER_RUNTIME" &>/dev/null; then
        echo "[ERROR] ${CONTAINER_RUNTIME} not found on PATH" >&2
        exit 1
    fi
fi

# Warn if no conda and not using a container
if [[ -z "$CONDA_CMD" ]] && ! $USE_CONTAINER; then
    echo "[WARNING] conda/mamba not found — tool-based downloads will require --docker or --apptainer" >&2
fi

# ============================================================================
# Database info
# ============================================================================

show_databases() {
    echo ""
    echo "Available databases:"
    echo ""
    printf "  %-12s %-8s  %s\n" "Database" "Size" "Description"
    printf "  %-12s %-8s  %s\n" "--------" "----" "-----------"
    printf "  %-12s %-8s  %s\n" "human"   "~4 GB"  "BBTools masked human reference (illumina_assembly decontamination)"
    printf "  %-12s %-8s  %s\n" "genomad"  "~3.5 GB" "geNomad marker profiles + MMseqs2 (virus + plasmid detection)"
    printf "  %-12s %-8s  %s\n" "checkv"   "~1.4 GB" "CheckV reference genomes (viral quality assessment)"
    printf "  %-12s %-8s  %s\n" "checkm"   "~280 MB" "CheckM v1 reference data (needed by COMEBin)"
    printf "  %-12s %-8s  %s\n" "checkm2"  "~3.5 GB" "CheckM2 DIAMOND db (MAG quality assessment)"
    printf "  %-12s %-8s  %s\n" "kaiju"    "~47 GB"  "Kaiju RefSeq protein db (contig-level taxonomy)"
    printf "  %-12s %-8s  %s\n" "macsyfinder" "~50 MB" "MacSyFinder models: TXSScan + CONJScan (secretion + conjugation)"
    printf "  %-12s %-8s  %s\n" "defensefinder" "~100 MB" "DefenseFinder models: ~280 defense system HMM profiles"
    printf "  %-12s %-8s  %s\n" "bakta"       "~37 GB"  "Bakta full annotation db (UniProt, AMRFinderPlus, Pfam, etc.)"
    printf "  %-12s %-8s  %s\n" "bakta-light" "~1.4 GB" "Bakta light annotation db (faster downloads, reduced annotation)"
    printf "  %-12s %-8s  %s\n" "kofam"    "~4 GB"   "KOfam profiles + ko_list (KEGG Orthology via HMM)"
    printf "  %-12s %-8s  %s\n" "eggnog"   "~12 GB"  "eggNOG-mapper DIAMOND db (COG/GO/EC/KEGG/Pfam)"
    printf "  %-12s %-8s  %s\n" "dbcan"    "~5 GB"   "dbCAN HMM + DIAMOND + substrate db (CAZyme annotation)"
    printf "  %-12s %-8s  %s\n" "metaeuk"  "~8.5 GB" "MetaEuk OrthoDB v11 Eukaryota (eukaryotic gene prediction)"
    printf "  %-12s %-8s  %s\n" "kraken2"  "~8 GB"   "Kraken2 PlusPFP-8 (k-mer contig-level taxonomy)"
    printf "  %-12s %-8s  %s\n" "silva"    "~900 MB" "SILVA 138.2 SSU + LSU NR99 (rRNA gene classification)"
    printf "  %-12s %-8s  %s\n" "pr2"      "~350 MB" "PR2 5.1.1 SSU (eukaryotic rRNA; SILVA under-resolves protists)"
    printf "  %-12s %-8s  %s\n" "silva132" "~60 MB"  "SILVA 132 train set (pre-2021 names: Proteobacteria, not Pseudomonadota)"
    printf "  %-12s %-8s  %s\n" "earthdna" "~1.3 GB" "EarthDNA SILVA 144 globe + ASV placement models (illumina_amplicon PLACE_GLOBE)"
    printf "  %-12s %-8s  %s\n" "marferret" "~9 GB"  "MarFERReT v1.1.1 marine eukaryotic proteins (DIAMOND + taxonomy + Pfam)"
    printf "  %-12s %-8s  %s\n" "gtdbtk"   "~61 GB"  "GTDB-Tk r232 reference data, ~98 GB extracted (phylogenetic MAG classification)"
    printf "  %-12s %-8s  %s\n" "pgap"     "~2.7 GB" "NCBI PGAP HMMs: TIGRFAM + NCBIfam + PRK (mag_analysis --protein_db_dir)"
    printf "  %-12s %-8s  %s\n" "funfam"   "~1.4 GB" "CATH FunFam HMMs v4.3.0, 212,872 models; not in --all (mag_analysis --protein_db_dir)"
    printf "  %-12s %-8s  %s\n" "metacyc-refs" "~5.5 GB" "Rhea + UniProt DIAMOND reference + GTDB->NCBI for MetaCyc pathways (mag_analysis --metacyc_refs)"
    printf "  %-12s %-8s  %s\n" "metacyc"  "~140 MB" "Licensed MetaCyc from your flat files/installer/.sif: --metacyc SRC; not in --all (mag_analysis --metacyc_db)"
    echo ""
    echo "  Note: Tiara, Whokaryote, and IslandPath HMM profiles are bundled with"
    echo "  their conda packages (no separate database download needed)."
    echo "  ECOSSDB gene-ES mappings and ontologies are bundled in the ecossdb/"
    echo "  submodule (initialized by install.sh, no download needed)."
    echo ""
    echo "Default download directory: ${DB_DIR}"
    echo ""
    echo "After downloading, pass database paths to the pipeline:"
    echo "  --human_ref  ${DB_DIR}/human_ref   (illumina_assembly pipeline)"
    echo "  --genomad_db ${DB_DIR}/genomad_db"
    echo "  --checkv_db  ${DB_DIR}/checkv_db"
    echo "  --checkm_data ${DB_DIR}/checkm_data"
    echo "  --checkm2_db ${DB_DIR}/checkm2_db"
    echo "  --kaiju_db   ${DB_DIR}/kaiju_db"
    echo "  --macsyfinder_models ${DB_DIR}/macsyfinder_models"
    echo "  --defensefinder_models ${DB_DIR}/defensefinder_models"
    echo "  --bakta_db         ${DB_DIR}/bakta/db"
    echo "  --bakta_light_db   ${DB_DIR}/bakta/db-light   (mag_analysis; nanopore_live: --bakta_db ${DB_DIR}/bakta/db-light)"
    echo "  --kofam_db   ${DB_DIR}/kofam_db"
    echo "  --eggnog_db  ${DB_DIR}/eggnog_db"
    echo "  --dbcan_db   ${DB_DIR}/dbcan_db"
    echo "  --metaeuk_db ${DB_DIR}/metaeuk_db/metaeuk_db"
    echo "  --kraken2_db ${DB_DIR}/kraken2_db"
    echo "  --silva_ssu_db ${DB_DIR}/silva_db/SILVA_138.2_SSURef_NR99.fasta   (mag_analysis)"
    echo "  --silva_lsu_db ${DB_DIR}/silva_db/SILVA_138.2_LSURef_NR99.fasta   (mag_analysis)"
    echo "  --ref_databases \"silva:${DB_DIR}/silva_db/SILVA_138.2_SSURef_NR99.fasta:Domain,Phylum,Class,Order,Family,Genus\"   (illumina_amplicon)"
    echo "  --earthdna_db ${DB_DIR}/earthdna_db/${EARTHDNA_RELEASE}   (illumina_amplicon)"
    echo "  --marferret_db ${DB_DIR}/marferret_db"
    echo "  --gtdbtk_db  ${DB_DIR}/gtdbtk_db"
    echo "  --protein_db_dir ${DB_DIR}/protein_dbs   (pgap, funfam; mag_analysis)"
    echo ""
}

if $LIST_ONLY; then
    show_databases
    exit 0
fi

# ============================================================================
# Interactive selection
# ============================================================================

if $INTERACTIVE; then
    show_databases
    echo "Select databases to download (space-separated, or 'all'):"
    echo "  1) human     - BBTools masked human reference (illumina_assembly, ~4 GB)"
    echo "  2) genomad   - geNomad (virus + plasmid detection)"
    echo "  3) checkv    - CheckV (viral quality assessment)"
    echo "  4) checkm    - CheckM v1 reference data (needed by COMEBin, ~280 MB)"
    echo "  5) checkm2   - CheckM2 (MAG quality assessment)"
    echo "  6) kaiju     - Kaiju RefSeq proteins (contig taxonomy, ~47 GB)"
    echo "  7) macsyfinder - MacSyFinder models: TXSScan + CONJScan (~50 MB)"
    echo "  8) defensefinder - DefenseFinder models: anti-phage defense (~100 MB)"
    echo "  9) bakta       - Bakta full annotation database (~37 GB)"
    echo " 10) bakta-light - Bakta light annotation database (~1.4 GB)"
    echo " 11) kofam     - KOfam profiles (KEGG Orthology, ~4 GB)"
    echo " 12) eggnog    - eggNOG-mapper DIAMOND db (~12 GB)"
    echo " 13) dbcan     - dbCAN HMM + DIAMOND db (CAZyme, ~5 GB)"
    echo " 14) metaeuk   - MetaEuk OrthoDB v11 Eukaryota (~8.5 GB)"
    echo " 15) kraken2   - Kraken2 PlusPFP-8 (contig taxonomy, ~8 GB)"
    echo " 16) silva     - SILVA SSU + LSU NR99 (rRNA classification, ~900 MB)"
    echo " 17) marferret - MarFERReT marine eukaryotic proteins (~9 GB)"
    echo " 18) pr2       - PR2 SSU eukaryotic rRNA classification (~350 MB)"
    echo " 19) silva132  - SILVA 132 train set, pre-2021 nomenclature (~60 MB)"
    echo " 20) earthdna  - EarthDNA globe + ASV placement models (~1.3 GB)"
    echo " 21) all       - All databases"
    echo ""
    read -rp "Choice [1-21, or names]: " choice

    case "$choice" in
        1|human)        DOWNLOAD_HUMAN=true ;;
        2|genomad)      DOWNLOAD_GENOMAD=true ;;
        3|checkv)       DOWNLOAD_CHECKV=true ;;
        4|checkm)       DOWNLOAD_CHECKM=true ;;
        5|checkm2)      DOWNLOAD_CHECKM2=true ;;
        6|kaiju)        DOWNLOAD_KAIJU=true ;;
        7|macsyfinder)  DOWNLOAD_MACSYFINDER=true ;;
        8|defensefinder) DOWNLOAD_DEFENSEFINDER=true ;;
        9|bakta)        DOWNLOAD_BAKTA=true ;;
        10|bakta-light)  DOWNLOAD_BAKTA_LIGHT=true ;;
        11|kofam)       DOWNLOAD_KOFAM=true ;;
        12|eggnog)      DOWNLOAD_EGGNOG=true ;;
        13|dbcan)       DOWNLOAD_DBCAN=true ;;
        14|metaeuk)     DOWNLOAD_METAEUK=true ;;
        15|kraken2)     DOWNLOAD_KRAKEN2=true ;;
        16|silva)       DOWNLOAD_SILVA=true ;;
        18|pr2)         DOWNLOAD_PR2=true ;;
        19|silva132)    DOWNLOAD_SILVA132=true ;;
        20|earthdna)    DOWNLOAD_EARTHDNA=true ;;
        17|marferret)   DOWNLOAD_MARFERRET=true ;;
        21|all)         DOWNLOAD_HUMAN=true; DOWNLOAD_GENOMAD=true; DOWNLOAD_CHECKV=true; DOWNLOAD_CHECKM=true; DOWNLOAD_CHECKM2=true; DOWNLOAD_KAIJU=true; DOWNLOAD_MACSYFINDER=true; DOWNLOAD_DEFENSEFINDER=true; DOWNLOAD_BAKTA=true; DOWNLOAD_BAKTA_LIGHT=true; DOWNLOAD_KOFAM=true; DOWNLOAD_EGGNOG=true; DOWNLOAD_DBCAN=true; DOWNLOAD_METAEUK=true; DOWNLOAD_KRAKEN2=true; DOWNLOAD_SILVA=true; DOWNLOAD_PR2=true; DOWNLOAD_SILVA132=true; DOWNLOAD_EARTHDNA=true; DOWNLOAD_MARFERRET=true ;;
        *)
            # Parse space-separated names
            for item in $choice; do
                case "$item" in
                    1|human)        DOWNLOAD_HUMAN=true ;;
                    2|genomad)      DOWNLOAD_GENOMAD=true ;;
                    3|checkv)       DOWNLOAD_CHECKV=true ;;
                    4|checkm)       DOWNLOAD_CHECKM=true ;;
                    5|checkm2)      DOWNLOAD_CHECKM2=true ;;
                    6|kaiju)        DOWNLOAD_KAIJU=true ;;
                    7|macsyfinder)  DOWNLOAD_MACSYFINDER=true ;;
                    8|defensefinder) DOWNLOAD_DEFENSEFINDER=true ;;
                    9|bakta)        DOWNLOAD_BAKTA=true ;;
                    10|bakta-light)  DOWNLOAD_BAKTA_LIGHT=true ;;
                    11|kofam)       DOWNLOAD_KOFAM=true ;;
                    12|eggnog)      DOWNLOAD_EGGNOG=true ;;
                    13|dbcan)       DOWNLOAD_DBCAN=true ;;
                    14|metaeuk)     DOWNLOAD_METAEUK=true ;;
                    15|kraken2)     DOWNLOAD_KRAKEN2=true ;;
                    16|silva)       DOWNLOAD_SILVA=true ;;
                    18|pr2)         DOWNLOAD_PR2=true ;;
                    19|silva132)    DOWNLOAD_SILVA132=true ;;
                    20|earthdna)    DOWNLOAD_EARTHDNA=true ;;
                    17|marferret)   DOWNLOAD_MARFERRET=true ;;
                    all)            DOWNLOAD_HUMAN=true; DOWNLOAD_GENOMAD=true; DOWNLOAD_CHECKV=true; DOWNLOAD_CHECKM=true; DOWNLOAD_CHECKM2=true; DOWNLOAD_KAIJU=true; DOWNLOAD_MACSYFINDER=true; DOWNLOAD_DEFENSEFINDER=true; DOWNLOAD_BAKTA=true; DOWNLOAD_BAKTA_LIGHT=true; DOWNLOAD_KOFAM=true; DOWNLOAD_EGGNOG=true; DOWNLOAD_DBCAN=true; DOWNLOAD_METAEUK=true; DOWNLOAD_KRAKEN2=true; DOWNLOAD_SILVA=true; DOWNLOAD_PR2=true; DOWNLOAD_SILVA132=true; DOWNLOAD_EARTHDNA=true; DOWNLOAD_MARFERRET=true ;;
                    *) echo "[WARNING] Unknown selection: $item" >&2 ;;
                esac
            done
            ;;
    esac

    if ! $DOWNLOAD_HUMAN && ! $DOWNLOAD_GENOMAD && ! $DOWNLOAD_CHECKV && ! $DOWNLOAD_CHECKM && ! $DOWNLOAD_CHECKM2 && ! $DOWNLOAD_KAIJU && ! $DOWNLOAD_MACSYFINDER && ! $DOWNLOAD_DEFENSEFINDER && ! $DOWNLOAD_BAKTA && ! $DOWNLOAD_BAKTA_LIGHT && ! $DOWNLOAD_KOFAM && ! $DOWNLOAD_EGGNOG && ! $DOWNLOAD_DBCAN && ! $DOWNLOAD_METAEUK && ! $DOWNLOAD_KRAKEN2 && ! $DOWNLOAD_SILVA && ! $DOWNLOAD_PR2 && ! $DOWNLOAD_SILVA132 && ! $DOWNLOAD_EARTHDNA && ! $DOWNLOAD_MARFERRET; then
        echo "No databases selected. Exiting."
        exit 0
    fi
fi

# ============================================================================
# Download functions
# ============================================================================

mkdir -p "${DB_DIR}"

download_human_ref() {
    local db_path="${DB_DIR}/human_ref"
    if [ -d "${db_path}/ref" ] && [ -f "${db_path}/ref/genome/1/summary.txt" ]; then
        echo "[INFO] BBTools human reference already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading BBTools masked human reference (~4 GB)..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    # BBTools' removehuman.sh does NOT download anything — it hard-codes an
    # internal NERSC path (/global/projectb/.../hg19) and only runs on NERSC.
    # The masked reference (ribosomal + animal/plant/fungal regions masked so
    # microbial reads aren't falsely stripped) lives on Zenodo. Download it and
    # build the bbmap index ourselves, into a dedicated folder under databases/
    # (path= keeps it out of bbmap's ephemeral ./ref default, and because the
    # dir is human_ref-only nothing else re-indexes over ref/genome/1).
    local masked_fa="${db_path}/hg19_main_mask_ribo_animal_allplant_allfungus.fa.gz"
    local masked_url="https://zenodo.org/records/1208052/files/hg19_main_mask_ribo_animal_allplant_allfungus.fa.gz"
    if [ ! -s "${masked_fa}" ]; then
        echo "  Downloading masked hg19 from Zenodo (~0.9 GB)..."
        if ! wget -q --show-progress -O "${masked_fa}" "${masked_url}"; then
            echo "  wget failed, retrying with curl..."
            curl -fSL --retry 3 -o "${masked_fa}" "${masked_url}" || {
                echo "[ERROR] Could not download masked human reference from Zenodo" >&2
                rm -f "${masked_fa}"; return 1; }
        fi
    fi

    # Indexing masked hg19 is the ONLY heavy step in this script — bbmap needs
    # ~26 GB RAM (measured MaxRSS 25.6 GB). Everything else is light. Check the
    # machine's real memory ceiling (physical AND any cgroup cap — HPC login
    # nodes cap far below their physical RAM) and warn clearly before we OOM.
    local avail_gb; avail_gb="$(_avail_mem_gb)"
    local need_gb=28
    local xmx=$(( avail_gb > 34 ? 30 : avail_gb - 4 )); [ "$xmx" -lt 8 ] && xmx=8
    if [ "$avail_gb" -lt "$need_gb" ]; then
        echo "[WARNING] Building the human bbmap index needs ~26 GB RAM, but this" >&2
        echo "          machine offers only ~${avail_gb} GB. The build will very likely be" >&2
        echo "          killed. Options:" >&2
        echo "            • run --human on a machine with >=32 GB RAM, or" >&2
        echo "            • submit it as a compute job:  sbatch --mem=32G --wrap='...--human...'" >&2
        echo "          (Only this step is memory-heavy; other databases are fine here.)" >&2
        echo "          Attempting anyway with -Xmx${xmx}g — expect failure if it's too small." >&2
    fi

    # k=14 usemodulo match what BBTools' removehuman.sh uses at runtime. With the
    # default k (13) / no usemodulo, removehuman.sh doesn't find a matching index
    # and tries to REBUILD it at runtime — into a read-only bind-mounted DB, which
    # fails and deadlocks bbmap (all threads futex-wait forever). Building the
    # index in the format removehuman.sh expects avoids that entirely.
    echo "  Building bbmap index at ${db_path} (k=14 usemodulo, -Xmx${xmx}g)..."
    if ! container_run bbmap.sh -Xmx${xmx}g \
            ref="/data/db/human_ref/$(basename "${masked_fa}")" \
            path="/data/db/human_ref" k=14 usemodulo build=1 2>&1 | tail -8; then
        echo "[ERROR] bbmap indexing failed — most likely out of memory (needs ~26 GB)." >&2
        echo "        Re-run --human on a machine/allocation with >=32 GB RAM." >&2
        echo "        The downloaded reference is kept at ${masked_fa}, so the retry" >&2
        echo "        won't re-download." >&2
        return 1
    fi

    # Verify the BBTools index was built
    if ! [ -d "${db_path}/ref" ] || ! [ -f "${db_path}/ref/genome/1/summary.txt" ]; then
        echo "[ERROR] Human reference build failed — no ref/genome/1/summary.txt" >&2
        echo "  Check ${db_path} for partial files" >&2
        return 1
    fi
    echo "[SUCCESS] BBTools human reference built at ${db_path}"

    # ── Pre-cache the Bloom filter into the index (bloom.serial) ──────────────
    # removehuman.sh runs bbmap with `bloomfilter`, which builds a ~11 GB k-mer
    # Bloom filter and serializes it to ref/index/1/bloom.serial. At runtime the
    # index is bind-mounted READ-ONLY, so that write fails; bbmap's async writer
    # thread crashes on the read-only FS and bbmap's shutdown then blocks on it
    # forever — every REMOVE_HUMAN task livelocks (it maps fine, writes output,
    # then never exits). Build bloom.serial now, while the index is still
    # writable, so runtime just loads it (~6 s) instead of rebuilding+writing.
    # Uses the exact bbmap flags removehuman.sh uses so the cache is a match.
    if [ -f "${db_path}/ref/index/1/bloom.serial" ]; then
        echo "[INFO] Bloom filter already cached at ${db_path}/ref/index/1/bloom.serial"
    else
        echo "  Pre-caching Bloom filter (bloom.serial) for read-only runtime use..."
        local seed_fq="${db_path}/.bloomseed.fq"
        : > "${seed_fq}"
        for _i in $(seq 1 20); do
            printf '@seed%d/1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n@seed%d/2\nTGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' "$_i" "$_i" >> "${seed_fq}"
        done
        container_run bbmap.sh -Xmx${xmx}g \
            path="/data/db/human_ref" \
            in="/data/db/human_ref/.bloomseed.fq" \
            outu="/data/db/human_ref/.bloomtmp.fq.gz" outm=/dev/null \
            minratio=0.9 maxindel=3 bwr=0.16 bw=12 quickmatch fast minhits=2 \
            pigz unpigz zl=6 qtrim=r trimq=10 untrim idtag usemodulo \
            printunmappedcount ztd=2 kfilter=25 maxsites=1 k=14 bloomfilter 2>&1 \
            | grep -iE "Bloom|serial" | head
        rm -f "${seed_fq}" "${db_path}/.bloomtmp.fq.gz"
        if [ -f "${db_path}/ref/index/1/bloom.serial" ]; then
            echo "[SUCCESS] Bloom filter cached ($(du -h "${db_path}/ref/index/1/bloom.serial" | cut -f1)) — REMOVE_HUMAN won't rebuild at runtime"
        else
            echo "[WARNING] bloom.serial not created — REMOVE_HUMAN may hang on a read-only index at runtime" >&2
        fi
    fi

    # Also download GRCh38 FASTA for minimap2 (nanopore pipeline).
    # minimap2 will auto-index from the FASTA on first use.
    local human_fa="${db_path}/GRCh38_noalt_as.fa.gz"
    if [ -f "${human_fa}" ]; then
        echo "[INFO] Human FASTA already exists at ${human_fa}"
    else
        echo "  Downloading GRCh38 no-alt FASTA for minimap2 (~900 MB)..."
        local fasta_url="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
        if wget -q --show-progress -O "${human_fa}" "${fasta_url}" 2>&1; then
            echo "[SUCCESS] Human FASTA downloaded to ${human_fa}"
        else
            echo "[WARNING] Could not download GRCh38 FASTA — nanopore human removal unavailable" >&2
            rm -f "${human_fa}"
        fi
    fi

    echo "  illumina_assembly: --human_ref ${db_path}"
    echo "  nanopore_assembly: --human_ref ${human_fa}"
}

download_genomad() {
    local db_path="${DB_DIR}/genomad_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/genomad_db" ]; then
        echo "[INFO] geNomad database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading geNomad database (~3.5 GB)..."
    echo "  Destination: ${db_path}"

    if $USE_CONTAINER; then
        container_run genomad download-database /data/db || return 1
    else
        local genomad_bin="${ENV_DIR}/dana-mag-quality/bin/genomad"
        if [ ! -x "${genomad_bin}" ]; then
            echo "[ERROR] geNomad not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "${genomad_bin}" download-database "${DB_DIR}" || return 1
    fi
    echo "[SUCCESS] geNomad database downloaded to ${db_path}"
    echo "  Use with: --genomad_db ${db_path}"
}

download_checkv() {
    local db_path="${DB_DIR}/checkv_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/README.txt" ]; then
        echo "[INFO] CheckV database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading CheckV database (~1.4 GB)..."
    echo "  Destination: ${db_path}"

    if $USE_CONTAINER; then
        container_run checkv download_database /data/db/checkv_db || return 1
    else
        local checkv_bin="${ENV_DIR}/dana-mag-quality/bin/checkv"
        if [ ! -x "${checkv_bin}" ]; then
            echo "[ERROR] CheckV not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "${checkv_bin}" download_database "${db_path}" || return 1
    fi
    # CheckV may download to a versioned subdirectory (checkv-db-v*)
    # If so, move contents up to the expected path
    local downloaded_dir
    downloaded_dir=$(ls -d "${db_path}"/checkv-db-v* 2>/dev/null | head -1)
    if [ -n "${downloaded_dir}" ] && [ -d "${downloaded_dir}" ]; then
        mv "${downloaded_dir}"/* "${db_path}"/
        rmdir "${downloaded_dir}"
    fi
    echo "[SUCCESS] CheckV database downloaded to ${db_path}"
    echo "  Use with: --checkv_db ${db_path}"
}

download_checkm() {
    local db_path="${DB_DIR}/checkm_data"
    if [ -d "${db_path}" ] && [ -f "${db_path}/genome_tree/genome_tree.derep.txt" ] \
            && [ -s "${db_path}/genome_tree/genome_tree.derep.txt" ]; then
        echo "[INFO] CheckM v1 data already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading CheckM v1 reference data (~280 MB)..."
    echo "  Needed by COMEBin (transitive dependency on checkm-genome)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    local url="https://zenodo.org/record/7401545/files/checkm_data_2015_01_16.tar.gz"
    local tarball="${db_path}/checkm_data_2015_01_16.tar.gz"
    local expected_sha="971ec469348bd6c3d9eb96142f567f12443310fa06c1892643940f35f86ac92c"

    wget -q --show-progress -O "${tarball}" "${url}"

    # Verify checksum
    local actual_sha
    actual_sha=$(sha256sum "${tarball}" | cut -d' ' -f1)
    if [ "${actual_sha}" != "${expected_sha}" ]; then
        echo "[ERROR] SHA256 mismatch for ${tarball}" >&2
        echo "  Expected: ${expected_sha}" >&2
        echo "  Got:      ${actual_sha}" >&2
        rm -f "${tarball}"
        return 1
    fi

    tar -xzf "${tarball}" -C "${db_path}"
    rm -f "${tarball}"

    # Point each env that has checkm-genome to the shared data directory
    for env_name in dana-mag-binning dana-mag-derep; do
        local env_path="${ENV_DIR}/${env_name}"
        local checkm_bin="${env_path}/bin/checkm"
        if [ -x "${checkm_bin}" ]; then
            echo "  Setting checkm data root for ${env_name}..."
            "${checkm_bin}" data setRoot "${db_path}" || true
        fi
    done

    echo "[SUCCESS] CheckM v1 data downloaded to ${db_path}"
    echo "  Use with: --checkm_data ${db_path}"
}

download_checkm2() {
    local db_path="${DB_DIR}/checkm2_db"
    if [ -d "${db_path}" ] && find -L "${db_path}" -maxdepth 2 -name '*.dmnd' 2>/dev/null | grep -q .; then
        echo "[INFO] CheckM2 database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading CheckM2 database (~3.5 GB)..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        container_run checkm2 database --download --path /data/db/checkm2_db || return 1
    else
        local checkm2_bin="${ENV_DIR}/dana-mag-quality/bin/checkm2"
        if [ ! -x "${checkm2_bin}" ]; then
            echo "[ERROR] CheckM2 not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "${checkm2_bin}" database --download --path "${db_path}" || return 1
    fi
    # Create a stable top-level symlink to the DIAMOND db file
    # (Binette and other tools need the .dmnd path, not the directory)
    local dmnd_file
    dmnd_file=$(find -L "${db_path}" -maxdepth 2 -name '*.dmnd' -type f | head -1)
    if [ -n "${dmnd_file}" ]; then
        ln -sf "$(realpath --relative-to="${db_path}" "${dmnd_file}")" "${db_path}/checkm2.dmnd"
    fi

    echo "[SUCCESS] CheckM2 database downloaded to ${db_path}"
    echo "  Use with: --checkm2_db ${db_path}"
}

download_kaiju() {
    local db_path="${DB_DIR}/kaiju_db"
    if [ -d "${db_path}" ] && find -L "${db_path}" -maxdepth 2 -name '*.fmi' 2>/dev/null | grep -q .; then
        echo "[INFO] Kaiju database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading Kaiju pre-built RefSeq database..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    # Download pre-built index from kaiju server (NOT kaiju-makedb which rebuilds from GenBank)
    local base_url="https://kaiju-idx.s3.eu-central-1.amazonaws.com/2024"
    local tarball="kaiju_db_refseq_ref_2024-08-14.tgz"
    if [ ! -f "${db_path}/${tarball}" ]; then
        echo "  Downloading pre-built index: ${tarball}"
        wget -c -q --show-progress -O "${db_path}/${tarball}" \
            "${base_url}/${tarball}" || return 1
    fi

    echo "[INFO] Extracting ${tarball}..."
    tar xzf "${db_path}/${tarball}" -C "${db_path}" || return 1
    rm -f "${db_path}/${tarball}"

    echo "[SUCCESS] Kaiju database downloaded to ${db_path}"
    echo "  Use with: --kaiju_db ${db_path}"
}

# MacSyFinder 2.1.4 reads only model definitions in grammar vers="2.0", and
# defense-finder (every 2.x and 3.0.0) pins macsyfinder 2.1.4.* in the shared
# dana-mag-genomic env. TXSScan from 1.1.4 and CONJScan from 2.0.2 are written in
# grammar 2.1, which 2.1.4 rejects ("has not the right version"), so pin the
# last 2.0-grammar releases.
MACSYFINDER_MODELS=(TXSScan==1.1.3 CONJScan==2.0.1)

download_macsyfinder() {
    local db_path="${DB_DIR}/macsyfinder_models"
    if [ -d "${db_path}/TXSScan" ] && [ -d "${db_path}/CONJScan" ]; then
        if grep -rqs 'vers="2\.[1-9]' "${db_path}/TXSScan/definitions" "${db_path}/CONJScan/definitions"; then
            echo "[INFO] MacSyFinder models at ${db_path} use a definition grammar MacSyFinder 2.1.4 cannot read;"
            echo "  replacing them with ${MACSYFINDER_MODELS[*]}"
            rm -rf "${db_path}/TXSScan" "${db_path}/CONJScan"
        else
            echo "[INFO] MacSyFinder models already exist at ${db_path}"
            echo "  Delete ${db_path} and re-run to force re-download."
            return 0
        fi
    fi

    echo ""
    echo "[INFO] Downloading MacSyFinder models (~50 MB)..."
    echo "  Models: ${MACSYFINDER_MODELS[*]} (secretion systems, conjugation systems)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    local model
    if $USE_CONTAINER; then
        for model in "${MACSYFINDER_MODELS[@]}"; do
            container_run macsydata install --target /data/db/macsyfinder_models "${model}" || return 1
        done
    else
        local macsydata_bin="${ENV_DIR}/dana-mag-genomic/bin/macsydata"
        if [ ! -x "${macsydata_bin}" ]; then
            echo "[ERROR] MacSyFinder not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        for model in "${MACSYFINDER_MODELS[@]}"; do
            "${macsydata_bin}" install --target "${db_path}" "${model}" || return 1
        done
    fi
    echo "[SUCCESS] MacSyFinder models downloaded to ${db_path}"
    echo "  Use with: --macsyfinder_models ${db_path}"
}

download_defensefinder() {
    local db_path="${DB_DIR}/defensefinder_models"
    if [ -d "${db_path}/defense-finder-models" ] && [ -d "${db_path}/CasFinder" ]; then
        echo "[INFO] DefenseFinder models already exist at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading DefenseFinder models (~100 MB)..."
    echo "  Models: ~280 anti-phage defense system HMM profiles"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        container_run defense-finder update --models-dir /data/db/defensefinder_models || return 1
        # Workaround: CasFinder 3.1.1 model version incompatibility
        local cf_ver
        cf_ver=$(cat "${db_path}/CasFinder/metadata.yml" 2>/dev/null | grep -oP 'vers: \K.*' | head -1)
        if [ "${cf_ver}" = "3.1.1" ]; then
            echo "  Downgrading CasFinder 3.1.1 → 3.1.0 (model version compatibility fix)"
            rm -rf "${db_path}/CasFinder"
            container_run msf_data install --target /data/db/defensefinder_models CasFinder==3.1.0 || return 1
        fi
    else
        local df_bin="${ENV_DIR}/dana-mag-genomic/bin/defense-finder"
        if [ ! -x "${df_bin}" ]; then
            echo "[ERROR] DefenseFinder not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "${df_bin}" update --models-dir "${db_path}"
        # Workaround: CasFinder 3.1.1 has model definition version 2.1 which is
        # incompatible with macsyfinder 2.1.4 bundled with defense-finder 2.0.1
        # (https://github.com/mdmparis/defense-finder/issues/91)
        # Downgrade to 3.1.0 which uses compatible model definition version 2.0
        local msf_data_bin="${ENV_DIR}/dana-mag-genomic/bin/macsydata"
        if [ -x "${msf_data_bin}" ]; then
            local cf_ver
            cf_ver=$(cat "${db_path}/CasFinder/metadata.yml" 2>/dev/null | grep -oP 'vers: \K.*' | head -1)
            if [ "${cf_ver}" = "3.1.1" ]; then
                echo "  Downgrading CasFinder 3.1.1 → 3.1.0 (model version compatibility fix)"
                rm -rf "${db_path}/CasFinder"
                "${msf_data_bin}" install --target "${db_path}" CasFinder==3.1.0
            fi
        fi
    fi
    echo "[SUCCESS] DefenseFinder models downloaded to ${db_path}"
    echo "  Use with: --defensefinder_models ${db_path}"
}

download_bakta() {
    local db_path="${DB_DIR}/bakta"
    if [ -d "${db_path}/db" ] && [ -f "${db_path}/db/version.json" ]; then
        echo "[INFO] Bakta full database already exists at ${db_path}/db"
        echo "  Delete ${db_path}/db and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading Bakta full database (~37 GB)..."
    echo "  Destination: ${db_path}/db"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        container_run bakta_db download --output /data/db/bakta --type full || return 1
    else
        local bakta_env="${ENV_DIR}/dana-mag-annotate"
        if [ ! -x "${bakta_env}/bin/bakta_db" ]; then
            echo "[ERROR] Bakta not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        # bakta_db requires AMRFinderPlus on PATH, so run inside the full conda env
        ${CONDA_CMD} run -p "${bakta_env}" bakta_db download --output "${db_path}" --type full || return 1
    fi
    echo "[SUCCESS] Bakta full database downloaded to ${db_path}/db"
    echo "  Use with: --bakta_db ${db_path}/db"
}

download_bakta_light() {
    local db_path="${DB_DIR}/bakta"
    if [ -d "${db_path}/db-light" ] && [ -f "${db_path}/db-light/version.json" ]; then
        echo "[INFO] Bakta light database already exists at ${db_path}/db-light"
        echo "  Delete ${db_path}/db-light and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading Bakta light database (~1.4 GB)..."
    echo "  Destination: ${db_path}/db-light"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        container_run bakta_db download --output /data/db/bakta --type light || return 1
    else
        local bakta_env="${ENV_DIR}/dana-mag-annotate"
        if [ ! -x "${bakta_env}/bin/bakta_db" ]; then
            echo "[ERROR] Bakta not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        # bakta_db requires AMRFinderPlus on PATH, so run inside the full conda env
        ${CONDA_CMD} run -p "${bakta_env}" bakta_db download --output "${db_path}" --type light || return 1
    fi
    echo "[SUCCESS] Bakta light database downloaded to ${db_path}/db-light"
    echo "  Use with: --bakta_light_db ${db_path}/db-light   (mag_analysis)"
    echo "            --bakta_db ${db_path}/db-light         (nanopore_live)"
}

# NCBI PGAP HMMs (https://ftp.ncbi.nlm.nih.gov/hmm/current/): the maintained
# TIGRFAMs (accessions TIGR*, source JCVI) plus NCBIfam and PRK models, each
# with its own cutoffs, searched at the noise cutoff. Written as one --protein_db_dir entry,
# <db_dir>/protein_dbs/PGAP/. Model names are not unique across the
# collection, so each model is renamed to its accession, and PGAP.genes.tsv is
# keyed by accession.
download_pgap() {
    local db_path="${DB_DIR}/protein_dbs/PGAP"
    local url="https://ftp.ncbi.nlm.nih.gov/hmm/current"
    if [ -s "${db_path}/PGAP.hmm" ] && [ -s "${db_path}/PGAP.genes.tsv" ]; then
        echo "[INFO] PGAP HMMs already exist at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading NCBI PGAP HMMs (~2.7 GB)..."
    echo "  Destination: ${db_path}"
    mkdir -p "${db_path}"

    wget -q -O "${db_path}/RELEASE_NOTES.txt" "${url}/RELEASE_NOTES.txt"
    wget -q -O "${db_path}/hmm_PGAP.tsv" "${url}/hmm_PGAP.tsv"
    wget -q -O "${db_path}/hmm_PGAP.LIB" "${url}/hmm_PGAP.LIB"

    # NAME precedes ACC in each model: hold NAME, then write the accession in its place.
    # A few models lack a noise cutoff (NC), which makes hmmsearch --cut_nc fail;
    # give those their gathering cutoff (GA) as NC, before the STATS lines.
    awk '/^NAME / { held = 1; ga = ""; nc = 0; next }
         /^ACC /  { if (held) print "NAME  " $2; held = 0 }
         /^GA /   { ga = $0; sub(/^GA/, "NC", ga) }
         /^NC /   { nc = 1 }
         /^STATS / { if (!nc && ga != "") print ga; nc = 1 }
         { print }' "${db_path}/hmm_PGAP.LIB" > "${db_path}/PGAP.hmm.tmp"
    local n_lib n_out
    n_lib=$(grep -c '^NAME ' "${db_path}/hmm_PGAP.LIB")
    n_out=$(grep -c '^NAME ' "${db_path}/PGAP.hmm.tmp")
    if [ "$n_lib" != "$n_out" ]; then
        echo "[ERROR] PGAP: ${n_lib} models in hmm_PGAP.LIB but ${n_out} renamed; a model lacks ACC" >&2
        return 1
    fi
    mv "${db_path}/PGAP.hmm.tmp" "${db_path}/PGAP.hmm"

    # Catalogue for protein_db_search.sh: target gene category pathway subpathway description.
    # gene = gene symbol, else the product name (most models have no symbol);
    # category = model source (TIGRFAM / NCBIfam / PRK), pathway = family type.
    awk -F'\t' -v OFS='\t' '
        NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i
                  print "target", "gene", "category", "pathway", "subpathway", "description"; next }
        { src = $c["source"]
          cat = (src == "JCVI") ? "TIGRFAM" : (src == "NCBIFAM") ? "NCBIfam" : (src ~ /PRK/) ? "PRK" : src
          gene = ($c["gene_symbol"] != "") ? $c["gene_symbol"] : $c["product_name"]
          print $c["#ncbi_accession"], gene, cat, $c["family_type"], $c["ec_numbers"], $c["product_name"] }
    ' "${db_path}/hmm_PGAP.tsv" > "${db_path}/PGAP.genes.tsv"

    # Noise cutoff: the trusted cutoffs NCBI annotates genomes with are often too
    # strict for metagenome proteins.
    printf '# PGAP noise cutoff (NC; models without one use GA)\nnc\n' > "${db_path}/PGAP.opts"
    {
        echo "NCBI PGAP HMMs, ${url}/"
        grep -m1 'Release number' "${db_path}/RELEASE_NOTES.txt" | sed 's/^ *//'
        echo "Downloaded $(date +%F); ${n_out} models; NAME set to ACC (accession)."
        echo "TIGRFAMs: accessions TIGR*, source JCVI (https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/tigrfams/)."
    } > "${db_path}/source.txt"
    rm -f "${db_path}/hmm_PGAP.LIB"

    echo "[SUCCESS] PGAP HMMs (${n_out} models) downloaded to ${db_path}"
    echo "  Use with: --protein_db_dir ${DB_DIR}/protein_dbs"
}

# CATH FunFam HMMs (v4.3.0, 2020, the last release with them): functional
# families within CATH superfamilies, searched at E <= 1e-3 and resolved to the
# best non-overlapping FunFam per domain with cath-resolve-hits. Written
# as <db_dir>/protein_dbs/CATH-FunFam/. Names are <superfamily>-FF-<n>, so
# --funfam-superfamilies (comma-separated codes, or code prefixes such as
# 3.40.50) keeps only those superfamilies: the full library is ~11x PGAP, too
# slow for a co-assembly's proteins.
download_funfam() {
    local db_path="${DB_DIR}/protein_dbs/CATH-FunFam"
    local url="ftp://orengoftp.biochem.ucl.ac.uk/cath/releases/all-releases/v4_3_0"
    if [ -s "${db_path}/CATH-FunFam.hmm" ] && [ -s "${db_path}/CATH-FunFam.genes.tsv" ]; then
        echo "[INFO] CATH FunFam HMMs already exist at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download (or to change --funfam-superfamilies)."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading CATH FunFam HMMs v4.3.0 (~1.4 GB)..."
    echo "  Destination: ${db_path}"
    [ -z "$FUNFAM_SUPERFAMILIES" ] || echo "  Superfamilies: ${FUNFAM_SUPERFAMILIES}"
    mkdir -p "${db_path}"

    wget -q -O "${db_path}/funfam-hmm3-v4_3_0.lib.gz" "${url}/sequence-data/funfam-hmm3-v4_3_0.lib.gz"
    wget -q -O "${db_path}/cath-names-v4_3_0.txt" "${url}/cath-classification-data/cath-names-v4_3_0.txt"

    # Keep whole models (records end at "//") whose superfamily matches the list.
    gzip -dc "${db_path}/funfam-hmm3-v4_3_0.lib.gz" | awk -v keep="$FUNFAM_SUPERFAMILIES" '
        BEGIN { n = split(keep, k, ",") }
        function wanted(sf,   i) {
            if (n == 0) return 1
            for (i = 1; i <= n; i++) if (sf == k[i] || index(sf, k[i] ".") == 1) return 1
            return 0
        }
        { rec = rec $0 "\n" }
        /^NAME / { split($2, a, "-FF-"); ok = wanted(a[1]) }
        /^\/\// { if (ok) printf "%s", rec; rec = ""; ok = 0 }
    ' > "${db_path}/CATH-FunFam.hmm"
    local n_out
    n_out=$(grep -c '^NAME ' "${db_path}/CATH-FunFam.hmm" || true)
    if [ "${n_out:-0}" -eq 0 ]; then
        echo "[ERROR] CATH FunFam: no models kept (--funfam-superfamilies '${FUNFAM_SUPERFAMILIES}')" >&2
        return 1
    fi

    # Catalogue: category = CATH class, pathway = superfamily code,
    # subpathway = superfamily name (where CATH names one).
    awk -v OFS='\t' '
        FNR == NR { if ($1 !~ /^#/ && $1 != "") { nm = $0; sub(/^[^:]*:/, "", nm); name[$1] = nm }; next }
        FNR == 1 { print "target", "gene", "category", "pathway", "subpathway", "description" }
        /^NAME / { split($2, a, "-FF-"); split(a[1], c, ".")
                   print $2, "", name[c[1]], a[1], name[a[1]], "" }
    ' "${db_path}/cath-names-v4_3_0.txt" "${db_path}/CATH-FunFam.hmm" > "${db_path}/CATH-FunFam.genes.tsv"

    # FunFam models have only trusted cutoffs (TC), which are often too strict for
    # metagenome proteins. Search at E <= 1e-3 instead and let cath-resolve-hits
    # keep each protein's best non-overlapping FunFam per domain; unresolved, a
    # protein matches dozens of related FunFams.
    printf '# E-value cutoff, then cath-resolve-hits per protein\n1e-3 resolve\n' > "${db_path}/CATH-FunFam.opts"
    {
        echo "CATH FunFam HMMs v4.3.0, ${url}/sequence-data/funfam-hmm3-v4_3_0.lib.gz"
        echo "Downloaded $(date +%F); ${n_out} models; superfamilies: ${FUNFAM_SUPERFAMILIES:-all}."
        echo "Searched at E <= 1e-3; cath-resolve-hits keeps each protein's best"
        echo "non-overlapping FunFam per domain (CATH-FunFam.opts: 1e-3 resolve)."
    } > "${db_path}/source.txt"
    rm -f "${db_path}/funfam-hmm3-v4_3_0.lib.gz"

    echo "[SUCCESS] CATH FunFam HMMs (${n_out} models) downloaded to ${db_path}"
    echo "  Use with: --protein_db_dir ${DB_DIR}/protein_dbs"
}

# Open references for MetaCyc pathways (mag_analysis --metacyc_refs): Rhea, KEGG ko->reaction,
# GTDB r226 -> NCBI taxids, and a DIAMOND database of Rhea-annotated UniProtKB proteins (Swiss-Prot
# plus one per UniRef90 cluster). Built by mag_analysis/bin/metacyc_scorer.py build-refs:
# downloads UniProt idmapping (7 GB) and streams TrEMBL (~40 GB) through a filter, so expect
# ~1 h, ~15 GB scratch at peak and ~5.5 GB kept. Rebuild per UniProt/Rhea release.
download_metacyc_refs() {
    local db_path="${DB_DIR}/metacyc_refs"
    if [ -s "${db_path}/seqref/seqref.dmnd" ] && [ -s "${db_path}/VERSION.json" ]; then
        echo "[INFO] MetaCyc open references already exist at ${db_path}"
        echo "  Delete ${db_path} and re-run to rebuild (e.g. for a new UniProt release)."
        return 0
    fi
    echo ""
    echo "[INFO] Building MetaCyc open references (~1 h, ~5.5 GB kept)..."
    echo "  Destination: ${db_path}"
    local threads; threads=$(nproc 2>/dev/null || echo 4); [ "$threads" -gt 16 ] && threads=16
    [ -n "$METACYC_THREADS" ] && threads=$METACYC_THREADS
    if $USE_CONTAINER; then
        container_run sh -c "export PATH=/opt/conda/envs/dana-mag-annotate/bin:\$PATH; \
            python3 /pipeline/bin/metacyc_scorer.py build-refs --refs /data/db/metacyc_refs --threads ${threads}" || return 1
    else
        local env_bin="${ENV_DIR}/dana-mag-annotate/bin"
        if [ ! -x "${env_bin}/diamond" ]; then
            echo "[ERROR] diamond not found in ${env_bin}. Run mag_analysis/install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        PATH="${env_bin}:${PATH}" python3 "${SCRIPT_DIR}/mag_analysis/bin/metacyc_scorer.py" build-refs \
            --refs "${db_path}" --threads "${threads}" || return 1
    fi
    echo "[SUCCESS] MetaCyc open references built in ${db_path}"
    echo "  Use with: --metacyc_refs ${db_path}"
}

# Licensed MetaCyc (mag_analysis --metacyc_db), from whatever the user has: a BioCyc flat-file
# tarball or directory, a Pathway Tools Linux installer (installed unattended as the calling
# user into a scratch dir, flat files exported, install deleted), or a Pathway Tools .sif.
# Never part of --all and never put into images or the repo: SRI licenses it per user/site.
install_metacyc() {
    local src="$1" db_path="${DB_DIR}/metacyc" mode
    if [ -s "${db_path}/pathways.dat" ] && [ -s "${db_path}/VERSION.json" ]; then
        echo "[INFO] MetaCyc already installed at ${db_path}: $(grep -o '"release": "[^"]*"' "${db_path}/VERSION.json")"
        echo "  Delete ${db_path} and re-run to replace it."
        return 0
    fi
    [ -e "$src" ] || { echo "[ERROR] --metacyc: ${src} does not exist" >&2; return 1; }
    if [ -d "$src" ] || tar -tf "$src" >/dev/null 2>&1; then mode=--flatfiles
    elif [[ "$src" == *.sif ]]; then mode=--sif
    elif head -c 4 "$src" | grep -q 'ELF'; then mode=--installer
    else echo "[ERROR] --metacyc: ${src} is not a flat-file tarball/dir, a .sif or a Pathway Tools installer" >&2; return 1
    fi
    echo ""
    echo "[INFO] Installing MetaCyc (${mode#--}) from ${src}"
    echo "  Destination: ${db_path} (owner-only; licensed data, do not share)"
    local runtime_args=()
    [ -n "$METACYC_RUNTIME" ] && runtime_args=(--runtime "$METACYC_RUNTIME")
    python3 "${SCRIPT_DIR}/mag_analysis/bin/metacyc_scorer.py" setup --db-dir "${DB_DIR}" "$mode" "$src" \
        "${runtime_args[@]}" || return 1
    echo "[SUCCESS] MetaCyc installed in ${db_path}"
    echo "  Use with: --metacyc_db ${db_path}"
}

download_kofam() {
    local db_path="${DB_DIR}/kofam_db"
    if [ -d "${db_path}/profiles" ] && [ -f "${db_path}/ko_list" ]; then
        echo "[INFO] KOfam database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading KOfam profiles (~4 GB)..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    # Download ko_list (adaptive score thresholds)
    wget -q -O "${db_path}/ko_list.gz" "ftp://ftp.genome.jp/pub/db/kofam/ko_list.gz"
    gunzip -f "${db_path}/ko_list.gz"

    # Download HMM profiles
    wget -q -O "${db_path}/profiles.tar.gz" "ftp://ftp.genome.jp/pub/db/kofam/profiles.tar.gz"
    tar -xzf "${db_path}/profiles.tar.gz" -C "${db_path}"
    rm -f "${db_path}/profiles.tar.gz"

    echo "[SUCCESS] KOfam database downloaded to ${db_path}"
    echo "  Use with: --kofam_db ${db_path}"
}

download_eggnog() {
    local db_path="${DB_DIR}/eggnog_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/eggnog.db" ]; then
        echo "[INFO] eggNOG database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading eggNOG-mapper database (~12 GB)..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        # Workaround: eggnog-mapper <=2.1.13 has broken download URLs
        # (eggnogdb.embl.de returns 404; eggnog5.embl.de is the working host)
        # Must patch all files — URL is in common.py, db_sqlite.py, and the download script
        container_run sh -c "find /opt/conda/envs/dana-mag-annotate -name '*.py' -exec grep -l 'eggnogdb.embl.de' {} \; | xargs sed -i 's|eggnogdb.embl.de|eggnog5.embl.de|g'; download_eggnog_data.py --data_dir /data/db/eggnog_db -y" || return 1
    else
        local emapper_bin="${ENV_DIR}/dana-mag-annotate/bin/download_eggnog_data.py"
        if [ ! -x "${emapper_bin}" ]; then
            echo "[ERROR] eggNOG-mapper not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        # Workaround: eggnog-mapper <=2.1.13 has broken download URLs
        # (eggnogdb.embl.de returns 404; eggnog5.embl.de is the working host)
        # https://github.com/eggnogdb/eggnog-mapper/issues/571
        sed -i "s|eggnogdb.embl.de|eggnog5.embl.de|g" "${emapper_bin}"
        "${emapper_bin}" --data_dir "${db_path}" -y || return 1
    fi
    echo "[SUCCESS] eggNOG database downloaded to ${db_path}"
    echo "  Use with: --eggnog_db ${db_path}"
}

download_dbcan() {
    local db_path="${DB_DIR}/dbcan_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/dbCAN.hmm" ] && [ -f "${db_path}/dbCAN.hmm.h3i" ]; then
        echo "[INFO] dbCAN database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading dbCAN databases (~5 GB)..."
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    if $USE_CONTAINER; then
        # Use AWS S3 mirror — bcb.unl.edu has persistent SSL cert issues
        container_run run_dbcan database --db_dir /data/db/dbcan_db --aws_s3 || return 1
        # Press HMM databases for HMMER (required before first run_dbcan use)
        echo "[INFO] Pressing HMM databases with hmmpress..."
        for hmm_name in dbCAN.hmm dbCAN-sub.hmm STP.hmm TF.hmm; do
            if [ -f "${db_path}/${hmm_name}" ] && [ ! -f "${db_path}/${hmm_name}.h3i" ]; then
                echo "  Pressing ${hmm_name}..."
                container_run /opt/conda/envs/dana-mag-genomic/bin/hmmpress "/data/db/dbcan_db/${hmm_name}" || return 1
            fi
        done
    else
        local run_dbcan="${ENV_DIR}/dana-mag-genomic/bin/run_dbcan"
        local hmmpress="${ENV_DIR}/dana-mag-genomic/bin/hmmpress"
        if [ ! -x "${run_dbcan}" ]; then
            echo "[ERROR] dbCAN not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        # Use AWS S3 mirror — bcb.unl.edu has persistent SSL cert issues
        # (https://github.com/bcb-unl/run_dbcan/issues/53)
        "${run_dbcan}" database --db_dir "${db_path}" --aws_s3 || return 1
        # Press HMM databases for HMMER (required before first run_dbcan use)
        echo "[INFO] Pressing HMM databases with hmmpress..."
        for hmm in "${db_path}"/dbCAN.hmm "${db_path}"/dbCAN-sub.hmm "${db_path}"/STP.hmm "${db_path}"/TF.hmm; do
            if [ -f "${hmm}" ] && [ ! -f "${hmm}.h3i" ]; then
                echo "  Pressing $(basename "${hmm}")..."
                "${hmmpress}" "${hmm}" || return 1
            fi
        done
    fi

    echo "[SUCCESS] dbCAN database downloaded to ${db_path}"
    echo "  Use with: --dbcan_db ${db_path}"
}

download_metaeuk() {
    local db_path="${DB_DIR}/metaeuk_db"
    if [ -f "${db_path}/metaeuk_db" ] && [ -f "${db_path}/metaeuk_db.dbtype" ]; then
        echo "[INFO] MetaEuk database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading MetaEuk OrthoDB v11 Eukaryota database (~8.5 GB compressed)..."
    echo "  Source: bioinf.uni-greifswald.de (OrthoDB v11, ~2,000 eukaryotic genomes)"
    echo "  Destination: ${db_path}"
    echo ""
    echo "  Note: OrthoDB v11 is used instead of v12 (~23 GB) because v12 decompresses"
    echo "  to ~70-80 GB and exceeds 64 GB RAM even with --split-memory-limit."
    echo "  For systems with >128 GB RAM, download v12 manually from:"
    echo "  https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Eukaryota.fa.gz"

    mkdir -p "${db_path}"

    # Download OrthoDB v11 Eukaryota protein FASTA (~2,000 eukaryotic genomes)
    local fasta_gz="${db_path}/Eukaryota.fa.gz"
    local fasta="${db_path}/Eukaryota.fa"
    if [ ! -f "${fasta}" ]; then
        echo "[INFO] Downloading Eukaryota.fa.gz..."
        wget -q --show-progress -O "${fasta_gz}" \
            "https://bioinf.uni-greifswald.de/bioinf/partitioned_odb11/Eukaryota.fa.gz"
        echo "[INFO] Decompressing..."
        gunzip -f "${fasta_gz}"
    else
        echo "[INFO] FASTA already downloaded: ${fasta}"
    fi

    # Convert to MMseqs2 database format
    echo "[INFO] Creating MMseqs2 database (metaeuk createdb)..."
    if $USE_CONTAINER; then
        container_run metaeuk createdb /data/db/metaeuk_db/Eukaryota.fa /data/db/metaeuk_db/metaeuk_db || return 1
    else
        local metaeuk_bin="${ENV_DIR}/dana-mag-classify/bin/metaeuk"
        if [ ! -x "${metaeuk_bin}" ]; then
            echo "[ERROR] MetaEuk not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "${metaeuk_bin}" createdb "${fasta}" "${db_path}/metaeuk_db" || return 1
    fi

    echo "[SUCCESS] MetaEuk database created at ${db_path}/metaeuk_db"
    echo "  Use with: --metaeuk_db ${db_path}/metaeuk_db"
}

download_kraken2() {
    local db_path="${DB_DIR}/kraken2_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/hash.k2d" ]; then
        echo "[INFO] Kraken2 database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading Kraken2 PlusPFP-8 database (~8 GB)..."
    echo "  Source: genome-idx S3 index (bacteria, archaea, viruses, fungi, protozoa, UniVec_Core)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    local url="https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_08gb_20240605.tar.gz"
    local tarball="${db_path}/k2_pluspfp_08gb.tar.gz"

    wget -q --show-progress -O "${tarball}" "${url}"
    tar -xzf "${tarball}" -C "${db_path}"
    rm -f "${tarball}"

    echo "[SUCCESS] Kraken2 database downloaded to ${db_path}"
    echo "  Use with: --kraken2_db ${db_path}"
}

download_silva() {
    local db_path="${DB_DIR}/silva_db"
    local ssu_fasta="${db_path}/SILVA_138.2_SSURef_NR99.fasta"
    local lsu_fasta="${db_path}/SILVA_138.2_LSURef_NR99.fasta"

    if [ -f "${ssu_fasta}" ] && [ -f "${lsu_fasta}" ]; then
        echo "[INFO] SILVA databases already exist at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading SILVA 138.2 SSU + LSU NR99 databases (~900 MB)..."
    echo "  Source: arb-silva.de (SILVA 138.2, non-redundant 99% identity)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    # Download SSU NR99 (~600 MB compressed)
    if [ ! -f "${ssu_fasta}" ]; then
        local ssu_gz="${db_path}/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"
        echo "[INFO] Downloading SILVA SSU NR99..."
        wget -q --show-progress -O "${ssu_gz}" \
            "https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"
        echo "[INFO] Decompressing and converting U→T for vsearch compatibility..."
        gunzip -c "${ssu_gz}" | sed '/^[^>]/s/U/T/g' > "${ssu_fasta}"
        rm -f "${ssu_gz}"
        echo "[INFO] SSU NR99 ready: ${ssu_fasta}"
    fi

    # Download LSU NR99 (~300 MB compressed)
    if [ ! -f "${lsu_fasta}" ]; then
        local lsu_gz="${db_path}/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz"
        echo "[INFO] Downloading SILVA LSU NR99..."
        wget -q --show-progress -O "${lsu_gz}" \
            "https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/Exports/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz"
        echo "[INFO] Decompressing and converting U→T for vsearch compatibility..."
        gunzip -c "${lsu_gz}" | sed '/^[^>]/s/U/T/g' > "${lsu_fasta}"
        rm -f "${lsu_gz}"
        echo "[INFO] LSU NR99 ready: ${lsu_fasta}"
    fi

    sync_amplicon_registry

    echo "[SUCCESS] SILVA databases downloaded to ${db_path}"
    echo "  Use with: --silva_ssu_db ${ssu_fasta}   (mag_analysis)"
    echo "            --silva_lsu_db ${lsu_fasta}   (mag_analysis)"
    echo "            --ref_databases \"silva:${ssu_fasta}:${SILVA_RANKS}\"   (illumina_amplicon)"
}

# Ranks are a property of the release, not the database: PR2 5.x inserted
# Subdivision, so a 4.x list shifts every rank below Division up one and a class
# is reported as a division. They are recorded next to the file they describe.
PR2_VERSION="5.1.1"
# SILVA 132 predates the 2021 ICNP renaming, so it still says Proteobacteria,
# Firmicutes and Bacteroidetes where 138.2 says Pseudomonadota, Bacillota and
# Bacteroidota. Kept alongside rather than instead: comparing against published
# work that used it needs the names that work used.
SILVA132_RANKS="Domain,Phylum,Class,Order,Family,Genus"
PR2_RANKS="Domain,Supergroup,Division,Subdivision,Class,Order,Family,Genus,Species"
SILVA_RANKS="Domain,Phylum,Class,Order,Family,Genus"

# Registry of the amplicon references on this host, ${DB_DIR}/amplicon_taxonomy.tsv.
# illumina_amplicon does not read the file itself: it takes the same rows as
# --ref_databases "name:path:ranks;...", and the ready-made value is printed
# after each sync. Order is precedence: the first row is the primary, and
# renormalisation, the groups and the ASV-level labels come from it. Rows are
# only ever added, never reordered or removed, so an operator who has arranged
# this file keeps their arrangement.
sync_amplicon_registry() {
    local reg="${DB_DIR}/amplicon_taxonomy.tsv"
    local silva_ssu="${DB_DIR}/silva_db/SILVA_138.2_SSURef_NR99.fasta"
    local pr2_fasta="${DB_DIR}/pr2_db/pr2_version_${PR2_VERSION}_SSU_dada2.fasta"
    local silva132="${DB_DIR}/silva_db/silva_nr_v132_train_set.fa"

    if [ ! -f "${reg}" ]; then
        {
            echo "# Taxonomy references this cluster provides, read at run time by the"
            echo "# amplicon job. Tab-separated: name, path (absolute or relative to this"
            echo "# directory), and the rank names the reference uses."
            echo "#"
            echo "# Order is precedence: the first row is the primary reference, and"
            echo "# renormalisation and the ASV-level labels come from it. A row whose file"
            echo "# is missing is skipped at run time with a warning."
            printf '#\n# name\tpath\tranks\n'
        } > "${reg}"
    fi

    # SILVA first when both are new, so it stays primary and adding PR2 changes
    # nothing about how a run is grouped.
    _register_reference "${reg}" "silva" "${silva_ssu}" "${SILVA_RANKS}"
    _register_reference "${reg}" "pr2"   "${pr2_fasta}" "${PR2_RANKS}"
    _register_reference "${reg}" "silva132" "${silva132}" "${SILVA132_RANKS}"

    # Whichever registered first is primary and stays primary, which is a
    # surprise if PR2 was fetched before SILVA. Say which it is rather than
    # reordering someone's file underneath them; the order is theirs to set.
    local primary
    primary=$(grep -v '^[[:space:]]*#' "${reg}" | grep -v '^[[:space:]]*$' | head -1 | cut -f1)
    if [ -n "${primary}" ]; then
        echo "[INFO] primary taxonomy reference: ${primary}  (first row of ${reg})"
        echo "       Renormalisation, the groups and the ASV-level labels come from it."
        echo "       Reorder the rows to change which."
        # The pipeline reads --ref_databases, not this file; hand over the rows
        # in that form so the registry's order is what the run uses.
        local ref_dbs
        ref_dbs=$(grep -v '^[[:space:]]*#' "${reg}" | grep -v '^[[:space:]]*$' \
                  | awk -F'\t' '{ printf "%s%s:%s:%s", (NR > 1 ? ";" : ""), $1, $2, $3 }')
        echo "       illumina_amplicon: --ref_databases \"${ref_dbs}\""
    fi
}

_register_reference() {
    local reg="$1" name="$2" path="$3" ranks="$4"
    [ -f "${path}" ] || return 0
    if grep -qP "^${name}\t" "${reg}" 2>/dev/null || grep -q "^${name}	" "${reg}" 2>/dev/null; then
        return 0
    fi
    printf '%s\t%s\t%s\n' "${name}" "${path}" "${ranks}" >> "${reg}"
    echo "[INFO] registered ${name} in ${reg}"
}

download_pr2() {
    local db_path="${DB_DIR}/pr2_db"
    local fasta="${db_path}/pr2_version_${PR2_VERSION}_SSU_dada2.fasta"

    if [ -f "${fasta}" ]; then
        echo "[INFO] PR2 already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        sync_amplicon_registry
        return 0
    fi

    echo ""
    echo "[INFO] Downloading PR2 ${PR2_VERSION} SSU (~55 MB compressed, ~350 MB on disk)..."
    echo "  Source: github.com/pr2database/pr2database (DADA2-formatted release)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    local gz="${db_path}/pr2_dada2.fasta.gz"
    wget -q --show-progress -O "${gz}" \
        "https://github.com/pr2database/pr2database/releases/download/v${PR2_VERSION}/pr2_version_${PR2_VERSION}_SSU_dada2.fasta.gz"
    # The DADA2 export is DNA already, so the U→T pass finds nothing to do. It
    # costs one stream and removes the question, which SILVA needs answered.
    echo "[INFO] Decompressing..."
    gunzip -c "${gz}" | sed '/^[^>]/s/U/T/g' > "${fasta}"
    rm -f "${gz}"

    echo "[SUCCESS] PR2 downloaded to ${fasta}"
    echo "  Ranks: ${PR2_RANKS}"
    sync_amplicon_registry
}

download_earthdna() {
    local db_path="${DB_DIR}/earthdna_db"
    if [ -f "${db_path}/${EARTHDNA_RELEASE}/manifest.json" ]; then
        echo "[INFO] EarthDNA ${EARTHDNA_RELEASE} already exists at ${db_path}/${EARTHDNA_RELEASE}"
        echo "  Delete it and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading EarthDNA ${EARTHDNA_RELEASE} reference (~1.8 GB compressed, ~2.5 GB on disk)..."
    echo "  Source: doi.org/10.5281/zenodo.23941986"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    local tgz="${db_path}/earthdna_${EARTHDNA_RELEASE}.tar.gz"
    wget -q --show-progress -O "${tgz}" "${EARTHDNA_URL}"
    echo "${EARTHDNA_SHA256}  ${tgz}" | sha256sum -c --quiet - || { echo "[ERROR] checksum mismatch: ${tgz}" >&2; return 1; }
    tar -xzf "${tgz}" -C "${db_path}"
    rm -f "${tgz}"

    echo "[SUCCESS] EarthDNA reference ready: ${db_path}/${EARTHDNA_RELEASE}"
    echo "  Use with: --earthdna_db ${db_path}/${EARTHDNA_RELEASE}   (illumina_amplicon)"
}

download_silva132() {
    local db_path="${DB_DIR}/silva_db"
    local fasta="${db_path}/silva_nr_v132_train_set.fa"

    if [ -f "${fasta}" ]; then
        echo "[INFO] SILVA 132 training set already exists at ${fasta}"
        sync_amplicon_registry
        return 0
    fi

    echo ""
    echo "[INFO] Downloading SILVA 132 training set (~60 MB compressed)..."
    echo "  Source: zenodo.org/records/1172783 (DADA2-formatted, 6 ranks)"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"
    local gz="${db_path}/silva_nr_v132_train_set.fa.gz"
    wget -q --show-progress -O "${gz}" \
        "https://zenodo.org/records/1172783/files/silva_nr_v132_train_set.fa.gz?download=1"
    # DNA already, unlike the arb-silva exports, which are RNA.
    gunzip -c "${gz}" > "${fasta}"
    rm -f "${gz}"

    echo "[SUCCESS] SILVA 132 downloaded to ${fasta}"
    echo "  Ranks: ${SILVA132_RANKS}"
    echo "  Note: pre-2021 nomenclature — Proteobacteria, not Pseudomonadota."
    sync_amplicon_registry
}

download_marferret() {
    local db_path="${DB_DIR}/marferret_db"
    if [ -d "${db_path}" ] && ls "${db_path}"/*.dmnd 1>/dev/null 2>&1 \
        && [ -f "${db_path}/taxdump/nodes.dmp" ]; then
        echo "[INFO] MarFERReT database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading MarFERReT v1.1.1 marine eukaryotic database (~9 GB total)..."
    echo "  Source: Zenodo (Carradec et al. 2023, Scientific Data 10:901)"
    echo "  Contents: ~28M protein sequences from 800 marine eukaryotic taxa"
    echo "  Destination: ${db_path}"

    mkdir -p "${db_path}"

    local zenodo_base="https://zenodo.org/records/10553848/files"

    # Pre-built DIAMOND database (~8.9 GB)
    if [ ! -f "${db_path}/MarFERReT.v1.1.1.dmnd" ]; then
        echo "[INFO] Downloading MarFERReT.v1.1.1.dmnd (~8.9 GB)..."
        wget -q --show-progress -O "${db_path}/MarFERReT.v1.1.1.dmnd" \
            "${zenodo_base}/MarFERReT.v1.1.1.dmnd"
    else
        echo "[INFO] DIAMOND database already present"
    fi

    # Taxonomy mapping (~90.6 MB)
    if [ ! -f "${db_path}/MarFERReT.v1.1.1.taxonomies.tab.gz" ]; then
        echo "[INFO] Downloading MarFERReT.v1.1.1.taxonomies.tab.gz (~90.6 MB)..."
        wget -q --show-progress -O "${db_path}/MarFERReT.v1.1.1.taxonomies.tab.gz" \
            "${zenodo_base}/MarFERReT.v1.1.1.taxonomies.tab.gz"
    else
        echo "[INFO] Taxonomy file already present"
    fi

    # Pfam annotations (~121.9 MB)
    if [ ! -f "${db_path}/MarFERReT.v1.1.1.best_pfam_annotations.csv.gz" ]; then
        echo "[INFO] Downloading MarFERReT.v1.1.1.best_pfam_annotations.csv.gz (~121.9 MB)..."
        wget -q --show-progress -O "${db_path}/MarFERReT.v1.1.1.best_pfam_annotations.csv.gz" \
            "${zenodo_base}/MarFERReT.v1.1.1.best_pfam_annotations.csv.gz"
    else
        echo "[INFO] Pfam annotation file already present"
    fi

    # NCBI taxdump (~70 MB): MarFERReT's taxonomy file holds taxids only, and
    # parse_marferret_results.py builds lineages from nodes.dmp/names.dmp.
    if [ ! -f "${db_path}/taxdump/nodes.dmp" ]; then
        echo "[INFO] Downloading NCBI taxdump for MarFERReT lineages (~70 MB)..."
        mkdir -p "${db_path}/taxdump"
        wget -q --show-progress -O "${db_path}/taxdump/taxdump.tar.gz" \
            "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz" \
            && tar xzf "${db_path}/taxdump/taxdump.tar.gz" -C "${db_path}/taxdump" \
                nodes.dmp names.dmp merged.dmp \
            && rm -f "${db_path}/taxdump/taxdump.tar.gz" \
            || { echo "[ERROR] NCBI taxdump download failed" >&2; return 1; }
    else
        echo "[INFO] NCBI taxdump already present"
    fi

    echo "[SUCCESS] MarFERReT database downloaded to ${db_path}"
    echo "  Use with: --marferret_db ${db_path}"
}

download_gtdbtk() {
    # The release must match the GTDB-Tk in the image (2.8.0 reads R232 only);
    # the unpacked directory records its release in .gtdbtk_release.
    local release=r232
    local db_path="${DB_DIR}/gtdbtk_db"
    if [ -d "${db_path}/taxonomy" ] && [ -d "${db_path}/markers" ]; then
        if [ "$(cat "${db_path}/.gtdbtk_release" 2>/dev/null)" = "$release" ]; then
            echo "[INFO] GTDB-Tk ${release} database already exists at ${db_path}"
            return 0
        fi
        echo "[ERROR] ${db_path} holds an older GTDB-Tk release; GTDB-Tk 2.8.0 needs ${release}." >&2
        echo "  Move it aside (e.g. to ${db_path}.r226) and re-run." >&2
        return 1
    fi

    echo ""
    echo "[INFO] Downloading GTDB-Tk ${release} reference data..."
    echo "  Destination: ${db_path}"
    echo ""
    echo "  The full package is ~61 GB (~98 GB extracted, skani sketches included)."
    echo "  Classification needs at least 140 GB of RAM with this release."
    echo ""
    echo "  Mirrors (Denmark is fastest worldwide):"
    echo "    EU:  https://data.gtdb.aau.ecogenomic.org/releases/"
    echo "    AU1: https://data.ace.uq.edu.au/public/gtdb/data/releases/"
    echo "    AU2: https://data.gtdb.ecogenomic.org/releases/"

    mkdir -p "${db_path}"

    local tarball="gtdbtk_${release}_data.tar.gz"
    local rel_path="release232/232.0/auxillary_files/gtdbtk_package/full_package/${tarball}"
    # Australian mirrors are fastest from most locations; Denmark as fallback
    local urls=(
        "https://data.gtdb.ecogenomic.org/releases/${rel_path}"
        "https://data.ace.uq.edu.au/public/gtdb/data/releases/${rel_path}"
        "https://data.gtdb.aau.ecogenomic.org/releases/${rel_path}"
    )

    if [ ! -f "${db_path}/${tarball}" ]; then
        echo "[INFO] Downloading ${tarball} (~61 GB)..."
        local downloaded=false
        if command -v aria2c &>/dev/null; then
            # aria2 supports multi-source parallel download + auto-resume
            echo "  Using aria2c (multi-source parallel download)"
            aria2c -x 4 -s 4 -c -d "${db_path}" -o "${tarball}" \
                "${urls[@]}" && downloaded=true
        fi
        if ! $downloaded; then
            # wget fallback — try mirrors in order, -c for resume
            for url in "${urls[@]}"; do
                echo "  Trying: ${url}"
                if wget -c -q --show-progress -O "${db_path}/${tarball}" "${url}"; then
                    downloaded=true
                    break
                fi
                echo "  Mirror failed, trying next..."
            done
        fi
        $downloaded || { echo "[ERROR] All download mirrors failed" >&2; return 1; }
    else
        echo "[INFO] Tarball already present, skipping download"
    fi

    echo "[INFO] Extracting ${tarball}..."
    tar xzf "${db_path}/${tarball}" -C "${db_path}" --strip-components=1 || return 1

    echo "[INFO] Removing tarball to free disk space..."
    rm -f "${db_path}/${tarball}"
    echo "$release" > "${db_path}/.gtdbtk_release"

    echo "[SUCCESS] GTDB-Tk database downloaded to ${db_path}"
    echo "  Use with: --gtdbtk_db ${db_path}"
}

download_antismash() {
    local db_path="${DB_DIR}/antismash_db"
    if [ -d "${db_path}" ] && [ -f "${db_path}/clusterblast/proteins.dmnd" ]; then
        echo "[INFO] antiSMASH database already exists at ${db_path}"
        echo "  Delete ${db_path} and re-run to force re-download."
        return 0
    fi

    echo ""
    echo "[INFO] Downloading antiSMASH databases..."
    echo "  Destination: ${db_path}"

    # The download ends by pre-building the search indexes inside db_path, so a
    # finished download is ready to use read-only (or to squash into a .sqsh).
    if $USE_CONTAINER; then
        container_run download-antismash-databases --database-dir /data/db/antismash_db || return 1
    else
        local antismash_bin="${ENV_DIR}/dana-mag-antismash/bin/download-antismash-databases"
        if [ ! -x "$antismash_bin" ]; then
            echo "[ERROR] antiSMASH not installed. Run ./install.sh first or use --docker/--apptainer." >&2
            return 1
        fi
        "$antismash_bin" --database-dir "${db_path}" || return 1
    fi

    echo "[SUCCESS] antiSMASH databases downloaded to ${db_path}"
    echo "  Use with: --antismash_db ${db_path}"
}

download_magscot() {
    local db_path="${DB_DIR}/magscot_hmm"
    # The marker HMMs, and the marker profiles magscot.py scores bins with.
    # Fetched per file, so an install that predates the profiles gains them.
    local files=(hmm/gtdbtk_rel207_tigrfam.hmm hmm/gtdbtk_rel207_Pfam-A.hmm
                 profiles/gtdb_rel207_default_markers.tsv
                 profiles/gtdb_rel207_bac120_markers.tsv
                 profiles/gtdb_rel207_ar53_markers.tsv)
    local base_url="https://raw.githubusercontent.com/ikmb/MAGScoT/main"

    echo ""
    echo "[INFO] MAGScoT GTDB rel207 marker HMMs and profiles -> ${db_path}"
    mkdir -p "${db_path}/profiles"
    local f dest
    for f in "${files[@]}"; do
        # HMMs sit at the top of magscot_hmm/, profiles in magscot_hmm/profiles/
        case "$f" in hmm/*) dest="${db_path}/${f#hmm/}" ;; *) dest="${db_path}/${f}" ;; esac
        if [ -s "${dest}" ]; then
            echo "  have ${f##*/}"
            continue
        fi
        curl -fSL "${base_url}/${f}" -o "${dest}.tmp" && mv "${dest}.tmp" "${dest}" || { rm -f "${dest}.tmp"; return 1; }
    done

    echo "[SUCCESS] MAGScoT HMMs and profiles in ${db_path}"
    echo "  Use with: --magscot_hmm_dir ${db_path}"
}

# ============================================================================
# Execute downloads
# ============================================================================

echo ""
echo "Database directory: ${DB_DIR}"

failed=0

if $DOWNLOAD_HUMAN; then
    ( download_human_ref ) || failed=$((failed + 1))
fi

if $DOWNLOAD_GENOMAD; then
    ( download_genomad ) || failed=$((failed + 1))
fi

if $DOWNLOAD_CHECKV; then
    ( download_checkv ) || failed=$((failed + 1))
fi

if $DOWNLOAD_CHECKM; then
    ( download_checkm ) || failed=$((failed + 1))
fi

if $DOWNLOAD_CHECKM2; then
    ( download_checkm2 ) || failed=$((failed + 1))
fi

if $DOWNLOAD_KAIJU; then
    ( download_kaiju ) || failed=$((failed + 1))
fi

if $DOWNLOAD_MACSYFINDER; then
    ( download_macsyfinder ) || failed=$((failed + 1))
fi

if $DOWNLOAD_DEFENSEFINDER; then
    ( download_defensefinder ) || failed=$((failed + 1))
fi

if $DOWNLOAD_BAKTA; then
    ( download_bakta ) || failed=$((failed + 1))
fi

if $DOWNLOAD_BAKTA_LIGHT; then
    ( download_bakta_light ) || failed=$((failed + 1))
fi

if $DOWNLOAD_KOFAM; then
    ( download_kofam ) || failed=$((failed + 1))
fi

if $DOWNLOAD_EGGNOG; then
    ( download_eggnog ) || failed=$((failed + 1))
fi

if $DOWNLOAD_DBCAN; then
    ( download_dbcan ) || failed=$((failed + 1))
fi

if $DOWNLOAD_METAEUK; then
    ( download_metaeuk ) || failed=$((failed + 1))
fi

if $DOWNLOAD_KRAKEN2; then
    ( download_kraken2 ) || failed=$((failed + 1))
fi

if $DOWNLOAD_SILVA; then
    ( download_silva ) || failed=$((failed + 1))
fi

if $DOWNLOAD_PR2; then
    ( download_pr2 ) || failed=$((failed + 1))
fi

if $DOWNLOAD_SILVA132; then
    ( download_silva132 ) || failed=$((failed + 1))
fi

if $DOWNLOAD_EARTHDNA; then
    ( download_earthdna ) || failed=$((failed + 1))
fi

if $DOWNLOAD_MARFERRET; then
    ( download_marferret ) || failed=$((failed + 1))
fi

if $DOWNLOAD_GTDBTK; then
    ( download_gtdbtk ) || failed=$((failed + 1))
fi

if $DOWNLOAD_ANTISMASH; then
    ( download_antismash ) || failed=$((failed + 1))
fi

if $DOWNLOAD_MAGSCOT; then
    ( download_magscot ) || failed=$((failed + 1))
fi

if $DOWNLOAD_PGAP; then
    ( download_pgap ) || failed=$((failed + 1))
fi

if $DOWNLOAD_FUNFAM; then
    ( download_funfam ) || failed=$((failed + 1))
fi

if $DOWNLOAD_METACYC_REFS; then
    ( download_metacyc_refs ) || failed=$((failed + 1))
fi

if [ -n "$METACYC_SRC" ]; then
    ( install_metacyc "$METACYC_SRC" ) || failed=$((failed + 1))
fi

echo ""
if (( failed > 0 )); then
    echo "[WARNING] ${failed} database download(s) failed"
    exit 1
else
    echo "[SUCCESS] All selected databases downloaded to: ${DB_DIR}"
    echo ""
    echo "Run the pipeline with database paths:"
    ! $DOWNLOAD_HUMAN  || echo "  --human_ref  ${DB_DIR}/human_ref   (illumina_assembly)"
    ! $DOWNLOAD_GENOMAD || echo "  --genomad_db ${DB_DIR}/genomad_db"
    ! $DOWNLOAD_CHECKV  || echo "  --checkv_db  ${DB_DIR}/checkv_db"
    ! $DOWNLOAD_CHECKM  || echo "  --checkm_data ${DB_DIR}/checkm_data"
    ! $DOWNLOAD_CHECKM2 || echo "  --checkm2_db ${DB_DIR}/checkm2_db"
    ! $DOWNLOAD_KAIJU   || echo "  --kaiju_db   ${DB_DIR}/kaiju_db"
    ! $DOWNLOAD_MACSYFINDER || echo "  --macsyfinder_models ${DB_DIR}/macsyfinder_models"
    ! $DOWNLOAD_DEFENSEFINDER || echo "  --defensefinder_models ${DB_DIR}/defensefinder_models"
    ! $DOWNLOAD_BAKTA         || echo "  --bakta_db         ${DB_DIR}/bakta/db"
    ! $DOWNLOAD_BAKTA_LIGHT   || echo "  --bakta_light_db   ${DB_DIR}/bakta/db-light   (mag_analysis; nanopore_live: --bakta_db ${DB_DIR}/bakta/db-light)"
    ! $DOWNLOAD_KOFAM   || echo "  --kofam_db   ${DB_DIR}/kofam_db"
    ! $DOWNLOAD_EGGNOG  || echo "  --eggnog_db  ${DB_DIR}/eggnog_db"
    ! $DOWNLOAD_DBCAN   || echo "  --dbcan_db   ${DB_DIR}/dbcan_db"
    ! $DOWNLOAD_METAEUK || echo "  --metaeuk_db ${DB_DIR}/metaeuk_db/metaeuk_db"
    ! $DOWNLOAD_KRAKEN2 || echo "  --kraken2_db ${DB_DIR}/kraken2_db"
    ! $DOWNLOAD_SILVA   || echo "  --silva_ssu_db ${DB_DIR}/silva_db/SILVA_138.2_SSURef_NR99.fasta   (mag_analysis)"
    ! $DOWNLOAD_SILVA   || echo "  --silva_lsu_db ${DB_DIR}/silva_db/SILVA_138.2_LSURef_NR99.fasta   (mag_analysis)"
    ! $DOWNLOAD_SILVA   || echo "  --ref_databases \"silva:${DB_DIR}/silva_db/SILVA_138.2_SSURef_NR99.fasta:${SILVA_RANKS}\"   (illumina_amplicon)"
    ! $DOWNLOAD_EARTHDNA  || echo "  --earthdna_db ${DB_DIR}/earthdna_db/${EARTHDNA_RELEASE}   (illumina_amplicon)"
    ! $DOWNLOAD_MARFERRET || echo "  --marferret_db ${DB_DIR}/marferret_db"
    ! $DOWNLOAD_GTDBTK   || echo "  --gtdbtk_db  ${DB_DIR}/gtdbtk_db"
    ! $DOWNLOAD_ANTISMASH || echo "  --antismash_db ${DB_DIR}/antismash_db"
    ! $DOWNLOAD_MAGSCOT   || echo "  --magscot_hmm_dir ${DB_DIR}/magscot_hmm"
    ! $DOWNLOAD_PGAP      || echo "  --protein_db_dir ${DB_DIR}/protein_dbs"
    ! $DOWNLOAD_FUNFAM    || echo "  --protein_db_dir ${DB_DIR}/protein_dbs   (CATH-FunFam)"
    ! $DOWNLOAD_METACYC_REFS || echo "  --metacyc_refs ${DB_DIR}/metacyc_refs"
    [ -z "$METACYC_SRC" ]   || echo "  --metacyc_db ${DB_DIR}/metacyc   (licensed; keep private)"
fi
