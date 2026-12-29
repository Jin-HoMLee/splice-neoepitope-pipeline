# Splice Neoepitope Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**Discover tumor-specific neoepitopes from RNA-Seq splice junctions - reproducibly and end-to-end.**

A modernised, reproducible reimplementation of the 2015 research pipeline for
predicting cancer neoepitopes arising from alternative splicing detected by
RNA-Seq. The pipeline aligns tumor and matched-normal RNA-Seq reads, isolates
splice junctions unique to the tumor, assembles and translates the
junction-spanning sequences, and scores each peptide for MHC class I
presentation.

**Key features**

- **End-to-end and reproducible** - one Snakemake workflow from FASTQ to HTML report.
- **Dual aligner support** - HISAT2 or STAR, selected per run.
- **Matched-normal filtering** - keeps only `tumor_exclusive` junctions; annotated and normal-shared junctions are excluded.
- **Patient-specific HLA typing** - OptiType resolves A/B/C alleles from the same samples (optional).
- **MHC class I presentation scoring** - MHCflurry 2.x `Class1PresentationPredictor` ranks candidates as strong, weak, or non presenters.
- **Optional structural validation** - TCRdock predicts the TCR-pMHC ternary complex for the top candidate on GPU.
- **Interactive HTML report** - origin summary, HLA QC, top presenters, and an embedded Mol* 3D viewer.

**Scope and honest boundary.** This is a *prediction* tool: it identifies and
ranks neoepitope candidates only. It performs no experimental validation, makes
no clinical or therapeutic recommendation, and is not intended for diagnostic
or treatment decisions. Treat every result as a hypothesis for laboratory
follow-up.

> **Original work**: Jin-Ho Lee, Seoul National University, 2015.
> *"Identification of Cancer-Specific Neoepitopes Arising from Alternative
> Splicing Detected by RNA-Seq."*

---

## Table of Contents

1. [Scientific Background](#scientific-background)
2. [Pipeline Overview](#pipeline-overview)
3. [Quick Start](#quick-start)
4. [Installation](#installation)
5. [Data Preparation](#data-preparation)
6. [TCRdock Structural Validation (Optional)](#tcrdock-structural-validation-optional)
7. [Running the Pipeline](#running-the-pipeline)
8. [Configuration](#configuration)
9. [Output](#output)
10. [Project Structure](#project-structure)
11. [Citation](#citation)
12. [Further Reading](#further-reading)

---

## Scientific Background

Tumors frequently exhibit splice junctions absent from matched normal tissue.
These tumor-specific junctions can produce novel peptide sequences — **neoepitopes** —
that are recognisable as foreign by the immune system and are candidate targets for
cancer immunotherapy.

<p align="center"><img src="assets/splice-junction.svg" alt="Splice junction: two single-stranded exons joined at the splice site, with the excised intron shown as a dashed arc" width="160"></p>

This pipeline identifies those junctions from RNA-seq data, filters them against the
matched normal sample, and predicts which resulting peptides are presented by MHC class I molecules.

> For full biological background and study design, see [`research/manuscript/INTRODUCTION.md`](research/manuscript/INTRODUCTION.md).

---

## Pipeline Overview

```
RNA-Seq FASTQ files
        │
        ▼ Step 1: Align (HISAT2 or STAR)
  Splice junction quantification files (.tsv)
        │
        ├─────────────────────────────────────────────────────┐
        ▼                                                     ▼
  Step 2: Classify by origin                        Step 2b: HLA typing (optional)
  - Remove annotated junctions (GENCODE)            OptiType on all sample FASTQs
  - Compare tumor vs. matched normal:               → patient-specific A/B/C alleles
      normal_shared (in normal) → excluded
      tumor_exclusive (not in normal) → keep
        │                                                     │
        ▼─────────────────────────────────────────────────────┘
        │
        ▼ Step 3: Assemble
  50 nt contigs (26 nt upstream + 24 nt downstream, bedtools getfasta)
        │
        ▼ Step 4: Translate
  Junction-spanning 9-mers (3 reading frames, complete-codon filter)
        │
        ▼ Step 5: Predict
  MHCflurry 2.x Class1PresentationPredictor → presentation_score + IC50 per peptide (best allele)
        │
        ▼ Step 6: TCRdock structural validation (optional, GPU)
  TCR-peptide-MHC ternary complex 3D structure (AlphaFold v2 backend)
        │
        ▼ Step 7: Report
  Junction origin summary + HLA typing QC + top presenters + Mol* 3D viewer HTML report
```

---

## Quick Start

### Local test run (chr22, ~2 min on MacBook Air M1)

```bash
bash scripts/prepare_test_data.sh   # one-time: downloads chr22 reference + FASTQs
conda activate snakemake
snakemake --cores 4 --use-conda --configfile config/test_config.yaml
```

Expected output: ~372 unannotated junctions → ~75 contigs → ~147 strong presenters
(best allele across 6 patient-specific HLA-A/B/C alleles).

### Offline Streamlit workbench (synthetic Phase 0 demo)

```bash
python -m venv app/.venv
app/.venv/bin/pip install -r app/requirements.txt
app/.venv/bin/streamlit run app/streamlit_app.py --server.address 127.0.0.1
```

The bundled workbench demo is synthetic, read-only, offline, and prediction-only.
Configure mode validates and previews a bounded native-HISAT2 run; Phase 0 does
not start Snakemake. See [`app/README.md`](app/README.md) for scope and safety
boundaries.

### Cloud run (full genome + TCRdock, ~4–6 hours)

> **Historical example:** The project retired its Google Cloud setup on 2026-06-26. See [ADR-0002](docs/adr/0002-cloud-storage-vs-compute.md).

```bash
bash scripts/run_cloud_gpu.sh \
    --samples config/samples/patient_001.tsv \
    --mode prod \
    --detach
```

> See [`docs/google_cloud_guide.md`](docs/google_cloud_guide.md) for prerequisites and cost estimates.

---

## Installation

Requires Conda (Miniforge recommended) and Snakemake 8.x. Rule-specific
environments are created automatically on first use — no manual dependency
installation needed.

```bash
git clone https://github.com/Jin-HoMLee/splice-neoepitope-pipeline.git
cd splice-neoepitope-pipeline
conda create -n snakemake -c conda-forge -c bioconda "snakemake>=8.0,<9" python=3.11 -y
conda activate snakemake
```

See [`docs/installation.md`](docs/installation.md) for the full setup guide
(multi-platform conda install, reference data download, sanity check).

---

## Data Preparation

Per-patient sample manifests live in `config/samples/`. FASTQ paths can be
local files, `gs://` URIs, or `https://` URLs — all downloaded automatically.

```tsv
patient_id  sample_id   sample_type          fastq1                    fastq2
patient_001 SRR9143066  Primary Tumor        https://ftp.sra.ebi.ac.uk/...
patient_001 SRR9143065  Solid Tissue Normal  https://ftp.sra.ebi.ac.uk/...
```

See [`docs/data_preparation.md`](docs/data_preparation.md) for aligner selection
(HISAT2 vs STAR), FASTQ sources, and full manifest format.

---

## TCRdock Structural Validation (Optional)

When enabled, predicts the 3D TCR-pMHC ternary complex for the top neoepitope
candidate using TCRdock (AlphaFold v2 backend). Requires a Linux x86-64 NVIDIA
GPU. Disabled by default — local / CPU-only runs are unaffected.

The predicted structure is embedded in the HTML report as an interactive
[Mol*](https://molstar.org) 3D viewer.

**Automated cloud run (retired Google Cloud setup):**

```bash
bash scripts/run_cloud_gpu.sh --samples config/samples/patient_001.tsv --mode prod --detach
```

See [`docs/google_cloud_guide.md`](docs/google_cloud_guide.md) for prerequisites,
cost estimates, and manual GPU VM setup.

---

## Running the Pipeline

### Dry run

```bash
conda activate snakemake
snakemake --cores 1 --use-conda -n \
    --configfile config/config.yaml \
    --config samples_tsv=config/samples/patient_001.tsv
```

### Full run

```bash
conda activate snakemake
snakemake --cores <N> --use-conda \
    --rerun-triggers mtime \
    --rerun-incomplete \
    --configfile config/config.yaml \
    --config samples_tsv=config/samples/patient_001.tsv
```

### Run a specific target

```bash
snakemake --cores 8 --use-conda \
    --configfile config/config.yaml \
    --config samples_tsv=config/samples/patient_001.tsv \
    results/patient_001/alignment/download.done
```

### Cluster execution (SLURM example)

```bash
snakemake --cores 100 --use-conda \
    --rerun-triggers mtime --rerun-incomplete \
    --configfile config/config.yaml \
    --config samples_tsv=config/samples/patient_001.tsv \
    --executor cluster-generic \
    --cluster-generic-submit-cmd "sbatch --mem={resources.mem_mb}M -c {threads}"
```

---

## Configuration

All parameters live in `config/config.yaml`. For TCRdock, merge
`config/gpu_config.yaml` via a single `--configfile` invocation.

See [`docs/configuration.md`](docs/configuration.md) for the full parameter reference.

---

## Output

With the default `output.results_dir`, a fictional patient ID `demo-A` puts the
following files under `results/demo-A/`. Start with the three standard report files:

| What you need | File relative to the patient folder |
| --- | --- |
| Read the report | `reports/report.html` |
| Check the run summary | `reports/report.tsv` |
| Review the top presenters | `reports/report_top_candidates.tsv` |

The report reads `mhcflurry/presentation_calibrated.tsv`. The earlier
`mhcflurry/presentation.tsv` contains the original presentation scores and
`best_allele`. See the [configuration guide](docs/configuration.md) for score definitions.

Other useful files in the same folder:

- Sample manifest and read counts: `alignment/manifest.tsv` and `alignment/{sample}/raw_junctions.tsv`.
- Classified junctions and assembled contigs: `junctions/novel_junctions.tsv` and `contigs/contigs.fa`.
- Translated peptides: `peptides/peptides.tsv`; with proteome filtering, `peptides/peptides_novel.tsv` contains the retained peptides.
- With HLA typing enabled: `hla_typing/{sample}/{sample}_result.tsv`, `hla_typing/alleles.tsv` and `hla_typing/hla_qc.tsv`.

<details>
<summary>Optional structure files (TCRdock)</summary>

These files are absent by default. With `tcrdock.enabled: true`, look for
`reports/report_3d_structure.tsv`, `tcrdock/top_candidate.pdb` and
`tcrdock/docking_scores.tsv`.

</details>

---

## Project Structure

```
splice-neoepitope-pipeline/
├── README.md
├── LICENSE
├── Snakefile                         # Main Snakemake workflow
├── config/
│   ├── config.yaml                   # Production configuration
│   ├── gpu_config.yaml               # GPU overlay (MHCflurry + TCRdock)
│   ├── test_config.yaml              # chr22 test configuration
│   └── samples/
│       ├── patient_001.tsv           # Gastric cancer (SRR9143066/SRR9143065)
│       ├── patient_001_test.tsv      # chr22 subset for local testing
│       └── patient_002.tsv           # Osteosarcoma (BostonGene BG003082)
├── scripts/
│   ├── prepare_test_data.sh          # One-time: download chr22 test data
│   ├── run_cloud_gpu.sh              # Automated CPU→GPU cloud lifecycle
│   └── setup_vm.sh                   # Consolidated pipeline and TCRdock VM setup
├── docker/
│   └── Dockerfile.pipeline           # TCRdock image (CUDA 11.8 + AlphaFold)
├── workflow/
│   ├── rules/
│   │   ├── alignment.smk             # Step 1: HISAT2 or STAR alignment
│   │   ├── filter_junctions.smk      # Step 2: Novel junction filtering
│   │   ├── hla_typing.smk            # Step 2b: OptiType HLA typing (optional)
│   │   ├── assemble_contigs.smk      # Step 3: Contig assembly
│   │   ├── translate_peptides.smk    # Step 4: Peptide translation
│   │   ├── mhc_affinity.smk          # Step 5: MHCflurry prediction
│   │   ├── structure.smk             # Step 6: TCRdock (optional, GPU)
│   │   └── analysis.smk              # Step 7: Report generation
│   ├── envs/
│   │   ├── hisat2.yaml               # hisat2, samtools, regtools
│   │   ├── biotools.yaml             # bedtools, biopython, pandas
│   │   ├── star.yaml                 # STAR aligner
│   │   ├── optitype.yaml             # OptiType, razers3, glpk
│   │   └── python.yaml               # mhcflurry, pandas, scipy, ...
│   └── scripts/
│       ├── filter_junctions.py
│       ├── build_reference_junctions.py
│       ├── assemble_contigs.py
│       ├── translate_peptides.py
│       ├── aggregate_hla_alleles.py
│       ├── run_mhcflurry.py
│       ├── run_tcrdock.py
│       └── generate_report.py
├── docs/
│   ├── google_cloud_guide.md         # GCP setup, cost guide, GPU run instructions
│   ├── migration_runbook.md          # GCP→RunPod+R2 migration plan (cost, cutover)
│   ├── installation.md               # Full installation guide
│   ├── data_preparation.md           # Aligner selection, FASTQ sources, manifest format
│   ├── configuration.md              # Full config.yaml parameter reference
│   ├── modernization_notes.md        # Changes from the 2015 pipeline
│   └── resources.md                  # Reference data download instructions
└── research/
    └── manuscript/
        ├── INTRODUCTION.md           # Biological background and study design
        └── DISCUSSIONS.md            # Design tradeoffs and future directions
```

---

## Citation

If you use this pipeline, please cite the original work:

> Jin-Ho Lee. *"Identification of Cancer-Specific Neoepitopes Arising from
> Alternative Splicing Detected by RNA-Seq."* Seoul National University, 2015.

And the key tools used:

- **Snakemake**: Mölder et al. (2021). Sustainable data analysis with Snakemake. *F1000Research*, 10, 33.
- **HISAT2**: Kim et al. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37, 907–915.
- **bedtools**: Quinlan & Hall (2010). BEDTools: a flexible suite of utilities for comparing genomic features. *Bioinformatics*, 26(6), 841–842.
- **OptiType**: Szolek A et al. (2014). OptiType: precision HLA typing from next-generation sequencing data. *Bioinformatics*, 30(23), 3310–3316.
- **MHCflurry 2.0**: O'Donnell TJ et al. (2020). MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems*, 11(1), 42-48.e7.
- **TCRdock**: Bradley P (2023). Structure-based prediction of T cell receptor:peptide-MHC interactions. *eLife*, 12, e82813.
- **Mol\***: Sehnal D et al. (2021). Mol\* Viewer: modern web app for 3D visualization and analysis of large biomolecular structures. *Nucleic Acids Research*, 49(W1), W431–W437.
- **GENCODE**: Frankish et al. (2023). GENCODE: reference annotation for the human and mouse genomes in 2023. *Nucleic Acids Research*, 51(D1), D942–D949.

---

## Further Reading

| Document | Contents |
|----------|----------|
| [`docs/installation.md`](docs/installation.md) | Full installation guide (conda, Snakemake, reference data) |
| [`docs/data_preparation.md`](docs/data_preparation.md) | Aligner selection, FASTQ sources, sample manifest format |
| [`docs/configuration.md`](docs/configuration.md) | Full `config/config.yaml` parameter reference |
| [`docs/google_cloud_guide.md`](docs/google_cloud_guide.md) | Retired Google Cloud setup: cost estimates, GPU VM lifecycle |
| [`docs/migration_runbook.md`](docs/migration_runbook.md) | Shelved RunPod migration plan: target stack, cost, cutover checklist |
| [`research/manuscript/INTRODUCTION.md`](research/manuscript/INTRODUCTION.md) | Biological background, motivation, and study design |
| [`research/manuscript/DISCUSSIONS.md`](research/manuscript/DISCUSSIONS.md) | Design tradeoffs, known limitations, and future directions |
| [`docs/modernization_notes.md`](docs/modernization_notes.md) | Detailed changes from the 2015 pipeline |
