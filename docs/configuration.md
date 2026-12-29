# Configuration Reference

All pipeline parameters live in `config/config.yaml`. For GPU steps (MHCflurry + TCRdock),
an overlay file `config/gpu_config.yaml` is merged at runtime.

---

## Reference Genome

```yaml
reference:
  genome_fasta: "references/GRCh38.primary_assembly.genome.fa"
  gencode_gtf:  "references/gencode.v47.annotation.gtf.gz"
  junction_bed: "references/reference_junctions.bed"   # auto-generated
```

See [`docs/resources.md`](resources.md) for download commands. The pipeline follows the nf-core layout convention (Issue #63): user-provided + downloaded references live in `references/`; pipeline-built alignment indices live in `indices/`. Both directories are gitignored.

---

## Alignment

```yaml
alignment:
  aligner: "hisat2"                           # "hisat2" (8 GB) or "star" (32 GB)
  hisat2_index_dir: "indices/hisat2"
  hisat2_prebuilt_url: "https://genome-idx.s3.amazonaws.com/hisat/hg38_tran.tar.gz"
  star_index_dir:   "indices/star"
  threads: 8
```

`hisat2_prebuilt_url` — URL to a prebuilt HISAT2 splice-aware index. Must use **UCSC naming** (`hg38_*`, `chr` prefix) to match the genome FASTA. Leave empty to build the index locally from `genome_fasta`. Delete `indices/hisat2/` on the VM to force re-download when the URL changes.

See [`docs/data_preparation.md`](data_preparation.md) for aligner comparison.

---

## Junction Filtering

```yaml
filtering:
  min_junction_reads: 10   # fixed floor applied to tumor and matched-normal junctions
```

`min_junction_reads` is an explicit integer floor: a junction is retained when
`mapped_reads >= min_junction_reads`. The same floor is applied to the tumor and
matched-normal arms, so the origin rule is explicit and comparable. Matched-normal
evidence below the floor is intentionally not a `normal_shared` match; every
retained match keeps its `normal_source` provenance. The production default is 10,
matching the explicit
junction-coverage cutoff used by pVACsplice. A 5-read floor is supported for
deliberately selected shallow/local panels; `config/test_config.yaml` uses it for
the 500K-read chr22 smoke fixture. The default is not a per-file mean: the raw
`mean_reads` statistic remains descriptive only.

---

## Contig Assembly

```yaml
assembly:
  upstream_nt:   26   # nt upstream of the splice junction
  downstream_nt: 24   # nt downstream of the splice junction
  contig_length: 50   # total contig length
```

---

## HLA Typing (OptiType)

```yaml
hla:
  enabled: true
  min_reads_per_locus: 30   # min OptiType read count to trust a call
  threads: 5                # razers3 mapping threads per sample; ≥5 forces sequential
                            # execution on 8-core VMs to prevent concurrent OOM
  solver: "cbc"             # ILP solver: cbc (recommended), glpk, or cplex
  ilp_threads: 4
```

When `hla.enabled: false`, the fallback alleles below are used for all predictions.

**Allele priority order:** tumor OptiType → serology → normal/blood OptiType → fallback.
Tumor calls are preferred as they reflect what the tumor cell actually presents, including any HLA loss-of-heterozygosity. Clinical serology alleles (Red Cross / WGS germline typing) are specified as `serology_A1/A2` … `serology_C1/C2` columns in the samples TSV — see [`docs/data_preparation.md`](data_preparation.md). Null alleles (e.g. `HLA-A*01:11N`) are excluded from prediction but retained in the QC output (`hla_qc.tsv`).

---

## Epitope Prediction (MHCflurry)

```yaml
mhcflurry:
  fallback_alleles:         # used when HLA typing is disabled or a locus has too few reads
    A: "HLA-A*02:01"
    B: "HLA-B*07:02"
    C: "HLA-C*07:02"
  threads: 8                # cores reserved for TF/BLAS within the single genotype predict() call
  presentation_percentile_strong: 0.5   # top 0.5% → strong (Jiang et al. 2024)
  presentation_percentile_weak:   2.0   # top 2.0% → weak
  hla_c_weight: 0.5         # weight for HLA-C in genotype_presentation_score (A/B = 1.0)
```

`Class1PresentationPredictor.predict()` is called once with all patient alleles as a genotype (≤6) for best-allele predictions, then independently per allele to recover per-allele scores. The `best_allele` column in `mhcflurry/presentation.tsv` is the best presenter for that peptide across the patient's HLA-A/B/C genotype. Per-allele scores are combined into `genotype_presentation_score` using the complementary-probability formula weighted by locus expression levels (`hla_c_weight` controls the HLA-C contribution; default 0.5 reflects ~50% lower surface density of HLA-C relative to HLA-A/B).

The report reads `mhcflurry/presentation_calibrated.tsv`. See the [README output map](../README.md#output) for the report files and optional structure outputs.

---

## TCRdock Structural Validation (GPU)

Disabled by default. Enable via the `config/gpu_config.yaml` overlay:

```bash
snakemake --configfile config/config.yaml config/gpu_config.yaml ...
```

Key parameters (in `config/gpu_config.yaml`):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `tcrdock.enabled` | `true` | Enables the TCRdock step |
| `tcrdock.docker_image` | `tcrdock:latest` | Docker image built by `setup_tcrdock_vm.sh` |
| `tcrdock.n_candidates` | `1` | Number of top candidates to model |
| `tcrdock.fallback_tcr` | DMF5 TCR | TCR sequences used until TRUST4 integration (#24) |

See [`docs/google_cloud_guide.md`](google_cloud_guide.md) for GPU VM setup.
