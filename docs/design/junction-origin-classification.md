# Junction origin classification

*Design explanation. Migrated verbatim (punctuation normalized to house style) from `CLAUDE.md` for [Issue #777](https://github.com/Jin-HoMLee/splice-neoepitope-pipeline/issues/777).*

Normal samples are used to filter tumor junctions at the junction level, not at the prediction level. The hierarchy:

```
all junctions
  └─ annotated        (in GENCODE)            → discard
  └─ unannotated      (not in GENCODE)
       ├─ normal_shared  (also in normal)  → discard (kept in TSV for reference)
       └─ tumor_exclusive    (no match in sources checked, if any) → neoepitope prediction
```

This is the clinically correct approach: a junction present in matched normal tissue is not tumor-specific and should not be a neoepitope target. The Fisher's exact test (end-of-pipeline statistical comparison) was removed in favour of this upstream filtering step.

When no normal sample is present, all unannotated junctions are labeled `tumor_exclusive` with a warning, subject to the optional GTEx population-normal filter - the pipeline still runs. This label does not prove biological absence.

## Normal evidence in reports

The filter writes `junctions/normal_evidence.json` alongside its existing classified
junctions and numeric funnel statistics. The workflow supplies this file to the
report. It records the shared tumor/patient-normal `min_junction_reads` cutoff,
whether GTEx membership filtering was applied, and each patient normal sample's
identifier, sample type and usable junction row count. Usable rows have a
parseable junction and reads at or above the cutoff, including annotated rows;
they are not a measurement of coverage at every tumor junction. A normal sample
with zero usable rows is recorded explicitly. GTEx applied means the supplied
panel was used for membership testing, even if it yielded no exclusions; the
run's read cutoff does not govern that panel's construction.

The HTML report shows this evidence under **Junction origin summary**. The
machine-readable `reports/report.tsv` carries a `normal_evidence` stage:

| Metric | Value | Notes |
|---|---|---|
| `patient_normal_comparison` | `checked`, `none_checked` or `unknown` | `checked` requires at least one usable patient normal row |
| `gtex_applied` | `yes`, `no` or `unknown` | Population-panel membership, separate from patient normal evidence |
| `min_junction_reads` | Integer or `unknown` | Shared tumor/patient-normal cutoff |
| `normal_usable_junction_rows` | Integer per normal sample, including zero | JSON object with `sample_id` and `sample_type` |

With neither usable patient normal rows nor GTEx applied, the report states that
no normal comparison was available. With only GTEx applied, it describes a
population-panel comparison, not a patient tissue comparison. Blood-only evidence
does not establish absence in the tissue of origin. A `tumor_exclusive` label
with evidence means not detected in the normal sources checked at the recorded
cutoff; no match is not proof of biological absence.

For standalone use, pass `--normal-evidence-output <json>` to
`filter_junctions.py` and `--normal-evidence <json>` to `generate_report.py`.
Without that record, reports mark comparison state, GTEx application and cutoff
as unknown, even when old exclusion counts are nonzero. Old summary TSVs without
the new stage also load as unknown. Do not infer the record from sample manifests,
current configuration or zero exclusion counts. Re-running the filter through
the workflow creates the record; regenerating HTML alone cannot recover it.

This reporting metadata does not change classification, subtraction, thresholds,
candidate identifiers, rankings, scores or counts. Existing numeric filter stats
remain tumor-only and retain their schema.
