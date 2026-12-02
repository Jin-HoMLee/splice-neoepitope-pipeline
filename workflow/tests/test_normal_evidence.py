"""Accepted normal-evidence specification: report comparisons, not absence.

This file owns the provenance and HTML/summary agreement contract. Public chr22
readings are replayed with explicitly varied sample metadata and panel availability;
the blood-only case tests reporting, not the biology of a real blood specimen.
"""

import csv
import json
from pathlib import Path

import pandas as pd
import pytest

from filter_junctions import classify_junctions
from generate_report import generate_report, _load_report_tsv


PUBLIC = Path(__file__).resolve().parents[2] / "research/experiments/issue_1162_star_container/star_off"
INTRONS = Path(__file__).resolve().parents[2] / "research/experiments/issue_1122_multimapped_reads/inputs/chr22_annotated_introns.tsv"


@pytest.fixture
def public_inputs(tmp_path):
    paths = []
    for sample, filename in (
        ("tumor", "SRR9143066_tumor_raw_junctions.tsv"),
        ("normal", "SRR9143065_normal_raw_junctions.tsv"),
    ):
        path = tmp_path / sample / "raw_junctions.tsv"
        path.parent.mkdir()
        path.write_bytes((PUBLIC / filename).read_bytes())
        paths.append(path)
    reference = tmp_path / "reference.bed"
    with INTRONS.open() as source, reference.open("w") as target:
        for row in csv.DictReader(source, delimiter="\t"):
            chrom, start, end, strand = row["junction_id"].split(":")
            target.write(f"{chrom}\t{int(start)-1}\t{end}\t.\t0\t{strand}\n")
    # These are observed GTEx hits from the public run, not a substitute panel.
    panel = pd.read_csv(PUBLIC / "novel_junctions.tsv", sep="\t")
    panel = panel[panel.junction_origin == "gtex_pantissue_shared"]
    gtex = tmp_path / "observed_gtex_hits.bed"
    panel[["chrom", "start", "end", "junction_id", "mapped_reads", "strand"]].to_csv(
        gtex, sep="\t", index=False, header=False,
    )
    return paths, reference, gtex


@pytest.mark.parametrize("normal_type,cutoff,panel_on,include_normal,low_normal_only,expected_state,expected_rows", [
    ("Solid Tissue Normal", 10, True, True, False, "checked", 12),
    ("Blood Derived Normal", 10, False, True, False, "checked", 12),
    ("Solid Tissue Normal", 2000, False, True, False, "none_checked", 0),
    ("Solid Tissue Normal", 10, False, True, True, "none_checked", 0),
    ("Solid Tissue Normal", 10, False, False, False, "none_checked", None),
    ("Solid Tissue Normal", 10, True, False, False, "none_checked", None),
])
def test_public_artifact_to_report(public_inputs, tmp_path, normal_type, cutoff,
                                   panel_on, include_normal, low_normal_only,
                                   expected_state, expected_rows):
    paths, reference, gtex = public_inputs
    if low_normal_only:
        lines = paths[1].read_text().splitlines()
        paths[1].write_text("\n".join(line for line in lines if float(line.split("\t")[1]) < 10) + "\n")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(f"file_id\tsample_type\ntumor\tPrimary Tumor\nnormal\t{normal_type}\n")
    classified, stats = tmp_path / "classified.tsv", tmp_path / "stats.tsv"
    provenance = tmp_path / "normal_evidence.json"
    classify_junctions(paths if include_normal else paths[:1], manifest, reference,
                       classified, stats, cutoff, gtex_bed=gtex if panel_on else None,
                       normal_evidence_output_path=provenance)
    predictions = tmp_path / "predictions.tsv"
    predictions.write_text("peptide\tpresentation_class\n")
    summary, output = tmp_path / "report.tsv", tmp_path / "report.html"
    generate_report(classified, predictions, output, patient_id="public-chr22",
                    output_tsv=summary, junction_filter_stats_tsv=stats,
                    normal_evidence_json=provenance)
    data = pd.read_csv(summary, sep="\t").fillna("")
    evidence = data[data.stage == "normal_evidence"]
    values = evidence.set_index("metric")["value"].to_dict()
    assert values["patient_normal_comparison"] == expected_state
    assert values["gtex_applied"] == ("yes" if panel_on else "no")
    assert values["min_junction_reads"] == str(cutoff)
    sources = evidence[evidence.metric == "normal_usable_junction_rows"]
    if expected_rows is None:
        assert sources.empty
    else:
        assert len(sources) == 1
        row = sources.iloc[0]
        # Public normal has 12 rows >=10 reads; its maximum is 1016 reads.
        assert int(row["value"]) == expected_rows
        assert json.loads(row.notes) == {"sample_id": "normal", "sample_type": normal_type}
    rendered = output.read_text(encoding="utf-8")
    assert _load_report_tsv(summary)["normal_evidence"] == evidence[["metric", "value", "notes"]].to_dict("records")
    assert f"<strong>{cutoff}</strong>" in rendered
    assert "not proof of biological absence" in rendered
    if expected_state == "none_checked" and not panel_on:
        assert "No normal comparison was available" in rendered
    if expected_rows == 0:
        assert "0 (no usable rows)" in rendered
    if low_normal_only:
        counts = pd.read_csv(classified, sep="\t").junction_origin.value_counts().to_dict()
        # Fifteen tumor rows meet 10 reads; two are annotated in the public GTF.
        assert counts == {"tumor_exclusive": 13}
    if expected_rows == 12:
        assert f"<td>{normal_type}</td><td>12 (usable rows)</td>" in rendered
    if not include_normal and panel_on:
        assert "only the GTEx population panel was checked" in rendered


def test_legacy_is_unknown_despite_observed_exclusions(tmp_path):
    predictions = tmp_path / "predictions.tsv"
    predictions.write_text("peptide\tpresentation_class\n")
    summary, output = tmp_path / "report.tsv", tmp_path / "report.html"
    generate_report(PUBLIC / "novel_junctions.tsv", predictions, output,
                    patient_id="public-chr22", output_tsv=summary,
                    junction_filter_stats_tsv=PUBLIC / "junction_filter_stats.tsv")
    evidence = _load_report_tsv(summary)["normal_evidence"]
    assert {row["value"] for row in evidence} == {"unknown"}
    rendered = output.read_text(encoding="utf-8")
    assert "Normal evidence is unknown" in rendered
    assert "Do not infer which comparisons ran" in rendered
    legacy = pd.read_csv(summary, sep="\t")
    legacy[legacy.stage != "normal_evidence"].to_csv(summary, sep="\t", index=False)
    assert _load_report_tsv(summary)["normal_evidence"] == evidence
