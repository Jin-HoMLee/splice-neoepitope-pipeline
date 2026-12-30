"""Unit + invariant tests for the project-map graph extractor.

Run with the project's pytest venv:
    workflow/tests/.venv/bin/python -m pytest tools/project_map/test_extract_graph.py -v

CI: collected by the `ci-tools-pytest` job in `.github/workflows/tests.yml`
(Issue #713). `build_graph()` discovers files via `git ls-files` (Issue #780),
so the atlas is reproducible across working-tree states: a local clone with
populated gitignored artifacts (`references/`, `logs/`, `data/`, `results/`,
`indices/`) produces the identical graph as a clean checkout, and the suite
passes regardless of whether the pipeline has been run locally. (Running it
requires a git working tree.)
"""
import importlib.util
import pathlib
import re
import subprocess

import pytest

_spec = importlib.util.spec_from_file_location(
    "extract_graph", pathlib.Path(__file__).parent / "extract_graph.py")
eg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(eg)


def test_classify_path_relative_paths():
    # These are the relative paths os.walk actually passes (no leading slash).
    assert eg.classify_path("research/manuscript/METHODS.md") == "manuscript"
    assert eg.classify_path("docs/google_cloud_guide.md") == "doc"
    assert eg.classify_path("research/evals/issue_188_boltz2/slides.qmd") == "slide"
    assert eg.classify_path("research/lab_notebook/pm.md") == "labnotebook"
    assert eg.classify_path("workflow/scripts/run_mhcflurry.py") == "script"
    assert eg.classify_path("workflow/envs/python.yaml") == "env"
    assert eg.classify_path("config/config.yaml") == "config"
    assert eg.classify_path("tools/ci/closure_audit.py") == "ci"
    assert eg.classify_path("research/notebooks/patient_001_results.ipynb") == "notebook"


def test_resolve_link():
    assert eg.resolve_link("docs/a.md", "b.md") == "docs/b.md"
    assert eg.resolve_link("docs/a.md", "sub/c.md#section") == "docs/sub/c.md"
    assert eg.resolve_link("research/evals/x/README.md",
                           "../../slides/nature.csl") == "research/slides/nature.csl"
    assert eg.resolve_link("docs/a.md", "https://x.com/y.md") is None  # external
    assert eg.resolve_link("docs/a.md", "#anchor-only") is None


@pytest.mark.parametrize("name", ["graph.json", "project_map.html"])
def test_autocrlf_checkout_keeps_map_bytes(tmp_path, name):
    """CRLF checkout followed by an LF rebuild left byte-identical blobs marked modified."""
    rel = f"tools/project_map/{name}"
    subprocess.run(
        ["git", "-c", "core.autocrlf=true", "checkout-index",
         f"--prefix={tmp_path.as_posix()}/", "--", rel],
        cwd=eg.PROJECT_ROOT, check=True,
    )
    blob = subprocess.check_output(["git", "show", f":{rel}"], cwd=eg.PROJECT_ROOT)
    assert (tmp_path / rel).read_bytes() == blob


def test_windows_path_matches_git_even_on_posix():
    """The Windows checkout regression must also be detectable in Linux CI."""
    path = pathlib.PureWindowsPath(eg.PROJECT_ROOT / "docs/adr/README.md")
    assert eg.repo_path(path) == "docs/adr/README.md"


def test_checkout_paths_preserve_node_types_and_links():
    """Native separators used to split Git paths from the IDs used by edges."""
    graph = eg.build_graph()
    nodes = {n["id"]: n for n in graph["nodes"]}
    assert all("\\" not in n["id"] and "\\" not in n["path"] for n in graph["nodes"])
    assert nodes["scripts__new_branch_sh"]["type"] == "script"
    assert nodes["docs__adr__0000_adr_template_md"]["type"] == "doc"

    edges = {(e["source"], e["type"], e["target"]) for e in graph["edges"]}
    assert ("docs__adr__README_md", "references", "docs__adr__0000_adr_template_md") in edges
    assert ("snakefile_main", "includes", "workflow__rules__analysis_smk") in edges
    assert ("rule__generate_report", "defined_in", "workflow__rules__analysis_smk") in edges


def test_research_half_is_connected():
    g = eg.build_graph()
    ids = {n["id"] for n in g["nodes"]}
    research_ids = {n["id"] for n in g["nodes"] if n["group"] == "research"}
    real = [e for e in g["edges"]
            if e["type"] != "contained_in"
            and (e["source"] in research_ids or e["target"] in research_ids)]
    assert len(real) > 10, f"research still nearly disconnected: {len(real)} real edges"
    # every edge endpoint is a real node (D3 forceLink safety)
    assert all(e["source"] in ids and e["target"] in ids for e in g["edges"])


def test_issue_tagging():
    g = eg.build_graph()
    by_path = {n.get("path"): n for n in g["nodes"] if n.get("path")}
    hit = [n for p, n in by_path.items() if "issue_218" in p and n.get("issue") == 218]
    assert hit, "expected nodes under issue_218_* to carry issue==218"
    # nodes outside any issue folder must not be tagged
    assert by_path.get("workflow/scripts/run_mhcflurry.py", {}).get("issue") is None


def test_resource_blob_is_gone():
    g = eg.build_graph()
    by_group = {}
    for n in g["nodes"]:
        by_group.setdefault(n["group"], []).append(n["type"])
    for grp, types in by_group.items():
        frac = types.count("resource") / len(types)
        assert frac < 0.40, f"group '{grp}' is {frac:.0%} unclassified 'resource'"


def test_git_tracked_paths_surfaces_git_stderr(monkeypatch):
    """When `git ls-files` fails, the raised error includes git's own stderr so
    an exotic failure (e.g. a corrupt index) is diagnosable, not just the generic
    'not a git working tree' hint (#788 review)."""
    def _boom(*args, **kwargs):
        raise subprocess.CalledProcessError(
            returncode=128, cmd=["git", "ls-files"],
            stderr="fatal: not a git repository (or any of the parent directories)")
    monkeypatch.setattr(eg.subprocess, "run", _boom)
    with pytest.raises(RuntimeError, match="not a git repository"):
        eg.git_tracked_paths()


def test_gitignored_runtime_dirs_contribute_no_nodes():
    """Regression for #780: discovery must exclude gitignored runtime/data dirs
    (`references/`, `results/`, `logs/`, `data/`, `indices/`) so the atlas is
    identical between a clean checkout and a clone that has run the pipeline.
    All five are fully gitignored (zero tracked files), so a git-tracked walk
    must emit no node — dir or file — rooted under any of them. The set is
    illustrative, not exhaustive: the underlying `git ls-files` filter excludes
    *any* gitignored path by construction; these are the known offenders from
    the bug report."""
    g = eg.build_graph()
    gitignored_roots = {"references", "results", "logs", "data", "indices"}
    offenders = []
    for n in g["nodes"]:
        path = (n.get("path") or "").replace("\\", "/")
        if path and path.split("/", 1)[0] in gitignored_roots:
            offenders.append(path)
    assert not offenders, (
        f"gitignored runtime dirs leaked {len(offenders)} node(s) into the atlas: "
        f"{sorted(offenders)[:10]}")


def test_map_coverage_before_and_after_endpoint_guard():
    """The offline map lost app membership and four kinds of rule links at the guard."""
    files, dirs = eg.git_tracked_paths()
    app_paths = {path for path in files | dirs if path == 'app' or path.startswith('app/')}
    declarations = {
        f"rule__{name}": path
        for path in files if pathlib.PurePosixPath(path).match("workflow/rules/*.smk")
        for name in re.findall(r"^\s*rule\s+(\w+):", (eg.PROJECT_ROOT / path).read_text(encoding="utf-8"), re.M)
    }
    # These real cross-links include a dependency *into* an uncurated rule.
    expected = {
        ("rule__apply_calibrator", "depends_on", "rule__run_mhcflurry"),
        ("rule__apply_calibrator", "runs_in", "workflow__envs__python_yaml"),
        ("rule__assemble_contigs_wide", "depends_on", "rule__filter_junctions"),
        ("rule__assemble_contigs_wide", "runs_in", "workflow__envs__biotools_yaml"),
        ("rule__assemble_contigs_wide", "calls", "workflow__scripts__assemble_contigs_py"),
        ("rule__emit_orf_fasta", "depends_on", "rule__assemble_contigs_wide"),
        ("rule__emit_orf_fasta", "runs_in", "workflow__envs__python_yaml"),
        ("rule__emit_orf_fasta", "calls", "workflow__scripts__orf_fasta_from_contigs_py"),
        ("rule__run_tcrdock", "depends_on", "rule__apply_calibrator"),
    }
    expected.update((rule, "defined_in", eg.slug(path)) for rule, path in declarations.items())
    candidates, links = eg.collect_candidates()
    nodes = {n["id"]: n for n in candidates}
    assert len(nodes) == len(candidates)
    triples = {(e["source"], e["type"], e["target"]) for e in links}
    assert not [e for e in triples if e[0] not in nodes or e[2] not in nodes]
    assert expected <= triples
    roots = {key for key, node in nodes.items() if node["type"] == "root"}
    assert roots == {"pipeline_root", "infrastructure_root", "research_root", "docs_root", "config_root"}
    parents = {}
    for child, kind, parent in triples:
        if kind != "contained_in":
            continue
        # The viewer accepts root-first containment for the Snakefile.
        if child in roots:
            child, parent = parent, child
        assert child not in parents
        parents[child] = parent
    assert parents.keys() == nodes.keys() - roots
    for child in parents:
        seen = set()
        ancestor = child
        while ancestor not in roots:
            assert ancestor not in seen, child
            seen.add(ancestor)
            ancestor = parents[ancestor]
        assert ancestor == eg.GROUP_ROOT_ID[nodes[child]["group"]]
    for path in app_paths:
        key = eg.slug(path)
        assert nodes[key]["path"] == path
        assert nodes[key]["group"] == "infrastructure"
        assert parents[key] == (eg.slug(path.rpartition("/")[0]) if path != "app" else "infrastructure_root")
    for rule, path in declarations.items():
        assert nodes[rule]["path"] == path
        assert parents[rule] == eg.slug(path)

    graph = eg.build_graph()
    assert {node["id"] for node in graph["nodes"]} == nodes.keys()
    assert {(e["source"], e["type"], e["target"]) for e in graph["edges"]} == triples
