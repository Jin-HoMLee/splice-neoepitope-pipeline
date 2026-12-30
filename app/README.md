# Splice Workbench Phase 0

A local, read-only Streamlit adapter over the existing Snakemake pipeline artifacts.

## Scope

Phase 0 provides:

- an offline synthetic demo with no network or subprocess;
- Explore and Configure modes;
- drillable funnel, candidate, structure-unavailable, provenance, and DAG surfaces;
- a typed allowlist for the 10-read default and acknowledged 5-read sensitivity preset;
- exact Snakemake dry-run argv preview using one `--configfile` list and `--` before the target;
- native HISAT2 as the only executable-profile preview;
- no browser uploads, arbitrary YAML/shell, GPU, cloud, remote storage, or TCRdock execution.

The synthetic presenter rows are illustrative UI fixtures. They are not MHCflurry predictions and make no clinical claim.

## Run

Create a dedicated UI environment, separate from the Snakemake and per-rule environments:

```bash
python -m venv app/.venv
app/.venv/bin/pip install -r app/requirements.txt
app/.venv/bin/streamlit run app/streamlit_app.py --server.address 127.0.0.1
```

The demo is read-only. Configure mode validates and previews; it does not launch Snakemake in Phase 0.

### Windows: `demo fixture checksum mismatch` after an update

Git can leave CRLF line endings in `app/demo/demo.json` even when `git status`
is clean. The demo checksum checks the exact file bytes, including line endings.

Leave the original checkout and its staged and unstaged edits intact. From the
repository root, create a fresh checkout of the same revision in a new sibling
folder (this requires extra disk space):

```bash
git worktree add --detach ../splice-demo HEAD
cd ../splice-demo
```

Run the demo from the new checkout. Git writes the bundled file with LF line
endings there. Keep the original checksum and leave the demo file unedited.

## Test

```bash
workflow/tests/.venv/bin/python -m pytest app/tests
```

The tests do not require Streamlit. Run them in a Git checkout so the demo
integrity test can exercise automatic line-ending conversion.

For the separate embedded layout check, leave the local demo running on port
8501. In the UI environment with Playwright and Chromium installed, run
`python app/tests/verify_embedded.py`. Set `BROWSER_CHANNEL=msedge` to use
installed Edge instead. This checks Mode against the header at two desktop
sizes and one narrow size on the synthetic Overview.

## Cytoscape and ELK boundary

`app/dag_component.py` is the offline component boundary and Phase 0 fallback. It receives validated nodes and edges only and implements the approved read-only graph behavior. The production custom-component bundle must vendor and version-pin Cytoscape.js and ELK.js locally before replacing the fallback; runtime CDN loading is not allowed.
