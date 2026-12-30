"""Offline graph component boundary for the selected Cytoscape + ELK renderer.

The Phase 0 Python shell supplies only validated node/edge data. The bundled HTML
fallback keeps the demo usable before the optional frontend bundle is built; the
frontend contract and pinned dependencies live under components/cytoscape_elk.
"""

import html
import json
from typing import Any, Dict, List

NODES: List[Dict[str, Any]] = [
    {"id": "samples", "label": "Sample staging", "layer": "input", "x": 30, "y": 145, "rule": "create_alignment_manifest"},
    {"id": "refs", "label": "Reference bundle", "layer": "input", "x": 30, "y": 45, "rule": "build_reference_junctions"},
    {"id": "align", "label": "HISAT2 alignment", "layer": "intermediate", "x": 240, "y": 145, "rule": "hisat2_align"},
    {"id": "filter", "label": "Origin filter", "layer": "intermediate", "x": 425, "y": 145, "rule": "filter_junctions"},
    {"id": "peptides", "label": "Peptides", "layer": "intermediate", "x": 610, "y": 145, "rule": "translate_peptides"},
    {"id": "hla", "label": "HLA genotype", "layer": "intermediate", "x": 425, "y": 270, "rule": "aggregate_hla_alleles"},
    {"id": "mhc", "label": "MHC presentation", "layer": "intermediate", "x": 795, "y": 145, "rule": "run_mhcflurry"},
    {"id": "report", "label": "Report artifacts", "layer": "output", "x": 980, "y": 145, "rule": "generate_report"},
]
EDGES = [
    ("refs", "align"), ("samples", "align"), ("align", "filter"),
    ("filter", "peptides"), ("samples", "hla"), ("peptides", "mhc"),
    ("hla", "mhc"), ("mhc", "report"),
]


def _inspector() -> str:
    labels = {node["id"]: html.escape(node["label"]) for node in NODES}

    def neighbors(side, steps):
        items = "".join(f"<li>{labels[step]}</li>" for step in steps) or "<li>None</li>"
        return f'<div><b>{side}</b><ul aria-label="{side}">{items}</ul></div>'

    options = []
    details = []
    for node in NODES:
        step = node["id"]
        selected = ' selected="selected"' if step == "samples" else ""
        options.append(f'<option value="{step}"{selected}>{labels[step]}</option>')
        before = neighbors("Before", (a for a, b in EDGES if b == step))
        after = neighbors("After", (b for a, b in EDGES if a == step))
        details.append(
            f'<template id="details-{step}">'
            f'<div class="rule"><b>Rule</b> <code>{html.escape(node["rule"])}</code></div>'
            f'{before}{after}</template>'
        )
    return f"""
    <div class="inspector">
      <div class="picker"><label for="step">Step</label>
        <select id="step"><option value="" disabled="disabled">Choose a step</option>{''.join(options)}</select>
      </div>
      <div role="status" aria-live="polite" aria-atomic="true" id="details"></div>
      <template id="details-"><span class="summary">All {len(NODES)} steps shown. No step selected.</span></template>
      {''.join(details)}
    </div>
    """


def render_dag(components: Any, *, height: int = 510) -> None:
    """Render the read-only offline graph without returning executable actions."""
    positions = {node["id"]: node for node in NODES}
    lines = []
    for source, target in EDGES:
        a, b = positions[source], positions[target]
        x1, y1 = a["x"] + 130, a["y"] + 33
        x2, y2 = b["x"], b["y"] + 33
        lines.append(
            f'<path class="edge" data-source="{source}" data-target="{target}" '
            f'd="M{x1} {y1} C{(x1+x2)//2} {y1} {(x1+x2)//2} {y2} {x2} {y2}" />'
        )
    buttons = []
    for node in NODES:
        buttons.append(
            '<button class="node layer-{layer}" data-id="{id}" data-rule="{rule}" aria-label="{label}" '
            'aria-describedby="type-{id}" style="left:{x}px;top:{y}px">'
            '<small id="type-{id}">{layer}</small><strong>{label}</strong></button>'.format(
                **{key: html.escape(str(value)) for key, value in node.items()}
            )
        )
    payload = html.escape(json.dumps({"nodes": NODES, "edges": EDGES}))
    document = f"""
    <style>
      *{{box-sizing:border-box}} body{{margin:0;font-family:Inter,system-ui;color:#172033}}
      .toolbar,.legend{{display:flex;gap:12px;align-items:center;padding:8px 10px;border:1px solid #d8dbea;background:#fff}}
      .toolbar{{border-radius:12px 12px 0 0;justify-content:space-between}} .toolbar span{{font-size:12px;color:#697386}}
      .legend{{border-top:0;font-size:11px;color:#697386}} .legend i{{width:12px;height:12px;border-radius:4px;display:inline-block;margin-right:4px}}
      .canvas{{flex:1;min-height:0;overflow:auto;position:relative;border:1px solid #d8dbea;border-top:0;background:#f8fafc radial-gradient(#d7dbea 1px,transparent 1px);background-size:18px 18px}}
      .stage{{position:relative;width:1150px;height:380px}} svg{{position:absolute;inset:0;width:1150px;height:380px}}
      .edge{{fill:none;stroke:#7c3aed;stroke-width:2.2;transition:.15s}} .edge.dim{{opacity:.1}} .edge.focus{{stroke-width:3.5}}
      .node{{position:absolute;width:130px;height:66px;border:2px solid;border-radius:13px;text-align:left;padding:9px;background:#fff;cursor:pointer;transition:.15s}}
      .node small{{display:block;text-transform:uppercase;font-size:8px;font-weight:900;letter-spacing:.08em}} .node strong{{font-size:11px}}
      .layer-input{{border-color:#2563eb;background:#eff6ff}} .layer-intermediate{{border-color:#7c3aed;background:#faf8ff}} .layer-output{{border-color:#15803d;background:#ecfdf3}}
      .node.dim{{opacity:.15}} .node.selected{{outline:3px solid #f0c66c;outline-offset:2px}}
      button.control{{border:1px solid #d8dbea;border-radius:7px;background:#fff;padding:5px 8px}}
      body{{height:100vh;display:flex;flex-direction:column}}
      .controls,.picker{{display:flex;align-items:center;gap:6px;white-space:nowrap}}
      .inspector{{display:flex;align-items:flex-start;gap:16px;padding:12px;border:1px solid #d8dbea;border-top:0;border-radius:0 0 12px 12px;font-size:14px}}
      .picker label,.inspector b{{font-weight:600}}
      select{{font:inherit;color:inherit;background:white;border:1px solid #9ca8bd;border-radius:6px;padding:6px}}
      #details{{display:grid;grid-template-columns:auto 1fr 1fr;gap:8px 18px;flex:1}}
      .summary{{grid-column:1/-1}}
      .rule code{{display:block;font-size:13px;overflow-wrap:anywhere}}
      ul{{margin:0;padding:0;list-style:none}}
      button:focus-visible,select:focus-visible,.node:focus-visible{{opacity:1;outline:var(--ring,3px) solid #064bc4;outline-offset:2px;transition:none}}
      .node{{scroll-margin:8px}} .node.selected{{border-color:#804000}}
      @media(max-width:850px){{
        .inspector{{flex-direction:column;align-items:stretch;gap:8px}}
        #details{{grid-template-columns:1fr 1fr}}
        .rule{{grid-column:1/-1}} .rule code{{display:inline}}
        .picker select{{flex:1;min-width:0}}
      }}
    </style>
    <div class="toolbar"><div><b>Cytoscape + ELK graph contract</b><br><span>offline read-only DAG</span></div><div class="controls"><button class="control" id="fit">Fit</button><button class="control" id="all">Show all</button></div></div>
    <div class="legend"><span><i style="background:#eff6ff;border:2px solid #2563eb"></i>Input</span><span><i style="background:#faf8ff;border:2px solid #7c3aed"></i>Intermediary</span><span><i style="background:#ecfdf3;border:2px solid #15803d"></i>Output</span></div>
    <div class="canvas" id="canvas"><div class="stage" id="stage"><svg viewBox="0 0 1150 380">{''.join(lines)}</svg>{''.join(buttons)}</div></div>
    {_inspector()}
    <script type="application/json" id="graph-data">{payload}</script>
    <script>
      const picker = document.getElementById('step');
      const details = document.getElementById('details');
      const nodes = document.querySelectorAll('.node');
      const edges = document.querySelectorAll('.edge');
      const canvas = document.getElementById('canvas');
      const stage = document.getElementById('stage');

      function select(id) {{
        picker.value = id;
        const adjacent = new Set([id]);
        edges.forEach(edge => {{
          const {{source, target}} = edge.dataset;
          const hit = source === id || target === id;
          if (hit) adjacent.add(source).add(target);
          edge.classList.toggle('focus', hit);
          edge.classList.toggle('dim', !!id && !hit);
        }});
        nodes.forEach(node => {{
          const selected = node.dataset.id === id;
          node.classList.toggle('selected', selected);
          node.classList.toggle('dim', !!id && !adjacent.has(node.dataset.id));
          if (selected) node.setAttribute('aria-current', 'step');
          else node.removeAttribute('aria-current');
        }});
        const template = document.getElementById('details-' + id);
        details.replaceChildren(template.content.cloneNode(true));
      }}

      function activate(id) {{
        select(id);
        // The inspector can shrink the canvas after Show all, hiding a lower step.
        document.querySelector('.selected').scrollIntoView({{block:'nearest', inline:'nearest'}});
      }}
      nodes.forEach(node => node.onclick = () => activate(node.dataset.id));
      picker.onchange = () => activate(picker.value);
      document.getElementById('all').onclick = event => {{
        event.currentTarget.focus();
        select('');
      }};
      function fit() {{
        if (!canvas.clientWidth || !canvas.clientHeight) return;
        const scale = Math.min(canvas.clientWidth / stage.offsetWidth, canvas.clientHeight / stage.offsetHeight);
        stage.style.zoom = scale;
        stage.style.setProperty('--ring', `${{3 / scale}}px`);
        canvas.scrollTo(0, 0);
      }}
      const resize = new ResizeObserver(fit);
      document.getElementById('fit').onclick = () => {{
        fit();
        resize.observe(canvas);
      }};
      select(picker.value);
    </script>
    """
    components.html(document, height=height, scrolling=False)
