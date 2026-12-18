# SPDX-License-Identifier: Apache-2.0
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Standalone interactive dashboard compiler for ChEMBL.

Combines molecular properties, 3D conformers, an Interactive Relationship Node
Map, bioactivity distributions, clinical indications/mechanisms, and similarity
heatmaps into an interactive, theme-responsive HTML5 dashboard application
(dashboard.html).
"""

from __future__ import annotations

import argparse
import html
import json
import re
from typing import Any

from _common import (
    CHEMBL_RELEASE,
    COLOR_AMBER,
    COLOR_EMERALD,
    COLOR_INDIGO,
    COLOR_TEAL,
    build_dashboard_payload,
    configure_stdio,
    format_phase_label,
    load_json_object_cli,
    load_text_file_cli,
    non_empty_str,
    parse_clinical_phase,
    resolve_clinical_data,
    sanitize_json_payload,
    to_relative_path,
    write_text_file,
)
from visualize_bioactivity import render_bioactivity_card
from visualize_compound import render_compound_card, sanitize_svg
from visualize_similarity import render_similarity_gallery

_SCRIPT_TAG_RE = re.compile(r"<(?=script\b)", re.IGNORECASE)
_MAX_CLINICAL_ROWS = 8
_CHEMBL_DISPLAY_RELEASE = CHEMBL_RELEASE.replace("_", " ")

_THEME_BUTTON_SPECS = (
    (
        "themeBtnLight",
        "light",
        "Light theme",
        '<circle cx="12" cy="12" r="4"></circle>'
        '<path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"></path>',
    ),
    (
        "themeBtnDark",
        "dark",
        "Dark theme",
        '<path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path>',
    ),
    (
        "themeBtnSystem",
        "system",
        "System theme",
        '<rect x="2" y="3" width="20" height="14" rx="2"></rect>'
        '<path d="M8 21h8M12 17v4"></path>',
    ),
)

_DISCLAIMER_TEXT = (
    "Disclaimer: ChEMBL bioactivity values, molecular properties, and"
    " predicted data are aggregated from scientific literature and"
    " high-throughput screening assays. They are intended for research and"
    " informational purposes only and must be experimentally validated before"
    " medicinal, diagnostic, or clinical application."
)

_CITATION_ZDRAZIL = (
    "Zdrazil, B. et al. The ChEMBL Database in 2023: a drug discovery"
    " platform spanning multiple bioactivity data types and time periods."
    " Nucleic Acids Research 52, D1180-D1192 (2024). doi:10.1093/nar/gkad1004"
)

_CITATION_DAVIES = (
    "Davies, M. et al. ChEMBL web services: streamlining access to drug"
    " discovery data and utilities. Nucleic Acids Research 43, W612-W620"
    " (2015). doi:10.1093/nar/gkv352"
)

_CLINICAL_PHASES = (
    ("Preclinical", 0),
    ("Phase I", 1),
    ("Phase II", 2),
    ("Phase III", 3),
    ("Approved", 4),
)


def _render_theme_selector_html() -> str:
  """Render the icon-only 3-way Light / Dark / System theme selector (zero visible text)."""
  buttons = "\n".join(
      f"""          <button type="button" id="{btn_id}" class="theme-selector-btn" data-theme="{mode}" title="{label}" aria-label="{label}" aria-pressed="false">
            <svg viewBox="0 0 24 24" aria-hidden="true" width="15" height="15" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round">{svg_body}</svg>
          </button>"""
      for btn_id, mode, label, svg_body in _THEME_BUTTON_SPECS
  )
  return f"""        <div id="themeSelector" class="theme-selector" role="group" aria-label="Color theme">
{buttons}
        </div>"""


def _render_timeline_nodes(curr_phase: int, first_approval: Any) -> str:
  nodes = []
  for name, level in _CLINICAL_PHASES:
    is_completed = level <= curr_phase and curr_phase > 0
    is_current = level == curr_phase
    if is_completed:
      dot_style = f"background-color:{COLOR_EMERALD};border-color:{COLOR_EMERALD};color:#FFFFFF;"
    elif is_current:
      dot_style = f"background-color:{COLOR_TEAL};border-color:{COLOR_TEAL};color:#FFFFFF;"
    else:
      dot_style = "background-color:var(--bg-page);border-color:var(--border);color:var(--text-secondary);"

    approval_note = (
        f'<span class="stage-meta">First Approval {html.escape(str(first_approval))}</span>'
        if (level == 4 and first_approval)
        else ""
    )
    nodes.append(
        f"""
        <div class="stage-step">
          <div class="stage-node" style="{dot_style}">{level}</div>
          <span class="stage-label">{name}</span>
          {approval_note}
        </div>
        """
    )
  return "".join(nodes)


def _render_mechanism_rows(mechanisms: list[dict[str, Any]]) -> str:
  valid = [m for m in (mechanisms if isinstance(mechanisms, (list, tuple)) else ()) if isinstance(m, dict)]
  rows = [
      f"""
        <tr class="table-row">
          <td class="cell-mono" style="font-weight:600">{html.escape(str(mech.get("mechanism_of_action") or "Unknown Mechanism"))}</td>
          <td class="cell-mono" style="color:{COLOR_TEAL};font-weight:600">{html.escape(str(mech.get("action_type") or "MODULATOR"))}</td>
          <td class="cell-mono">{html.escape(str(mech.get("target_name") or "Target"))}</td>
          <td class="cell-mono mono-secondary">{html.escape(str(mech.get("target_chembl_id") or "-"))}</td>
        </tr>
        """
      for mech in valid[:_MAX_CLINICAL_ROWS]
  ]
  return "".join(rows) if rows else '<tr><td colspan="4" class="empty-table-cell">No mechanism annotations recorded</td></tr>'


def _render_indication_rows(indications: list[dict[str, Any]]) -> str:
  valid = [i for i in (indications if isinstance(indications, (list, tuple)) else ()) if isinstance(i, dict)]
  rows = [
      f"""
        <tr class="table-row">
          <td class="cell-mono" style="font-weight:600">{html.escape(str(ind.get("mesh_heading") or ind.get("efo_term") or "Indication"))}</td>
          <td class="cell-mono mono-secondary">{html.escape(str(ind.get("atc_code") or "-"))}</td>
          <td class="cell-mono" style="color:{COLOR_EMERALD};font-weight:600">{html.escape(format_phase_label(ind.get("max_phase_for_ind"), default="Clinical"))}</td>
        </tr>
        """
      for ind in valid[:_MAX_CLINICAL_ROWS]
  ]
  return "".join(rows) if rows else '<tr><td colspan="3" class="empty-table-cell">No clinical indications recorded</td></tr>'


def render_clinical_tracker(
    compound_data: dict[str, Any] | None,
    drug_data: dict[str, Any] | None,
) -> str:
  """Render flat Bento clinical development timeline, mechanisms, and indications."""
  mol = compound_data or {}
  max_phase = mol.get("max_phase")
  mechanisms, indications = resolve_clinical_data(compound_data, drug_data)

  if max_phase is None and not mechanisms and not indications:
    return ""

  curr_phase = parse_clinical_phase(max_phase)

  return f"""
<section class="bento-panel" id="clinical-section">
  <div class="bento-header">
    <div class="header-title-group">
      <h2 class="panel-title">Clinical Development &amp; Target Mechanisms</h2>
      <span class="mono-meta">Max Clinical Stage: Phase {html.escape(str(curr_phase))}</span>
    </div>
  </div>

  <div class="stage-timeline-bar">
    {_render_timeline_nodes(curr_phase, mol.get("first_approval"))}
  </div>

  <div class="bento-grid-2">
    <div class="bento-cell no-padding">
      <div class="subcell-toolbar padded-toolbar">
        <h3 class="cell-title">Mechanisms of Action</h3>
      </div>
      <div class="table-scroll-container">
        <table class="data-table">
          <thead>
            <tr>
              <th>Mechanism</th>
              <th>Action</th>
              <th>Target</th>
              <th>Target ID</th>
            </tr>
          </thead>
          <tbody>
            {_render_mechanism_rows(mechanisms)}
          </tbody>
        </table>
      </div>
    </div>

    <div class="bento-cell no-padding">
      <div class="subcell-toolbar padded-toolbar">
        <h3 class="cell-title">Clinical Indications</h3>
      </div>
      <div class="table-scroll-container">
        <table class="data-table">
          <thead>
            <tr>
              <th>Indication (MeSH / EFO)</th>
              <th>ATC Classification</th>
              <th>Stage</th>
            </tr>
          </thead>
          <tbody>
            {_render_indication_rows(indications)}
          </tbody>
        </table>
      </div>
    </div>
  </div>
</section>
"""


def render_relationship_node_map_section() -> str:
  """Render the Interactive Relationship Node Map component."""
  return f"""
<section class="bento-panel" id="relationship-map-section">
  <div class="bento-header">
    <div class="header-title-group">
      <h2 class="panel-title">Interactive Relationship Node Map</h2>
      <span class="mono-meta">Tanimoto Structural Similarity Topology</span>
    </div>
    <div class="control-group">
      <button type="button" onclick="zoomNetwork(1.25)" class="btn-control" title="Zoom In Node Map">Zoom In</button>
      <button type="button" onclick="zoomNetwork(0.8)" class="btn-control" title="Zoom Out Node Map">Zoom Out</button>
      <button type="button" onclick="resetPhysicsPositions()" class="btn-control" title="Reset Node Map View">Reset View</button>
      <button type="button" onclick="perturbPhysicsGraph()" class="btn-control">Perturb</button>
      <button type="button" id="physics-toggle-btn" aria-pressed="false" onclick="togglePhysicsSimulation()" class="btn-control">Pause</button>
    </div>
  </div>

  <div class="bento-subcell">
    <div class="viz-viewport-network">
      <svg id="physics-viewport" class="network-svg" viewBox="0 0 680 310" preserveAspectRatio="xMidYMid meet"></svg>
      <div id="physics-tooltip" class="network-tooltip hidden"></div>
    </div>
    <div class="viz-legend">
      <span class="mono-meta">Drag any node to inspect connectivity &middot; Scroll or use controls to zoom.</span>
      <div class="viz-legend-inline">
        <span class="legend-item"><span class="legend-dot" style="background:{COLOR_INDIGO}"></span>Query Compound</span>
        <span class="legend-item"><span class="legend-dot" style="background:{COLOR_EMERALD}"></span>High Similarity (&ge;90%)</span>
        <span class="legend-item"><span class="legend-dot" style="background:{COLOR_TEAL}"></span>Primary Analog (85&ndash;89%)</span>
        <span class="legend-item"><span class="legend-dot" style="background:{COLOR_AMBER}"></span>Moderate Analog (&lt;85%)</span>
      </div>
    </div>
  </div>
</section>
"""


def build_full_dashboard(
    title: str,
    compound_data: dict[str, Any] | None = None,
    sdf_content: str | None = None,
    svg_content: str | None = None,
    activity_data: dict[str, Any] | None = None,
    drug_data: dict[str, Any] | None = None,
    similarity_data: dict[str, Any] | None = None,
    query_context: dict[str, Any] | None = None,
) -> str:
  """Assemble the complete interactive HTML dashboard."""
  sanitized_svg = sanitize_svg(svg_content) if svg_content else None

  compound_section = (
      render_compound_card(compound_data, sdf_content, sanitized_svg)
      if compound_data
      else ""
  )
  relationship_map_section = (
      render_relationship_node_map_section()
      if (compound_data or similarity_data)
      else ""
  )
  clinical_section = render_clinical_tracker(compound_data, drug_data)
  bioactivity_section = (
      render_bioactivity_card(activity_data) if activity_data else ""
  )
  similarity_section = (
      render_similarity_gallery(similarity_data) if similarity_data else ""
  )

  embedded_payload = build_dashboard_payload(
      title=title,
      disclaimer=_DISCLAIMER_TEXT,
      query_context=query_context,
      compound_data=compound_data,
      sdf_content=sdf_content,
      svg_content=sanitized_svg,
      activity_data=activity_data,
      drug_data=drug_data,
      similarity_data=similarity_data,
  )
  json_str = (
      json.dumps(sanitize_json_payload(embedded_payload), separators=(",", ":"), allow_nan=False)
      .replace("<", "\\u003c")
      .replace(">", "\\u003e")
      .replace("&", "\\u0026")
  )
  raw_sdf = sdf_content or ""
  if "<" in raw_sdf:
    safe_sdf = _SCRIPT_TAG_RE.sub(
        r"<\\",
        raw_sdf.replace("</", "<\\/").replace("<!--", "<\\!--"),
    )
  else:
    safe_sdf = raw_sdf

  ctx = query_context if isinstance(query_context, dict) else {}
  safe_title = str(title)
  q_type = str(ctx.get("type") or ("Compound Lookup" if compound_data else "Analytics Query"))
  q_val = ctx.get("value") or (compound_data.get("molecule_chembl_id") if isinstance(compound_data, dict) else None) or safe_title

  return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8"/>
  <meta name="viewport" content="width=device-width, initial-scale=1.0"/>
  <meta name="description" content="Interactive ChEMBL molecular structure, bioactivity potency, and chemical similarity analytics dashboard for {html.escape(safe_title)}."/>
  <title>{html.escape(safe_title)} - ChEMBL Analytics</title>

  <script>
{_THEME_INIT_JS}  </script>

  <!-- Typography Pairing: DM Sans & IBM Plex Mono -->
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/@fontsource/dm-sans@5.0.0/index.min.css"/>
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/@fontsource/ibm-plex-mono@5.0.0/index.min.css"/>

  <style>
{_DASHBOARD_CSS}  </style>
</head>
<body>
  <!-- Top Application Header -->
  <header class="app-header">
    <div class="header-inner">
      <div class="brand-hierarchy">
        <h1 class="page-title">{html.escape(safe_title)}</h1>
        <span class="query-tag">{html.escape(q_type)}: {html.escape(str(q_val))} &middot; {_CHEMBL_DISPLAY_RELEASE}</span>
      </div>
      <div class="header-controls">
        <button type="button" id="export-json-btn" onclick="exportDataJSON()" class="btn-control">Export JSON</button>
        <!-- 3-Way Icon-Only Theme Selector (Light / Dark / System) -->
{_render_theme_selector_html()}
      </div>
    </div>
  </header>

  <!-- Main Dashboard Workspace -->
  <main class="workspace-container">
    {compound_section}
    {relationship_map_section}
    {clinical_section}
    {bioactivity_section}
    {similarity_section}
  </main>

  <!-- Academic Citations & Compliance Footer -->
  <footer class="app-footer">
    <div class="footer-inner">
      <p>{html.escape(_DISCLAIMER_TEXT)}</p>
      <p><strong>References:</strong> {html.escape(_CITATION_ZDRAZIL)} | {html.escape(_CITATION_DAVIES)}</p>
      <div class="footer-meta-row">
        <span>chembl-database-visualize</span>
        <span>EMBL-EBI ChEMBL (CC BY-SA 3.0 / 4.0)</span>
      </div>
    </div>
  </footer>

  <!-- Embedded Raw 3D SDF Conformer Coordinates -->
  <script id="sdf-data" type="text/plain">
{safe_sdf}
  </script>

  <!-- Embedded Dashboard Raw Payload -->
  <script id="dashboard-data" type="application/json">
{json_str}
  </script>

  <!-- Client-Side Interactive State & Visualization Engine -->
  <script>
{_DASHBOARD_JS}  </script>
</body>
</html>
"""


def main() -> None:
  configure_stdio()
  parser = argparse.ArgumentParser(description="Generate comprehensive interactive HTML5 ChEMBL dashboard.")
  parser.add_argument("--compound_json", type=str, default=None, help="Path to compound JSON file")
  parser.add_argument("--sdf", type=str, default=None, help="Path to SDF 3D conformer file")
  parser.add_argument("--image", type=str, default=None, help="Path to SVG 2D structure file")
  parser.add_argument("--activity_json", type=str, default=None, help="Path to activity JSON file")
  parser.add_argument("--drug_json", type=str, default=None, help="Path to drug indication/mechanism JSON")
  parser.add_argument("--similarity_json", type=str, default=None, help="Path to similarity JSON file")
  parser.add_argument("--query_type", type=str, default=None, help="Query category label for header")
  parser.add_argument("--query_value", type=str, default=None, help="Query identifier or value for header")
  parser.add_argument("--title", type=str, default="ChEMBL Analytical Dashboard", help="Dashboard title")
  parser.add_argument("-o", "--output", type=non_empty_str, required=True, help="Output HTML file path")
  args = parser.parse_args()

  compound_data = load_json_object_cli(parser, args.compound_json, "--compound_json")
  sdf_content = load_text_file_cli(parser, args.sdf, "--sdf")
  svg_content = load_text_file_cli(parser, args.image, "--image")
  activity_data = load_json_object_cli(parser, args.activity_json, "--activity_json")
  drug_data = load_json_object_cli(parser, args.drug_json, "--drug_json")
  similarity_data = load_json_object_cli(parser, args.similarity_json, "--similarity_json")

  query_context = {
      k: v
      for k, v in (("type", args.query_type), ("value", args.query_value))
      if v
  } or None

  dashboard_html = build_full_dashboard(
      title=args.title,
      compound_data=compound_data,
      sdf_content=sdf_content,
      svg_content=svg_content,
      activity_data=activity_data,
      drug_data=drug_data,
      similarity_data=similarity_data,
      query_context=query_context,
  )

  write_text_file(args.output, dashboard_html)
  print(f"Generated standalone dashboard HTML at {to_relative_path(args.output)}")


# Runs synchronously in <head> before first paint to prevent a light/dark flash (FOUC).
_THEME_INIT_JS = r"""    (function () {
      let mode = 'system';
      try {
        const saved = window.localStorage ? window.localStorage.getItem('chembl-theme') : null;
        if (saved === 'light' || saved === 'dark' || saved === 'system') {
          mode = saved;
        }
      } catch (e) {
        // Sandboxed iframes may throw SecurityError when accessing localStorage.
      }
      const prefersDark = Boolean(window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches);
      const isDark = mode === 'dark' || (mode === 'system' && prefersDark);
      const htmlEl = document.documentElement;
      htmlEl.classList.toggle('dark', isDark);
      htmlEl.setAttribute('data-theme', isDark ? 'dark' : 'light');
      htmlEl.setAttribute('data-theme-mode', mode);
    })();
"""

_DARK_THEME_VARS = """      --bg-page: #0D0E11;
      --bg-surface: #16171D;
      --border: #292A30;
      --text-primary: #ECE8E2;
      --text-secondary: #9A9895;
      --chart-grid: #292A30;"""

_DASHBOARD_CSS = r"""    /* =========================================================================
       Color Tokens & Theme Specification
       Light Mode:
         Background: #FAFAF9 | Surface: #FFFFFF | Border: #E7E5E4
         Text Primary: #1C1917 | Text Secondary: #787774
       Dark Mode:
         Background: #0D0E11 | Surface: #16171D | Border: #292A30
         Text Primary: #ECE8E2 | Text Secondary: #9A9895
       Data Visualization Palette:
         Vibrant Teal: #0D9488 | Energetic Amber: #D97706
         Vivid Indigo: #4F46E5 | Functional Emerald: #059669
         Deep Rose: #E11D48
       ========================================================================= */
    :root,
    html[data-theme="light"] {
      --bg-page: #FAFAF9;
      --bg-surface: #FFFFFF;
      --border: #E7E5E4;
      --text-primary: #1C1917;
      --text-secondary: #787774;
      --chart-grid: #E7E5E4;

      --viz-teal: #0D9488;
      --viz-amber: #D97706;
      --viz-indigo: #4F46E5;
      --viz-emerald: #059669;
      --viz-rose: #E11D48;

      --font-sans: 'DM Sans', -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif;
      --font-mono: 'IBM Plex Mono', ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
    }

    html.dark,
    body.dark,
    html[data-theme="dark"] {
""" + _DARK_THEME_VARS + r"""
    }

    /* No-JS / pre-hydration fallback for OS dark preference when light is not explicitly set. */
    @media (prefers-color-scheme: dark) {
      :root:not([data-theme="light"]) {
""" + _DARK_THEME_VARS + r"""
      }
    }

    *, *::before, *::after {
      box-sizing: border-box;
      margin: 0;
      padding: 0;
    }

    body {
      background-color: var(--bg-page);
      color: var(--text-primary);
      font-family: var(--font-sans);
      font-size: 14px;
      line-height: 1.5;
      min-height: 100vh;
      display: flex;
      flex-direction: column;
      -webkit-font-smoothing: antialiased;
      transition: background-color 0.15s ease, color 0.15s ease;
    }

    /* Top Navigation Bar */
    .app-header {
      background-color: var(--bg-surface);
      border-bottom: 1px solid var(--border);
      position: sticky;
      top: 0;
      z-index: 40;
    }

    .header-inner {
      max-width: 1320px;
      margin: 0 auto;
      padding: 0 24px;
      height: 58px;
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 16px;
    }

    .brand-hierarchy {
      display: flex;
      align-items: baseline;
      gap: 12px;
      flex-wrap: wrap;
    }

    .page-title {
      font-size: 17px;
      font-weight: 700;
      letter-spacing: -0.02em;
      color: var(--text-primary);
    }

    .query-tag {
      font-family: var(--font-mono);
      font-size: 12px;
      color: var(--text-secondary);
    }

    .header-controls {
      display: flex;
      align-items: center;
      gap: 10px;
    }

    /* Segmented 3-Way Icon-Only Theme Selector */
    .theme-selector {
      display: inline-flex;
      align-items: center;
      gap: 2px;
      padding: 2px;
      border-radius: 7px;
      border: 1px solid var(--border);
      background-color: var(--bg-page);
    }

    .theme-selector-btn {
      width: 28px;
      height: 28px;
      border: none;
      border-radius: 5px;
      background-color: transparent;
      color: var(--text-secondary);
      display: inline-flex;
      align-items: center;
      justify-content: center;
      cursor: pointer;
      padding: 0;
      transition: background-color 0.15s ease, color 0.15s ease;
    }

    .theme-selector-btn:hover {
      background-color: var(--bg-surface);
      color: var(--text-primary);
    }

    .theme-selector-btn:focus-visible {
      outline: 2px solid var(--viz-teal);
      outline-offset: 1px;
    }

    .theme-selector-btn.active,
    .theme-selector-btn[aria-pressed="true"] {
      background-color: var(--viz-teal);
      color: #FFFFFF;
    }

    .theme-selector-btn svg {
      display: block;
      pointer-events: none;
    }

    /* Action & Control Buttons */
    .btn-control {
      font-family: var(--font-sans);
      font-size: 12px;
      font-weight: 500;
      padding: 5px 10px;
      border-radius: 6px;
      border: 1px solid var(--border);
      background-color: var(--bg-surface);
      color: var(--text-primary);
      cursor: pointer;
      transition: border-color 0.15s ease, color 0.15s ease, background-color 0.15s ease;
    }

    .btn-control:hover {
      border-color: var(--viz-teal);
      color: var(--viz-teal);
    }

    .btn-control:focus-visible {
      outline: 2px solid var(--viz-teal);
      outline-offset: 1px;
    }

    .btn-control.active {
      background-color: var(--viz-teal);
      border-color: var(--viz-teal);
      color: #FFFFFF;
    }

    /* Main Workspace Container */
    .workspace-container {
      max-width: 1320px;
      width: 100%;
      margin: 0 auto;
      padding: 24px;
      flex: 1;
    }

    /* Flat Bento Panel Architecture (No Card-in-Card Nesting) */
    .bento-panel {
      background-color: var(--bg-surface);
      border: 1px solid var(--border);
      border-radius: 8px;
      margin-bottom: 24px;
      overflow: hidden;
    }

    .bento-header {
      padding: 16px 20px;
      border-bottom: 1px solid var(--border);
      display: flex;
      align-items: center;
      justify-content: space-between;
      flex-wrap: wrap;
      gap: 12px;
    }

    .header-title-group {
      display: flex;
      align-items: baseline;
      gap: 12px;
      flex-wrap: wrap;
    }

    .panel-title {
      font-size: 16px;
      font-weight: 700;
      letter-spacing: -0.015em;
      color: var(--text-primary);
    }

    .mono-meta {
      font-family: var(--font-mono);
      font-size: 12px;
      color: var(--text-secondary);
    }

    .bento-grid-2 {
      display: grid;
      grid-template-columns: repeat(2, minmax(0, 1fr));
    }

    .bento-grid-5-7 {
      display: grid;
      grid-template-columns: 5fr 7fr;
    }

    @media (max-width: 960px) {
      .bento-grid-2,
      .bento-grid-5-7 {
        grid-template-columns: 1fr;
      }
    }

    .bento-cell {
      border-right: 1px solid var(--border);
      display: flex;
      flex-direction: column;
      min-width: 0;
    }

    .bento-cell:last-child {
      border-right: none;
    }

    .bento-split-vertical > .bento-subcell {
      border-bottom: 1px solid var(--border);
    }

    .bento-split-vertical > .bento-subcell:last-child {
      border-bottom: none;
    }

    .bento-subcell {
      padding: 18px 20px;
      display: flex;
      flex-direction: column;
      min-width: 0;
    }

    .bento-subcell.no-padding,
    .bento-cell.no-padding {
      padding: 0;
    }

    .subcell-toolbar {
      display: flex;
      align-items: center;
      justify-content: space-between;
      flex-wrap: wrap;
      gap: 8px;
      margin-bottom: 12px;
    }

    .padded-toolbar {
      padding: 14px 20px;
      margin-bottom: 0;
      border-bottom: 1px solid var(--border);
    }

    .cell-title {
      font-size: 12px;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      color: var(--text-secondary);
    }

    .control-group {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 6px;
    }

    /* Visualization Viewports */
    .viz-viewport-2d,
    .viz-viewport-3d,
    .viz-viewport-radar,
    .viz-viewport-hist {
      display: flex;
      align-items: center;
      justify-content: center;
      overflow: hidden;
      position: relative;
      cursor: grab;
    }

    .viz-viewport-2d:active,
    .viz-viewport-3d:active,
    .viz-viewport-radar:active,
    .viz-viewport-hist:active {
      cursor: grabbing;
    }

    .viz-viewport-2d {
      height: 240px;
    }

    .viz-viewport-3d {
      height: 256px;
      min-height: 256px;
      width: 100%;
      background-color: var(--bg-surface);
    }

    .viz-viewport-radar {
      height: 260px;
    }

    .viz-viewport-hist {
      height: 240px;
      padding: 12px 16px 16px;
    }

    .viz-viewport-network {
      height: 310px;
      width: 100%;
      position: relative;
      background-color: var(--bg-surface);
      border: 1px solid var(--border);
      border-radius: 6px;
      overflow: hidden;
    }

    .network-svg {
      width: 100%;
      height: 100%;
      display: block;
      cursor: grab;
    }

    .network-svg:active {
      cursor: grabbing;
    }

    .network-tooltip {
      position: absolute;
      padding: 6px 10px;
      border-radius: 6px;
      background-color: var(--bg-surface);
      border: 1px solid var(--border);
      color: var(--text-primary);
      font-family: var(--font-mono);
      font-size: 11px;
      pointer-events: none;
      z-index: 20;
    }

    .hidden {
      display: none !important;
    }

    .viz-legend {
      margin-top: 10px;
      padding-top: 10px;
      border-top: 1px solid var(--border);
      display: flex;
      align-items: center;
      justify-content: space-between;
      flex-wrap: wrap;
      gap: 10px;
      font-size: 11px;
      color: var(--text-secondary);
    }

    .viz-legend-inline {
      display: flex;
      align-items: center;
      flex-wrap: wrap;
      gap: 12px;
      font-size: 11px;
      color: var(--text-secondary);
      font-family: var(--font-mono);
    }

    .legend-item {
      display: inline-flex;
      align-items: center;
      gap: 6px;
    }

    .legend-dot {
      width: 8px;
      height: 8px;
      border-radius: 50%;
      display: inline-block;
    }

    /* Flat Descriptor Matrix (Hairline Divided) */
    .descriptor-matrix {
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      border-bottom: 1px solid var(--border);
    }

    @media (max-width: 600px) {
      .descriptor-matrix {
        grid-template-columns: repeat(2, minmax(0, 1fr));
      }
    }

    .descriptor-cell {
      padding: 14px 16px;
      border-right: 1px solid var(--border);
      border-bottom: 1px solid var(--border);
      display: flex;
      flex-direction: column;
      gap: 2px;
    }

    .descriptor-cell:nth-child(3n) {
      border-right: none;
    }

    .descriptor-cell:nth-last-child(-n+3) {
      border-bottom: none;
    }

    .descriptor-label {
      font-size: 11px;
      color: var(--text-secondary);
      font-weight: 500;
    }

    .descriptor-value {
      font-family: var(--font-mono);
      font-size: 16px;
      font-weight: 600;
      color: var(--text-primary);
    }

    .descriptor-value small {
      font-size: 11px;
      font-weight: 400;
      color: var(--text-secondary);
    }

    .descriptor-limit {
      font-family: var(--font-mono);
      font-size: 10px;
      color: var(--text-secondary);
    }

    .identifier-strip {
      padding: 12px 20px;
      display: flex;
      flex-direction: column;
      gap: 6px;
    }

    .identifier-row {
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 12px;
      font-size: 12px;
    }

    .identifier-key {
      color: var(--text-secondary);
      font-weight: 500;
    }

    .identifier-val {
      font-family: var(--font-mono);
      font-size: 11px;
      color: var(--text-primary);
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
      max-width: 380px;
    }

    /* Metric Strip */
    .metric-strip-4 {
      display: grid;
      grid-template-columns: repeat(4, minmax(0, 1fr));
      border-bottom: 1px solid var(--border);
    }

    @media (max-width: 720px) {
      .metric-strip-4 {
        grid-template-columns: repeat(2, minmax(0, 1fr));
      }
    }

    .metric-cell {
      padding: 14px 20px;
      border-right: 1px solid var(--border);
      display: flex;
      flex-direction: column;
      gap: 2px;
    }

    .metric-cell:last-child {
      border-right: none;
    }

    .metric-big {
      font-family: var(--font-mono);
      font-size: 20px;
      font-weight: 600;
      color: var(--text-primary);
    }

    /* Clinical Stage Timeline */
    .stage-timeline-bar {
      display: grid;
      grid-template-columns: repeat(5, minmax(0, 1fr));
      border-bottom: 1px solid var(--border);
      padding: 18px 20px;
      gap: 8px;
    }

    .stage-step {
      display: flex;
      flex-direction: column;
      align-items: center;
      text-align: center;
      gap: 6px;
    }

    .stage-node {
      width: 28px;
      height: 28px;
      border-radius: 50%;
      border: 1.5px solid var(--border);
      display: flex;
      align-items: center;
      justify-content: center;
      font-family: var(--font-mono);
      font-size: 12px;
      font-weight: 600;
    }

    .stage-label {
      font-size: 12px;
      font-weight: 600;
      color: var(--text-primary);
    }

    .stage-meta {
      font-family: var(--font-mono);
      font-size: 10px;
      color: var(--viz-emerald);
    }

    /* Monospace Data Tables (Thin horizontal dividers, no vertical borders) */
    .table-scroll-container {
      overflow-x: auto;
      max-height: 330px;
      overflow-y: auto;
    }

    .data-table {
      width: 100%;
      border-collapse: collapse;
      text-align: left;
      font-family: var(--font-mono);
      font-size: 12px;
    }

    .data-table thead th {
      position: sticky;
      top: 0;
      background-color: var(--bg-surface);
      color: var(--text-secondary);
      font-family: var(--font-mono);
      font-size: 11px;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      padding: 10px 14px;
      border-bottom: 1px solid var(--border);
      z-index: 10;
    }

    .data-table tbody tr.table-row {
      border-bottom: 1px solid var(--border);
    }

    .data-table tbody tr.table-row:last-child {
      border-bottom: none;
    }

    .cell-mono {
      padding: 10px 14px;
      font-family: var(--font-mono);
      font-size: 12px;
      color: var(--text-primary);
      white-space: nowrap;
    }

    .cell-truncate {
      max-width: 220px;
      overflow: hidden;
      text-overflow: ellipsis;
    }

    .mono-secondary {
      font-family: var(--font-mono);
      color: var(--text-secondary);
    }

    .heatmap-cell {
      font-weight: 600;
      text-align: right;
    }

    /* Critical / Violation Status Indicator */
    .status-alert {
      font-family: var(--font-mono);
      font-size: 11px;
      font-weight: 600;
      padding: 2px 8px;
      border-radius: 6px;
    }

    .alert-critical {
      color: var(--viz-rose);
      border: 1px solid var(--viz-rose);
      background-color: rgba(225, 29, 72, 0.08);
    }

    .alert-warning {
      color: var(--viz-amber);
      border: 1px solid var(--viz-amber);
      background-color: rgba(217, 119, 6, 0.08);
    }

    /* Filter Input & Range Sliders */
    .input-filter {
      font-family: var(--font-mono);
      font-size: 12px;
      padding: 6px 10px;
      border-radius: 6px;
      border: 1px solid var(--border);
      background-color: var(--bg-page);
      color: var(--text-primary);
      min-width: 190px;
      outline: none;
    }

    .input-filter:focus {
      border-color: var(--viz-teal);
    }

    .input-filter:focus-visible {
      outline: 2px solid var(--viz-teal);
      outline-offset: 1px;
    }

    .filter-controls-bar {
      display: flex;
      align-items: center;
      flex-wrap: wrap;
      gap: 16px;
    }

    .slider-group {
      display: flex;
      align-items: center;
      gap: 8px;
    }

    .slider-label {
      font-size: 12px;
      color: var(--text-secondary);
      font-weight: 500;
    }

    .range-slider {
      width: 110px;
      accent-color: var(--viz-teal);
      cursor: pointer;
    }

    .mono-slider-val {
      font-family: var(--font-mono);
      font-size: 12px;
      font-weight: 600;
      color: var(--viz-teal);
      min-width: 48px;
    }

    /* Flat Bento Analog Grid (Hairline Divided) */
    .analog-bento-grid {
      display: grid;
      grid-template-columns: repeat(auto-fill, minmax(240px, 1fr));
      border-top: 1px solid var(--border);
    }

    .analog-card {
      padding: 16px 18px;
      border-right: 1px solid var(--border);
      border-bottom: 1px solid var(--border);
      display: flex;
      flex-direction: column;
      justify-content: space-between;
      gap: 12px;
      background-color: var(--bg-surface);
    }

    .analog-id-row {
      display: flex;
      align-items: center;
      justify-content: space-between;
      margin-bottom: 4px;
    }

    .mono-id {
      font-family: var(--font-mono);
      font-size: 12px;
      font-weight: 600;
      color: var(--text-primary);
    }

    .mono-match {
      font-family: var(--font-mono);
      font-size: 11px;
      font-weight: 600;
    }

    .analog-name {
      font-size: 14px;
      font-weight: 700;
      color: var(--text-primary);
      margin-bottom: 8px;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }

    .sim-bar-track {
      width: 100%;
      height: 5px;
      border-radius: 3px;
      background-color: var(--border);
      overflow: hidden;
      margin-bottom: 10px;
    }

    .sim-bar-fill {
      height: 100%;
      border-radius: 3px;
    }

    .analog-smiles {
      font-family: var(--font-mono);
      font-size: 11px;
      color: var(--text-secondary);
      padding: 8px 0;
      border-top: 1px solid var(--border);
      border-bottom: 1px solid var(--border);
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }

    .analog-metrics-row {
      display: grid;
      grid-template-columns: repeat(3, 1fr);
      gap: 8px;
    }

    .analog-metric-pair {
      display: flex;
      flex-direction: column;
    }

    .mono-val {
      font-family: var(--font-mono);
      font-size: 12px;
      font-weight: 600;
      color: var(--text-primary);
    }

    .analog-footer-row {
      padding-top: 8px;
      border-top: 1px solid var(--border);
      font-size: 10px;
      overflow: hidden;
      text-overflow: ellipsis;
      white-space: nowrap;
    }

    .empty-state,
    .empty-table-cell {
      padding: 24px;
      text-align: center;
      font-family: var(--font-mono);
      font-size: 12px;
      color: var(--text-secondary);
    }

    /* Footer */
    .app-footer {
      border-top: 1px solid var(--border);
      background-color: var(--bg-surface);
      padding: 20px 24px;
      font-size: 11px;
      color: var(--text-secondary);
    }

    .footer-inner {
      max-width: 1320px;
      margin: 0 auto;
      display: flex;
      flex-direction: column;
      gap: 8px;
    }

    .footer-meta-row {
      display: flex;
      align-items: center;
      justify-content: space-between;
      flex-wrap: wrap;
      gap: 8px;
      padding-top: 8px;
      border-top: 1px solid var(--border);
      font-family: var(--font-mono);
    }
"""

_DASHBOARD_JS = r"""    // =========================================================================
    // 1. Safe Theme Management, Shared Helpers & XML Escaping
    // =========================================================================
    const XML_ESCAPE_MAP = {
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;'
    };

    function escapeXml(str) {
      return String(str ?? '').replace(/[&<>"']/g, c => XML_ESCAPE_MAP[c]);
    }

    function clampZoom(val, factor, min, max) {
      return Math.min(max, Math.max(min, +(val * factor).toFixed(3)));
    }

    function syncToggleButtonGroup(selector, dataAttr, activeValue) {
      document.querySelectorAll(selector).forEach(btn => {
        const isSelected = btn.getAttribute(dataAttr) === activeValue;
        btn.classList.toggle('active', isSelected);
        btn.setAttribute('aria-pressed', isSelected ? 'true' : 'false');
      });
    }

    function safeGetStorage(key) {
      try {
        return window.localStorage ? window.localStorage.getItem(key) : null;
      } catch (e) {
        return null;
      }
    }

    function safeSetStorage(key, val) {
      try {
        if (window.localStorage) {
          window.localStorage.setItem(key, val);
        }
      } catch (e) {
        // Ignore storage errors in sandboxed iframes
      }
    }

    const THEME_STORAGE_KEY = 'chembl-theme';
    const THEME_BTN_SELECTOR = '#themeSelector .theme-selector-btn';
    let currentThemeMode = 'system';

    function normalizeThemeMode(mode) {
      return mode === 'light' || mode === 'dark' || mode === 'system' ? mode : 'system';
    }

    function getSystemDarkMediaQuery() {
      return window.matchMedia ? window.matchMedia('(prefers-color-scheme: dark)') : null;
    }

    function resolveEffectiveDark(mode, prefersDarkOverride) {
      if (mode === 'dark') return true;
      if (mode === 'light') return false;
      if (typeof prefersDarkOverride === 'boolean') return prefersDarkOverride;
      const mql = getSystemDarkMediaQuery();
      return Boolean(mql && mql.matches);
    }

    function updateThemeButtons(mode) {
      syncToggleButtonGroup(THEME_BTN_SELECTOR, 'data-theme', mode);
    }

    function applyThemeMode(mode, options) {
      const opts = options || {};
      const normalized = normalizeThemeMode(mode);
      currentThemeMode = normalized;
      if (opts.persist) {
        safeSetStorage(THEME_STORAGE_KEY, normalized);
      }
      const isDark = resolveEffectiveDark(normalized, opts.prefersDarkOverride);
      const htmlEl = document.documentElement;
      htmlEl.classList.toggle('dark', isDark);
      htmlEl.setAttribute('data-theme', isDark ? 'dark' : 'light');
      htmlEl.setAttribute('data-theme-mode', normalized);
      if (document.body) {
        document.body.classList.toggle('dark', isDark);
      }
      updateThemeButtons(normalized);
    }

    (function initTheme() {
      applyThemeMode(safeGetStorage(THEME_STORAGE_KEY), { persist: false });

      document.querySelectorAll(THEME_BTN_SELECTOR).forEach(btn => {
        btn.addEventListener('click', () => {
          applyThemeMode(btn.getAttribute('data-theme'), { persist: true });
        });
      });

      const mediaQuery = getSystemDarkMediaQuery();
      if (!mediaQuery) return;
      const onSystemThemeChange = e => {
        if (currentThemeMode !== 'system') return;
        const override = e && typeof e.matches === 'boolean' ? e.matches : undefined;
        applyThemeMode('system', { persist: false, prefersDarkOverride: override });
      };
      if (typeof mediaQuery.addEventListener === 'function') {
        mediaQuery.addEventListener('change', onSystemThemeChange);
      } else if (typeof mediaQuery.addListener === 'function') {
        mediaQuery.addListener(onSystemThemeChange);
      }
    })();

    function exportDataJSON() {
      const rawEl = document.getElementById('dashboard-data');
      if (!rawEl) return;
      const blob = new Blob([rawEl.textContent], { type: 'application/json' });
      const url = URL.createObjectURL(blob);
      const a = document.createElement('a');
      a.href = url;
      a.download = 'chembl_dashboard_data.json';
      if (document.body && typeof document.body.appendChild === 'function') {
        document.body.appendChild(a);
      }
      a.click();
      if (a.parentNode && typeof a.parentNode.removeChild === 'function') {
        a.parentNode.removeChild(a);
      }
      setTimeout(() => URL.revokeObjectURL(url), 1000);
    }

    // =========================================================================
    // 2. Interactive Zoom & Pan Engine for SVG Viewports (chem2d, radar, hist)
    // =========================================================================
    const viewContainers = {
      chem2d: 'chem-svg-container',
      radar: 'radar-svg-container',
      hist: 'hist-svg-container'
    };

    const viewTransforms = {
      chem2d: { scale: 1.0, tx: 0, ty: 0 },
      radar: { scale: 1.0, tx: 0, ty: 0 },
      hist: { scale: 1.0, tx: 0, ty: 0 }
    };

    const viewElements = {};
    let activePanTarget = null;
    let panStartX = 0;
    let panStartY = 0;
    let panFramePending = false;
    let panListenersBound = false;

    function getTargetElements(target) {
      let cached = viewElements[target];
      if (!cached) {
        const id = viewContainers[target];
        const container = id ? document.getElementById(id) : null;
        if (!container) return null;
        const svg = container.querySelector('svg');
        if (svg) svg.style.transformOrigin = 'center center';
        cached = { container, svg };
        viewElements[target] = cached;
      }
      return cached;
    }

    function applyViewTransform(target, isDragging) {
      const els = getTargetElements(target);
      if (!els) return;
      const st = viewTransforms[target];
      els.container.setAttribute('data-zoom', String(st.scale));
      if (els.svg) {
        els.svg.style.transition = isDragging ? 'none' : 'transform 0.14s ease-out';
        els.svg.style.transform = `translate(${st.tx.toFixed(1)}px, ${st.ty.toFixed(1)}px) scale(${st.scale.toFixed(3)})`;
      }
    }

    function zoomView(target, factor) {
      const st = viewTransforms[target];
      if (!st) return;
      st.scale = clampZoom(st.scale, factor, 0.4, 4.0);
      applyViewTransform(target, false);
    }

    function resetView(target) {
      const st = viewTransforms[target];
      if (!st) return;
      st.scale = 1.0;
      st.tx = 0;
      st.ty = 0;
      applyViewTransform(target, false);
    }

    function initInteractivePanZoom() {
      Object.keys(viewContainers).forEach(target => {
        const els = getTargetElements(target);
        if (!els) return;
        const { container } = els;
        container.setAttribute('data-zoom', '1');
        if (container.__panZoomBound) return;
        container.__panZoomBound = true;

        container.addEventListener('wheel', e => {
          e.preventDefault();
          zoomView(target, e.deltaY < 0 ? 1.12 : 0.89);
        }, { passive: false });

        container.addEventListener('mousedown', e => {
          if (e.button !== undefined && e.button !== 0) return;
          activePanTarget = target;
          panStartX = e.clientX;
          panStartY = e.clientY;
        });
      });

      if (panListenersBound) return;
      panListenersBound = true;

      window.addEventListener('mousemove', e => {
        if (!activePanTarget) return;
        const st = viewTransforms[activePanTarget];
        st.tx += e.clientX - panStartX;
        st.ty += e.clientY - panStartY;
        panStartX = e.clientX;
        panStartY = e.clientY;
        if (!panFramePending) {
          const target = activePanTarget;
          panFramePending = true;
          requestAnimationFrame(() => {
            panFramePending = false;
            applyViewTransform(target, true);
          });
        }
      });

      window.addEventListener('mouseup', () => {
        activePanTarget = null;
      });
      window.addEventListener('blur', () => {
        activePanTarget = null;
      });
    }

    // =========================================================================
    // 3. Structural Data Diagram (3D Conformer Interactive Projection Engine)
    // =========================================================================
    const ELEMENT_COLORS = {
      C: '#0D9488',
      O: '#E11D48',
      N: '#4F46E5',
      H: '#787774',
      S: '#D97706',
      P: '#D97706',
      F: '#059669',
      Cl: '#059669',
      Br: '#D97706',
      I: '#4F46E5'
    };
    const ATOM_BASE_RADIUS = { H: 4.2, C: 6.8 };
    const DEFAULT_3D_STATE = { style: 'ballstick', zoom: 1.0, rotX: 0.35, rotY: 0.45 };

    let draw3DConformer = null;
    let isSpinning3D = false;
    let isDragging3D = false;
    let spinTimer3D = null;
    let last3DX = 0;
    let last3DY = 0;
    let drag3DFramePending = false;
    let listeners3DBound = false;
    let state3D = {
      ...DEFAULT_3D_STATE,
      atoms: [],
      bonds: [],
      cx: 0,
      cy: 0,
      cz: 0
    };

    function getElementColor(elem) {
      // Guard against prototype keys (e.g. 'toString') from untrusted SDF element symbols.
      return Object.prototype.hasOwnProperty.call(ELEMENT_COLORS, elem) ? ELEMENT_COLORS[elem] : '#0D9488';
    }

    function getAtomBaseRadius(elem) {
      return Object.prototype.hasOwnProperty.call(ATOM_BASE_RADIUS, elem) ? ATOM_BASE_RADIUS[elem] : 7.8;
    }

    function stopSpin3D() {
      if (spinTimer3D !== null) {
        clearInterval(spinTimer3D);
        spinTimer3D = null;
      }
    }

    function parseV3000Sdf(lines) {
      const atoms = [];
      const bonds = [];
      const idToIndex = {};
      let section = '';

      for (const raw of lines) {
        const line = raw.trim();
        if (line.includes('BEGIN ATOM')) { section = 'atom'; continue; }
        if (line.includes('END ATOM')) { section = ''; continue; }
        if (line.includes('BEGIN BOND')) { section = 'bond'; continue; }
        if (line.includes('END BOND')) { section = ''; continue; }
        if (!section || !line.startsWith('M  V30 ')) continue;

        const tokens = line.slice(7).trim().split(/\s+/);
        if (section === 'atom' && tokens.length >= 5) {
          const atomIdx = parseInt(tokens[0], 10);
          const elem = tokens[1] || 'C';
          const x = parseFloat(tokens[2]);
          const y = parseFloat(tokens[3]);
          const z = parseFloat(tokens[4]);
          if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
            idToIndex[atomIdx] = atoms.length;
            atoms.push({ x, y, z, elem });
          }
        } else if (section === 'bond' && tokens.length >= 4) {
          const order = parseInt(tokens[1], 10) || 1;
          const a1 = idToIndex[parseInt(tokens[2], 10)];
          const a2 = idToIndex[parseInt(tokens[3], 10)];
          if (a1 !== undefined && a2 !== undefined) {
            bonds.push({ a1, a2, order });
          }
        }
      }
      return { atoms, bonds };
    }

    function parseV2000Sdf(lines) {
      const atoms = [];
      const bonds = [];
      let countsLineIdx = -1;
      for (let i = 0; i < Math.min(lines.length, 15); i++) {
        if (lines[i].includes('V2000')) {
          countsLineIdx = i;
          break;
        }
      }
      if (countsLineIdx === -1) return { atoms, bonds };

      const numAtoms = parseInt(lines[countsLineIdx].substring(0, 3).trim(), 10) || 0;
      const numBonds = parseInt(lines[countsLineIdx].substring(3, 6).trim(), 10) || 0;
      for (let i = 1; i <= numAtoms; i++) {
        const line = lines[countsLineIdx + i];
        if (!line) break;
        const x = parseFloat(line.substring(0, 10).trim());
        const y = parseFloat(line.substring(10, 20).trim());
        const z = parseFloat(line.substring(20, 30).trim());
        const elem = line.substring(31, 34).trim() || 'C';
        if (Number.isFinite(x) && Number.isFinite(y) && Number.isFinite(z)) {
          atoms.push({ x, y, z, elem });
        }
      }
      for (let i = 1; i <= numBonds; i++) {
        const line = lines[countsLineIdx + numAtoms + i];
        if (!line) break;
        const a1Raw = parseInt(line.substring(0, 3).trim(), 10);
        const a2Raw = parseInt(line.substring(3, 6).trim(), 10);
        const order = parseInt(line.substring(6, 9).trim(), 10) || 1;
        if (
          Number.isInteger(a1Raw) && Number.isInteger(a2Raw) &&
          a1Raw >= 1 && a2Raw >= 1 &&
          a1Raw <= atoms.length && a2Raw <= atoms.length
        ) {
          bonds.push({ a1: a1Raw - 1, a2: a2Raw - 1, order });
        }
      }
      return { atoms, bonds };
    }

    function parseSdfAtomsAndBonds(sdf) {
      const lines = sdf.split(/\r?\n/);
      return sdf.includes('V3000') ? parseV3000Sdf(lines) : parseV2000Sdf(lines);
    }

    function renderBondLine(x1, y1, x2, y2, color, width) {
      return `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${color}" stroke-opacity="0.78" stroke-width="${width.toFixed(1)}" stroke-linecap="round"/>`;
    }

    function renderConformerSvg(svgEl) {
      const vw = 360;
      const vh = 256;
      const cw = vw / 2;
      const ch = vh / 2;
      const baseScale = (Math.min(vw, vh) / 6.8) * state3D.zoom;

      const cosY = Math.cos(state3D.rotY);
      const sinY = Math.sin(state3D.rotY);
      const cosX = Math.cos(state3D.rotX);
      const sinX = Math.sin(state3D.rotX);

      const proj = state3D.atoms.map(a => {
        const x1 = a.dx * cosY + a.dz * sinY;
        const z1 = -a.dx * sinY + a.dz * cosY;
        const y2 = a.dy * cosX - z1 * sinX;
        const z2 = a.dy * sinX + z1 * cosX;
        return {
          px: cw + x1 * baseScale,
          py: ch - y2 * baseScale,
          pz: z2,
          elem: a.elem,
          color: a.color,
          baseRadius: a.baseRadius,
          escapedElem: a.escapedElem
        };
      });

      const parts = [];

      if (state3D.style === 'surface') {
        for (const a of proj) {
          const surfR = (a.elem === 'H' ? 16 : 24) * state3D.zoom;
          parts.push(`<circle cx="${a.px.toFixed(1)}" cy="${a.py.toFixed(1)}" r="${surfR.toFixed(1)}" fill="${a.color}" fill-opacity="0.16"/>`);
        }
      }

      if (state3D.style !== 'sphere') {
        const strokeW = (state3D.style === 'stick' ? 3.8 : 2.4) * Math.sqrt(state3D.zoom);
        for (const b of state3D.bonds) {
          const p1 = proj[b.a1];
          const p2 = proj[b.a2];
          if (!p1 || !p2) continue;
          if (b.order === 2) {
            const dx = p2.px - p1.px;
            const dy = p2.py - p1.py;
            const len = Math.hypot(dx, dy) || 1;
            const ox = (-dy / len) * 2.2;
            const oy = (dx / len) * 2.2;
            const dblW = strokeW * 0.72;
            parts.push(renderBondLine(p1.px + ox, p1.py + oy, p2.px + ox, p2.py + oy, p1.color, dblW));
            parts.push(renderBondLine(p1.px - ox, p1.py - oy, p2.px - ox, p2.py - oy, p1.color, dblW));
          } else {
            parts.push(renderBondLine(p1.px, p1.py, p2.px, p2.py, p1.color, strokeW));
          }
        }
      }

      const radiusScale = state3D.style === 'stick' ? 0.55 : (state3D.style === 'sphere' ? 1.85 : 1.0);
      proj.sort((a, b) => a.pz - b.pz);
      for (const a of proj) {
        const r = Math.max(2.2, a.baseRadius * radiusScale * state3D.zoom);
        parts.push(`<circle cx="${a.px.toFixed(1)}" cy="${a.py.toFixed(1)}" r="${r.toFixed(1)}" fill="${a.color}" stroke="var(--bg-surface)" stroke-width="1.3"/>`);
        if (a.elem !== 'C' && a.elem !== 'H' && state3D.style !== 'stick') {
          parts.push(`<text x="${a.px.toFixed(1)}" y="${(a.py + 3.2).toFixed(1)}" fill="#FFFFFF" font-family="IBM Plex Mono, monospace" font-size="8.5" font-weight="600" text-anchor="middle">${a.escapedElem}</text>`);
        }
      }

      svgEl.innerHTML = parts.join('');
    }

    function init3DViewer() {
      stopSpin3D();
      isSpinning3D = false;
      const spinBtn = document.getElementById('spin-toggle-btn');
      if (spinBtn) {
        spinBtn.textContent = 'Auto-Spin';
        spinBtn.classList.remove('active');
        spinBtn.setAttribute('aria-pressed', 'false');
      }
      const container = document.getElementById('mol-3d-viewer');
      if (!container) return;

      const sdfEl = document.getElementById('sdf-data');
      const sdfCoords = sdfEl ? sdfEl.textContent.trim() : '';
      const parsed = sdfCoords ? parseSdfAtomsAndBonds(sdfCoords) : { atoms: [], bonds: [] };
      state3D.atoms = parsed.atoms;
      state3D.bonds = parsed.bonds;

      if (state3D.atoms.length === 0) {
        draw3DConformer = null;
        container.setAttribute('data-has-3d', 'false');
        container.innerHTML = '<div class="empty-state">3D conformer coordinates unavailable</div>';
        return;
      }

      let cx = 0, cy = 0, cz = 0;
      for (const a of state3D.atoms) { cx += a.x; cy += a.y; cz += a.z; }
      state3D.cx = cx / state3D.atoms.length;
      state3D.cy = cy / state3D.atoms.length;
      state3D.cz = cz / state3D.atoms.length;

      // Pre-center coordinates and cache invariant style attributes once per molecule load.
      for (const a of state3D.atoms) {
        a.dx = a.x - state3D.cx;
        a.dy = a.y - state3D.cy;
        a.dz = a.z - state3D.cz;
        a.color = getElementColor(a.elem);
        a.baseRadius = getAtomBaseRadius(a.elem);
        a.escapedElem = escapeXml(a.elem);
      }

      container.innerHTML = '';
      container.setAttribute('data-has-3d', 'true');
      container.setAttribute('data-zoom', String(state3D.zoom));
      container.setAttribute('data-style', state3D.style);

      const svgEl = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
      svgEl.setAttribute('id', 'conformer-3d-svg');
      svgEl.setAttribute('viewBox', '0 0 360 256');
      svgEl.setAttribute('preserveAspectRatio', 'xMidYMid meet');
      svgEl.style.width = '100%';
      svgEl.style.height = '100%';
      svgEl.style.display = 'block';
      container.appendChild(svgEl);

      draw3DConformer = () => renderConformerSvg(svgEl);

      isDragging3D = false;
      svgEl.addEventListener('mousedown', e => {
        if (e.button !== undefined && e.button !== 0) return;
        isDragging3D = true;
        last3DX = e.clientX;
        last3DY = e.clientY;
      });
      svgEl.addEventListener('wheel', e => {
        e.preventDefault();
        zoom3D(e.deltaY < 0 ? 1.15 : 0.87);
      }, { passive: false });

      if (!listeners3DBound) {
        listeners3DBound = true;
        window.addEventListener('mouseup', () => { isDragging3D = false; });
        window.addEventListener('blur', () => { isDragging3D = false; });
        window.addEventListener('mousemove', e => {
          if (!isDragging3D) return;
          state3D.rotY += (e.clientX - last3DX) * 0.014;
          state3D.rotX += (e.clientY - last3DY) * 0.014;
          last3DX = e.clientX;
          last3DY = e.clientY;
          if (!drag3DFramePending) {
            drag3DFramePending = true;
            requestAnimationFrame(() => {
              drag3DFramePending = false;
              if (typeof draw3DConformer === 'function') {
                draw3DConformer();
              }
            });
          }
        });
      }

      updateStyleButtonHighlight(state3D.style);
      draw3DConformer();
    }

    function updateStyleButtonHighlight(activeStyle) {
      syncToggleButtonGroup('[data-style-btn]', 'data-style-btn', activeStyle);
    }

    function setViewerStyle(styleType) {
      state3D.style = styleType || DEFAULT_3D_STATE.style;
      const container = document.getElementById('mol-3d-viewer');
      if (container) container.setAttribute('data-style', state3D.style);
      updateStyleButtonHighlight(state3D.style);
      if (typeof draw3DConformer === 'function') {
        draw3DConformer();
      }
    }

    function zoom3D(factor) {
      state3D.zoom = clampZoom(state3D.zoom, factor, 0.45, 3.5);
      const container = document.getElementById('mol-3d-viewer');
      if (container) container.setAttribute('data-zoom', String(state3D.zoom));
      if (typeof draw3DConformer === 'function') {
        draw3DConformer();
      }
    }

    function toggleSpin3D() {
      if (typeof draw3DConformer !== 'function') {
        isSpinning3D = false;
        stopSpin3D();
        return;
      }
      const btn = document.getElementById('spin-toggle-btn');
      isSpinning3D = !isSpinning3D;
      if (isSpinning3D && spinTimer3D === null) {
        spinTimer3D = setInterval(() => {
          if (isSpinning3D && !isDragging3D && typeof draw3DConformer === 'function') {
            state3D.rotY += 0.035;
            draw3DConformer();
          }
        }, 40);
      } else if (!isSpinning3D) {
        stopSpin3D();
      }
      if (btn) {
        btn.textContent = isSpinning3D ? 'Pause Spin' : 'Auto-Spin';
        btn.classList.toggle('active', isSpinning3D);
        btn.setAttribute('aria-pressed', isSpinning3D ? 'true' : 'false');
      }
    }

    function reset3DView() {
      isSpinning3D = false;
      stopSpin3D();
      state3D.zoom = DEFAULT_3D_STATE.zoom;
      state3D.rotX = DEFAULT_3D_STATE.rotX;
      state3D.rotY = DEFAULT_3D_STATE.rotY;
      const btn = document.getElementById('spin-toggle-btn');
      if (btn) {
        btn.textContent = 'Auto-Spin';
        btn.classList.remove('active');
        btn.setAttribute('aria-pressed', 'false');
      }
      const container = document.getElementById('mol-3d-viewer');
      if (container) container.setAttribute('data-zoom', '1');
      setViewerStyle(DEFAULT_3D_STATE.style);
    }

    // =========================================================================
    // 4. 2D Structure Highlight & Table / Analog Filter Controls
    // =========================================================================
    let highlightFGActive = true;
    function toggleFunctionalGroupHighlights() {
      const btn = document.getElementById('toggle-fg-btn');
      const targets = document.querySelectorAll('#chem-svg-container circle, #chem-svg-container .chem-ring-fill');
      highlightFGActive = !highlightFGActive;
      if (btn) {
        btn.textContent = highlightFGActive ? 'Hide Highlights' : 'Show Highlights';
        btn.setAttribute('aria-pressed', highlightFGActive ? 'true' : 'false');
      }
      const targetOpacity = highlightFGActive ? '1' : '0';
      targets.forEach(el => {
        el.style.opacity = targetOpacity;
        el.style.transition = 'opacity 0.2s ease';
      });
    }

    let activityRowCache = null;

    function getActivityFilterRows() {
      if (activityRowCache) return activityRowCache;
      const rows = Array.from(
        document.querySelectorAll('#activity-table tbody tr.table-row'),
        el => ({ el, text: (el.textContent || '').toLowerCase() })
      );
      if (rows.length > 0) activityRowCache = rows;
      return rows;
    }

    function filterActivityTable() {
      const query = (document.getElementById('activity-table-search')?.value || '').toLowerCase();
      for (const row of getActivityFilterRows()) {
        const nextDisplay = row.text.includes(query) ? '' : 'none';
        if (row.el.style.display !== nextDisplay) {
          row.el.style.display = nextDisplay;
        }
      }
    }

    function resetActivityFilter() {
      const input = document.getElementById('activity-table-search');
      if (input) {
        input.value = '';
      }
      filterActivityTable();
    }

    let analogFilterCache = null;

    function getAnalogFilterItems() {
      if (analogFilterCache) return analogFilterCache;
      const parseItem = el => ({
        el,
        sim: parseFloat(el.getAttribute('data-similarity') || 0),
        mwt: parseFloat(el.getAttribute('data-mwt') || 0)
      });
      const cards = Array.from(document.querySelectorAll('.analog-card'), parseItem);
      const heatRows = Array.from(document.querySelectorAll('.analog-heatmap-row'), parseItem);
      if (cards.length > 0 || heatRows.length > 0) {
        analogFilterCache = { cards, heatRows };
      }
      return { cards, heatRows };
    }

    function matchesAnalogFilter(item, simMin, mwtMax) {
      return (item.sim >= simMin) && (item.mwt <= mwtMax);
    }

    function updateAnalogFilters() {
      const simMin = parseFloat(document.getElementById('similarity-filter')?.value || 0);
      const mwtMax = parseFloat(document.getElementById('mwt-filter')?.value || 1000);

      const simValEl = document.getElementById('similarity-filter-val');
      if (simValEl) simValEl.textContent = simMin + '%';

      const mwtValEl = document.getElementById('mwt-filter-val');
      if (mwtValEl) mwtValEl.textContent = mwtMax + ' Da';

      const { cards, heatRows } = getAnalogFilterItems();
      let visible = 0;
      for (const item of cards) {
        const match = matchesAnalogFilter(item, simMin, mwtMax);
        const nextDisplay = match ? '' : 'none';
        if (item.el.style.display !== nextDisplay) item.el.style.display = nextDisplay;
        if (match) visible++;
      }

      for (const item of heatRows) {
        const nextDisplay = matchesAnalogFilter(item, simMin, mwtMax) ? '' : 'none';
        if (item.el.style.display !== nextDisplay) item.el.style.display = nextDisplay;
      }

      const counter = document.getElementById('visible-analog-count');
      if (counter) counter.textContent = visible;
    }

    function resetAnalogFilters() {
      const simInput = document.getElementById('similarity-filter');
      const mwtInput = document.getElementById('mwt-filter');
      if (simInput) simInput.value = simInput.getAttribute('min') || '0';
      if (mwtInput) mwtInput.value = mwtInput.getAttribute('max') || '800';
      updateAnalogFilters();
    }

    // =========================================================================
    // 5. Interactive Relationship Node Map Engine (Zoom, Drag, Force Sim)
    // =========================================================================
    let renderPhysicsNetwork = null;
    let stepPhysicsLoop = null;
    let physicsRunning = true;
    let physicsAnimId = null;
    let nodes = [];
    let links = [];
    let draggedNode = null;
    let mousePos = { x: 0, y: 0 };
    let networkZoom = 1.0;
    let networkWidth = 680;
    let networkHeight = 310;
    let settledFrames = 0;
    let networkViewportEl = null;
    let networkViewportRect = null;
    let physicsWindowListenersBound = false;

    function ensurePhysicsRunning() {
      settledFrames = 0;
      if (physicsRunning && !physicsAnimId && typeof stepPhysicsLoop === 'function') {
        physicsAnimId = requestAnimationFrame(stepPhysicsLoop);
      }
    }

    function findNodeAt(x, y) {
      for (const n of nodes) {
        const dx = n.x - x;
        const dy = n.y - y;
        const hitR = n.radius + 6;
        if (dx * dx + dy * dy <= hitR * hitR) {
          return n;
        }
      }
      return null;
    }

    function getAnalogStyle(sim) {
      // Thresholds mirror _similarity_tier_color() in scripts/visualize_similarity.py.
      if (sim >= 90) return { color: '#059669', edgeRgba: 'rgba(5, 150, 105, 0.48)' };
      if (sim >= 85) return { color: '#0D9488', edgeRgba: 'rgba(13, 148, 136, 0.48)' };
      return { color: '#D97706', edgeRgba: 'rgba(217, 119, 6, 0.45)' };
    }

    function buildNetworkGraph(rawData, cx, cy) {
      const mol = (rawData && typeof rawData.molecule === 'object' && rawData.molecule) ? rawData.molecule : {};
      const analogs = Array.isArray(rawData?.similarities)
        ? rawData.similarities.filter(a => a && typeof a === 'object' && a.molecule_chembl_id)
        : [];
      const firstAnalog = analogs.length > 0 ? analogs[0] : null;
      const centerId = mol.molecule_chembl_id || (firstAnalog ? firstAnalog.molecule_chembl_id : '');
      const centerName = mol.pref_name || (firstAnalog ? (firstAnalog.pref_name || centerId) : 'Query Compound');

      if (!centerId) {
        return { nodes: [], links: [] };
      }

      const centerNode = {
        id: centerId,
        escapedId: escapeXml(centerId),
        name: centerName,
        isCenter: true,
        fw: '600',
        fs: '11',
        x: cx,
        y: cy,
        vx: 0,
        vy: 0,
        radius: 18,
        color: '#4F46E5',
        edgeRgba: 'rgba(79, 70, 229, 0.45)',
        details: `${centerId} (${centerName}) - Query Compound`
      };
      const graphNodes = [centerNode];
      const graphLinks = [];

      const finalAnalogs = analogs.filter(a => a.molecule_chembl_id !== centerId);
      finalAnalogs.forEach((an, i) => {
        const rawSim = an.similarity;
        const parsedSim = (rawSim !== null && rawSim !== undefined && rawSim !== '' && typeof rawSim !== 'boolean')
          ? Number(rawSim)
          : NaN;
        const sim = Number.isFinite(parsedSim) ? Math.max(0, Math.min(100, parsedSim)) : 85.0;
        const angle = (i / finalAnalogs.length) * 2 * Math.PI;
        const dist = 82 + (100 - sim) * 2.8;
        const { color, edgeRgba } = getAnalogStyle(sim);
        const displayName = an.pref_name || an.molecule_chembl_id;
        const nodeObj = {
          id: an.molecule_chembl_id,
          escapedId: escapeXml(an.molecule_chembl_id),
          name: displayName,
          isCenter: false,
          fw: '500',
          fs: '10',
          x: cx + dist * Math.cos(angle),
          y: cy + dist * Math.sin(angle),
          initAngle: angle,
          initDist: dist,
          vx: (Math.random() - 0.5) * 1.2,
          vy: (Math.random() - 0.5) * 1.2,
          radius: 13,
          similarity: sim,
          color,
          edgeRgba,
          details: `${displayName} (${an.molecule_chembl_id}) - ${sim.toFixed(1)}% Tanimoto similarity`
        };
        graphNodes.push(nodeObj);
        graphLinks.push({
          source: centerNode,
          target: nodeObj,
          targetDist: dist,
          strength: 0.04 * (Math.max(10, sim) / 100),
          strokeWidth: Math.max(1.5, sim / 34).toFixed(1)
        });
      });

      return { nodes: graphNodes, links: graphLinks };
    }

    function applyRepulsionForces() {
      for (let i = 0; i < nodes.length; i++) {
        const n1 = nodes[i];
        for (let j = i + 1; j < nodes.length; j++) {
          const n2 = nodes[j];
          const dx = n2.x - n1.x;
          const dy = n2.y - n1.y;
          const minDist = n1.radius + n2.radius + 42;
          const distSq = dx * dx + dy * dy;
          if (distSq >= minDist * minDist) continue;
          const dist = Math.sqrt(distSq) || 1;
          const force = ((minDist - dist) / dist) * 0.45;
          n1.vx -= dx * force;
          n1.vy -= dy * force;
          n2.vx += dx * force;
          n2.vy += dy * force;
        }
      }
    }

    function applySpringForces() {
      for (const l of links) {
        const dx = l.target.x - l.source.x;
        const dy = l.target.y - l.source.y;
        const dist = Math.hypot(dx, dy) || 1;
        const force = (dist - l.targetDist) * l.strength;
        const fx = (dx / dist) * force;
        const fy = (dy / dist) * force;

        if (!l.source.isCenter || draggedNode !== l.source) {
          l.source.vx += fx * 0.35;
          l.source.vy += fy * 0.35;
        }
        if (draggedNode !== l.target) {
          l.target.vx -= fx;
          l.target.vy -= fy;
        }
      }
    }

    function integrateNodePositions(halfW, halfH) {
      let maxSpeedSq = 0;
      for (const n of nodes) {
        if (n === draggedNode) {
          n.x = mousePos.x;
          n.y = mousePos.y;
          n.vx = 0;
          n.vy = 0;
          continue;
        }

        n.vx = (n.vx + (halfW - n.x) * 0.0025) * 0.87;
        n.vy = (n.vy + (halfH - n.y) * 0.0025) * 0.87;
        n.x += n.vx;
        n.y += n.vy;

        const pad = n.radius + 18;
        if (n.x < pad) { n.x = pad; n.vx *= -0.5; }
        if (n.x > networkWidth - pad) { n.x = networkWidth - pad; n.vx *= -0.5; }
        if (n.y < pad) { n.y = pad; n.vy *= -0.5; }
        if (n.y > networkHeight - pad) { n.y = networkHeight - pad; n.vy *= -0.5; }

        const speedSq = n.vx * n.vx + n.vy * n.vy;
        if (speedSq > maxSpeedSq) maxSpeedSq = speedSq;
      }
      return maxSpeedSq;
    }

    function refreshNetworkViewportRect() {
      if (networkViewportEl) {
        networkViewportRect = networkViewportEl.getBoundingClientRect();
      }
    }

    function measureNetworkViewport() {
      if (!networkViewportEl) return;
      refreshNetworkViewportRect();
      networkWidth = (networkViewportRect && networkViewportRect.width > 100) ? networkViewportRect.width : 680;
      networkHeight = (networkViewportRect && networkViewportRect.height > 100) ? networkViewportRect.height : 310;
      networkViewportEl.setAttribute('viewBox', `0 0 ${networkWidth} ${networkHeight}`);
    }

    function clientToGraphCoords(clientX, clientY) {
      if (!networkViewportRect) refreshNetworkViewportRect();
      const rect = networkViewportRect || { left: 0, top: 0 };
      const rawX = clientX - rect.left;
      const rawY = clientY - rect.top;
      const halfW = networkWidth / 2;
      const halfH = networkHeight / 2;
      return {
        x: (rawX - halfW) / networkZoom + halfW,
        y: (rawY - halfH) / networkZoom + halfH,
        rawX,
        rawY
      };
    }

    function renderNetworkSvg(viewport) {
      const halfW = networkWidth / 2;
      const halfH = networkHeight / 2;
      const transformAttr = `translate(${halfW.toFixed(1)},${halfH.toFixed(1)}) scale(${networkZoom.toFixed(3)}) translate(${(-halfW).toFixed(1)},${(-halfH).toFixed(1)})`;
      const parts = [`<g id="physics-graph-group" transform="${transformAttr}">`];
      for (const l of links) {
        parts.push(`<line x1="${l.source.x.toFixed(1)}" y1="${l.source.y.toFixed(1)}" x2="${l.target.x.toFixed(1)}" y2="${l.target.y.toFixed(1)}" stroke="${l.target.edgeRgba}" stroke-width="${l.strokeWidth}"/>`);
      }
      for (const n of nodes) {
        parts.push(`<circle cx="${n.x.toFixed(1)}" cy="${n.y.toFixed(1)}" r="${n.radius}" fill="${n.color}" stroke="var(--bg-surface)" stroke-width="2"/>`);
        parts.push(`<text x="${n.x.toFixed(1)}" y="${(n.y + n.radius + 13).toFixed(1)}" fill="var(--text-primary)" font-family="IBM Plex Mono, monospace" font-size="${n.fs}" font-weight="${n.fw}" text-anchor="middle">${n.escapedId}</text>`);
      }
      parts.push('</g>');
      viewport.innerHTML = parts.join('');
    }

    function stepPhysics() {
      if (!physicsRunning) {
        physicsAnimId = null;
        return;
      }

      applyRepulsionForces();
      applySpringForces();
      const maxSpeedSq = integrateNodePositions(networkWidth / 2, networkHeight / 2);

      renderPhysicsNetwork();

      // Auto-sleep once settled to avoid idle 60 FPS CPU/battery burn; wakes on user interaction.
      if (!draggedNode && maxSpeedSq < 0.0025) {
        settledFrames++;
        if (settledFrames >= 20) {
          physicsAnimId = null;
          return;
        }
      } else {
        settledFrames = 0;
      }
      physicsAnimId = requestAnimationFrame(stepPhysics);
    }

    function initPhysicsNetwork() {
      const viewport = document.getElementById('physics-viewport');
      if (!viewport) return;

      networkViewportEl = viewport;
      const tooltip = document.getElementById('physics-tooltip');
      measureNetworkViewport();
      viewport.setAttribute('data-zoom', String(networkZoom));

      if (!physicsWindowListenersBound) {
        physicsWindowListenersBound = true;
        window.addEventListener('resize', measureNetworkViewport);
        // Invalidate cached rect lazily on scroll instead of forcing layout every scroll tick.
        window.addEventListener('scroll', () => { networkViewportRect = null; }, { passive: true });
        window.addEventListener('mouseup', () => { draggedNode = null; });
        window.addEventListener('blur', () => { draggedNode = null; });
      }

      let rawData = {};
      try {
        rawData = JSON.parse(document.getElementById('dashboard-data')?.textContent || '{}');
      } catch (e) {}

      const graph = buildNetworkGraph(rawData, networkWidth / 2, networkHeight / 2);
      nodes = graph.nodes;
      links = graph.links;

      if (nodes.length === 0) {
        if (physicsAnimId) {
          cancelAnimationFrame(physicsAnimId);
          physicsAnimId = null;
        }
        renderPhysicsNetwork = null;
        if (tooltip) tooltip.classList.add('hidden');
        viewport.innerHTML = `<text x="${networkWidth / 2}" y="${networkHeight / 2}" text-anchor="middle" font-family="IBM Plex Mono, monospace" font-size="11" fill="var(--text-secondary)">No structural similarity network available</text>`;
        return;
      }

      if (!viewport.__physicsBound) {
        viewport.__physicsBound = true;
        viewport.addEventListener('mouseenter', refreshNetworkViewportRect);
        viewport.addEventListener('mouseleave', () => {
          if (tooltip) tooltip.classList.add('hidden');
        });
        viewport.addEventListener('wheel', e => {
          e.preventDefault();
          zoomNetwork(e.deltaY < 0 ? 1.15 : 0.87);
        }, { passive: false });
        viewport.addEventListener('mousedown', e => {
          if (e.button !== undefined && e.button !== 0) return;
          refreshNetworkViewportRect();
          const pt = clientToGraphCoords(e.clientX, e.clientY);
          mousePos.x = pt.x;
          mousePos.y = pt.y;
          draggedNode = findNodeAt(mousePos.x, mousePos.y);
          if (draggedNode) ensurePhysicsRunning();
        });
        viewport.addEventListener('mousemove', e => {
          const pt = clientToGraphCoords(e.clientX, e.clientY);
          mousePos.x = pt.x;
          mousePos.y = pt.y;
          const hovered = findNodeAt(mousePos.x, mousePos.y);
          if (hovered && tooltip) {
            tooltip.style.left = Math.min(networkWidth - 220, Math.max(8, pt.rawX + 12)) + 'px';
            tooltip.style.top = Math.max(8, pt.rawY - 28) + 'px';
            tooltip.textContent = hovered.details;
            tooltip.classList.remove('hidden');
          } else if (tooltip) {
            tooltip.classList.add('hidden');
          }
        });
      }

      renderPhysicsNetwork = () => renderNetworkSvg(viewport);
      stepPhysicsLoop = stepPhysics;
      settledFrames = 0;
      renderPhysicsNetwork();
      if (physicsAnimId) cancelAnimationFrame(physicsAnimId);
      physicsAnimId = physicsRunning ? requestAnimationFrame(stepPhysics) : null;
    }

    function zoomNetwork(factor) {
      networkZoom = clampZoom(networkZoom, factor, 0.45, 3.5);
      const viewport = document.getElementById('physics-viewport');
      if (viewport) viewport.setAttribute('data-zoom', String(networkZoom));
      if (typeof renderPhysicsNetwork === 'function') {
        renderPhysicsNetwork();
      }
    }

    function togglePhysicsSimulation() {
      physicsRunning = !physicsRunning;
      const btn = document.getElementById('physics-toggle-btn');
      if (btn) {
        btn.textContent = physicsRunning ? 'Pause' : 'Resume';
        btn.classList.toggle('active', !physicsRunning);
        btn.setAttribute('aria-pressed', !physicsRunning ? 'true' : 'false');
      }
      if (physicsRunning) {
        ensurePhysicsRunning();
      } else if (physicsAnimId) {
        cancelAnimationFrame(physicsAnimId);
        physicsAnimId = null;
      }
    }

    function perturbPhysicsGraph() {
      for (const n of nodes) {
        n.vx += (Math.random() - 0.5) * 14;
        n.vy += (Math.random() - 0.5) * 14;
      }
      ensurePhysicsRunning();
      if (typeof renderPhysicsNetwork === 'function') {
        renderPhysicsNetwork();
      }
    }

    function resetPhysicsPositions() {
      networkZoom = 1.0;
      const viewport = document.getElementById('physics-viewport');
      if (viewport) viewport.setAttribute('data-zoom', '1');
      const cx = networkWidth / 2;
      const cy = networkHeight / 2;
      nodes.forEach((n, idx) => {
        if (idx === 0 || n.isCenter) {
          n.x = cx;
          n.y = cy;
        } else {
          const angle = n.initAngle ?? ((idx / Math.max(1, nodes.length - 1)) * 2 * Math.PI);
          const dist = n.initDist ?? 110;
          n.x = cx + dist * Math.cos(angle);
          n.y = cy + dist * Math.sin(angle);
        }
        n.vx = 0;
        n.vy = 0;
      });
      ensurePhysicsRunning();
      if (typeof renderPhysicsNetwork === 'function') {
        renderPhysicsNetwork();
      }
    }

    function bootAllVisualizations() {
      initInteractivePanZoom();
      init3DViewer();
      initPhysicsNetwork();
    }

    if (document.readyState === 'loading') {
      document.addEventListener('DOMContentLoaded', bootAllVisualizations);
    } else {
      bootAllVisualizations();
    }
"""


if __name__ == "__main__":
  main()
