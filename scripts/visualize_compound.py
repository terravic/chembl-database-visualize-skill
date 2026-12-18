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

"""Compound profiler and physicochemical visualization component.

Parses molecule JSON and structural files (SVG, SDF), calculates Lipinski Rule
of 5 metrics and violation status, and generates standalone HTML components
including an SVG radar chart and 2D/3D structure viewers.
"""

from __future__ import annotations

import argparse
import html
import math
import os
import re
from typing import Any
import xml.etree.ElementTree as ET

from _common import (
    COLOR_AMBER,
    COLOR_EMERALD,
    COLOR_INDIGO,
    COLOR_ROSE,
    COLOR_TEAL,
    configure_stdio,
    format_phase_label,
    get_project_root,
    has_3d_sdf,
    load_json_object_cli,
    load_text_file_cli,
    non_empty_str,
    render_zoom_controls,
    safe_float,
    safe_int,
    write_text_file,
)

_SVG_NS = "http://www.w3.org/2000/svg"
_XLINK_NS = "http://www.w3.org/1999/xlink"
_XML_NS = "http://www.w3.org/XML/1998/namespace"
ET.register_namespace("", _SVG_NS)

_SVG_TAG_RE = re.compile(r"<svg\b", re.IGNORECASE)
_SVG_DTD_RE = re.compile(r"<!\s*(?:DOCTYPE|ENTITY)\b", re.IGNORECASE)
_LOCAL_FRAGMENT_RE = re.compile(r"^#[A-Za-z_][A-Za-z0-9_.:-]*$")
_CSS_URL_OPEN_RE = re.compile(r"url\s*\(", re.IGNORECASE)
_CSS_URL_RE = re.compile(r"url\s*\(([^)]*)\)", re.IGNORECASE)
_CSS_UNSAFE_RE = re.compile(
    r"[<>\\]|@import\b|@charset\b|expression\s*\(|(?:javascript|vbscript|data)\s*:|behavior\s*:|-moz-binding",
    re.IGNORECASE,
)
_WHITE_FILL_RE = re.compile(
    r"(?:^|;)\s*fill\s*:\s*(?:#(?:ffffff|fff)|white)\s*(?:;|$)",
    re.IGNORECASE,
)
_NON_THEME_FONT_RE = re.compile(r"(?:Roboto|Inter),?\s*", re.IGNORECASE)

_ALLOWED_SVG_TAGS = frozenset((
    "svg",
    "g",
    "defs",
    "style",
    "title",
    "desc",
    "rect",
    "circle",
    "ellipse",
    "line",
    "polyline",
    "polygon",
    "path",
    "text",
    "tspan",
    "clipPath",
    "linearGradient",
    "radialGradient",
    "stop",
    "symbol",
    "marker",
    "use",
))

_ALLOWED_SVG_ATTRS = frozenset((
    "viewBox", "width", "height", "x", "y", "x1", "y1", "x2", "y2",
    "cx", "cy", "r", "rx", "ry", "dx", "dy", "d", "points",
    "fill", "fill-opacity", "fill-rule",
    "stroke", "stroke-width", "stroke-linecap", "stroke-linejoin",
    "stroke-miterlimit", "stroke-dasharray", "stroke-dashoffset", "stroke-opacity",
    "opacity", "color", "display", "visibility",
    "style", "class", "id", "transform",
    "font-family", "font-size", "font-weight", "font-style",
    "text-anchor", "dominant-baseline", "alignment-baseline",
    "letter-spacing", "text-rendering", "shape-rendering",
    "preserveAspectRatio", "version", "baseProfile",
    "offset", "stop-color", "stop-opacity",
    "gradientUnits", "gradientTransform", "spreadMethod",
    "fx", "fy", "clip-path", "clip-rule", "clipPathUnits",
    "marker-start", "marker-mid", "marker-end",
    "markerWidth", "markerHeight", "markerUnits", "refX", "refY", "orient",
    "vector-effect", "paint-order", "space",
    "aria-label", "aria-hidden", "role",
))

_PAINT_REF_ATTRS = frozenset((
    "fill", "stroke", "clip-path", "marker-start", "marker-mid", "marker-end",
))


def _split_xml_name(name: str) -> tuple[str, str]:
  """Split an ElementTree Clark-notation name into (namespace, local_name)."""
  if name.startswith("{"):
    ns, _, local = name[1:].partition("}")
    return ns, local
  return "", name


def _has_safe_css_urls(value: str) -> bool:
  """Return True only when every url(...) reference targets a local #fragment."""
  opens = _CSS_URL_OPEN_RE.findall(value)
  if not opens:
    return True
  matches = _CSS_URL_RE.findall(value)
  if len(matches) != len(opens):
    return False
  return all(_LOCAL_FRAGMENT_RE.match(target.strip().strip("\"'")) for target in matches)


def _is_safe_css(css: str) -> bool:
  """Validate CSS declarations/rules against script, external URL, and tag breakout vectors."""
  return not _CSS_UNSAFE_RE.search(css) and _has_safe_css_urls(css)


def _is_white_background_rect(local_tag: str, attrib: dict[str, str]) -> bool:
  """Detect opaque white background <rect> elements emitted by RDKit/ChEMBL."""
  if local_tag != "rect":
    return False
  fill = attrib.get("fill", "").strip().lower()
  if fill in ("#ffffff", "#fff", "white"):
    return True
  style = attrib.get("style", "")
  return bool(style and _WHITE_FILL_RE.search(style))


def _sanitize_svg_element(src: ET.Element) -> ET.Element | None:
  """Recursively rebuild an allowlisted SVG element tree, dropping active/unsafe nodes."""
  ns, local_tag = _split_xml_name(src.tag)
  if ns not in ("", _SVG_NS) or local_tag not in _ALLOWED_SVG_TAGS:
    return None

  clean_attrib: dict[str, str] = {}
  for raw_key, raw_val in src.attrib.items():
    attr_ns, attr_local = _split_xml_name(raw_key)
    val = str(raw_val)

    if attr_local.lower().startswith("on"):
      continue

    # Allow local fragment href ONLY on <use> (never external URLs or javascript:/data:).
    if attr_local == "href" and attr_ns in ("", _SVG_NS, _XLINK_NS):
      if local_tag == "use" and _LOCAL_FRAGMENT_RE.match(val.strip()):
        clean_attrib["href"] = val.strip()
      continue

    if attr_ns not in ("", _SVG_NS, _XML_NS) or attr_local not in _ALLOWED_SVG_ATTRS:
      continue
    if attr_ns == _XML_NS and attr_local != "space":
      continue

    if attr_local == "style":
      val = _NON_THEME_FONT_RE.sub("", val)
      if not _is_safe_css(val):
        continue
    elif attr_local == "font-family":
      val = _NON_THEME_FONT_RE.sub("", val)
      if _CSS_UNSAFE_RE.search(val):
        continue
    elif attr_local in _PAINT_REF_ATTRS:
      if _CSS_UNSAFE_RE.search(val) or not _has_safe_css_urls(val):
        continue
    elif _CSS_UNSAFE_RE.search(val):
      continue

    out_key = f"{{{_XML_NS}}}space" if attr_ns == _XML_NS else attr_local
    clean_attrib[out_key] = val

  if _is_white_background_rect(local_tag, clean_attrib):
    return None

  dst = ET.Element(f"{{{_SVG_NS}}}{local_tag}", clean_attrib)

  if local_tag == "style":
    css_text = _NON_THEME_FONT_RE.sub("", src.text or "")
    if not css_text.strip() or not _is_safe_css(css_text):
      return None
    dst.text = css_text
    return dst

  if src.text:
    dst.text = src.text

  for child in src:
    clean_child = _sanitize_svg_element(child)
    if clean_child is not None:
      if child.tail:
        clean_child.tail = child.tail
      dst.append(clean_child)
    elif child.tail:
      # Preserve plain text following a dropped inline element without reviving the element.
      if len(dst):
        dst[-1].tail = (dst[-1].tail or "") + child.tail
      else:
        dst.text = (dst.text or "") + child.tail

  return dst


def sanitize_svg(svg: str) -> str:
  """Parse and rebuild SVG using a strict XML allowlist; fail closed on malformed or unsafe markup."""
  if not svg or not isinstance(svg, str):
    return ""
  cleaned_input = svg.lstrip("\ufeff \t\r\n")
  if not cleaned_input or _SVG_DTD_RE.search(cleaned_input):
    return ""
  try:
    root = ET.fromstring(cleaned_input)
  except ET.ParseError:
    return ""
  root_ns, root_tag = _split_xml_name(root.tag)
  if root_ns not in ("", _SVG_NS) or root_tag != "svg":
    return ""
  sanitized_root = _sanitize_svg_element(root)
  if sanitized_root is None:
    return ""
  return ET.tostring(sanitized_root, encoding="unicode")


RO5_THRESHOLDS = {
    "mwt": {"name": "MW (Da)", "max": 500.0, "scale_max": 800.0, "field": "full_mwt"},
    "alogp": {"name": "AlogP", "max": 5.0, "scale_max": 8.0, "field": "alogp"},
    "hbd": {"name": "H-Bond Donors", "max": 5.0, "scale_max": 10.0, "field": "hbd"},
    "hba": {"name": "H-Bond Acceptors", "max": 10.0, "scale_max": 15.0, "field": "hba"},
    "rtb": {"name": "Rotatable Bonds", "max": 10.0, "scale_max": 15.0, "field": "rtb"},
    "psa": {"name": "TPSA (A^2)", "max": 140.0, "scale_max": 200.0, "field": "psa"},
}

# (key, violation_prefix, value_fmt, limit_fmt, limit_suffix)
_RO5_VIOLATION_SPECS = (
    ("mwt", "MW", ".1f", ".0f", " Da"),
    ("alogp", "AlogP", ".2f", ".1f", ""),
    ("hbd", "HBD", "d", ".0f", ""),
    ("hba", "HBA", "d", ".0f", ""),
)


def evaluate_lipinski(properties: dict[str, Any] | None) -> dict[str, Any]:
  """Evaluate Lipinski Rule of 5 and return metric values and violations."""
  props = properties if isinstance(properties, dict) else {}
  values: dict[str, float | int] = {
      "mwt": safe_float(props.get(RO5_THRESHOLDS["mwt"]["field"]), 0.0),
      "alogp": safe_float(props.get(RO5_THRESHOLDS["alogp"]["field"]), 0.0),
      "hbd": safe_int(props.get(RO5_THRESHOLDS["hbd"]["field"]), 0),
      "hba": safe_int(props.get(RO5_THRESHOLDS["hba"]["field"]), 0),
      "rtb": safe_int(props.get(RO5_THRESHOLDS["rtb"]["field"]), 0),
      "psa": safe_float(props.get(RO5_THRESHOLDS["psa"]["field"]), 0.0),
  }

  details = []
  for key, prefix, val_fmt, lim_fmt, suffix in _RO5_VIOLATION_SPECS:
    val = values[key]
    limit = RO5_THRESHOLDS[key]["max"]
    if val > limit:
      details.append(f"{prefix} {format(val, val_fmt)} > {format(limit, lim_fmt)}{suffix}")

  violations = len(details)
  if violations == 0:
    badge = "Lipinski Compliant (0 violations)"
    badge_class = "status-normal"
  elif violations == 1:
    badge = "Moderate (1 violation)"
    badge_class = "status-warning"
  else:
    badge = f"High Violation ({violations} violations)"
    badge_class = "status-critical"

  return {
      **values,
      "violations": violations,
      "violation_details": details,
      "badge": badge,
      "badge_class": badge_class,
  }


def _scale_ro5_fraction(val: float, limit: float, scale_max: float, threshold_frac: float) -> float:
  """Map compliant values into [0, threshold_frac] and excesses into [threshold_frac, 1.0]."""
  if val <= limit:
    frac = (val / limit) * threshold_frac
  else:
    excess = min(val - limit, scale_max - limit)
    frac = threshold_frac + (excess / (scale_max - limit)) * (1.0 - threshold_frac)
  return max(0.05, min(1.05, frac))


def _radar_text_anchor(cos_a: float) -> str:
  if cos_a > 0.3:
    return "start"
  if cos_a < -0.3:
    return "end"
  return "middle"


def generate_radar_svg(metrics: dict[str, Any], width: int = 360, height: int = 300) -> str:
  """Generate an SVG Radar chart comparing compound properties against Ro5."""
  cx, cy = width / 2.0, height / 2.0 - 8.0
  radius = 95.0
  keys = tuple(RO5_THRESHOLDS)
  num_axes = len(keys)
  unit_vecs = [
      (
          math.cos(i * (2.0 * math.pi / num_axes) - (math.pi / 2.0)),
          math.sin(i * (2.0 * math.pi / num_axes) - (math.pi / 2.0)),
      )
      for i in range(num_axes)
  ]

  grid_paths = []
  for r_frac in (0.25, 0.5, 0.75, 1.0):
    r = radius * r_frac
    pts = [f"{cx + r * ux:.1f},{cy + r * uy:.1f}" for ux, uy in unit_vecs]
    pts_closed = " ".join(pts) + f" {pts[0]}"
    grid_paths.append(
        f'<polygon points="{pts_closed}" fill="none" stroke="var(--chart-grid, #E7E5E4)" stroke-width="1" stroke-dasharray="2,2"/>'
    )

  threshold_frac = 0.65
  thresh_r = radius * threshold_frac
  thresh_polygon = " ".join(
      f"{cx + thresh_r * ux:.1f},{cy + thresh_r * uy:.1f}" for ux, uy in unit_vecs
  )

  mol_pts = []
  mol_dots = []
  axis_lines = []
  axis_labels = []

  has_violations = safe_int(metrics.get("violations"), 0) > 0
  poly_stroke = COLOR_ROSE if has_violations else COLOR_TEAL
  poly_fill = "rgba(225, 29, 72, 0.20)" if has_violations else "rgba(13, 148, 136, 0.22)"
  label_dist = radius + 22.0

  for k, (ux, uy) in zip(keys, unit_vecs):
    info = RO5_THRESHOLDS[k]
    val = safe_float(metrics.get(k), 0.0)
    limit = info["max"]
    val_frac = _scale_ro5_fraction(val, limit, info["scale_max"], threshold_frac)

    pt_x = cx + radius * val_frac * ux
    pt_y = cy + radius * val_frac * uy
    mol_pts.append(f"{pt_x:.1f},{pt_y:.1f}")
    dot_color = COLOR_ROSE if val > limit else COLOR_TEAL
    mol_dots.append(
        f'<circle cx="{pt_x:.1f}" cy="{pt_y:.1f}" r="4" fill="{dot_color}"><title>{info["name"]}: {val} (Limit: {limit})</title></circle>'
    )

    axis_lines.append(
        f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{cx + radius * ux:.1f}" y2="{cy + radius * uy:.1f}" stroke="var(--chart-grid, #E7E5E4)" stroke-width="1"/>'
    )
    axis_labels.append(
        f'<text x="{cx + label_dist * ux:.1f}" y="{cy + label_dist * uy + 4.0:.1f}" font-family="IBM Plex Mono, monospace" font-size="10" font-weight="500" fill="var(--text-secondary, #787774)" text-anchor="{_radar_text_anchor(ux)}">{info["name"]}</text>'
    )

  mol_polygon = " ".join(mol_pts)

  return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="100%" height="100%">
  <rect width="{width}" height="{height}" fill="transparent"/>
  {"".join(grid_paths)}
  {"".join(axis_lines)}
  <polygon points="{thresh_polygon}" fill="rgba(5, 150, 105, 0.08)" stroke="{COLOR_EMERALD}" stroke-width="1.6" stroke-dasharray="4,3"/>
  <polygon points="{mol_polygon}" fill="{poly_fill}" stroke="{poly_stroke}" stroke-width="2.2"/>
  {"".join(mol_dots)}
  {"".join(axis_labels)}
  <g transform="translate(14, {height - 16})">
    <line x1="0" y1="6" x2="16" y2="6" stroke="{COLOR_EMERALD}" stroke-width="2" stroke-dasharray="3,2"/>
    <text x="22" y="9" font-family="IBM Plex Mono, monospace" font-size="10" fill="{COLOR_EMERALD}">Ro5 Boundary</text>
    <rect x="125" y="2" width="12" height="8" fill="{poly_fill}" stroke="{poly_stroke}" stroke-width="1.5"/>
    <text x="143" y="9" font-family="IBM Plex Mono, monospace" font-size="10" fill="{poly_stroke}">Target Compound</text>
  </g>
</svg>"""


def _load_aspirin_fallback_svg() -> str | None:
  """Load bundled Aspirin 2D SVG fixture when available."""
  ws_root = get_project_root()
  for subdir in ("assets", "sample_data"):
    candidate = os.path.join(ws_root, subdir, "chembl25_aspirin.svg")
    try:
      with open(candidate, "r", encoding="utf-8") as f:
        content = f.read()
    except OSError:
      continue
    if _SVG_TAG_RE.search(content):
      return sanitize_svg(content)
  return None


def render_color_chemical_svg(
    svg_content: str | None,
    chembl_id: str = "",
    smiles: str = "",
) -> str:
  """Sanitize and enhance 2D chemical structure SVG with theme adaptation."""
  if svg_content and _SVG_TAG_RE.search(svg_content):
    sanitized = sanitize_svg(svg_content)
    if _SVG_TAG_RE.search(sanitized):
      return sanitized

  if chembl_id and chembl_id.upper() == "CHEMBL25":
    fallback = _load_aspirin_fallback_svg()
    if fallback:
      return fallback

  if smiles and smiles != "N/A":
    return f'<div class="empty-state"><span>Canonical SMILES</span><code>{html.escape(str(smiles))}</code></div>'

  return '<div class="empty-state">2D Structure Preview Unavailable</div>'


# (label, key, value_fmt, unit_html, limit_fmt, highlight_violation)
_DESCRIPTOR_CELL_SPECS = (
    ("Molecular Weight", "mwt", ".2f", " <small>Da</small>", ".0f", True),
    ("Lipophilicity (AlogP)", "alogp", ".2f", "", ".1f", True),
    ("H-Bond Donors", "hbd", "d", "", ".0f", True),
    ("H-Bond Acceptors", "hba", "d", "", ".0f", True),
    ("Rotatable Bonds", "rtb", "d", "", ".0f", False),
    ("Polar Surface Area", "psa", ".1f", " <small>&Aring;&sup2;</small>", ".0f", False),
)


def _render_descriptor_cells(metrics: dict[str, Any]) -> str:
  """Render the 6-cell physicochemical descriptor matrix from RO5_THRESHOLDS."""
  cells = []
  for label, key, fmt, unit_html, lim_fmt, highlight_violation in _DESCRIPTOR_CELL_SPECS:
    val = metrics[key]
    limit = RO5_THRESHOLDS[key]["max"]
    style_attr = ""
    if highlight_violation:
      color = COLOR_ROSE if val > limit else "var(--text-primary)"
      style_attr = f' style="color: {color}"'
    cells.append(
        f"""          <div class="descriptor-cell">
            <span class="descriptor-label">{label}</span>
            <span class="descriptor-value"{style_attr}>{format(val, fmt)}{unit_html}</span>
            <span class="descriptor-limit">Threshold &le; {format(limit, lim_fmt)}</span>
          </div>"""
    )
  return "\n".join(cells)


def render_compound_card(
    molecule_data: dict[str, Any],
    sdf_content: str | None = None,
    svg_content: str | None = None,
) -> str:
  """Render a flat Bento grid section for the compound with Zoom/Reset controls."""
  mol = molecule_data if isinstance(molecule_data, dict) else {}
  raw_props = mol.get("molecule_properties")
  if not isinstance(raw_props, dict):
    raw_props = mol.get("properties")
  props = raw_props if isinstance(raw_props, dict) else {}
  metrics = evaluate_lipinski(props)
  radar_svg = generate_radar_svg(metrics)

  chembl_id = str(mol.get("molecule_chembl_id") or "UNKNOWN")
  pref_name = str(mol.get("pref_name") or "Unspecified Compound")
  phase_text = format_phase_label(mol.get("max_phase"))
  formula = str(props.get("full_molformula") or "N/A")
  raw_structs = mol.get("molecule_structures")
  if not isinstance(raw_structs, dict):
    raw_structs = mol.get("structure")
  structures = raw_structs if isinstance(raw_structs, dict) else {}
  smiles = str(structures.get("canonical_smiles") or "N/A")
  inchi_key = str(structures.get("standard_inchi_key") or "N/A")

  has_3d = has_3d_sdf(sdf_content)
  svg_display = render_color_chemical_svg(
      svg_content,
      chembl_id=chembl_id,
      smiles=smiles,
  )
  descriptor_cells_html = _render_descriptor_cells(metrics)

  violation_indicator = ""
  if metrics["violations"] > 0:
    alert_class = "alert-critical" if metrics["violations"] > 1 else "alert-warning"
    violation_indicator = f'<span class="status-alert {alert_class}">{html.escape(metrics["badge"])}</span>'

  return f"""
<section class="bento-panel" id="compound-overview-section">
  <div class="bento-header">
    <div class="header-title-group">
      <h2 class="panel-title">{html.escape(pref_name)}</h2>
      <span class="mono-meta">{html.escape(chembl_id)} &middot; {html.escape(formula)} &middot; {html.escape(phase_text)}</span>
    </div>
    <div>
      {violation_indicator}
    </div>
  </div>

  <div class="bento-grid-2">
    <!-- Left Cell: 2D Chemical Structure & 3D Conformer -->
    <div class="bento-cell bento-split-vertical">
      <div class="bento-subcell">
        <div class="subcell-toolbar">
          <h3 class="cell-title">2D Chemical Structure</h3>
          <div class="control-group">
            {render_zoom_controls("chem2d")}
            <button type="button" id="toggle-fg-btn" aria-pressed="true" onclick="toggleFunctionalGroupHighlights()" class="btn-control">Toggle Highlights</button>
          </div>
        </div>
        <div id="chem-svg-container" class="viz-viewport-2d">
          <div id="chem2d-stage">
            {svg_display}
          </div>
        </div>
        <div class="viz-legend">
          <span class="legend-item"><span class="legend-dot" style="background:{COLOR_ROSE}"></span>Carbonyl / Hydroxyl O</span>
          <span class="legend-item"><span class="legend-dot" style="background:{COLOR_AMBER}"></span>Ester O</span>
          <span class="legend-item"><span class="legend-dot" style="background:{COLOR_INDIGO}"></span>Methyl CH3</span>
          <span class="legend-item"><span class="legend-dot" style="background:{COLOR_TEAL}"></span>Aromatic Ring</span>
        </div>
      </div>

      <div class="bento-subcell">
        <div class="subcell-toolbar">
          <h3 class="cell-title">Structural Data Diagram</h3>
          <div class="control-group">
            <button type="button" id="mol3d-zoom-in" onclick="zoom3D(1.25)" class="btn-control" title="Zoom In">Zoom In</button>
            <button type="button" id="mol3d-zoom-out" onclick="zoom3D(0.8)" class="btn-control" title="Zoom Out">Zoom Out</button>
            <button type="button" id="mol3d-reset" onclick="reset3DView()" class="btn-control" title="Reset View">Reset View</button>
            <button type="button" id="spin-toggle-btn" aria-pressed="false" onclick="toggleSpin3D()" class="btn-control">Auto-Spin</button>
            <button type="button" id="style-btn-stick" data-style-btn="stick" aria-pressed="false" onclick="setViewerStyle('stick')" class="btn-control">Sticks</button>
            <button type="button" id="style-btn-ballstick" data-style-btn="ballstick" aria-pressed="true" onclick="setViewerStyle('ballstick')" class="btn-control active">Ball &amp; Stick</button>
            <button type="button" id="style-btn-sphere" data-style-btn="sphere" aria-pressed="false" onclick="setViewerStyle('sphere')" class="btn-control">Spheres</button>
            <button type="button" id="style-btn-surface" data-style-btn="surface" aria-pressed="false" onclick="setViewerStyle('surface')" class="btn-control">Surface</button>
          </div>
        </div>
        <div id="mol-3d-viewer" class="viz-viewport-3d" data-has-3d="{str(has_3d).lower()}">
        </div>
        <div class="viz-legend">
          <span class="mono-meta">Drag to rotate 3D conformer &middot; Scroll or use buttons to zoom</span>
          <div class="viz-legend-inline">
            <span class="legend-item"><span class="legend-dot" style="background:{COLOR_TEAL}"></span>C</span>
            <span class="legend-item"><span class="legend-dot" style="background:{COLOR_ROSE}"></span>O</span>
            <span class="legend-item"><span class="legend-dot" style="background:#787774"></span>H</span>
          </div>
        </div>
      </div>
    </div>

    <!-- Right Cell: Lipinski Radar & Flat Property Matrix -->
    <div class="bento-cell bento-split-vertical">
      <div class="bento-subcell">
        <div class="subcell-toolbar">
          <h3 class="cell-title">Physicochemical Profile (Lipinski Ro5)</h3>
          <div class="control-group">
            <span class="mono-meta">{metrics["violations"]} Violations</span>
            {render_zoom_controls("radar")}
          </div>
        </div>
        <div id="radar-svg-container" class="viz-viewport-radar">
          <div id="radar-stage">
            {radar_svg}
          </div>
        </div>
      </div>

      <div class="bento-subcell no-padding">
        <div class="subcell-toolbar padded-toolbar">
          <h3 class="cell-title">Physicochemical Descriptors</h3>
        </div>
        <div class="descriptor-matrix">
{descriptor_cells_html}
        </div>
        <div class="identifier-strip">
          <div class="identifier-row">
            <span class="identifier-key">SMILES</span>
            <span class="identifier-val" title="{html.escape(smiles)}">{html.escape(smiles)}</span>
          </div>
          <div class="identifier-row">
            <span class="identifier-key">InChIKey</span>
            <span class="identifier-val">{html.escape(inchi_key)}</span>
          </div>
        </div>
      </div>
    </div>
  </div>
</section>
"""


def main() -> None:
  configure_stdio()
  parser = argparse.ArgumentParser(description="Generate compound physicochemical profile.")
  parser.add_argument("--molecule_json", type=str, required=True, help="Path to molecule JSON file")
  parser.add_argument("--sdf_file", type=str, default=None, help="Path to SDF 3D conformer file")
  parser.add_argument("--image_file", type=str, default=None, help="Path to SVG 2D structure file")
  parser.add_argument("--output_html", type=non_empty_str, required=True, help="Path to output HTML file")
  args = parser.parse_args()

  mol_data = load_json_object_cli(parser, args.molecule_json, "--molecule_json")
  assert mol_data is not None
  sdf_content = load_text_file_cli(parser, args.sdf_file, "--sdf_file")
  svg_content = load_text_file_cli(parser, args.image_file, "--image_file")

  write_text_file(args.output_html, render_compound_card(mol_data, sdf_content, svg_content))
  print(f"Generated compound visualization card at {args.output_html}")


if __name__ == "__main__":
  main()
