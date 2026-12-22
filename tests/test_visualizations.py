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

"""Unit and runtime verification tests for ChEMBL dashboard components."""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "scripts"))

import generate_dashboard
import visualize_bioactivity
import visualize_compound
import visualize_similarity


class TestVisualizations(unittest.TestCase):
  """Test suite for analytical and visualization modules."""

  @classmethod
  def _build_sample_aspirin_dashboard(cls) -> str:
    sample_dir = os.path.join(PROJECT_ROOT, "sample_data")
    with open(os.path.join(sample_dir, "chembl25_aspirin.json"), "r", encoding="utf-8") as f:
      compound_data = json.load(f)
    with open(os.path.join(sample_dir, "chembl25_aspirin.sdf"), "r", encoding="utf-8") as f:
      sdf_content = f.read()
    with open(os.path.join(sample_dir, "chembl25_aspirin.svg"), "r", encoding="utf-8") as f:
      svg_content = f.read()
    with open(os.path.join(sample_dir, "egfr_activities.json"), "r", encoding="utf-8") as f:
      activity_data = json.load(f)
    with open(os.path.join(sample_dir, "similarity_aspirin.json"), "r", encoding="utf-8") as f:
      similarity_data = json.load(f)

    return generate_dashboard.build_full_dashboard(
        title="ASPIRIN (CHEMBL25) - Profile & Analytics",
        compound_data=compound_data,
        sdf_content=sdf_content,
        svg_content=svg_content,
        activity_data=activity_data,
        similarity_data=similarity_data,
    )

  def _assert_icon_only_theme_selector(self, html_content: str, label: str = "dashboard") -> None:
    """Assert the 3-way Light / Dark / System icon-only theme selector contract."""
    self.assertNotIn("theme-toggle-btn", html_content)
    self.assertNotIn("theme-light-label", html_content)
    self.assertNotIn("theme-dark-label", html_content)
    self.assertNotIn(">Light Mode<", html_content)
    self.assertNotIn(">Dark Mode<", html_content)

    selector_match = re.search(
        r'<div id="themeSelector"[^>]*>(.*?)</div>', html_content, re.S
    )
    self.assertIsNotNone(selector_match, f"{label}: missing #themeSelector container")
    selector_block = selector_match.group(0)
    self.assertIn('class="theme-selector"', selector_block)
    self.assertIn('role="group"', selector_block)
    self.assertIn('aria-label="Color theme"', selector_block)
    self.assertNotIn("onclick=", selector_block)

    for btn_id, mode, btn_label in (
        ("themeBtnLight", "light", "Light theme"),
        ("themeBtnDark", "dark", "Dark theme"),
        ("themeBtnSystem", "system", "System theme"),
    ):
      btn_match = re.search(
          rf'<button\b[^>]*\bid="{btn_id}"[^>]*>(.*?)</button>',
          selector_block,
          re.S,
      )
      self.assertIsNotNone(btn_match, f"{label}: missing theme button #{btn_id}")
      btn_html = btn_match.group(0)
      self.assertIn(f'data-theme="{mode}"', btn_html)
      self.assertIn(f'title="{btn_label}"', btn_html)
      self.assertIn(f'aria-label="{btn_label}"', btn_html)
      self.assertIn('aria-pressed="false"', btn_html)
      self.assertIn("<svg ", btn_match.group(1))

    # Strip all tags/SVGs inside #themeSelector to assert zero visible text
    selector_visible_text = re.sub(r"<[^>]+>", "", selector_match.group(1)).strip()
    self.assertEqual(
        selector_visible_text,
        "",
        f"{label}: theme selector must be icon-only with zero visible text, got: {selector_visible_text!r}",
    )

  def test_lipinski_evaluation_compliant(self):
    """Verify Ro5 compliance scoring and return contract for drug-like molecule."""
    props = {
        "full_mwt": 180.16,
        "alogp": 1.31,
        "hbd": 1,
        "hba": 3,
        "rtb": 2,
        "psa": 63.6,
    }
    metrics = visualize_compound.evaluate_lipinski(props)
    self.assertEqual(metrics["violations"], 0)
    self.assertEqual(metrics["violation_details"], [])
    self.assertIn("Compliant", metrics["badge"])
    self.assertEqual(metrics["badge_class"], "status-normal")

  def test_lipinski_evaluation_violations(self):
    """Verify Ro5 violation counting, details, and badge classes."""
    moderate = visualize_compound.evaluate_lipinski({"full_mwt": 550.25, "alogp": 2.0, "hbd": 1, "hba": 4})
    self.assertEqual(moderate["violations"], 1)
    self.assertEqual(moderate["violation_details"], ["MW 550.2 > 500 Da"])
    self.assertIn("Moderate", moderate["badge"])
    self.assertEqual(moderate["badge_class"], "status-warning")

    props = {
        "full_mwt": 620.5,  # >500
        "alogp": 6.2,       # >5.0
        "hbd": 6,          # >5
        "hba": 12,         # >10
    }
    metrics = visualize_compound.evaluate_lipinski(props)
    self.assertEqual(metrics["violations"], 4)
    self.assertEqual(
        metrics["violation_details"],
        ["MW 620.5 > 500 Da", "AlogP 6.20 > 5.0", "HBD 6 > 5", "HBA 12 > 10"],
    )
    self.assertIn("High Violation", metrics["badge"])
    self.assertEqual(metrics["badge_class"], "status-critical")

  def test_radar_svg_generation(self):
    """Verify SVG radar chart markup."""
    props = {"full_mwt": 180.16, "alogp": 1.31, "hbd": 1, "hba": 3, "rtb": 2, "psa": 63.6}
    metrics = visualize_compound.evaluate_lipinski(props)
    svg = visualize_compound.generate_radar_svg(metrics)
    self.assertIn("<svg", svg)
    self.assertIn("</svg>", svg)
    self.assertIn("polygon", svg)
    self.assertIn("Ro5 Boundary", svg)

  def test_pic50_calculation(self):
    """Verify pIC50 mathematical calculation and edge cases including NaN/Inf."""
    self.assertEqual(visualize_bioactivity.calculate_pic50(1.0), 9.0)
    self.assertEqual(visualize_bioactivity.calculate_pic50(10.0), 8.0)
    self.assertEqual(visualize_bioactivity.calculate_pic50(100.0), 7.0)
    self.assertEqual(visualize_bioactivity.calculate_pic50(1000.0), 6.0)
    self.assertIsNone(visualize_bioactivity.calculate_pic50(0.0))
    self.assertIsNone(visualize_bioactivity.calculate_pic50(-5.0))
    self.assertIsNone(visualize_bioactivity.calculate_pic50(float("nan")))
    self.assertIsNone(visualize_bioactivity.calculate_pic50(float("inf")))
    self.assertIsNone(visualize_bioactivity.calculate_pic50(None))

  def test_bioactivity_processing(self):
    """Verify bioactivity binning, potency tiers, target affinities, unit handling, and NaN safety."""
    acts = [
        {"standard_value": "10.0", "standard_units": "nM", "standard_type": "IC50", "target_pref_name": "EGFR"},
        {"standard_value": "0.5", "standard_units": "\u03bcM", "standard_type": "IC50", "target_pref_name": "EGFR"},  # 500 nM
        {"standard_value": "20000.0", "standard_units": "nM", "standard_type": "IC50", "target_pref_name": "COX-1"},
        {"standard_value": "2.0", "standard_units": "m", "standard_type": "IC50"},        # meters -> Unclassified
        {"standard_value": "50.0", "standard_units": "", "standard_type": "IC50"},        # unitless -> Unclassified
        {"standard_value": "-10.0", "standard_units": "nM", "standard_type": "IC50"},     # <=0 -> Unclassified
        {"standard_value": "0.0", "standard_units": "nM", "standard_type": "IC50"},       # <=0 -> Unclassified
        {"normalized_value_nM": "50.0", "standard_type": "IC50"},                         # string-typed normalized
        {"standard_value": "NaN", "standard_units": "nM", "standard_type": "IC50"},
    ]
    res = visualize_bioactivity.process_activities(acts)
    self.assertEqual(res["stats"]["count"], 4)
    self.assertEqual(res["potency_counts"]["high"], 2)
    self.assertEqual(res["potency_counts"]["moderate"], 1)
    self.assertEqual(res["potency_counts"]["weak"], 1)
    self.assertEqual(
        [rec["potency_tier"] for rec in res["records"]],
        [
            "High (<100 nM)",
            "Moderate (100-10,000 nM)",
            "Low (>10,000 nM)",
            "Unclassified",
            "Unclassified",
            "Unclassified",
            "Unclassified",
            "High (<100 nM)",
            "Unclassified",
        ],
    )
    self.assertEqual(
        res["target_affinities"],
        {
            "EGFR": [8.0, 6.3],
            "COX-1": [4.7],
            "Unspecified Target": [7.3],
        },
    )
    # Histogram must not crash on NaN / Inf passed directly
    svg = visualize_bioactivity.generate_histogram_svg([float("nan"), float("inf"), 7.5])
    self.assertIn("<svg", svg)
    # Presorted bisect fast-path must match validating path across all bin boundaries
    boundary_vals = sorted([-1.0, 2.5, 3.0, 3.99, 4.0, 4.5, 5.0, 6.99, 7.0, 8.0, 9.99, 10.0, 11.0, 14.2])
    self.assertEqual(
        visualize_bioactivity.generate_histogram_svg(boundary_vals, _presorted_finite=True),
        visualize_bioactivity.generate_histogram_svg(boundary_vals, _presorted_finite=False),
    )

  def test_aspirin_fallback_svg_precedence_and_invalid_first_candidate_fallback(self):
    """Verify assets/ takes precedence over sample_data/ and non-SVG/empty assets fall back cleanly."""
    with tempfile.TemporaryDirectory() as tmpdir:
      assets_dir = os.path.join(tmpdir, "assets")
      sample_dir = os.path.join(tmpdir, "sample_data")
      os.makedirs(assets_dir)
      os.makedirs(sample_dir)

      assets_svg = os.path.join(assets_dir, "chembl25_aspirin.svg")
      sample_svg = os.path.join(sample_dir, "chembl25_aspirin.svg")
      with open(assets_svg, "w", encoding="utf-8") as f:
        f.write('<svg xmlns="http://www.w3.org/2000/svg"><title>ASSETS_SVG</title></svg>')
      with open(sample_svg, "w", encoding="utf-8") as f:
        f.write('<svg xmlns="http://www.w3.org/2000/svg"><title>SAMPLE_SVG</title></svg>')

      with mock.patch("_common.get_project_root", return_value=tmpdir):
        # 1. Valid assets/ fixture wins over sample_data/
        loaded = visualize_compound._load_aspirin_fallback_svg()
        self.assertIsNotNone(loaded)
        self.assertIn("ASSETS_SVG", loaded)
        self.assertNotIn("SAMPLE_SVG", loaded)

        # 2. Empty, non-SVG, or unsafe/malformed assets/ fixture falls back to sample_data/
        for bad_content in ("", "not-an-svg-file", "<svg/onload=alert(1)></svg>"):
          with self.subTest(bad_content=bad_content):
            with open(assets_svg, "w", encoding="utf-8") as f:
              f.write(bad_content)
            fallback = visualize_compound._load_aspirin_fallback_svg()
            self.assertIsNotNone(fallback)
            self.assertIn("SAMPLE_SVG", fallback)

  def test_live_chembl_v34_field_shapes(self):
    """Verify string max_phase='4.0', max_phase=0, None molecule_properties, and float-string hbd."""
    metrics = visualize_compound.evaluate_lipinski({
        "full_mwt": "180.16",
        "alogp": "1.31",
        "hbd": "1.0",
        "hba": "3.0",
        "rtb": "N/A",
        "psa": "63.6",
    })
    self.assertEqual(metrics["hbd"], 1)
    self.assertEqual(metrics["hba"], 3)
    self.assertEqual(metrics["rtb"], 0)

    # Biologic with molecule_properties=None
    card = visualize_compound.render_compound_card({
        "molecule_chembl_id": "CHEMBL1201585",
        "pref_name": "TRASTUZUMAB",
        "max_phase": "4.0",
        "molecule_properties": None,
        "molecule_structures": None,
    })
    self.assertIn("TRASTUZUMAB", card)
    self.assertIn("Phase 4", card)
    # Must NOT load Aspirin 2D SVG for non-CHEMBL25 compound
    self.assertIn("2D Structure Preview Unavailable", card)

    # render_clinical_tracker handles string max_phase='4.0' and max_phase=0 (Preclinical)
    tracker_str = generate_dashboard.render_clinical_tracker({"max_phase": "4.0"}, None)
    self.assertIn("Phase 4", tracker_str)
    tracker_zero = generate_dashboard.render_clinical_tracker({"max_phase": 0}, None)
    self.assertIn("Phase 0", tracker_zero)

  def test_xss_and_script_escaping(self):
    """Verify untrusted SDF, SVG, first_approval, and molecule IDs cannot break out or inject script."""
    malicious_mol = {
        "molecule_chembl_id": "CHEMBL999<img src=x onerror=alert(1)>",
        "pref_name": "TEST<script>alert(1)</script>",
        "max_phase": 4,
        "first_approval": "1999<script>alert(2)</script>",
        "molecule_properties": {"full_mwt": 200.0},
    }
    malicious_sdf = "TEST\n  RDKit 3D\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 <X> 0  0\nM  END\n</script><script>alert(3)</script><!--"
    malicious_svg = '<svg xmlns="http://www.w3.org/2000/svg" onload="alert(4)"><script>alert(5)</script><a xlink:href="javascript:alert(6)"><circle cx="5" cy="5" r="5"/></a></svg>'

    dash = generate_dashboard.build_full_dashboard(
        title="XSS Test",
        compound_data=malicious_mol,
        sdf_content=malicious_sdf,
        svg_content=malicious_svg,
    )
    self.assertNotIn("<script>alert(1)</script>", dash)
    self.assertNotIn("<script>alert(2)</script>", dash)
    self.assertNotIn("<script>alert(3)</script>", dash)
    self.assertNotIn("onload=\"alert(4)\"", dash)
    self.assertNotIn("<script>alert(5)</script>", dash)
    self.assertNotIn("javascript:alert(6)", dash)
    # Exactly two executable inline script tags should exist (anti-FOUC head init + main engine)
    exec_scripts = re.findall(r"<script>(.*?)</script>", dash, re.S)
    self.assertEqual(len(exec_scripts), 2)
    for script_body in exec_scripts:
      self.assertNotIn("alert(", script_body)

  def test_sanitize_svg_blocks_xss_bypasses_and_dtd_while_preserving_valid_svg(self):
    """Verify XML allowlist SVG sanitizer defeats regex bypasses, DTDs, and unsafe CSS/URIs."""
    # Malformed HTML-style XSS payloads and DTD/entity declarations must fail closed to "".
    fail_closed_payloads = (
        "<svg/onload=alert(1)></svg>",
        "<svg><scr<script/>ipt>alert(1)</scr<script/>ipt></svg>",
        "<svg><a href=javascript:alert(1)><rect width='10' height='10'/></a></svg>",
        "<svg></svg><img/src=x/onerror=alert(1)>",
        '<!DOCTYPE svg [<!ENTITY x "boom">]><svg xmlns="http://www.w3.org/2000/svg"><text>&x;</text></svg>',
    )
    for payload in fail_closed_payloads:
      with self.subTest(payload=payload[:40]):
        self.assertEqual(visualize_compound.sanitize_svg(payload), "")

    # Well-formed XML SVGs with active tags, foreign namespaces, or unsafe CSS/URIs must strip them.
    strip_payloads = (
        ('<svg xmlns="http://www.w3.org/2000/svg"><a href="&#106;avascript:alert(1)"><circle cx="5" cy="5" r="5"/></a></svg>', ("javascript:", "<a")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><iframe srcdoc="&lt;script&gt;alert(1)&lt;/script&gt;"/></svg>', ("<iframe", "srcdoc", "alert(")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><animate onbegin="alert(1)" attributeName="x" dur="1s"/></svg>', ("<animate", "onbegin")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><set attributeName="href" to="javascript:alert(1)"/></svg>', ("<set", "javascript:")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><use href="https://evil.test/x.svg#p"/></svg>', ("evil.test", "href=")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><style>@import url(https://evil.test/a.css);</style></svg>', ("@import", "evil.test")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><style>&lt;/style&gt;&lt;script&gt;alert(1)&lt;/script&gt;</style></svg>', ("<script", "alert(")),
        ('<svg xmlns="http://www.w3.org/2000/svg"><style>rect{fill:url\t(https://evil.test/x)}</style></svg>', ("evil.test",)),
        ('<svg xmlns="http://www.w3.org/2000/svg"><style>rect{fill:u\\72 l(https://evil.test/x)}</style></svg>', ("evil.test",)),
        ('<svg xmlns="http://www.w3.org/2000/svg" xmlns:h="http://www.w3.org/1999/xhtml"><h:script>alert(1)</h:script></svg>', ("script", "alert(")),
    )
    for payload, forbidden in strip_payloads:
      with self.subTest(payload=payload[:50]):
        cleaned = visualize_compound.sanitize_svg(payload)
        for token in forbidden:
          self.assertNotIn(token, cleaned.lower())

    # Valid RDKit-style SVG (XML decl, white background rect, path, local <use>) is preserved cleanly.
    rdkit_svg = (
        "<?xml version='1.0' encoding='iso-8859-1'?>\n"
        "<svg xmlns='http://www.w3.org/2000/svg' xmlns:xlink='http://www.w3.org/1999/xlink' viewBox='0 0 100 100'>"
        "<defs><circle id='a1' cx='10' cy='10' r='5'/></defs>"
        "<rect style='opacity:1.0;fill:#FFFFFF;stroke:none' width='100' height='100'/>"
        "<path d='M 0,0 L 50,50' style='fill:none;stroke:#000000;stroke-width:2px'/>"
        "<use xlink:href='#a1'/>"
        "</svg>"
    )
    cleaned_rdkit = visualize_compound.sanitize_svg(rdkit_svg)
    self.assertIn("<path ", cleaned_rdkit)
    self.assertIn('href="#a1"', cleaned_rdkit)
    self.assertNotIn("#FFFFFF", cleaned_rdkit)
    self.assertEqual(cleaned_rdkit, visualize_compound.sanitize_svg(cleaned_rdkit))

  def test_similarity_gallery_tier_and_heavy_mwt_slider(self):
    """Verify 84.7% uses Amber (<85%) and MW > 800 Da expands slider max dynamically."""
    sim_data = {
        "molecules": [
            {
                "molecule_chembl_id": "CHEMBL_HEAVY",
                "pref_name": "MACROCYCLE",
                "similarity": "84.7",
                "molecule_structures": {"canonical_smiles": "CCCCCCCC"},
                "molecule_properties": {"full_mwt": "1150.5", "alogp": "4.2", "hbd": "2.0", "hba": "6.0"},
            }
        ]
    }
    html_out = visualize_similarity.render_similarity_gallery(sim_data)
    self.assertIn("color:#D97706", html_out)  # <85% is Amber, not Teal
    self.assertIn('max="1200" value="1200"', html_out)
    self.assertIn('id="similarity-filter" min="0" max="100" value="0"', html_out)

  def test_similarity_gallery(self):
    """Verify similarity gallery and heatmap rendering."""
    sim_data = {
        "molecules": [
            {
                "molecule_chembl_id": "CHEMBL26",
                "pref_name": "SALICYLIC ACID",
                "similarity": 91.2,
                "molecule_structures": {"canonical_smiles": "O=C(O)c1ccccc1O"},
                "molecule_properties": {"full_mwt": 138.12, "alogp": 1.48},
            }
        ]
    }
    html_out = visualize_similarity.render_similarity_gallery(sim_data)
    self.assertIn("CHEMBL26", html_out)
    self.assertIn("SALICYLIC ACID", html_out)
    self.assertIn("91.2% Match", html_out)
    self.assertIn("Normalized Descriptor Heatmap Matrix", html_out)

  def test_dashboard_compiler_design_and_controls(self):
    """Verify interactive dashboard color tokens, node map, theme toggle, and zoom controls."""
    dashboard = self._build_sample_aspirin_dashboard()

    # Verify relationship node map elements
    self.assertIn("physics-viewport", dashboard)
    self.assertIn("stepPhysics", dashboard)
    self.assertIn("Interactive Relationship Node Map", dashboard)
    self.assertNotIn("Physics Graph", dashboard)
    self.assertNotIn("Pause Physics", dashboard)

    self._assert_icon_only_theme_selector(dashboard, label="compiled dashboard")

    # Verify Light & Dark theme color tokens
    for token in ("#FAFAF9", "#FFFFFF", "#E7E5E4", "#1C1917", "#787774", "#0D0E11", "#16171D", "#292A30", "#ECE8E2", "#9A9895"):
      self.assertIn(token, dashboard)

    # Verify Data Visualization Color Palette
    for pal_color in ("#0D9488", "#D97706", "#4F46E5", "#059669", "#E11D48"):
      self.assertIn(pal_color, dashboard)

    # Verify all interactive visual components have Zoom In, Zoom Out, and Reset View controls
    expected_controls = [
        "zoomView('chem2d', 1.25)",
        "zoomView('chem2d', 0.8)",
        "resetView('chem2d')",
        "zoom3D(1.25)",
        "zoom3D(0.8)",
        "reset3DView()",
        "zoomView('radar', 1.25)",
        "zoomView('radar', 0.8)",
        "resetView('radar')",
        "zoomNetwork(1.25)",
        "zoomNetwork(0.8)",
        "resetPhysicsPositions()",
        "zoomView('hist', 1.25)",
        "zoomView('hist', 0.8)",
        "resetView('hist')",
        "resetActivityFilter()",
        "resetAnalogFilters()",
    ]
    for ctrl in expected_controls:
      self.assertIn(ctrl, dashboard, f"Missing interactive control: {ctrl}")

    # Verify all 5 sections contain populated data
    for expected_data in (
        "CHEMBL25",
        "ASPIRIN",
        "CC(=O)Oc1ccccc1C(=O)O",
        "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
        "Cyclooxygenase-1 inhibitor",
        "Cyclooxygenase-2 inhibitor",
        "Myocardial Infarction",
        "CHEMBL26",
        "SALICYLIC ACID",
        "CHEMBL112",
        "DIFLUNISAL",
    ):
      self.assertTrue(expected_data in dashboard, f"Missing expected data in dashboard: {expected_data}")

  def test_javascript_syntax_and_runtime_execution(self):
    """Compile a fresh dashboard and verify embedded JS syntax, security, and runtime behavior."""
    if shutil.which("node") is None:
      self.skipTest("node is not installed in this environment")

    html_content = self._build_sample_aspirin_dashboard()

    scripts = re.findall(r"<script>(.*?)</script>", html_content, re.S)
    self.assertEqual(len(scripts), 2, "Expected anti-FOUC init and main inline <script> blocks")
    init_js, js_code = scripts

    sdf_match = re.search(r'<script id="sdf-data" type="text/plain">(.*?)</script>', html_content, re.S)
    json_match = re.search(r'<script id="dashboard-data" type="application/json">(.*?)</script>', html_content, re.S)
    self.assertIsNotNone(sdf_match)
    self.assertIsNotNone(json_match)

    harness_js = f"""
    const assert = require('assert');

    function makeEl(id, opts = {{}}) {{
      const attrs = Object.assign({{}}, opts.attrs || {{}});
      const classes = new Set(opts.classes || []);
      const children = [];
      const listeners = {{}};
      const childSvg = {{
        style: {{}},
        setAttribute(k, v) {{ attrs[k] = v; }},
        getAttribute(k) {{ return attrs[k]; }}
      }};
      return {{
        id,
        textContent: opts.textContent || '',
        innerHTML: '',
        value: opts.value || '',
        style: {{}},
        classList: {{
          toggle(c, force) {{
            if (force === undefined) {{
              if (classes.has(c)) {{ classes.delete(c); return false; }}
              classes.add(c); return true;
            }}
            if (force) classes.add(c); else classes.delete(c);
            return force;
          }},
          add(c) {{ classes.add(c); }},
          remove(c) {{ classes.delete(c); }},
          contains(c) {{ return classes.has(c); }}
        }},
        setAttribute(k, v) {{ attrs[k] = String(v); }},
        getAttribute(k) {{ return attrs[k]; }},
        hasAttribute(k) {{ return Object.prototype.hasOwnProperty.call(attrs, k); }},
        appendChild(child) {{ children.push(child); this.firstChild = child; }},
        querySelector(sel) {{ return sel === 'svg' ? childSvg : null; }},
        getBoundingClientRect() {{ return {{ width: 680, height: 310, left: 0, top: 0 }}; }},
        addEventListener(ev, fn) {{ (listeners[ev] = listeners[ev] || []).push(fn); }},
        click() {{ (listeners.click || []).forEach(fn => fn({{ target: this }})); }},
        children,
        childSvg
      }};
    }}

    const elements = {{
      'sdf-data': makeEl('sdf-data', {{ textContent: {json.dumps(sdf_match.group(1))} }}),
      'dashboard-data': makeEl('dashboard-data', {{ textContent: {json.dumps(json_match.group(1))} }}),
      'themeSelector': makeEl('themeSelector'),
      'themeBtnLight': makeEl('themeBtnLight', {{ classes: ['theme-selector-btn'], attrs: {{ 'data-theme': 'light' }} }}),
      'themeBtnDark': makeEl('themeBtnDark', {{ classes: ['theme-selector-btn'], attrs: {{ 'data-theme': 'dark' }} }}),
      'themeBtnSystem': makeEl('themeBtnSystem', {{ classes: ['theme-selector-btn'], attrs: {{ 'data-theme': 'system' }} }}),
      'mol-3d-viewer': makeEl('mol-3d-viewer'),
      'physics-viewport': makeEl('physics-viewport'),
      'physics-tooltip': makeEl('physics-tooltip'),
      'physics-toggle-btn': makeEl('physics-toggle-btn'),
      'spin-toggle-btn': makeEl('spin-toggle-btn'),
      'style-btn-stick': makeEl('style-btn-stick', {{ attrs: {{ 'data-style-btn': 'stick' }} }}),
      'style-btn-ballstick': makeEl('style-btn-ballstick', {{ attrs: {{ 'data-style-btn': 'ballstick' }} }}),
      'style-btn-sphere': makeEl('style-btn-sphere', {{ attrs: {{ 'data-style-btn': 'sphere' }} }}),
      'style-btn-surface': makeEl('style-btn-surface', {{ attrs: {{ 'data-style-btn': 'surface' }} }}),
      'toggle-fg-btn': makeEl('toggle-fg-btn'),
      'chem-svg-container': makeEl('chem-svg-container'),
      'radar-svg-container': makeEl('radar-svg-container'),
      'hist-svg-container': makeEl('hist-svg-container'),
      'activity-table-search': makeEl('activity-table-search'),
      'similarity-filter': makeEl('similarity-filter', {{ value: '70' }}),
      'mwt-filter': makeEl('mwt-filter', {{ value: '800' }}),
      'similarity-filter-val': makeEl('similarity-filter-val'),
      'mwt-filter-val': makeEl('mwt-filter-val'),
      'visible-analog-count': makeEl('visible-analog-count')
    }};

    const allElements = Object.values(elements);
    const mqlListeners = [];
    const darkMql = {{
      matches: false,
      addEventListener(ev, fn) {{ if (ev === 'change') mqlListeners.push(fn); }},
      fireChange(isDark) {{
        this.matches = isDark;
        mqlListeners.forEach(fn => fn({{ matches: isDark }}));
      }}
    }};

    global.window = {{
      // Simulate sandboxed iframe where localStorage throws SecurityError
      get localStorage() {{
        throw new Error('SecurityError: Storage is disabled inside sandboxed iframe');
      }},
      matchMedia: () => darkMql,
      addEventListener() {{}},
      requestAnimationFrame: () => 1,
      cancelAnimationFrame() {{}}
    }};
    global.requestAnimationFrame = () => 1;
    global.cancelAnimationFrame = () => {{}};

    global.document = {{
      readyState: 'complete',
      documentElement: makeEl('html'),
      body: makeEl('body'),
      getElementById(id) {{ return elements[id] || null; }},
      createElementNS(ns, tag) {{ return makeEl(tag); }},
      createElement(tag) {{ return makeEl(tag); }},
      querySelectorAll(sel) {{
        const attrMatch = sel.match(/^\\[([a-z0-9_-]+)\\]$/i);
        if (attrMatch) return allElements.filter(el => el.hasAttribute(attrMatch[1]));
        const clsMatch = sel.match(/\\.([a-z0-9_-]+)$/i);
        if (clsMatch) return allElements.filter(el => el.classList.contains(clsMatch[1]));
        return [];
      }},
      addEventListener() {{}}
    }};

    {init_js}
    {js_code}

    function assertThemeState(expectedMode, expectedEffective) {{
      const expectDark = expectedEffective === 'dark';
      assert.strictEqual(document.documentElement.getAttribute('data-theme-mode'), expectedMode);
      assert.strictEqual(document.documentElement.getAttribute('data-theme'), expectedEffective);
      assert.strictEqual(document.documentElement.classList.contains('dark'), expectDark);
      assert.strictEqual(document.body.classList.contains('dark'), expectDark);
      for (const [id, mode] of [['themeBtnLight', 'light'], ['themeBtnDark', 'dark'], ['themeBtnSystem', 'system']]) {{
        const isActive = mode === expectedMode;
        assert.strictEqual(elements[id].getAttribute('aria-pressed'), isActive ? 'true' : 'false');
        assert.strictEqual(elements[id].classList.contains('active'), isActive);
      }}
    }}

    function assertActiveStyleBtn(activeStyle) {{
      for (const style of ['stick', 'ballstick', 'sphere', 'surface']) {{
        const btn = elements['style-btn-' + style];
        const isActive = style === activeStyle;
        assert.strictEqual(btn.classList.contains('active'), isActive);
        assert.strictEqual(btn.getAttribute('aria-pressed'), isActive ? 'true' : 'false');
      }}
    }}

    // Verify 1: 3-way Light / Dark / System selector works even when localStorage throws
    assertThemeState('system', 'light');

    // Live system color-scheme change updates effective theme in 'system' mode
    darkMql.fireChange(true);
    assertThemeState('system', 'dark');
    darkMql.fireChange(false);
    assertThemeState('system', 'light');

    // Explicit Dark button click pins dark theme and ignores OS changes
    elements['themeBtnDark'].click();
    assertThemeState('dark', 'dark');
    darkMql.fireChange(false);
    assertThemeState('dark', 'dark');

    // Explicit Light button click pins light theme and ignores OS changes
    elements['themeBtnLight'].click();
    assertThemeState('light', 'light');
    darkMql.fireChange(true);
    assertThemeState('light', 'light');

    // Clicking System button resumes following live OS preference (currently dark)
    elements['themeBtnSystem'].click();
    assertThemeState('system', 'dark');

    // Verify 2: 3D Conformer ('Structural Data Diagram') rendered 21 atoms and bonds
    const svg3d = elements['mol-3d-viewer'].firstChild;
    assert(svg3d, '3D SVG must be appended to #mol-3d-viewer');
    assert(svg3d.innerHTML.includes('<circle'), '3D conformer must render atom circles');
    assert(svg3d.innerHTML.includes('<line'), '3D conformer must render bond lines');
    const circleCount3D = (svg3d.innerHTML.match(/<circle/g) || []).length;
    assert.strictEqual(circleCount3D, 21, 'Aspirin 3D conformer must render 21 atoms');

    // Verify initial active style button is 'ballstick' only
    assertActiveStyleBtn('ballstick');

    // Test 3D Zoom In, Zoom Out, Reset View, Style switches + Button Highlighting, and Spin
    zoom3D(1.25);
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-zoom'), '1.25');
    zoom3D(0.8);
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-zoom'), '1');

    setViewerStyle('stick');
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-style'), 'stick');
    assertActiveStyleBtn('stick');

    setViewerStyle('surface');
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-style'), 'surface');
    assert(svg3d.innerHTML.includes('fill-opacity="0.16"'), 'Surface style must render VDW surface');
    assertActiveStyleBtn('surface');

    setViewerStyle('sphere');
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-style'), 'sphere');
    assertActiveStyleBtn('sphere');

    toggleSpin3D();
    assert.strictEqual(elements['spin-toggle-btn'].textContent, 'Pause Spin');
    reset3DView();
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-zoom'), '1');
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-style'), 'ballstick');
    assert.strictEqual(elements['spin-toggle-btn'].textContent, 'Auto-Spin');
    assertActiveStyleBtn('ballstick');

    // Verify 3: Interactive Relationship Node Map rendered all nodes & edges
    const netHtml = elements['physics-viewport'].innerHTML;
    assert(netHtml.includes('id="physics-graph-group"'), 'Node map must render physics-graph-group');
    assert(netHtml.includes('CHEMBL25'), 'Node map must include query compound CHEMBL25');
    assert(netHtml.includes('CHEMBL26'), 'Node map must include analog CHEMBL26');
    assert(netHtml.includes('CHEMBL112'), 'Node map must include analog CHEMBL112');
    const nodeCircles = (netHtml.match(/<circle/g) || []).length;
    assert.strictEqual(nodeCircles, 5, 'Node map must render 5 compound nodes');

    // Test Node Map Zoom In, Zoom Out, Reset View, and initAngle===0 non-collision
    zoomNetwork(1.25);
    assert.strictEqual(elements['physics-viewport'].getAttribute('data-zoom'), '1.25');
    assert(elements['physics-viewport'].innerHTML.includes('scale(1.250)'));
    zoomNetwork(0.8);
    assert.strictEqual(elements['physics-viewport'].getAttribute('data-zoom'), '1');
    resetPhysicsPositions();
    assert.strictEqual(elements['physics-viewport'].getAttribute('data-zoom'), '1');
    // Analog #0 (initAngle === 0) must stay distinct from Analog #1
    assert.notStrictEqual(
      nodes[1].x.toFixed(2) + ',' + nodes[1].y.toFixed(2),
      nodes[2].x.toFixed(2) + ',' + nodes[2].y.toFixed(2),
      'Analog #0 must not collide onto Analog #1 after resetPhysicsPositions()'
    );

    // Pause must cancel animation frame loop cleanly without busy-looping
    togglePhysicsSimulation();
    assert.strictEqual(physicsRunning, false);
    assert.strictEqual(physicsAnimId, null);
    togglePhysicsSimulation();
    assert.strictEqual(physicsRunning, true);

    // Verify 4: V3000 SDF parser works natively and empty SDF does NOT fabricate Aspirin
    const v3000 = [
      'TEST_V3000', '', '',
      '  0  0  0     0  0            999 V3000',
      'M  V30 BEGIN CTAB',
      'M  V30 COUNTS 2 1 0 0 0',
      'M  V30 BEGIN ATOM',
      'M  V30 1 C 0.0 0.0 0.0 0',
      'M  V30 2 O 1.2 0.0 0.0 0',
      'M  V30 END ATOM',
      'M  V30 BEGIN BOND',
      'M  V30 1 2 1 2',
      'M  V30 END BOND',
      'M  V30 END CTAB',
      'M  END'
    ].join('\\n');
    const parsedV3000 = parseSdfAtomsAndBonds(v3000);
    assert.strictEqual(parsedV3000.atoms.length, 2, 'V3000 SDF must parse 2 atoms');
    assert.strictEqual(parsedV3000.bonds.length, 1, 'V3000 SDF must parse 1 bond');

    // Empty SDF must render unavailable state instead of Aspirin fallback and must not start spin timer
    elements['sdf-data'].textContent = '';
    init3DViewer();
    assert.strictEqual(elements['mol-3d-viewer'].getAttribute('data-has-3d'), 'false');
    assert(elements['mol-3d-viewer'].innerHTML.includes('3D conformer coordinates unavailable'));
    toggleSpin3D();
    assert.strictEqual(spinTimer3D, null, 'toggleSpin3D must not start timer when no 3D structure exists');

    // Malformed V2000 bond lines must be skipped rather than fabricating 0-0 self-bonds
    const badBondV2000 = [
      'TEST', '', '',
      '  2  2  0  0  0  0  0  0  0  0999 V2000',
      '    0.0000    0.0000    0.0000 C   0  0',
      '    1.2000    0.0000    0.0000 O   0  0',
      '  1  2  1  0  0  0  0',
      'BAD  99  1  0  0  0  0',
      'M  END'
    ].join('\\n');
    const parsedBadBond = parseSdfAtomsAndBonds(badBondV2000);
    assert.strictEqual(parsedBadBond.atoms.length, 2);
    assert.strictEqual(parsedBadBond.bonds.length, 1);

    // Malformed similarities (null entry, 0 similarity, NaN similarity) must not crash or emit NaN coords
    elements['dashboard-data'].textContent = JSON.stringify({{
      molecule: {{ molecule_chembl_id: 'CHEMBL941', pref_name: 'IMATINIB' }},
      similarities: [
        null,
        {{ molecule_chembl_id: 'CHEMBL_ZERO', pref_name: 'ZERO_SIM', similarity: 0 }},
        {{ molecule_chembl_id: 'CHEMBL_NAN', pref_name: 'BAD_SIM', similarity: 'not-a-number' }}
      ]
    }});
    initPhysicsNetwork();
    assert(!elements['physics-viewport'].innerHTML.includes('NaN'), 'Physics SVG must never contain NaN coordinates');
    const zeroNode = nodes.find(n => n.id === 'CHEMBL_ZERO');
    assert(zeroNode, 'Zero-similarity analog must be rendered');
    assert.strictEqual(zeroNode.similarity, 0, 'Falsy 0 similarity must not be replaced by 85');

    // Empty similarities must NOT fabricate SALICYLIC ACID / CHEMBL25
    elements['dashboard-data'].textContent = JSON.stringify({{ molecule: {{ molecule_chembl_id: 'CHEMBL941', pref_name: 'IMATINIB' }}, similarities: [] }});
    initPhysicsNetwork();
    assert(!elements['physics-viewport'].innerHTML.includes('CHEMBL26'), 'Must not fabricate Aspirin analogs');
    assert(elements['physics-viewport'].innerHTML.includes('CHEMBL941'));

    // Untrusted node ID must be XML-escaped in SVG innerHTML
    elements['dashboard-data'].textContent = JSON.stringify({{ molecule: {{ molecule_chembl_id: 'ID<img onerror=x>', pref_name: 'X' }}, similarities: [] }});
    initPhysicsNetwork();
    assert(!elements['physics-viewport'].innerHTML.includes('<img'), 'Untrusted node ID must be escaped');
    assert(elements['physics-viewport'].innerHTML.includes('&lt;img'));

    // Verify 5: 2D Structure, Radar, and Histogram Zoom In / Zoom Out / Reset View
    for (const target of ['chem2d', 'radar', 'hist']) {{
      const cid = viewContainers[target];
      zoomView(target, 1.25);
      assert.strictEqual(elements[cid].getAttribute('data-zoom'), '1.25');
      assert(elements[cid].childSvg.style.transform.includes('scale(1.250)'));
      zoomView(target, 0.8);
      assert.strictEqual(elements[cid].getAttribute('data-zoom'), '1');
      resetView(target);
      assert.strictEqual(elements[cid].getAttribute('data-zoom'), '1');
    }}

    clearInterval(spinTimer3D);

    // Verify 6: localStorage persistence when storage is writable
    const memStore = new Map();
    Object.defineProperty(global.window, 'localStorage', {{
      configurable: true,
      value: {{
        getItem: k => (memStore.has(k) ? memStore.get(k) : null),
        setItem: (k, v) => memStore.set(k, String(v))
      }}
    }});
    elements['themeBtnDark'].click();
    assert.strictEqual(memStore.get('chembl-theme'), 'dark');
    elements['themeBtnLight'].click();
    assert.strictEqual(memStore.get('chembl-theme'), 'light');
    elements['themeBtnSystem'].click();
    assert.strictEqual(memStore.get('chembl-theme'), 'system');

    console.log('ALL_RUNTIME_ASSERTIONS_PASSED');
    """

    with tempfile.TemporaryDirectory() as tmpdir:
      # 1. Verify JS syntax via `node --check` on every executable <script> block
      for idx, script_body in enumerate(scripts):
        js_file = os.path.join(tmpdir, f"script_{idx}.js")
        with open(js_file, "w", encoding="utf-8") as tf:
          tf.write(script_body)
        check_res = subprocess.run(
            ["node", "--check", js_file],
            capture_output=True, text=True, encoding="utf-8", errors="replace", check=False,
        )
        self.assertEqual(check_res.returncode, 0, f"JS syntax error in script #{idx}: {check_res.stderr}")

      # 2. Execute JS inside the simulated sandboxed DOM
      harness_path = os.path.join(tmpdir, "harness.js")
      with open(harness_path, "w", encoding="utf-8") as hf:
        hf.write(harness_js)
      run_res = subprocess.run(
          ["node", harness_path],
          capture_output=True, text=True, encoding="utf-8", errors="replace", check=False,
      )
      self.assertEqual(run_res.returncode, 0, f"Runtime verification failed:\nSTDOUT: {run_res.stdout}\nSTDERR: {run_res.stderr}")
      self.assertIn("ALL_RUNTIME_ASSERTIONS_PASSED", run_res.stdout)

  def test_malformed_field_shapes_and_strict_json_embedding(self):
    """Verify non-dict/non-list/non-string field shapes and NaN/Inf floats never crash or emit invalid JSON."""
    malformed_mol = {
        "molecule_chembl_id": "CHEMBL_EDGE",
        "pref_name": "EDGE CASE",
        "max_phase": "   ",
        "molecule_properties": ["not-a-dict"],
        "molecule_structures": "not-a-dict",
        "mechanisms": [None, "bad", {"mechanism_of_action": "Valid MoA"}],
        "indications": "not-a-list",
        "raw_nan": float("nan"),
        "raw_inf": float("inf"),
    }
    malformed_act = {
        "activities": [
            {
                "activity_id": 0,
                "assay_chembl_id": 12345,
                "target_pref_name": ["list-target"],
                "target_organism": 9606,
                "standard_type": 50,
                "standard_relation": 1,
                "standard_value": 10.0,
                "standard_units": "nM",
            }
        ]
    }
    malformed_sim = {
        "molecules": [
            {
                "molecule_chembl_id": "CHEMBL_NEG",
                "pref_name": "NEG SIM",
                "similarity": -25.0,
                "molecule_structures": "bad",
                "molecule_properties": ["bad"],
            }
        ]
    }
    dash = generate_dashboard.build_full_dashboard(
        title="Edge Case Test",
        compound_data=malformed_mol,
        activity_data=malformed_act,
        similarity_data=malformed_sim,
    )
    self.assertIn("Preclinical", dash)
    self.assertNotIn("Phase  ", dash)
    self.assertIn("Valid MoA", dash)
    self.assertIn("width:0.0%", dash)
    self.assertIn('aria-label="Filter bioactivity table by target or assay"', dash)

    # Embedded #dashboard-data must be strict RFC 8259 JSON (no bare NaN/Infinity)
    match = re.search(r'<script id="dashboard-data" type="application/json">(.*?)</script>', dash, re.S)
    self.assertIsNotNone(match)
    raw_json = match.group(1)
    self.assertNotIn("NaN", raw_json)
    self.assertNotIn("Infinity", raw_json)
    parsed = json.loads(raw_json)
    self.assertIsNone(parsed["molecule"]["raw_nan"])
    self.assertIsNone(parsed["molecule"]["raw_inf"])

    # Non-list top-level arrays must not crash renderers
    self.assertIn("No bioactivity measurements found", visualize_bioactivity.render_bioactivity_card({"activities": 42}))
    self.assertIn("No chemical analogs found", visualize_similarity.render_similarity_gallery({"molecules": 42}))

  def test_committed_dashboards_have_icon_only_theme_selector(self):
    """Verify all committed dashboard HTML files ship the icon-only 3-way theme selector."""
    for rel_path in ("dashboard.html", os.path.join("output", "aspirin", "dashboard.html")):
      full_path = os.path.join(PROJECT_ROOT, rel_path)
      with self.subTest(path=rel_path):
        with open(full_path, "r", encoding="utf-8") as f:
          content = f.read()
        self._assert_icon_only_theme_selector(content, label=rel_path)


if __name__ == "__main__":
  unittest.main()
