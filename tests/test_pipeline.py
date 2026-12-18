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

"""End-to-end integration tests for run_pipeline.py."""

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

import run_pipeline

PIPELINE_SCRIPT = os.path.join(PROJECT_ROOT, "scripts", "run_pipeline.py")
GEN_DASHBOARD_SCRIPT = os.path.join(PROJECT_ROOT, "scripts", "generate_dashboard.py")
VIS_COMPOUND_SCRIPT = os.path.join(PROJECT_ROOT, "scripts", "visualize_compound.py")
SCHEMA_PATH = os.path.join(PROJECT_ROOT, "assets", "dashboard_schema.json")


def _assert_matches_dashboard_schema(testcase: unittest.TestCase, payload: dict) -> None:
  """Validate payload against required keys and property types in dashboard_schema.json."""
  with open(SCHEMA_PATH, "r", encoding="utf-8") as f:
    schema = json.load(f)
  for req in schema.get("required", []):
    testcase.assertIn(req, payload, f"Missing required top-level key: {req}")
  meta = payload["metadata"]
  testcase.assertIsInstance(meta, dict)
  for req in schema["properties"]["metadata"]["required"]:
    testcase.assertIn(req, meta, f"Missing required metadata key: {req}")
    testcase.assertIsInstance(meta[req], str)
  testcase.assertIn("structures", payload)
  testcase.assertIsInstance(payload["structures"], dict)
  testcase.assertIsInstance(payload["structures"].get("has_3d"), bool)
  for list_key in ("bioactivities", "mechanisms", "indications", "similarities"):
    testcase.assertIn(list_key, payload, f"Missing top-level schema key: {list_key}")
    testcase.assertIsInstance(payload[list_key], list)


class TestPipelineIntegration(unittest.TestCase):
  """End-to-end integration tests for the unified pipeline."""

  def setUp(self):
    self.temp_dir = tempfile.mkdtemp()

  def tearDown(self):
    if os.path.exists(self.temp_dir):
      shutil.rmtree(self.temp_dir)

  def test_molecule_mock_pipeline(self):
    """Test full compound profiling pipeline in mock mode and verify schema parity."""
    cmd = [
        sys.executable,
        PIPELINE_SCRIPT,
        "--molecule", "CHEMBL25",
        "--mock",
        "-o", self.temp_dir,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    self.assertEqual(proc.returncode, 0, f"Pipeline failed: {proc.stderr}")

    # Verify generated artifacts
    dashboard_path = os.path.join(self.temp_dir, "dashboard.html")
    data_path = os.path.join(self.temp_dir, "data.json")
    sdf_path = os.path.join(self.temp_dir, "structure.sdf")
    svg_path = os.path.join(self.temp_dir, "structure.svg")

    self.assertTrue(os.path.exists(dashboard_path))
    self.assertTrue(os.path.exists(data_path))
    self.assertTrue(os.path.exists(sdf_path))
    self.assertTrue(os.path.exists(svg_path))

    # Verify data.json conforms to assets/dashboard_schema.json
    with open(data_path, "r", encoding="utf-8") as f:
      data_json = json.load(f)
    _assert_matches_dashboard_schema(self, data_json)

    # Inspect dashboard contents and embedded #dashboard-data schema parity
    with open(dashboard_path, "r", encoding="utf-8") as f:
      html_content = f.read()

    self.assertNotIn("3Dmol-min.js", html_content)
    self.assertNotIn("tailwindcss compatibility hook", html_content)
    self.assertIn("ASPIRIN", html_content)
    self.assertIn("CHEMBL25", html_content)
    self.assertIn("Zdrazil", html_content)
    self.assertIn("Davies", html_content)
    self.assertIn("Disclaimer:", html_content)

    match = re.search(r'<script id="dashboard-data" type="application/json">(.*?)</script>', html_content, re.S)
    self.assertIsNotNone(match)
    embedded = json.loads(match.group(1))
    _assert_matches_dashboard_schema(self, embedded)

  def test_target_mock_pipeline(self):
    """Test target bioactivity profiling pipeline in mock mode without CHEMBL25 leakage."""
    cmd = [
        sys.executable,
        PIPELINE_SCRIPT,
        "--target", "CHEMBL203",
        "--activity_type", "IC50",
        "--mock",
        "-o", self.temp_dir,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    self.assertEqual(proc.returncode, 0, f"Target pipeline failed: {proc.stderr}")

    dashboard_path = os.path.join(self.temp_dir, "dashboard.html")
    self.assertTrue(os.path.exists(dashboard_path))
    with open(dashboard_path, "r", encoding="utf-8") as f:
      html_content = f.read()
    self.assertIn("Target SAR: CHEMBL203", html_content)
    self.assertNotIn("Compound Lookup: CHEMBL25", html_content)
    self.assertNotIn("SALICYLIC ACID", html_content)
    self.assertIn("bioactivity-section", html_content)

  def test_similarity_mock_pipeline(self):
    """Test chemical similarity pipeline in mock mode renders compound overview on fresh dir."""
    cmd = [
        sys.executable,
        PIPELINE_SCRIPT,
        "--smiles", "CC(=O)Oc1ccccc1C(=O)O",
        "--similarity", "85",
        "--mock",
        "-o", self.temp_dir,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    self.assertEqual(proc.returncode, 0, f"Similarity pipeline failed: {proc.stderr}")

    dashboard_path = os.path.join(self.temp_dir, "dashboard.html")
    self.assertTrue(os.path.exists(dashboard_path))
    with open(dashboard_path, "r", encoding="utf-8") as f:
      html_content = f.read()
    self.assertIn("compound-overview-section", html_content)
    self.assertIn("similarity-section", html_content)

  def test_search_mock_pipeline(self):
    """Test free-text --search pipeline in mock mode renders matched compound card."""
    cmd = [
        sys.executable,
        PIPELINE_SCRIPT,
        "--search", "ibuprofen",
        "--mock",
        "-o", self.temp_dir,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    self.assertEqual(proc.returncode, 0, f"Search pipeline failed: {proc.stderr}")

    dashboard_path = os.path.join(self.temp_dir, "dashboard.html")
    self.assertTrue(os.path.exists(dashboard_path))
    with open(dashboard_path, "r", encoding="utf-8") as f:
      html_content = f.read()
    self.assertIn("compound-overview-section", html_content)
    self.assertIn("IBUPROFEN", html_content)
    self.assertNotIn("ASPIRIN", html_content)

  def test_no_stale_artifact_reuse_across_runs(self):
    """Re-running --target in a dir previously used by --molecule CHEMBL25 must not splice Aspirin."""
    res1 = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--molecule", "CHEMBL25", "--mock", "-o", self.temp_dir],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    self.assertEqual(res1.returncode, 0, res1.stderr)

    res2 = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--target", "CHEMBL203", "--mock", "-o", self.temp_dir],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    self.assertEqual(res2.returncode, 0, res2.stderr)

    with open(os.path.join(self.temp_dir, "dashboard.html"), "r", encoding="utf-8") as f:
      html_content = f.read()
    self.assertNotIn("compound-overview-section", html_content)
    self.assertNotIn("ASPIRIN", html_content)
    self.assertIn("Target SAR: CHEMBL203", html_content)

  def test_cli_fail_closed_invalid_overrides_and_non_object_json(self):
    """Verify explicit nonexistent paths and non-object JSON fail closed with non-zero exit."""
    bad_json = os.path.join(self.temp_dir, "list.json")
    with open(bad_json, "w", encoding="utf-8") as f:
      json.dump([1, 2, 3], f)

    out_html = os.path.join(self.temp_dir, "out.html")
    mol_ok = os.path.join(PROJECT_ROOT, "sample_data", "chembl25_aspirin.json")
    cases = (
        ("missing_compound_json", [sys.executable, GEN_DASHBOARD_SCRIPT, "--compound_json", os.path.join(self.temp_dir, "nope.json"), "-o", out_html]),
        ("non_object_json", [sys.executable, GEN_DASHBOARD_SCRIPT, "--compound_json", bad_json, "-o", out_html]),
        ("missing_sdf_file", [sys.executable, VIS_COMPOUND_SCRIPT, "--molecule_json", mol_ok, "--sdf_file", os.path.join(self.temp_dir, "nope.sdf"), "--output_html", out_html]),
        ("missing_artifact_dir", [sys.executable, PIPELINE_SCRIPT, "--molecule", "CHEMBL25", "--mock", "--artifact_dir", os.path.join(self.temp_dir, "missing_dir"), "-o", self.temp_dir]),
        ("empty_output_dir", [sys.executable, PIPELINE_SCRIPT, "--molecule", "CHEMBL25", "--mock", "-o", ""]),
    )
    for label, cmd in cases:
      with self.subTest(case=label):
        res = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        self.assertNotEqual(res.returncode, 0)

  def test_no_normalize_cli_summary_text(self):
    """Verify --no_normalize summary does not claim records were normalized."""
    proc = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--target", "CHEMBL203", "--no_normalize", "--mock", "-o", self.temp_dir],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    self.assertEqual(proc.returncode, 0, proc.stderr)
    self.assertNotIn("normalized to standard nM", proc.stdout)
    self.assertIn("normalization disabled", proc.stdout)

  def test_windows_cp1252_greek_compound_stdout(self):
    """Verify Greek characters in compound names do not crash under PYTHONIOENCODING=cp1252."""
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "cp1252"
    proc = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--search", "\u03b1-TOCOPHEROL", "--mock", "-o", self.temp_dir],
        capture_output=True, text=True, encoding="cp1252", errors="replace", env=env,
    )
    self.assertEqual(proc.returncode, 0, f"cp1252 crash: {proc.stderr}")

  def test_pipeline_fails_closed_on_primary_api_error_and_empty_smiles_no_aspirin(self):
    """Verify run_pipeline exits non-zero on primary API error and never fabricates Aspirin on empty SMILES."""
    # 1. Primary molecule fetch failure must exit non-zero
    with mock.patch.object(run_pipeline, "run_cmd", return_value=(1, "", '{"status":"error","message":"HTTP 404"}')):
      with mock.patch.object(sys, "argv", ["run_pipeline.py", "--molecule", "INVALID999", "-o", self.temp_dir]):
        with self.assertRaises(SystemExit) as ctx:
          run_pipeline.main()
        self.assertNotEqual(ctx.exception.code, 0)

    # 2. Empty SMILES similarity hits must NOT fabricate CHEMBL25 / Aspirin
    def fake_run_empty_smiles(cmd):
      if "chembl_api.py" in cmd[1] and cmd[2] == "similarity":
        out_idx = cmd.index("--output") + 1
        with open(cmd[out_idx], "w", encoding="utf-8") as f:
          json.dump({"molecules": [], "page_meta": {"total_count": 0}}, f)
        return (0, '{"status":"success"}', "")
      if "generate_dashboard.py" in cmd[1]:
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        return (proc.returncode, proc.stdout, proc.stderr)
      raise AssertionError(f"Unexpected command invoked for empty SMILES: {cmd}")

    out_empty = os.path.join(self.temp_dir, "empty_smiles")
    with mock.patch.object(run_pipeline, "run_cmd", side_effect=fake_run_empty_smiles):
      with mock.patch.object(sys, "argv", ["run_pipeline.py", "--smiles", "CCCC", "-o", out_empty]):
        run_pipeline.main()

    with open(os.path.join(out_empty, "data.json"), "r", encoding="utf-8") as f:
      empty_data = json.load(f)
    self.assertNotEqual(empty_data["molecule"]["molecule_chembl_id"], "CHEMBL25")
    self.assertEqual(empty_data["molecule"]["molecule_properties"], {})
    with open(os.path.join(out_empty, "dashboard.html"), "r", encoding="utf-8") as f:
      empty_html = f.read()
    self.assertNotIn("CHEMBL25", empty_html)
    self.assertNotIn("ASPIRIN", empty_html)

    # 3. Biologic with molecule_properties=None & --activity_type Ki honored in --molecule mode
    captured_cmds: list[list[str]] = []

    def fake_run_biologic(cmd):
      captured_cmds.append(cmd)
      if "chembl_api.py" in cmd[1]:
        out_idx = cmd.index("--output") + 1
        sub = cmd[2]
        if sub == "molecule" and "--dl_format" not in cmd:
          with open(cmd[out_idx], "w", encoding="utf-8") as f:
            json.dump({
                "molecule_chembl_id": "CHEMBL1201585",
                "pref_name": "TRASTUZUMAB",
                "max_phase": "4.0",
                "molecule_properties": None,
                "molecule_structures": None,
            }, f)
          return (0, '{"status":"success"}', "")
        if sub == "activity":
          with open(cmd[out_idx], "w", encoding="utf-8") as f:
            json.dump({"activities": []}, f)
          return (0, '{"status":"success"}', "")
        return (1, "", '{"status":"error","message":"404"}')
      if "generate_dashboard.py" in cmd[1]:
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        return (proc.returncode, proc.stdout, proc.stderr)
      return (0, "", "")

    out_bio = os.path.join(self.temp_dir, "biologic")
    with mock.patch.object(run_pipeline, "run_cmd", side_effect=fake_run_biologic):
      with mock.patch.object(run_pipeline.time, "sleep"):
        with mock.patch.object(sys, "argv", ["run_pipeline.py", "--molecule", "CHEMBL1201585", "--activity_type", "Ki", "-o", out_bio]):
          run_pipeline.main()

    act_cmds = [c for c in captured_cmds if len(c) > 2 and c[2] == "activity"]
    self.assertEqual(len(act_cmds), 1)
    self.assertIn("standard_type=Ki", act_cmds[0])

  def test_license_guard_creation_isolated(self):
    """Verify verify_license_guard creates file in isolated dir and tolerates read-only errors."""
    iso_root = os.path.join(self.temp_dir, "iso_ws")
    os.makedirs(iso_root, exist_ok=True)
    with mock.patch.object(run_pipeline, "get_workspace_root", return_value=iso_root):
      run_pipeline.verify_license_guard()
      guard_file = os.path.join(iso_root, ".licenses", "chembl_database_visualize_LICENSE.txt")
      self.assertTrue(os.path.exists(guard_file))
      with open(guard_file, "r", encoding="utf-8") as f:
        content = f.read()
      self.assertIn("ChEMBL terms of use", content)
      self.assertIn("Timestamp:", content)

    # Read-only / PermissionError must warn instead of crashing
    ro_root = os.path.join(self.temp_dir, "ro_ws")
    with mock.patch.object(run_pipeline, "get_workspace_root", return_value=ro_root):
      with mock.patch("os.makedirs", side_effect=PermissionError("read-only")):
        run_pipeline.verify_license_guard()

  def test_bom_and_invalid_utf8_cli_and_filesystem_edge_cases(self):
    """Verify UTF-8 BOM JSON succeeds, invalid UTF-8 fails cleanly, and file/symlink/timeout edges are handled."""
    # 1. UTF-8 BOM JSON is accepted cleanly by generate_dashboard.py
    bom_mol = os.path.join(self.temp_dir, "bom_mol.json")
    with open(bom_mol, "wb") as f:
      f.write("\ufeff{\"molecule_chembl_id\":\"CHEMBL25\",\"pref_name\":\"ASPIRIN\"}".encode("utf-8"))
    bom_out = os.path.join(self.temp_dir, "bom.html")
    res_bom = subprocess.run(
        [sys.executable, GEN_DASHBOARD_SCRIPT, "--compound_json", bom_mol, "-o", bom_out],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    self.assertEqual(res_bom.returncode, 0, res_bom.stderr)
    self.assertTrue(os.path.isfile(bom_out))

    # 2. Invalid UTF-8 bytes fail closed via parser.error (exit 2, no traceback)
    bad_utf8 = os.path.join(self.temp_dir, "bad_utf8.json")
    with open(bad_utf8, "wb") as f:
      f.write(b"\xff\xfe\x00\x01")
    res_bad = subprocess.run(
        [sys.executable, GEN_DASHBOARD_SCRIPT, "--compound_json", bad_utf8, "-o", bom_out],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    self.assertNotEqual(res_bad.returncode, 0)
    self.assertNotIn("Traceback", res_bad.stderr)
    self.assertIsNone(run_pipeline._load_valid_json(bad_utf8))

    # 3. --output_dir pointing to an existing regular file fails closed cleanly
    blocker = os.path.join(self.temp_dir, "not_a_dir")
    with open(blocker, "w", encoding="utf-8") as f:
      f.write("file")
    res_file = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--molecule", "CHEMBL25", "--mock", "-o", blocker],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    self.assertNotEqual(res_file.returncode, 0)
    self.assertNotIn("Traceback", res_file.stderr)

    # 4. --artifact_dir aliasing --output_dir via symlink does not raise SameFileError
    out_real = os.path.join(self.temp_dir, "real_out")
    os.makedirs(out_real, exist_ok=True)
    alias_dir = os.path.join(self.temp_dir, "alias_out")
    try:
      os.symlink(out_real, alias_dir)
    except OSError:
      alias_dir = out_real
    res_alias = subprocess.run(
        [sys.executable, PIPELINE_SCRIPT, "--molecule", "CHEMBL25", "--mock", "--artifact_dir", alias_dir, "-o", out_real],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
    )
    self.assertEqual(res_alias.returncode, 0, res_alias.stderr)

    # 5. run_cmd handles subprocess.TimeoutExpired cleanly and forces child PYTHONIOENCODING=utf-8
    with mock.patch.object(
        run_pipeline.subprocess,
        "run",
        side_effect=subprocess.TimeoutExpired(cmd=["python"], timeout=5),
    ):
      code, _, err = run_pipeline.run_cmd(["python"], timeout=5)
    self.assertEqual(code, 124)
    self.assertIn("timed out", err)


if __name__ == "__main__":
  unittest.main()
