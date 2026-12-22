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

"""Unit tests for chembl_api.py."""

from __future__ import annotations

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock
import urllib.error

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import _common
import chembl_api


class TestChemblApi(unittest.TestCase):
  """Test suite for ChEMBL API client and mock engine."""

  def test_unit_normalization(self):
    """Verify case-sensitive concentration unit conversion to nM and NaN/Inf safety."""
    data = {
        "activities": [
            {"standard_value": "1.0", "standard_units": "uM"},
            {"standard_value": "1.5", "standard_units": "\u00b5M"},
            {"standard_value": "2.0", "standard_units": "\u03bcM"},  # Greek mu
            {"standard_value": "0.5", "standard_units": "mM"},
            {"standard_value": "250", "standard_units": "nM"},
            {"standard_value": "1000", "standard_units": "pM"},
            {"standard_value": "2", "standard_units": "m"},     # meters != Molar
            {"standard_value": "5", "standard_units": "mm"},    # millimeters != mM
            {"standard_value": "10", "standard_units": ""},     # unitless
            {"standard_value": "NaN", "standard_units": "nM"},
            {"standard_value": "Infinity", "standard_units": "nM"},
            {"standard_value": "invalid", "standard_units": "uM"},
            {"standard_value": None, "standard_units": "nM"},
        ]
    }
    normalized = chembl_api._normalize_activity_records(data)
    acts = normalized["activities"]
    self.assertEqual(acts[0]["normalized_value_nM"], 1000.0)
    self.assertEqual(acts[1]["normalized_value_nM"], 1500.0)
    self.assertEqual(acts[2]["normalized_value_nM"], 2000.0)
    self.assertEqual(acts[3]["normalized_value_nM"], 500000.0)
    self.assertEqual(acts[4]["normalized_value_nM"], 250.0)
    self.assertEqual(acts[5]["normalized_value_nM"], 1.0)
    self.assertIsNone(acts[6]["normalized_value_nM"])
    self.assertIsNone(acts[7]["normalized_value_nM"])
    self.assertIsNone(acts[8]["normalized_value_nM"])
    self.assertIsNone(acts[9]["normalized_value_nM"])
    self.assertIsNone(acts[10]["normalized_value_nM"])
    self.assertIsNone(acts[11]["normalized_value_nM"])
    self.assertIsNone(acts[12]["normalized_value_nM"])

  def test_url_builder(self):
    """Verify REST URL construction, encoding, duplicate filters, and searchable validation."""
    url1 = chembl_api._build_url("molecule", item_id="CHEMBL25")
    self.assertEqual(url1, "https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL25.json")

    # Path traversal and query/fragment characters must be percent-encoded
    url_enc = chembl_api._build_url("molecule", item_id="../../status?x=1#frag")
    self.assertNotIn("/../", url_enc)
    self.assertIn("..%2F..%2Fstatus%3Fx%3D1%23frag", url_enc)

    # Duplicate filter keys must be preserved
    url2 = chembl_api._build_url(
        "activity",
        limit=10,
        offset=0,
        filters=["standard_type=IC50", "standard_type=Ki"],
    )
    self.assertIn("limit=10", url2)
    self.assertIn("offset=0", url2)
    self.assertIn("standard_type=IC50", url2)
    self.assertIn("standard_type=Ki", url2)

    # Malformed filter rejected
    with self.assertRaises(ValueError):
      chembl_api._build_url("activity", filters=["malformed_no_equals"])

    # Non-searchable endpoint rejected
    with self.assertRaises(ValueError):
      chembl_api._build_url("mechanism", search_query="cox")

  def test_cli_validation_bounds_and_empty_output(self):
    """Verify argparse rejects out-of-range CLI flags and empty --output."""
    parser = chembl_api.build_parser()
    invalid_invocations = [
        ["similarity", "--smiles", "CCCC", "--similarity", "-50", "--output", "out.json"],
        ["similarity", "--smiles", "CCCC", "--similarity", "101", "--output", "out.json"],
        ["molecule", "--id", "CHEMBL25", "--limit", "0", "--output", "out.json"],
        ["molecule", "--id", "CHEMBL25", "--offset", "-1", "--output", "out.json"],
        ["image", "--id", "CHEMBL25", "--dimensions", "9999", "--output", "out.svg"],
        ["molecule", "--id", "CHEMBL25", "--dl_format", "sdf", "--output", ""],
    ]
    for argv in invalid_invocations:
      with self.subTest(argv=argv):
        with self.assertRaises(SystemExit) as ctx:
          parser.parse_args(argv)
        self.assertNotEqual(ctx.exception.code, 0)

  def test_similarity_and_substructure_preserve_offset_zero(self):
    """Verify --offset 0 is included in similarity and substructure request URLs."""
    captured_urls: list[str] = []

    def fake_request(url: str):
      captured_urls.append(url)
      return {"molecules": []}

    with tempfile.TemporaryDirectory() as tmpdir:
      out_path = os.path.join(tmpdir, "out.json")
      parser = chembl_api.build_parser()
      with mock.patch.object(chembl_api, "_make_request", side_effect=fake_request):
        args_sim = parser.parse_args([
            "similarity", "--smiles", "CCO", "--similarity", "80",
            "--limit", "5", "--offset", "0", "--output", out_path,
        ])
        chembl_api.cmd_similarity(args_sim)
        args_sub = parser.parse_args([
            "substructure", "--smiles", "CCO", "--limit", "5", "--offset", "0", "--output", out_path,
        ])
        chembl_api.cmd_substructure(args_sub)

    self.assertEqual(len(captured_urls), 2)
    self.assertIn("offset=0", captured_urls[0])
    self.assertIn("offset=0", captured_urls[1])

  def test_fail_closed_on_http_errors(self):
    """Verify CLI commands exit non-zero and do not write error JSON to --output."""
    with tempfile.TemporaryDirectory() as tmpdir:
      out_path = os.path.join(tmpdir, "should_not_exist.json")
      parser = chembl_api.build_parser()
      err_payload = {"status": "error", "message": "HTTP error 404: Not Found"}
      with mock.patch.object(chembl_api, "_make_request", return_value=err_payload):
        for argv, fn in [
            (["status", "--output", out_path], chembl_api.cmd_status),
            (["molecule", "--id", "INVALID999", "--output", out_path], chembl_api.cmd_generic),
            (["similarity", "--smiles", "CCO", "--similarity", "80", "--output", out_path], chembl_api.cmd_similarity),
            (["substructure", "--smiles", "CCO", "--output", out_path], chembl_api.cmd_substructure),
        ]:
          with self.subTest(argv=argv):
            args = parser.parse_args(argv)
            with self.assertRaises(SystemExit) as ctx:
              fn(args)
            self.assertEqual(ctx.exception.code, 1)
            self.assertFalse(os.path.exists(out_path))

      img_path = os.path.join(tmpdir, "img.svg")
      with mock.patch.object(chembl_api, "_download_binary", return_value=err_payload):
        args_img = parser.parse_args(["image", "--id", "INVALID999", "--output", img_path])
        with self.assertRaises(SystemExit) as ctx:
          chembl_api.cmd_image(args_img)
        self.assertEqual(ctx.exception.code, 1)

        args_sdf = parser.parse_args(["molecule", "--id", "INVALID999", "--dl_format", "sdf", "--output", img_path])
        with self.assertRaises(SystemExit) as ctx:
          chembl_api.cmd_molecule_download(args_sdf)
        self.assertEqual(ctx.exception.code, 1)

  def test_http_client_closes_http_error_and_uses_monotonic(self):
    """Verify StandardHttpClient closes HTTPError sockets and does not retry ValueError."""
    client = chembl_api.StandardHttpClient(chembl_api.BASE_URL, qps=100.0)
    err = urllib.error.HTTPError("https://example.test", 404, "Not Found", {}, io.BytesIO(b"missing"))
    err.close = mock.MagicMock(wraps=err.close)
    with mock.patch("urllib.request.urlopen", side_effect=err):
      with self.assertRaises(RuntimeError):
        client.fetch_bytes("https://example.test/x")
    err.close.assert_called_once()

    # Non-network programming errors (ValueError) must fail immediately without retry
    with mock.patch("urllib.request.urlopen", side_effect=ValueError("bad url")) as m_open:
      with self.assertRaises(ValueError):
        client.fetch_bytes("https://example.test/x")
    self.assertEqual(m_open.call_count, 1)

  def test_to_relative_path_rejects_sibling_prefix(self):
    """Verify to_relative_path does not match sibling directory sharing prefix."""
    root = os.path.abspath(_common.get_project_root())
    sibling = root + "-other" + os.sep + "out.json"
    self.assertEqual(_common.to_relative_path(sibling), sibling)

  def test_bundled_fixture_reader_enforces_filename_and_subdir_allowlists(self):
    """Verify bundled fixture helpers reject invalid filenames, ADS/trailing-dot names, invalid subdirs, and non-regular files."""
    invalid_names = (
        "",
        ".",
        "..",
        ".. ",
        "/etc/passwd",
        "../README.md",
        "sub/file.json",
        "sub\\file.json",
        "bad\x00name.json",
        "C:chembl25_aspirin.json",
        "chembl25_aspirin.json:stream",
        ".:$DATA",
        ":stream",
        "chembl25_aspirin.json.",
        "chembl25_aspirin.json\n",
        ".hidden.json",
        "CON",
        "NUL.json",
        "com1.svg",
        "LPT9.txt",
        None,
    )
    for bad_name in invalid_names:
      with self.subTest(bad_name=bad_name):
        with self.assertRaises(ValueError):
          _common.read_bundled_fixture_bytes(bad_name)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
          _common.iter_bundled_fixture_bytes(bad_name)  # type: ignore[arg-type]

    for bad_subdirs in (("/etc",), ("../sample_data",), ("scripts",), "assets"):
      with self.subTest(bad_subdirs=bad_subdirs):
        with self.assertRaises(ValueError):
          _common.read_bundled_fixture_bytes("chembl25_aspirin.json", subdirs=bad_subdirs)  # type: ignore[arg-type]

    with tempfile.TemporaryDirectory() as tmpdir:
      sample_dir = os.path.join(tmpdir, "sample_data")
      assets_dir = os.path.join(tmpdir, "assets")
      os.makedirs(sample_dir)
      os.makedirs(assets_dir)

      # Subdirectory colliding with fixture name must be skipped cleanly via fstat S_ISREG
      os.makedirs(os.path.join(sample_dir, "fixture.txt"))
      with open(os.path.join(assets_dir, "fixture.txt"), "wb") as f:
        f.write(b"REGULAR_FILE")

      with mock.patch.object(_common, "get_project_root", return_value=tmpdir):
        self.assertEqual(_common.read_bundled_fixture_bytes("fixture.txt"), b"REGULAR_FILE")

        if hasattr(os, "mkfifo"):
          fifo_path = os.path.join(sample_dir, "pipe.txt")
          os.mkfifo(fifo_path)
          self.assertIsNone(_common.read_bundled_fixture_bytes("pipe.txt", subdirs=("sample_data",)))

  def test_bundled_fixture_reader_symlink_confinement(self):
    """Verify symlinks escaping fixture directories are blocked while symlinked fixture dirs still work."""
    with tempfile.TemporaryDirectory() as tmpdir:
      sample_dir = os.path.join(tmpdir, "sample_data")
      assets_dir = os.path.join(tmpdir, "assets")
      outside_dir = os.path.join(tmpdir, "outside")
      os.makedirs(sample_dir)
      os.makedirs(assets_dir)
      os.makedirs(outside_dir)

      secret_path = os.path.join(outside_dir, "secret.txt")
      with open(secret_path, "wb") as f:
        f.write(b"TOP_SECRET")
      with open(os.path.join(assets_dir, "escape.txt"), "wb") as f:
        f.write(b"SAFE_ASSET")

      linked_root = os.path.join(tmpdir, "linked_root")
      os.makedirs(linked_root)
      try:
        # Symlink inside sample_data escaping outside must be ignored (never read)
        os.symlink(secret_path, os.path.join(sample_dir, "escape.txt"))
        # Symlinked fixture directories (like skills/chembl_database_visualize/assets) must still work
        os.symlink(sample_dir, os.path.join(linked_root, "sample_data"), target_is_directory=True)
        os.symlink(assets_dir, os.path.join(linked_root, "assets"), target_is_directory=True)
      except (OSError, NotImplementedError):
        self.skipTest("symlinks unavailable in this environment")

      with mock.patch.object(_common, "get_project_root", return_value=linked_root):
        # Verify both native dir_fd mode and non-dir_fd fallback enforce confinement
        for fallback_only in (False, True):
          with self.subTest(fallback_only=fallback_only):
            ctx = (
                mock.patch.object(os, "supports_dir_fd", set())
                if fallback_only
                else contextlib.nullcontext()
            )
            with ctx:
              self.assertEqual(_common.read_bundled_fixture_bytes("escape.txt"), b"SAFE_ASSET")
              self.assertEqual(
                  list(_common.iter_bundled_fixture_bytes("escape.txt", subdirs=("sample_data",))),
                  [],
              )

  def test_mock_search_returns_molecules_list(self):
    """Verify molecule --search --mock returns ChEMBL list shape with molecules key."""
    with tempfile.TemporaryDirectory() as tmpdir:
      out_path = os.path.join(tmpdir, "search.json")
      parser = chembl_api.build_parser()
      args = parser.parse_args(["molecule", "--search", "aspirin", "--output", out_path, "--mock"])
      chembl_api.cmd_generic(args)
      with open(out_path, "r", encoding="utf-8") as f:
        res = json.load(f)
      self.assertIn("molecules", res)
      self.assertEqual(len(res["molecules"]), 1)
      self.assertEqual(res["molecules"][0]["molecule_chembl_id"], "CHEMBL25")

  def test_mock_status(self):
    """Verify status response in mock mode."""
    with tempfile.TemporaryDirectory() as tmpdir:
      tmp_path = os.path.join(tmpdir, "status.json")
      parser = chembl_api.build_parser()
      args = parser.parse_args(["status", "--output", tmp_path, "--mock"])
      chembl_api.cmd_status(args)

      with open(tmp_path, "r", encoding="utf-8") as f:
        res = json.load(f)
      self.assertEqual(res.get("status"), "UP")
      self.assertTrue(res.get("mock"))
      self.assertIn("_license_notice", res)

  def test_mock_molecule(self):
    """Verify mock molecule fetch for CHEMBL25."""
    with tempfile.TemporaryDirectory() as tmpdir:
      tmp_path = os.path.join(tmpdir, "molecule.json")
      parser = chembl_api.build_parser()
      args = parser.parse_args(["molecule", "--id", "CHEMBL25", "--output", tmp_path, "--mock"])
      chembl_api.cmd_generic(args)

      with open(tmp_path, "r", encoding="utf-8") as f:
        res = json.load(f)
      self.assertEqual(res.get("molecule_chembl_id"), "CHEMBL25")
      self.assertEqual(res.get("pref_name"), "ASPIRIN")
      self.assertIn("molecule_properties", res)

  def test_mock_live_validation_parity_and_repeated_filters(self):
    """Verify --mock enforces the same filter/ids/exclusivity validation as live mode and accumulates --filter."""
    parser = chembl_api.build_parser()

    # Mutually exclusive --id / --ids / --search and whitespace-only flags fail at parse time
    for argv in (
        ["molecule", "--id", "CHEMBL25", "--search", "aspirin", "--output", "out.json", "--mock"],
        ["molecule", "--id", "CHEMBL25", "--ids", "CHEMBL25;CHEMBL26", "--output", "out.json"],
        ["molecule", "--id", "   ", "--output", "out.json"],
        ["molecule", "--search", "   ", "--output", "out.json"],
        ["image", "--id", "CHEMBL25", "--engine", "   ", "--output", "out.svg"],
    ):
      with self.subTest(argv=argv):
        with self.assertRaises(SystemExit) as ctx:
          parser.parse_args(argv)
        self.assertNotEqual(ctx.exception.code, 0)

    # Repeated --filter flags must accumulate rather than overwrite
    args_multi = parser.parse_args([
        "activity", "--filter", "target_chembl_id=CHEMBL203",
        "--filter", "standard_type=IC50", "--output", "out.json",
    ])
    self.assertEqual(args_multi.filter, ["target_chembl_id=CHEMBL203", "standard_type=IC50"])

    # --mock must fail closed on malformed --filter and empty --ids just like live mode
    with tempfile.TemporaryDirectory() as tmpdir:
      out_path = os.path.join(tmpdir, "out.json")
      for argv in (
          ["activity", "--filter", "bad_no_equals", "--output", out_path, "--mock"],
          ["molecule", "--ids", ";;;", "--output", out_path, "--mock"],
      ):
        with self.subTest(mock_invalid=argv):
          args = parser.parse_args(argv)
          with self.assertRaises(SystemExit) as ctx:
            chembl_api.cmd_generic(args)
          self.assertEqual(ctx.exception.code, 1)
          self.assertFalse(os.path.exists(out_path))

      # Mock binary downloads must fail closed cleanly when --output is a directory
      args_img = parser.parse_args(["image", "--id", "CHEMBL25", "--output", tmpdir, "--mock"])
      with self.assertRaises(SystemExit) as ctx:
        chembl_api.cmd_image(args_img)
      self.assertEqual(ctx.exception.code, 1)

  def test_make_request_rejects_non_object_json_and_handles_bom_and_non_string_units(self):
    """Verify _make_request fails closed on JSON arrays, decodes UTF-8 BOM, and ignores non-string units."""
    fake_client = mock.MagicMock()
    fake_client.fetch_json.return_value = [1, 2, 3]
    with mock.patch.object(chembl_api, "_get_client", return_value=fake_client):
      res = chembl_api._make_request("https://example.test/list.json")
    self.assertEqual(res.get("status"), "error")

    # UTF-8 BOM JSON via StandardHttpClient.fetch_json
    client = chembl_api.StandardHttpClient(chembl_api.BASE_URL, qps=100.0)
    bom_bytes = "\ufeff{\"status\":\"UP\"}".encode("utf-8")
    with mock.patch.object(client, "fetch_bytes", return_value=bom_bytes):
      self.assertEqual(client.fetch_json("https://example.test/status.json"), {"status": "UP"})

    # Non-string standard_units and non-dict root must not crash normalization
    self.assertEqual(chembl_api._normalize_activity_records(["not-a-dict"]), ["not-a-dict"])
    norm = chembl_api._normalize_activity_records({"activities": [{"standard_value": 10, "standard_units": 123}]})
    self.assertIsNone(norm["activities"][0]["normalized_value_nM"])


if __name__ == "__main__":
  unittest.main()
