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

"""Unified end-to-end pipeline runner for the ChEMBL Database Visualize skill.

Orchestrates compound lookups, bioactivity normalization, 2D/3D structure
retrieval, chemical similarity clustering, and interactive dashboard compilation.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import os
import shutil
import subprocess
import sys
import time
from typing import Any

from _common import (
    configure_stdio,
    get_project_root,
    has_3d_sdf,
    int_range,
    non_empty_str,
    parse_finite_float,
    resolve_clinical_data,
    to_relative_path,
    utc_now_iso,
)

_LICENSE_NOTICE = (
    "Notification: Please check the ChEMBL terms of use and licensing at"
    " https://chembl.gitbook.io/chembl-interface-documentation/about and"
    " https://www.ebi.ac.uk/chembl/. ChEMBL data is available under"
    " CC BY-SA 3.0 / CC BY-SA 4.0."
)

_CITATION_SUMMARY = (
    "Attribution: ChEMBL Database (Zdrazil et al. 2024, Davies et al. 2015)."
    " CC BY-SA 3.0/4.0."
)

_SCIENTIFIC_DISCLAIMER = (
    "Disclaimer: ChEMBL data is aggregated from scientific literature and"
    " screening assays. Experimental validation is required prior to therapeutic"
    " or clinical application."
)


def get_workspace_root() -> str:
  """Locate the workspace root directory."""
  return get_project_root()


def verify_license_guard() -> None:
  """Verify workspace license guard file; create with UTC timestamp if missing."""
  ws_root = get_workspace_root()
  guard_dir = os.path.join(ws_root, ".licenses")
  guard_file = os.path.join(guard_dir, "chembl_database_visualize_LICENSE.txt")
  fallback_guard = os.path.join(guard_dir, "chembl_database_LICENSE.txt")

  if os.path.exists(guard_file) or os.path.exists(fallback_guard):
    return

  print("================================================================================")
  print(_LICENSE_NOTICE)
  print("================================================================================")
  try:
    os.makedirs(guard_dir, exist_ok=True)
    with open(guard_file, "w", encoding="utf-8") as f:
      f.write(f"{_LICENSE_NOTICE}\nTimestamp: {utc_now_iso()}\n")
  except OSError as e:
    print(f"Warning: Could not persist license guard at {guard_file}: {e}", file=sys.stderr)


def run_cmd(args: list[str]) -> tuple[int, str, str]:
  """Execute a subprocess command with UTF-8 pipes and return (code, stdout, stderr)."""
  env = dict(os.environ)
  env["PYTHONUTF8"] = "1"
  proc = subprocess.run(
      args,
      capture_output=True,
      text=True,
      encoding="utf-8",
      errors="replace",
      env=env,
  )
  return proc.returncode, proc.stdout, proc.stderr


def _load_valid_json(path: str) -> dict[str, Any] | None:
  """Load a JSON object file, returning None if missing, invalid, or an error payload."""
  try:
    with open(path, "r", encoding="utf-8") as f:
      obj = json.load(f)
  except (OSError, json.JSONDecodeError):
    return None
  if not isinstance(obj, dict) or obj.get("status") == "error":
    return None
  return obj


def _read_optional_text(path: str | None) -> str:
  """Read a UTF-8 text file if produced in this run, returning empty string on error."""
  if not path:
    return ""
  try:
    with open(path, "r", encoding="utf-8", errors="replace") as f:
      return f.read()
  except OSError:
    return ""


def _write_json_file(path: str, payload: Any) -> None:
  with open(path, "w", encoding="utf-8") as f:
    json.dump(payload, f, indent=2)


def _fail_pipeline(step: str, code: int, stderr: str, stdout: str = "") -> None:
  detail = (stderr or stdout or "unknown error").strip()
  print(f"Error in {step}: {detail}", file=sys.stderr)
  sys.exit(code if code != 0 else 1)


class _RateLimitedApiRunner:
  """Enforce <= 5.0 QPS spacing across sequential live chembl_api.py subprocesses."""

  def __init__(self, is_mock: bool, min_interval: float = 0.2) -> None:
    self._is_mock = is_mock
    self._min_interval = min_interval
    self._last_call: float | None = None

  def run(self, cmd: list[str]) -> tuple[int, str, str]:
    if not self._is_mock:
      now = time.monotonic()
      if self._last_call is not None:
        elapsed = now - self._last_call
        if elapsed < self._min_interval:
          time.sleep(self._min_interval - elapsed)
      self._last_call = time.monotonic()
    return run_cmd(cmd)


@dataclass
class _PipelineArtifacts:
  """Artifacts produced during a single pipeline run (prevents stale-file reuse)."""

  query_mode: str
  query_type_label: str
  query_value: str
  dashboard_title: str
  compound_data: dict[str, Any] | None = None
  activity_data: dict[str, Any] | None = None
  drug_data: dict[str, Any] | None = None
  similarity_data: dict[str, Any] | None = None
  produced_mol_file: str | None = None
  produced_sdf: str | None = None
  produced_svg: str | None = None
  produced_act_file: str | None = None
  produced_sim_file: str | None = None


def _build_activity_cmd(
    api_script: str,
    filter_key: str,
    filter_val: str,
    args: argparse.Namespace,
    out_path: str,
    mock_flag: list[str],
) -> list[str]:
  filters = [f"{filter_key}={filter_val}"]
  if args.activity_type and args.activity_type.strip():
    filters.append(f"standard_type={args.activity_type.strip()}")
  cmd = [
      sys.executable, api_script, "activity",
      "--filter", *filters,
      "--limit", str(args.limit),
      "--output", out_path,
  ]
  if not args.no_normalize:
    cmd.append("--normalize")
  return cmd + mock_flag


def _fetch_structure_assets(
    runner: _RateLimitedApiRunner,
    api_script: str,
    chembl_id: str,
    svg_file: str,
    sdf_file: str,
    mock_flag: list[str],
    *,
    warn: bool = False,
) -> tuple[str | None, str | None]:
  """Download best-effort 3D SDF and 2D SVG assets; biologics or non-3D records may 404."""
  produced_sdf: str | None = None
  code_sdf, _, err_sdf = runner.run([
      sys.executable, api_script, "molecule",
      "--id", chembl_id,
      "--dl_format", "sdf",
      "--output", sdf_file,
  ] + mock_flag)
  if code_sdf == 0 and os.path.isfile(sdf_file):
    produced_sdf = sdf_file
  elif warn and code_sdf != 0:
    print(f"Warning: 3D SDF unavailable for {chembl_id}: {err_sdf.strip()}", file=sys.stderr)

  produced_svg: str | None = None
  code_svg, _, err_svg = runner.run([
      sys.executable, api_script, "image",
      "--id", chembl_id,
      "--output", svg_file,
  ] + mock_flag)
  if code_svg == 0 and os.path.isfile(svg_file):
    produced_svg = svg_file
  elif warn and code_svg != 0:
    print(f"Warning: 2D SVG unavailable for {chembl_id}: {err_svg.strip()}", file=sys.stderr)

  return produced_sdf, produced_svg


def _run_molecule_workflow(
    args: argparse.Namespace,
    runner: _RateLimitedApiRunner,
    api_script: str,
    out_dir: str,
    svg_file: str,
    sdf_file: str,
    mock_flag: list[str],
) -> _PipelineArtifacts:
  chembl_id = args.molecule.strip().upper()
  artifacts = _PipelineArtifacts(
      query_mode="molecule",
      query_type_label="Compound Lookup",
      query_value=chembl_id,
      dashboard_title=f"Compound Analysis: {chembl_id}",
  )

  mol_out = os.path.join(out_dir, "molecule_raw.json")
  code, out, err = runner.run([
      sys.executable, api_script, "molecule",
      "--id", chembl_id,
      "--output", mol_out,
  ] + mock_flag)
  if code != 0:
    _fail_pipeline(f"fetching molecule {chembl_id}", code, err, out)
  compound_data = _load_valid_json(mol_out)
  if not compound_data:
    _fail_pipeline(f"parsing molecule {chembl_id}", 1, "Invalid or error JSON response")

  artifacts.compound_data = compound_data
  artifacts.produced_mol_file = mol_out
  pref_name = compound_data.get("pref_name")
  if pref_name:
    artifacts.dashboard_title = f"{pref_name} ({chembl_id}) - Profile & Analytics"

  artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(
      runner, api_script, chembl_id, svg_file, sdf_file, mock_flag, warn=True
  )

  act_out = os.path.join(out_dir, "activities_raw.json")
  code, _, err = runner.run(
      _build_activity_cmd(api_script, "molecule_chembl_id", chembl_id, args, act_out, mock_flag)
  )
  if code == 0:
    artifacts.activity_data = _load_valid_json(act_out)
    if artifacts.activity_data is not None:
      artifacts.produced_act_file = act_out
  else:
    print(f"Warning: Bioactivity fetch failed for {chembl_id}: {err.strip()}", file=sys.stderr)

  mech_out = os.path.join(out_dir, "mechanisms_raw.json")
  code_m, _, _ = runner.run([
      sys.executable, api_script, "mechanism",
      "--filter", f"molecule_chembl_id={chembl_id}",
      "--output", mech_out,
  ] + mock_flag)
  ind_out = os.path.join(out_dir, "indications_raw.json")
  code_i, _, _ = runner.run([
      sys.executable, api_script, "drug_indication",
      "--filter", f"molecule_chembl_id={chembl_id}",
      "--output", ind_out,
  ] + mock_flag)

  mechs: list[Any] = []
  if code_m == 0:
    m_obj = _load_valid_json(mech_out)
    if m_obj and isinstance(m_obj.get("mechanisms"), list):
      mechs = m_obj["mechanisms"]
  inds: list[Any] = []
  if code_i == 0:
    i_obj = _load_valid_json(ind_out)
    if i_obj and isinstance(i_obj.get("drug_indications"), list):
      inds = i_obj["drug_indications"]
  if mechs or inds:
    artifacts.drug_data = {"mechanisms": mechs, "drug_indications": inds}

  # Fetch similarity analogs only when canonical SMILES is available.
  smiles = (compound_data.get("molecule_structures") or {}).get("canonical_smiles")
  if smiles:
    sim_out = os.path.join(out_dir, "similarity_raw.json")
    code, _, err = runner.run([
        sys.executable, api_script, "similarity",
        "--smiles", smiles,
        "--similarity", str(args.similarity),
        "--limit", str(args.limit),
        "--output", sim_out,
    ] + mock_flag)
    if code == 0:
      artifacts.similarity_data = _load_valid_json(sim_out)
      if artifacts.similarity_data is not None:
        artifacts.produced_sim_file = sim_out
    else:
      print(f"Warning: Similarity search failed for {chembl_id}: {err.strip()}", file=sys.stderr)

  return artifacts


def _run_target_workflow(
    args: argparse.Namespace,
    runner: _RateLimitedApiRunner,
    api_script: str,
    out_dir: str,
    mock_flag: list[str],
) -> _PipelineArtifacts:
  target_id = args.target.strip().upper()
  tgt_out = os.path.join(out_dir, "target_raw.json")
  code, out, err = runner.run([
      sys.executable, api_script, "target",
      "--id", target_id,
      "--output", tgt_out,
  ] + mock_flag)
  if code != 0:
    _fail_pipeline(f"fetching target {target_id}", code, err, out)
  tgt_data = _load_valid_json(tgt_out)
  if not tgt_data:
    _fail_pipeline(f"parsing target {target_id}", 1, "Invalid or error JSON response")
  tgt_name = tgt_data.get("pref_name") or target_id

  act_out = os.path.join(out_dir, "activities_raw.json")
  code, out, err = runner.run(
      _build_activity_cmd(api_script, "target_chembl_id", target_id, args, act_out, mock_flag)
  )
  if code != 0:
    _fail_pipeline(f"fetching activities for target {target_id}", code, err, out)
  activity_data = _load_valid_json(act_out)
  if activity_data is None:
    _fail_pipeline(f"parsing activities for target {target_id}", 1, "Invalid or error JSON response")

  return _PipelineArtifacts(
      query_mode="target",
      query_type_label="Target SAR",
      query_value=target_id,
      dashboard_title=f"{tgt_name} ({target_id}) - Target Bioactivity Profile",
      activity_data=activity_data,
      produced_act_file=act_out,
  )


def _run_smiles_workflow(
    args: argparse.Namespace,
    runner: _RateLimitedApiRunner,
    api_script: str,
    out_dir: str,
    svg_file: str,
    sdf_file: str,
    mock_flag: list[str],
) -> _PipelineArtifacts:
  query_smiles = args.smiles.strip()
  short_smiles = f"{query_smiles[:30]}..." if len(query_smiles) > 30 else query_smiles
  artifacts = _PipelineArtifacts(
      query_mode="smiles",
      query_type_label="Similarity Search",
      query_value=query_smiles,
      dashboard_title=f"Chemical Similarity Search: {short_smiles}",
  )

  sim_out = os.path.join(out_dir, "similarity_raw.json")
  code, out, err = runner.run([
      sys.executable, api_script, "similarity",
      "--smiles", query_smiles,
      "--similarity", str(args.similarity),
      "--limit", str(args.limit),
      "--output", sim_out,
  ] + mock_flag)
  if code != 0:
    _fail_pipeline("running SMILES similarity search", code, err, out)
  similarity_data = _load_valid_json(sim_out)
  if similarity_data is None:
    _fail_pipeline("parsing SMILES similarity response", 1, "Invalid or error JSON response")
  artifacts.similarity_data = similarity_data
  artifacts.produced_sim_file = sim_out

  hits = similarity_data.get("molecules") or []
  top_hit = hits[0] if (hits and isinstance(hits[0], dict)) else None
  if top_hit and top_hit.get("molecule_chembl_id"):
    ref_id = str(top_hit["molecule_chembl_id"])
    compound_data = {
        "molecule_chembl_id": ref_id,
        "pref_name": top_hit.get("pref_name") or "Top Similarity Hit",
        "max_phase": top_hit.get("max_phase"),
        "molecule_structures": top_hit.get("molecule_structures") or {"canonical_smiles": query_smiles},
        "molecule_properties": top_hit.get("molecule_properties") or {},
    }
    artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(
        runner, api_script, ref_id, svg_file, sdf_file, mock_flag
    )
  else:
    compound_data = {
        "molecule_chembl_id": "QUERY",
        "pref_name": "Query SMILES",
        "max_phase": None,
        "molecule_structures": {"canonical_smiles": query_smiles},
        "molecule_properties": {},
    }

  mol_out = os.path.join(out_dir, "molecule_raw.json")
  _write_json_file(mol_out, compound_data)
  artifacts.compound_data = compound_data
  artifacts.produced_mol_file = mol_out
  return artifacts


def _run_search_workflow(
    args: argparse.Namespace,
    runner: _RateLimitedApiRunner,
    api_script: str,
    out_dir: str,
    svg_file: str,
    sdf_file: str,
    mock_flag: list[str],
) -> _PipelineArtifacts:
  search_q = args.search.strip()
  artifacts = _PipelineArtifacts(
      query_mode="search",
      query_type_label="Free-Text Search",
      query_value=search_q,
      dashboard_title=f"ChEMBL Query: {search_q}",
  )

  srch_out = os.path.join(out_dir, "search_raw.json")
  code, out, err = runner.run([
      sys.executable, api_script, "molecule",
      "--search", search_q,
      "--limit", str(args.limit),
      "--output", srch_out,
  ] + mock_flag)
  if code != 0:
    _fail_pipeline(f"searching molecules for {search_q!r}", code, err, out)
  raw_srch = _load_valid_json(srch_out)
  if raw_srch is None:
    _fail_pipeline(f"parsing search response for {search_q!r}", 1, "Invalid or error JSON response")

  mols = raw_srch.get("molecules") or []
  if not mols or not isinstance(mols[0], dict):
    return artifacts

  compound_data = mols[0]
  artifacts.compound_data = compound_data
  artifacts.dashboard_title = f"{compound_data.get('pref_name') or 'Compound'} - Search Profile"
  mol_out = os.path.join(out_dir, "molecule_raw.json")
  _write_json_file(mol_out, compound_data)
  artifacts.produced_mol_file = mol_out

  hit_id = compound_data.get("molecule_chembl_id")
  if hit_id:
    artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(
        runner, api_script, str(hit_id), svg_file, sdf_file, mock_flag
    )
  return artifacts


def _write_consolidated_data(artifacts: _PipelineArtifacts, data_file: str) -> None:
  sdf_text = _read_optional_text(artifacts.produced_sdf)
  svg_text = _read_optional_text(artifacts.produced_svg)
  mechanisms, indications = resolve_clinical_data(artifacts.compound_data, artifacts.drug_data)

  consolidated = {
      "metadata": {
          "title": artifacts.dashboard_title,
          "generated_at": utc_now_iso(),
          "chembl_release": "ChEMBL_34",
          "skill_version": "2.0.0",
          "disclaimer": _SCIENTIFIC_DISCLAIMER,
      },
      "query_context": {"type": artifacts.query_type_label, "value": artifacts.query_value},
      "query_type": artifacts.query_mode,
      "title": artifacts.dashboard_title,
      "molecule": artifacts.compound_data,
      "structures": {
          "has_3d": has_3d_sdf(sdf_text),
          "sdf": sdf_text,
          "svg": svg_text,
      },
      "bioactivities": artifacts.activity_data.get("activities", []) if artifacts.activity_data else [],
      "mechanisms": mechanisms,
      "indications": indications,
      "similarities": artifacts.similarity_data.get("molecules", []) if artifacts.similarity_data else [],
      "attribution": _CITATION_SUMMARY,
      "disclaimer": _SCIENTIFIC_DISCLAIMER,
  }
  _write_json_file(data_file, consolidated)


def _compile_dashboard(
    artifacts: _PipelineArtifacts,
    gen_script: str,
    out_dir: str,
    dashboard_file: str,
) -> None:
  dash_cmd = [
      sys.executable, gen_script,
      "--title", artifacts.dashboard_title,
      "--query_type", artifacts.query_type_label,
      "--query_value", artifacts.query_value,
      "--output", dashboard_file,
  ]
  if artifacts.produced_mol_file:
    dash_cmd.extend(["--compound_json", artifacts.produced_mol_file])
  if artifacts.produced_sdf:
    dash_cmd.extend(["--sdf", artifacts.produced_sdf])
  if artifacts.produced_svg:
    dash_cmd.extend(["--image", artifacts.produced_svg])
  if artifacts.produced_act_file:
    dash_cmd.extend(["--activity_json", artifacts.produced_act_file])
  if artifacts.drug_data:
    drug_f = os.path.join(out_dir, "drug_summary.json")
    _write_json_file(drug_f, artifacts.drug_data)
    dash_cmd.extend(["--drug_json", drug_f])
  if artifacts.produced_sim_file:
    dash_cmd.extend(["--similarity_json", artifacts.produced_sim_file])

  code, _, err = run_cmd(dash_cmd)
  if code != 0:
    print(f"Error compiling dashboard: {err}", file=sys.stderr)
    sys.exit(code)


def _format_ro5_summary(props: dict[str, Any]) -> str:
  ro5_viol = props.get("num_ro5_violations")
  if ro5_viol is None:
    ro5_viol = props.get("ro5_violations")
  if ro5_viol is None:
    return "N/A (Unknown)"
  parsed = parse_finite_float(ro5_viol)
  if parsed is None:
    return f"{ro5_viol} (Unknown)"
  ro5_int = int(parsed)
  status = "Compliant" if ro5_int == 0 else "Non-compliant"
  return f"{ro5_int} violations ({status})"


def _print_summary(
    artifacts: _PipelineArtifacts,
    args: argparse.Namespace,
    ws_root: str,
    dashboard_file: str,
    art_dash: str | None,
    data_file: str,
) -> None:
  print("================================================================================")
  print("ChEMBL Visualization Pipeline Completed Successfully")
  print("================================================================================")
  print(f"Title:        {artifacts.dashboard_title}")
  if artifacts.compound_data:
    props = artifacts.compound_data.get("molecule_properties") or {}
    name = artifacts.compound_data.get("pref_name") or "N/A"
    cid = artifacts.compound_data.get("molecule_chembl_id") or "N/A"
    print(f"Compound:     {name} ({cid})")
    print(
        f"Formula:      {props.get('full_molformula') or 'N/A'}"
        f" | MW: {props.get('full_mwt', 'N/A')} Da"
        f" | AlogP: {props.get('alogp', 'N/A')}"
    )
    print(f"Lipinski Ro5: {_format_ro5_summary(props)}")
  if artifacts.activity_data:
    acts = artifacts.activity_data.get("activities") or []
    norm_note = "(normalization disabled)" if args.no_normalize else "normalized to standard nM"
    print(f"Bioactivity:  {len(acts)} records {norm_note}")
  if artifacts.similarity_data:
    mols = artifacts.similarity_data.get("molecules") or []
    print(f"Analogs:      {len(mols)} chemical analogs identified")

  print("Artifacts:")
  print(f"  - Dashboard HTML:  {to_relative_path(dashboard_file, root=ws_root)}")
  if art_dash:
    print(f"  - Artifact Copy:   {to_relative_path(art_dash, root=ws_root)}")
  print(f"  - Consolidated:    {to_relative_path(data_file, root=ws_root)}")
  if artifacts.produced_sdf:
    print(f"  - 3D Conformer:    {to_relative_path(artifacts.produced_sdf, root=ws_root)}")
  if artifacts.produced_svg:
    print(f"  - 2D Vector SVG:   {to_relative_path(artifacts.produced_svg, root=ws_root)}")
  print("--------------------------------------------------------------------------------")
  print(_CITATION_SUMMARY)
  print(_SCIENTIFIC_DISCLAIMER)
  print("================================================================================")


def main() -> None:
  configure_stdio()
  parser = argparse.ArgumentParser(
      description="Run the end-to-end ChEMBL visualization pipeline."
  )
  group = parser.add_mutually_exclusive_group(required=True)
  group.add_argument("-m", "--molecule", type=non_empty_str, help="ChEMBL Molecule ID (e.g. CHEMBL25)")
  group.add_argument("-t", "--target", type=non_empty_str, help="ChEMBL Target ID (e.g. CHEMBL203)")
  group.add_argument("-s", "--smiles", type=non_empty_str, help="SMILES string for similarity search")
  group.add_argument("-q", "--search", type=non_empty_str, help="Free-text search query")

  parser.add_argument("--similarity", type=int_range(0, 100), default=85, help="Similarity threshold 0-100 (default: 85)")
  parser.add_argument("--activity_type", type=str, default="IC50", help="Bioactivity type (default: IC50)")
  parser.add_argument("--limit", type=int_range(1), default=10, help="Max results (default: 10, >= 1)")
  parser.add_argument("--no_normalize", action="store_true", help="Disable bioactivity normalization to nM")
  parser.add_argument("--mock", action="store_true", help="Run offline synthetic mock pipeline")
  parser.add_argument("--artifact_dir", type=str, default=None, help="Optional agent harness artifact directory")
  parser.add_argument("-o", "--output_dir", type=non_empty_str, required=True, help="Output destination directory")

  args = parser.parse_args()

  if args.artifact_dir is not None:
    if not args.artifact_dir.strip() or not os.path.isdir(args.artifact_dir):
      parser.error(f"--artifact_dir directory not found: {args.artifact_dir!r}")

  verify_license_guard()

  out_dir = os.path.abspath(args.output_dir)
  os.makedirs(out_dir, exist_ok=True)

  ws_root = os.path.abspath(get_workspace_root())
  api_script = os.path.join(ws_root, "scripts", "chembl_api.py")
  gen_script = os.path.join(ws_root, "scripts", "generate_dashboard.py")
  mock_flag = ["--mock"] if args.mock else []
  runner = _RateLimitedApiRunner(is_mock=args.mock)

  sdf_file = os.path.join(out_dir, "structure.sdf")
  svg_file = os.path.join(out_dir, "structure.svg")
  data_file = os.path.join(out_dir, "data.json")
  dashboard_file = os.path.join(out_dir, "dashboard.html")

  if args.molecule:
    artifacts = _run_molecule_workflow(args, runner, api_script, out_dir, svg_file, sdf_file, mock_flag)
  elif args.target:
    artifacts = _run_target_workflow(args, runner, api_script, out_dir, mock_flag)
  elif args.smiles:
    artifacts = _run_smiles_workflow(args, runner, api_script, out_dir, svg_file, sdf_file, mock_flag)
  else:
    artifacts = _run_search_workflow(args, runner, api_script, out_dir, svg_file, sdf_file, mock_flag)

  _write_consolidated_data(artifacts, data_file)
  _compile_dashboard(artifacts, gen_script, out_dir, dashboard_file)

  # If artifact_dir is specified, copy dashboard.html there (fail closed on copy error).
  art_dash: str | None = None
  if args.artifact_dir:
    art_dash = os.path.join(os.path.abspath(args.artifact_dir), "dashboard.html")
    if os.path.abspath(dashboard_file) != os.path.abspath(art_dash):
      shutil.copyfile(dashboard_file, art_dash)

  _print_summary(artifacts, args, ws_root, dashboard_file, art_dash, data_file)


if __name__ == "__main__":
  main()
