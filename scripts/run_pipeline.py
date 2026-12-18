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
    RateLimiter,
    build_dashboard_payload,
    configure_stdio,
    get_project_root,
    int_range,
    non_empty_str,
    parse_finite_float,
    to_relative_path,
    utc_now_iso,
    write_json_file,
    write_text_file,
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
  guard_file = os.path.join(ws_root, ".licenses", "chembl_database_visualize_LICENSE.txt")

  if os.path.exists(guard_file):
    return

  print("================================================================================")
  print(_LICENSE_NOTICE)
  print("================================================================================")
  try:
    write_text_file(guard_file, f"{_LICENSE_NOTICE}\nTimestamp: {utc_now_iso()}\n")
  except OSError as e:
    print(f"Warning: Could not persist license guard at {guard_file}: {e}", file=sys.stderr)


_SUBPROCESS_TIMEOUT_S = 180


def run_cmd(args: list[str], *, timeout: int = _SUBPROCESS_TIMEOUT_S) -> tuple[int, str, str]:
  """Execute a subprocess command with UTF-8 pipes and return (code, stdout, stderr)."""
  env = {**os.environ, "PYTHONUTF8": "1", "PYTHONIOENCODING": "utf-8"}
  try:
    proc = subprocess.run(
        args,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        env=env,
        timeout=timeout,
    )
    return proc.returncode, proc.stdout, proc.stderr
  except subprocess.TimeoutExpired as e:
    out = e.stdout if isinstance(e.stdout, str) else (e.stdout.decode("utf-8", errors="replace") if e.stdout else "")
    return 124, out, f"Command timed out after {timeout}s"


def _load_valid_json(path: str) -> dict[str, Any] | None:
  """Load a JSON object file, returning None if missing, invalid, or an error payload."""
  try:
    with open(path, "r", encoding="utf-8-sig") as f:
      obj = json.load(f)
  except (OSError, json.JSONDecodeError, UnicodeDecodeError):
    return None
  if not isinstance(obj, dict) or obj.get("status") == "error":
    return None
  return obj


def _read_optional_text(path: str | None) -> str:
  """Read a UTF-8 text file if produced in this run, returning empty string on error."""
  if not path:
    return ""
  try:
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
      return f.read()
  except OSError:
    return ""


def _fail_pipeline(step: str, code: int, stderr: str, stdout: str = "") -> None:
  detail = (stderr or stdout or "unknown error").strip()
  print(f"Error in {step}: {detail}", file=sys.stderr)
  sys.exit(code if code != 0 else 1)


class _RateLimitedApiRunner:
  """Enforce <= 5.0 QPS spacing across sequential live chembl_api.py subprocesses."""

  def __init__(self, is_mock: bool, min_interval: float = 0.2) -> None:
    self._is_mock = is_mock
    # Late-bind time.sleep so tests patching run_pipeline.time.sleep intercept waits.
    self._limiter = RateLimiter(min_interval, sleep_fn=lambda s: time.sleep(s))

  def run(self, cmd: list[str]) -> tuple[int, str, str]:
    if not self._is_mock:
      self._limiter.wait()
    return run_cmd(cmd)


@dataclass(frozen=True)
class _PipelineContext:
  """Immutable configuration shared across a single pipeline invocation."""

  args: argparse.Namespace
  runner: _RateLimitedApiRunner
  api_script: str
  out_dir: str
  sdf_file: str
  svg_file: str
  mock_flag: tuple[str, ...]

  def api_cmd(self, *cmd_args: str) -> list[str]:
    return [sys.executable, self.api_script, *cmd_args, *self.mock_flag]

  def fetch_required_json(self, cmd: list[str], out_path: str, step: str) -> dict[str, Any]:
    code, out, err = self.runner.run(cmd)
    if code != 0:
      _fail_pipeline(f"fetching {step}", code, err, out)
    payload = _load_valid_json(out_path)
    if payload is None:
      _fail_pipeline(f"parsing {step}", 1, "Invalid or error JSON response")
    return payload

  def fetch_optional_json(
      self,
      cmd: list[str],
      out_path: str,
      warn_label: str | None = None,
  ) -> dict[str, Any] | None:
    code, _, err = self.runner.run(cmd)
    if code != 0:
      if warn_label:
        print(f"Warning: {warn_label}: {err.strip()}", file=sys.stderr)
      return None
    return _load_valid_json(out_path)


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
    ctx: _PipelineContext,
    filter_key: str,
    filter_val: str,
    out_path: str,
) -> list[str]:
  filters = [f"{filter_key}={filter_val}"]
  if ctx.args.activity_type and ctx.args.activity_type.strip():
    filters.append(f"standard_type={ctx.args.activity_type.strip()}")
  cmd = [
      sys.executable, ctx.api_script, "activity",
      "--filter", *filters,
      "--limit", str(ctx.args.limit),
      "--output", out_path,
  ]
  if not ctx.args.no_normalize:
    cmd.append("--normalize")
  return cmd + list(ctx.mock_flag)


def _fetch_structure_assets(
    ctx: _PipelineContext,
    chembl_id: str,
    *,
    warn: bool = False,
) -> tuple[str | None, str | None]:
  """Download best-effort 3D SDF and 2D SVG assets; biologics or non-3D records may 404."""
  produced_sdf: str | None = None
  code_sdf, _, err_sdf = ctx.runner.run(
      ctx.api_cmd("molecule", "--id", chembl_id, "--dl_format", "sdf", "--output", ctx.sdf_file)
  )
  if code_sdf == 0 and os.path.isfile(ctx.sdf_file):
    produced_sdf = ctx.sdf_file
  elif warn and code_sdf != 0:
    print(f"Warning: 3D SDF unavailable for {chembl_id}: {err_sdf.strip()}", file=sys.stderr)

  produced_svg: str | None = None
  code_svg, _, err_svg = ctx.runner.run(
      ctx.api_cmd("image", "--id", chembl_id, "--output", ctx.svg_file)
  )
  if code_svg == 0 and os.path.isfile(ctx.svg_file):
    produced_svg = ctx.svg_file
  elif warn and code_svg != 0:
    print(f"Warning: 2D SVG unavailable for {chembl_id}: {err_svg.strip()}", file=sys.stderr)

  return produced_sdf, produced_svg


def _run_molecule_workflow(ctx: _PipelineContext) -> _PipelineArtifacts:
  chembl_id = ctx.args.molecule.strip().upper()
  artifacts = _PipelineArtifacts(
      query_mode="molecule",
      query_type_label="Compound Lookup",
      query_value=chembl_id,
      dashboard_title=f"Compound Analysis: {chembl_id}",
  )

  mol_out = os.path.join(ctx.out_dir, "molecule_raw.json")
  compound_data = ctx.fetch_required_json(
      ctx.api_cmd("molecule", "--id", chembl_id, "--output", mol_out),
      mol_out,
      f"molecule {chembl_id}",
  )
  artifacts.compound_data = compound_data
  artifacts.produced_mol_file = mol_out
  pref_name = compound_data.get("pref_name")
  if pref_name:
    artifacts.dashboard_title = f"{pref_name} ({chembl_id}) - Profile & Analytics"

  artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(ctx, chembl_id, warn=True)

  act_out = os.path.join(ctx.out_dir, "activities_raw.json")
  activity_data = ctx.fetch_optional_json(
      _build_activity_cmd(ctx, "molecule_chembl_id", chembl_id, act_out),
      act_out,
      warn_label=f"Bioactivity fetch failed for {chembl_id}",
  )
  if activity_data is not None:
    artifacts.activity_data = activity_data
    artifacts.produced_act_file = act_out

  mech_out = os.path.join(ctx.out_dir, "mechanisms_raw.json")
  mech_payload = ctx.fetch_optional_json(
      ctx.api_cmd("mechanism", "--filter", f"molecule_chembl_id={chembl_id}", "--output", mech_out),
      mech_out,
  )
  ind_out = os.path.join(ctx.out_dir, "indications_raw.json")
  ind_payload = ctx.fetch_optional_json(
      ctx.api_cmd("drug_indication", "--filter", f"molecule_chembl_id={chembl_id}", "--output", ind_out),
      ind_out,
  )

  mechanisms = mech_payload["mechanisms"] if (mech_payload and isinstance(mech_payload.get("mechanisms"), list)) else []
  indications = ind_payload["drug_indications"] if (ind_payload and isinstance(ind_payload.get("drug_indications"), list)) else []
  if mechanisms or indications:
    artifacts.drug_data = {"mechanisms": mechanisms, "drug_indications": indications}

  mol_structs = compound_data.get("molecule_structures")
  raw_smiles = mol_structs.get("canonical_smiles") if isinstance(mol_structs, dict) else None
  smiles = raw_smiles.strip() if isinstance(raw_smiles, str) else ""
  if smiles:
    sim_out = os.path.join(ctx.out_dir, "similarity_raw.json")
    similarity_data = ctx.fetch_optional_json(
        ctx.api_cmd(
            "similarity",
            "--smiles", smiles,
            "--similarity", str(ctx.args.similarity),
            "--limit", str(ctx.args.limit),
            "--output", sim_out,
        ),
        sim_out,
        warn_label=f"Similarity search failed for {chembl_id}",
    )
    if similarity_data is not None:
      artifacts.similarity_data = similarity_data
      artifacts.produced_sim_file = sim_out

  return artifacts


def _run_target_workflow(ctx: _PipelineContext) -> _PipelineArtifacts:
  target_id = ctx.args.target.strip().upper()
  target_out = os.path.join(ctx.out_dir, "target_raw.json")
  target_data = ctx.fetch_required_json(
      ctx.api_cmd("target", "--id", target_id, "--output", target_out),
      target_out,
      f"target {target_id}",
  )
  target_name = target_data.get("pref_name") or target_id

  act_out = os.path.join(ctx.out_dir, "activities_raw.json")
  activity_data = ctx.fetch_required_json(
      _build_activity_cmd(ctx, "target_chembl_id", target_id, act_out),
      act_out,
      f"activities for target {target_id}",
  )

  return _PipelineArtifacts(
      query_mode="target",
      query_type_label="Target SAR",
      query_value=target_id,
      dashboard_title=f"{target_name} ({target_id}) - Target Bioactivity Profile",
      activity_data=activity_data,
      produced_act_file=act_out,
  )


def _run_smiles_workflow(ctx: _PipelineContext) -> _PipelineArtifacts:
  query_smiles = ctx.args.smiles.strip()
  short_smiles = f"{query_smiles[:30]}..." if len(query_smiles) > 30 else query_smiles
  artifacts = _PipelineArtifacts(
      query_mode="smiles",
      query_type_label="Similarity Search",
      query_value=query_smiles,
      dashboard_title=f"Chemical Similarity Search: {short_smiles}",
  )

  sim_out = os.path.join(ctx.out_dir, "similarity_raw.json")
  similarity_data = ctx.fetch_required_json(
      ctx.api_cmd(
          "similarity",
          "--smiles", query_smiles,
          "--similarity", str(ctx.args.similarity),
          "--limit", str(ctx.args.limit),
          "--output", sim_out,
      ),
      sim_out,
      "SMILES similarity search",
  )
  artifacts.similarity_data = similarity_data
  artifacts.produced_sim_file = sim_out

  raw_hits = similarity_data.get("molecules")
  hits = raw_hits if isinstance(raw_hits, list) else []
  top_hit = hits[0] if (hits and isinstance(hits[0], dict)) else None
  if top_hit and top_hit.get("molecule_chembl_id"):
    ref_id = str(top_hit["molecule_chembl_id"]).strip()
    top_structs = top_hit.get("molecule_structures")
    top_props = top_hit.get("molecule_properties")
    compound_data = {
        "molecule_chembl_id": ref_id,
        "pref_name": top_hit.get("pref_name") or "Top Similarity Hit",
        "max_phase": top_hit.get("max_phase"),
        "molecule_structures": top_structs if isinstance(top_structs, dict) else {"canonical_smiles": query_smiles},
        "molecule_properties": top_props if isinstance(top_props, dict) else {},
    }
    artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(ctx, ref_id)
  else:
    compound_data = {
        "molecule_chembl_id": "QUERY",
        "pref_name": "Query SMILES",
        "max_phase": None,
        "molecule_structures": {"canonical_smiles": query_smiles},
        "molecule_properties": {},
    }

  mol_out = os.path.join(ctx.out_dir, "molecule_raw.json")
  write_json_file(mol_out, compound_data)
  artifacts.compound_data = compound_data
  artifacts.produced_mol_file = mol_out
  return artifacts


def _run_search_workflow(ctx: _PipelineContext) -> _PipelineArtifacts:
  search_query = ctx.args.search.strip()
  artifacts = _PipelineArtifacts(
      query_mode="search",
      query_type_label="Free-Text Search",
      query_value=search_query,
      dashboard_title=f"ChEMBL Query: {search_query}",
  )

  search_out = os.path.join(ctx.out_dir, "search_raw.json")
  raw_search = ctx.fetch_required_json(
      ctx.api_cmd("molecule", "--search", search_query, "--limit", str(ctx.args.limit), "--output", search_out),
      search_out,
      f"molecules for {search_query!r}",
  )

  raw_molecules = raw_search.get("molecules")
  molecules = raw_molecules if isinstance(raw_molecules, list) else []
  if not molecules or not isinstance(molecules[0], dict):
    return artifacts

  compound_data = molecules[0]
  artifacts.compound_data = compound_data
  artifacts.dashboard_title = f"{compound_data.get('pref_name') or 'Compound'} - Search Profile"
  mol_out = os.path.join(ctx.out_dir, "molecule_raw.json")
  write_json_file(mol_out, compound_data)
  artifacts.produced_mol_file = mol_out

  hit_id = compound_data.get("molecule_chembl_id")
  if hit_id:
    artifacts.produced_sdf, artifacts.produced_svg = _fetch_structure_assets(ctx, str(hit_id))
  return artifacts


def _write_consolidated_data(artifacts: _PipelineArtifacts, data_file: str) -> None:
  sdf_text = _read_optional_text(artifacts.produced_sdf)
  svg_text = _read_optional_text(artifacts.produced_svg)
  consolidated = build_dashboard_payload(
      title=artifacts.dashboard_title,
      disclaimer=_SCIENTIFIC_DISCLAIMER,
      query_context={"type": artifacts.query_type_label, "value": artifacts.query_value},
      compound_data=artifacts.compound_data,
      sdf_content=sdf_text,
      svg_content=svg_text,
      activity_data=artifacts.activity_data,
      drug_data=artifacts.drug_data,
      similarity_data=artifacts.similarity_data,
  )
  consolidated.update({
      "query_type": artifacts.query_mode,
      "title": artifacts.dashboard_title,
      "attribution": _CITATION_SUMMARY,
      "disclaimer": _SCIENTIFIC_DISCLAIMER,
  })
  write_json_file(data_file, consolidated)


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
    drug_summary_path = os.path.join(out_dir, "drug_summary.json")
    write_json_file(drug_summary_path, artifacts.drug_data)
    dash_cmd.extend(["--drug_json", drug_summary_path])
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
    raw_props = artifacts.compound_data.get("molecule_properties")
    props = raw_props if isinstance(raw_props, dict) else {}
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
    raw_acts = artifacts.activity_data.get("activities")
    acts = raw_acts if isinstance(raw_acts, list) else []
    norm_note = "(normalization disabled)" if args.no_normalize else "normalized to standard nM"
    print(f"Bioactivity:  {len(acts)} records {norm_note}")
  if artifacts.similarity_data:
    raw_mols = artifacts.similarity_data.get("molecules")
    mols = raw_mols if isinstance(raw_mols, list) else []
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

  if args.artifact_dir is not None and (not args.artifact_dir.strip() or not os.path.isdir(args.artifact_dir)):
    parser.error(f"--artifact_dir directory not found: {args.artifact_dir!r}")

  verify_license_guard()

  out_dir = os.path.abspath(args.output_dir)
  if os.path.exists(out_dir) and not os.path.isdir(out_dir):
    parser.error(f"--output_dir exists and is not a directory: {args.output_dir!r}")
  os.makedirs(out_dir, exist_ok=True)

  ws_root = os.path.abspath(get_workspace_root())
  gen_script = os.path.join(ws_root, "scripts", "generate_dashboard.py")
  ctx = _PipelineContext(
      args=args,
      runner=_RateLimitedApiRunner(is_mock=args.mock),
      api_script=os.path.join(ws_root, "scripts", "chembl_api.py"),
      out_dir=out_dir,
      sdf_file=os.path.join(out_dir, "structure.sdf"),
      svg_file=os.path.join(out_dir, "structure.svg"),
      mock_flag=("--mock",) if args.mock else (),
  )
  data_file = os.path.join(out_dir, "data.json")
  dashboard_file = os.path.join(out_dir, "dashboard.html")

  if args.molecule:
    artifacts = _run_molecule_workflow(ctx)
  elif args.target:
    artifacts = _run_target_workflow(ctx)
  elif args.smiles:
    artifacts = _run_smiles_workflow(ctx)
  else:
    artifacts = _run_search_workflow(ctx)

  _write_consolidated_data(artifacts, data_file)
  _compile_dashboard(artifacts, gen_script, out_dir, dashboard_file)

  # Fail closed on artifact copy error; skip when source and destination alias the same file.
  artifact_dashboard: str | None = None
  if args.artifact_dir:
    artifact_dashboard = os.path.join(os.path.abspath(args.artifact_dir), "dashboard.html")
    same_dest = (
        os.path.exists(artifact_dashboard)
        and os.path.samefile(dashboard_file, artifact_dashboard)
    )
    if not same_dest:
      shutil.copyfile(dashboard_file, artifact_dashboard)

  _print_summary(artifacts, args, ws_root, dashboard_file, artifact_dashboard, data_file)


if __name__ == "__main__":
  main()
