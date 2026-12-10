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
import datetime
import json
import os
import shutil
import subprocess
import sys
import time
from typing import Any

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
  script_dir = os.path.dirname(os.path.abspath(__file__))
  return os.path.dirname(script_dir)


def _configure_stdio() -> None:
  """Prevent UnicodeEncodeError on non-UTF-8 consoles (e.g. Windows cp1252)."""
  for stream in (sys.stdout, sys.stderr):
    if hasattr(stream, "reconfigure"):
      try:
        stream.reconfigure(errors="replace")
      except Exception:
        pass


def _int_range(min_val: int, max_val: int | None = None):
  def _validate(raw: str) -> int:
    try:
      val = int(raw)
    except ValueError as e:
      raise argparse.ArgumentTypeError(f"invalid int value: {raw!r}") from e
    if val < min_val or (max_val is not None and val > max_val):
      bound = f"{min_val}..{max_val}" if max_val is not None else f">= {min_val}"
      raise argparse.ArgumentTypeError(f"value {val} out of allowed range ({bound})")
    return val
  return _validate


def _non_empty_str(raw: str) -> str:
  if not raw or not raw.strip():
    raise argparse.ArgumentTypeError("value must be a non-empty string")
  return raw


def verify_license_guard() -> None:
  """Verify workspace license guard file; create with UTC timestamp if missing."""
  ws_root = get_workspace_root()
  guard_dir = os.path.join(ws_root, ".licenses")
  guard_file = os.path.join(guard_dir, "chembl_database_visualize_LICENSE.txt")
  fallback_guard = os.path.join(guard_dir, "chembl_database_LICENSE.txt")

  if not os.path.exists(guard_file) and not os.path.exists(fallback_guard):
    print("================================================================================")
    print(_LICENSE_NOTICE)
    print("================================================================================")
    try:
      os.makedirs(guard_dir, exist_ok=True)
      now_iso = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
      with open(guard_file, "w", encoding="utf-8") as f:
        f.write(f"{_LICENSE_NOTICE}\nTimestamp: {now_iso}\n")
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
  if not os.path.isfile(path):
    return None
  try:
    with open(path, "r", encoding="utf-8") as f:
      obj = json.load(f)
  except (OSError, json.JSONDecodeError):
    return None
  if not isinstance(obj, dict) or obj.get("status") == "error":
    return None
  return obj


def main() -> None:
  _configure_stdio()
  parser = argparse.ArgumentParser(
      description="Run the end-to-end ChEMBL visualization pipeline."
  )
  group = parser.add_mutually_exclusive_group(required=True)
  group.add_argument("-m", "--molecule", type=_non_empty_str, help="ChEMBL Molecule ID (e.g. CHEMBL25)")
  group.add_argument("-t", "--target", type=_non_empty_str, help="ChEMBL Target ID (e.g. CHEMBL203)")
  group.add_argument("-s", "--smiles", type=_non_empty_str, help="SMILES string for similarity search")
  group.add_argument("-q", "--search", type=_non_empty_str, help="Free-text search query")

  parser.add_argument("--similarity", type=_int_range(0, 100), default=85, help="Similarity threshold 0-100 (default: 85)")
  parser.add_argument("--activity_type", type=str, default="IC50", help="Bioactivity type (default: IC50)")
  parser.add_argument("--limit", type=_int_range(1), default=10, help="Max results (default: 10, >= 1)")
  parser.add_argument("--no_normalize", action="store_true", help="Disable bioactivity normalization to nM")
  parser.add_argument("--mock", action="store_true", help="Run offline synthetic mock pipeline")
  parser.add_argument("--artifact_dir", type=str, default=None, help="Optional agent harness artifact directory")
  parser.add_argument("-o", "--output_dir", type=_non_empty_str, required=True, help="Output destination directory")

  args = parser.parse_args()

  if args.artifact_dir is not None:
    if not args.artifact_dir.strip() or not os.path.isdir(args.artifact_dir):
      parser.error(f"--artifact_dir directory not found: {args.artifact_dir!r}")

  # Step 1: Verify license guard
  verify_license_guard()

  # Ensure output directory exists
  out_dir = os.path.abspath(args.output_dir)
  os.makedirs(out_dir, exist_ok=True)

  ws_root = os.path.abspath(get_workspace_root())
  api_script = os.path.join(ws_root, "scripts", "chembl_api.py")
  gen_script = os.path.join(ws_root, "scripts", "generate_dashboard.py")

  mock_flag = ["--mock"] if args.mock else []

  # Enforce <= 5.0 QPS spacing across sequential live chembl_api.py subprocesses
  last_live_api_call: list[float | None] = [None]

  def run_api_cmd(cmd: list[str]) -> tuple[int, str, str]:
    if not args.mock:
      now = time.monotonic()
      if last_live_api_call[0] is not None:
        elapsed = now - last_live_api_call[0]
        if elapsed < 0.2:
          time.sleep(0.2 - elapsed)
      last_live_api_call[0] = time.monotonic()
    return run_cmd(cmd)

  def fail_pipeline(step: str, code: int, stderr: str, stdout: str = "") -> None:
    detail = (stderr or stdout or "unknown error").strip()
    print(f"Error in {step}: {detail}", file=sys.stderr)
    sys.exit(code if code != 0 else 1)

  compound_data: dict[str, Any] | None = None
  activity_data: dict[str, Any] | None = None
  drug_data: dict[str, Any] | None = None
  similarity_data: dict[str, Any] | None = None

  sdf_file = os.path.join(out_dir, "structure.sdf")
  svg_file = os.path.join(out_dir, "structure.svg")
  data_file = os.path.join(out_dir, "data.json")
  dashboard_file = os.path.join(out_dir, "dashboard.html")

  # Track only artifacts produced during THIS run (prevents stale-file reuse)
  produced_mol_file: str | None = None
  produced_sdf: str | None = None
  produced_svg: str | None = None
  produced_act_file: str | None = None
  produced_drug_file: str | None = None
  produced_sim_file: str | None = None

  dashboard_title = "ChEMBL Analytical Dashboard"
  query_mode = "molecule"
  query_type_label = "Compound Lookup"
  query_value = ""

  # Step 2: Handle Molecule Workflow
  if args.molecule:
    chembl_id = args.molecule.strip().upper()
    query_mode = "molecule"
    query_type_label = "Compound Lookup"
    query_value = chembl_id
    dashboard_title = f"Compound Analysis: {chembl_id}"

    # Fetch molecule JSON (required primary call)
    mol_out = os.path.join(out_dir, "molecule_raw.json")
    code, out, err = run_api_cmd([
        sys.executable, api_script, "molecule",
        "--id", chembl_id,
        "--output", mol_out,
    ] + mock_flag)
    if code != 0:
      fail_pipeline(f"fetching molecule {chembl_id}", code, err, out)
    compound_data = _load_valid_json(mol_out)
    if not compound_data:
      fail_pipeline(f"parsing molecule {chembl_id}", 1, "Invalid or error JSON response")
    produced_mol_file = mol_out
    pref_name = compound_data.get("pref_name")
    if pref_name:
      dashboard_title = f"{pref_name} ({chembl_id}) - Profile & Analytics"

    # Download 3D SDF (best-effort; biologics or non-3D records may 404)
    code, _, err = run_api_cmd([
        sys.executable, api_script, "molecule",
        "--id", chembl_id,
        "--dl_format", "sdf",
        "--output", sdf_file,
    ] + mock_flag)
    if code == 0 and os.path.isfile(sdf_file):
      produced_sdf = sdf_file
    elif code != 0:
      print(f"Warning: 3D SDF unavailable for {chembl_id}: {err.strip()}", file=sys.stderr)

    # Download 2D SVG (best-effort)
    code, _, err = run_api_cmd([
        sys.executable, api_script, "image",
        "--id", chembl_id,
        "--output", svg_file,
    ] + mock_flag)
    if code == 0 and os.path.isfile(svg_file):
      produced_svg = svg_file
    elif code != 0:
      print(f"Warning: 2D SVG unavailable for {chembl_id}: {err.strip()}", file=sys.stderr)

    # Fetch bioactivities
    act_out = os.path.join(out_dir, "activities_raw.json")
    act_filters = [f"molecule_chembl_id={chembl_id}"]
    if args.activity_type and args.activity_type.strip():
      act_filters.append(f"standard_type={args.activity_type.strip()}")
    act_cmd = [
        sys.executable, api_script, "activity",
        "--filter", *act_filters,
        "--limit", str(args.limit),
        "--output", act_out,
    ]
    if not args.no_normalize:
      act_cmd.append("--normalize")
    code, _, err = run_api_cmd(act_cmd + mock_flag)
    if code == 0:
      activity_data = _load_valid_json(act_out)
      if activity_data is not None:
        produced_act_file = act_out
    else:
      print(f"Warning: Bioactivity fetch failed for {chembl_id}: {err.strip()}", file=sys.stderr)

    # Fetch mechanisms & indications
    mech_out = os.path.join(out_dir, "mechanisms_raw.json")
    code_m, _, _ = run_api_cmd([
        sys.executable, api_script, "mechanism",
        "--filter", f"molecule_chembl_id={chembl_id}",
        "--output", mech_out,
    ] + mock_flag)
    ind_out = os.path.join(out_dir, "indications_raw.json")
    code_i, _, _ = run_api_cmd([
        sys.executable, api_script, "drug_indication",
        "--filter", f"molecule_chembl_id={chembl_id}",
        "--output", ind_out,
    ] + mock_flag)

    mechs, inds = [], []
    if code_m == 0:
      m_obj = _load_valid_json(mech_out)
      if m_obj and isinstance(m_obj.get("mechanisms"), list):
        mechs = m_obj["mechanisms"]
    if code_i == 0:
      i_obj = _load_valid_json(ind_out)
      if i_obj and isinstance(i_obj.get("drug_indications"), list):
        inds = i_obj["drug_indications"]
    drug_data = {"mechanisms": mechs, "drug_indications": inds}

    # Fetch chemical similarity analogs only when canonical SMILES is available
    sim_out = os.path.join(out_dir, "similarity_raw.json")
    smiles = (compound_data.get("molecule_structures") or {}).get("canonical_smiles")
    if smiles:
      sim_cmd = [
          sys.executable, api_script, "similarity",
          "--smiles", smiles,
          "--similarity", str(args.similarity),
          "--limit", str(args.limit),
          "--output", sim_out,
      ] + mock_flag
      code, _, err = run_api_cmd(sim_cmd)
      if code == 0:
        similarity_data = _load_valid_json(sim_out)
        if similarity_data is not None:
          produced_sim_file = sim_out
      else:
        print(f"Warning: Similarity search failed for {chembl_id}: {err.strip()}", file=sys.stderr)

  # Step 3: Handle Target Workflow
  elif args.target:
    target_id = args.target.strip().upper()
    query_mode = "target"
    query_type_label = "Target SAR"
    query_value = target_id
    dashboard_title = f"Target SAR Profiling: {target_id}"

    # Fetch target details (required primary call)
    tgt_out = os.path.join(out_dir, "target_raw.json")
    code, out, err = run_api_cmd([
        sys.executable, api_script, "target",
        "--id", target_id,
        "--output", tgt_out,
    ] + mock_flag)
    if code != 0:
      fail_pipeline(f"fetching target {target_id}", code, err, out)
    tgt_data = _load_valid_json(tgt_out)
    if not tgt_data:
      fail_pipeline(f"parsing target {target_id}", 1, "Invalid or error JSON response")
    tgt_name = tgt_data.get("pref_name") or target_id
    dashboard_title = f"{tgt_name} ({target_id}) - Target Bioactivity Profile"

    # Fetch bioactivities for target (required for target profile)
    act_out = os.path.join(out_dir, "activities_raw.json")
    act_filters = [f"target_chembl_id={target_id}"]
    if args.activity_type and args.activity_type.strip():
      act_filters.append(f"standard_type={args.activity_type.strip()}")
    act_cmd = [
        sys.executable, api_script, "activity",
        "--filter", *act_filters,
        "--limit", str(args.limit),
        "--output", act_out,
    ]
    if not args.no_normalize:
      act_cmd.append("--normalize")
    code, out, err = run_api_cmd(act_cmd + mock_flag)
    if code != 0:
      fail_pipeline(f"fetching activities for target {target_id}", code, err, out)
    activity_data = _load_valid_json(act_out)
    if activity_data is None:
      fail_pipeline(f"parsing activities for target {target_id}", 1, "Invalid or error JSON response")
    produced_act_file = act_out

  # Step 4: Handle SMILES Similarity Workflow
  elif args.smiles:
    query_smiles = args.smiles.strip()
    query_mode = "smiles"
    query_type_label = "Similarity Search"
    query_value = query_smiles
    dashboard_title = f"Chemical Similarity Search: {query_smiles[:30]}..." if len(query_smiles) > 30 else f"Chemical Similarity Search: {query_smiles}"

    sim_out = os.path.join(out_dir, "similarity_raw.json")
    code, out, err = run_api_cmd([
        sys.executable, api_script, "similarity",
        "--smiles", query_smiles,
        "--similarity", str(args.similarity),
        "--limit", str(args.limit),
        "--output", sim_out,
    ] + mock_flag)
    if code != 0:
      fail_pipeline("running SMILES similarity search", code, err, out)
    similarity_data = _load_valid_json(sim_out)
    if similarity_data is None:
      fail_pipeline("parsing SMILES similarity response", 1, "Invalid or error JSON response")
    produced_sim_file = sim_out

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
      code_img, _, _ = run_api_cmd([
          sys.executable, api_script, "image",
          "--id", ref_id,
          "--output", svg_file,
      ] + mock_flag)
      if code_img == 0 and os.path.isfile(svg_file):
        produced_svg = svg_file
      code_sdf, _, _ = run_api_cmd([
          sys.executable, api_script, "molecule",
          "--id", ref_id,
          "--dl_format", "sdf",
          "--output", sdf_file,
      ] + mock_flag)
      if code_sdf == 0 and os.path.isfile(sdf_file):
        produced_sdf = sdf_file
    else:
      compound_data = {
          "molecule_chembl_id": "QUERY",
          "pref_name": "Query SMILES",
          "max_phase": None,
          "molecule_structures": {"canonical_smiles": query_smiles},
          "molecule_properties": {},
      }

    mol_out = os.path.join(out_dir, "molecule_raw.json")
    with open(mol_out, "w", encoding="utf-8") as f:
      json.dump(compound_data, f, indent=2)
    produced_mol_file = mol_out

  # Step 5: Handle Free-Text Search Workflow
  elif args.search:
    search_q = args.search.strip()
    query_mode = "search"
    query_type_label = "Free-Text Search"
    query_value = search_q
    dashboard_title = f"ChEMBL Query: {search_q}"

    srch_out = os.path.join(out_dir, "search_raw.json")
    code, out, err = run_api_cmd([
        sys.executable, api_script, "molecule",
        "--search", search_q,
        "--limit", str(args.limit),
        "--output", srch_out,
    ] + mock_flag)
    if code != 0:
      fail_pipeline(f"searching molecules for {search_q!r}", code, err, out)
    raw_srch = _load_valid_json(srch_out)
    if raw_srch is None:
      fail_pipeline(f"parsing search response for {search_q!r}", 1, "Invalid or error JSON response")

    mols = raw_srch.get("molecules") or []
    if mols and isinstance(mols[0], dict):
      compound_data = mols[0]
      dashboard_title = f"{compound_data.get('pref_name') or 'Compound'} - Search Profile"
      mol_out = os.path.join(out_dir, "molecule_raw.json")
      with open(mol_out, "w", encoding="utf-8") as f:
        json.dump(compound_data, f, indent=2)
      produced_mol_file = mol_out

      hit_id = compound_data.get("molecule_chembl_id")
      if hit_id:
        code_img, _, _ = run_api_cmd([
            sys.executable, api_script, "image",
            "--id", str(hit_id),
            "--output", svg_file,
        ] + mock_flag)
        if code_img == 0 and os.path.isfile(svg_file):
          produced_svg = svg_file
        code_sdf, _, _ = run_api_cmd([
            sys.executable, api_script, "molecule",
            "--id", str(hit_id),
            "--dl_format", "sdf",
            "--output", sdf_file,
        ] + mock_flag)
        if code_sdf == 0 and os.path.isfile(sdf_file):
          produced_sdf = sdf_file

  # Step 6: Consolidate data into schema-conformant data.json
  sdf_text = ""
  if produced_sdf and os.path.isfile(produced_sdf):
    with open(produced_sdf, "r", encoding="utf-8", errors="replace") as f:
      sdf_text = f.read()
  svg_text = ""
  if produced_svg and os.path.isfile(produced_svg):
    with open(produced_svg, "r", encoding="utf-8", errors="replace") as f:
      svg_text = f.read()

  mechanisms = (
      (drug_data.get("mechanisms") if drug_data and drug_data.get("mechanisms") else None)
      or ((compound_data or {}).get("mechanisms") or [])
  )
  indications = (
      (drug_data.get("drug_indications") if drug_data and drug_data.get("drug_indications") else None)
      or ((compound_data or {}).get("indications") or [])
  )
  now_iso = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
  has_3d = bool(sdf_text and ("V2000" in sdf_text or "V3000" in sdf_text))

  consolidated = {
      "metadata": {
          "title": dashboard_title,
          "generated_at": now_iso,
          "chembl_release": "ChEMBL_34",
          "skill_version": "2.0.0",
          "disclaimer": _SCIENTIFIC_DISCLAIMER,
      },
      "query_context": {"type": query_type_label, "value": query_value},
      "query_type": query_mode,
      "title": dashboard_title,
      "molecule": compound_data,
      "structures": {
          "has_3d": has_3d,
          "sdf": sdf_text,
          "svg": svg_text,
      },
      "bioactivities": activity_data.get("activities", []) if activity_data else [],
      "mechanisms": mechanisms,
      "indications": indications,
      "similarities": similarity_data.get("molecules", []) if similarity_data else [],
      "attribution": _CITATION_SUMMARY,
      "disclaimer": _SCIENTIFIC_DISCLAIMER,
  }
  with open(data_file, "w", encoding="utf-8") as f:
    json.dump(consolidated, f, indent=2)

  # Step 7: Build Dashboard via generate_dashboard.py using ONLY artifacts from this run
  dash_cmd = [
      sys.executable, gen_script,
      "--title", dashboard_title,
      "--query_type", query_type_label,
      "--query_value", query_value,
      "--output", dashboard_file,
  ]
  if produced_mol_file:
    dash_cmd.extend(["--compound_json", produced_mol_file])
  if produced_sdf:
    dash_cmd.extend(["--sdf", produced_sdf])
  if produced_svg:
    dash_cmd.extend(["--image", produced_svg])
  if produced_act_file:
    dash_cmd.extend(["--activity_json", produced_act_file])
  if drug_data:
    drug_f = os.path.join(out_dir, "drug_summary.json")
    with open(drug_f, "w", encoding="utf-8") as f:
      json.dump(drug_data, f, indent=2)
    produced_drug_file = drug_f
    dash_cmd.extend(["--drug_json", produced_drug_file])
  if produced_sim_file:
    dash_cmd.extend(["--similarity_json", produced_sim_file])

  code, _, err = run_cmd(dash_cmd)
  if code != 0:
    print(f"Error compiling dashboard: {err}", file=sys.stderr)
    sys.exit(code)

  # If artifact_dir is specified, copy dashboard.html there (fail closed on copy error)
  art_dash: str | None = None
  if args.artifact_dir:
    art_dash = os.path.join(os.path.abspath(args.artifact_dir), "dashboard.html")
    if os.path.abspath(dashboard_file) != os.path.abspath(art_dash):
      shutil.copyfile(dashboard_file, art_dash)

  # Step 8: Print CLI Execution Summary
  print("================================================================================")
  print("ChEMBL Visualization Pipeline Completed Successfully")
  print("================================================================================")
  print(f"Title:        {dashboard_title}")
  if compound_data:
    p = compound_data.get("molecule_properties") or {}
    ro5_viol = p.get("num_ro5_violations")
    if ro5_viol is None:
      ro5_viol = p.get("ro5_violations")
    if ro5_viol is None:
      ro5_display = "N/A (Unknown)"
    else:
      try:
        ro5_int = int(float(ro5_viol))
        ro5_display = f"{ro5_int} violations ({'Compliant' if ro5_int == 0 else 'Non-compliant'})"
      except (ValueError, TypeError):
        ro5_display = f"{ro5_viol} (Unknown)"
    print(f"Compound:     {compound_data.get('pref_name') or 'N/A'} ({compound_data.get('molecule_chembl_id') or 'N/A'})")
    print(f"Formula:      {p.get('full_molformula') or 'N/A'} | MW: {p.get('full_mwt', 'N/A')} Da | AlogP: {p.get('alogp', 'N/A')}")
    print(f"Lipinski Ro5: {ro5_display}")
  if activity_data:
    acts = activity_data.get("activities") or []
    norm_note = "(normalization disabled)" if args.no_normalize else "normalized to standard nM"
    print(f"Bioactivity:  {len(acts)} records {norm_note}")
  if similarity_data:
    mols = similarity_data.get("molecules") or []
    print(f"Analogs:      {len(mols)} chemical analogs identified")

  def to_rel(p: str) -> str:
    try:
      abs_p = os.path.abspath(p)
      if os.path.commonpath([abs_p, ws_root]) == ws_root:
        rel = os.path.relpath(abs_p, ws_root)
        return f"./{rel}" if not rel.startswith((".", "/")) else rel
    except (ValueError, OSError):
      pass
    return p

  print("Artifacts:")
  print(f"  - Dashboard HTML:  {to_rel(dashboard_file)}")
  if art_dash:
    print(f"  - Artifact Copy:   {to_rel(art_dash)}")
  print(f"  - Consolidated:    {to_rel(data_file)}")
  if produced_sdf:
    print(f"  - 3D Conformer:    {to_rel(produced_sdf)}")
  if produced_svg:
    print(f"  - 2D Vector SVG:   {to_rel(produced_svg)}")
  print("--------------------------------------------------------------------------------")
  print(_CITATION_SUMMARY)
  print(_SCIENTIFIC_DISCLAIMER)
  print("================================================================================")


if __name__ == "__main__":
  main()
