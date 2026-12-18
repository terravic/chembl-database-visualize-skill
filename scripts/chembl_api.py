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

"""ChEMBL REST API client CLI with offline mock engine.

CLI tool covering all ChEMBL web services API endpoints. Writes JSON or binary
output to a file specified by --output. Enforces 5.0 QPS rate limiting and
retries transient errors (HTTP 429, 503) with exponential backoff. Provides an
offline mock mode (--mock) using synthetic fixtures.
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import json
import os
import random
import sys
import time
from typing import Any
import urllib.error
import urllib.parse
import urllib.request

from _common import (
    CHEMBL_RELEASE,
    RateLimiter,
    SKILL_VERSION,
    UNIT_CONVERSION_TO_NM,
    configure_stdio,
    get_project_root,
    int_range,
    non_empty_str,
    normalize_value_to_nm,
    to_relative_path,
    write_bytes_file,
    write_json_file,
)

BASE_URL = "https://www.ebi.ac.uk/chembl/api/data"
_LICENSE_NOTICE = (
    "Data extracted from the EMBL-EBI ChEMBL Database (CC BY-SA 3.0 / 4.0)."
    " Review the licensing terms at https://www.ebi.ac.uk/chembl/"
)
_FILE_LICENSE_NOTICE = (
    "Data from the ChEMBL Database. Please review the licensing terms at"
    " https://www.ebi.ac.uk/chembl/"
)
_REQUEST_HEADERS = {
    "User-Agent": f"chembl-database-visualize/{SKILL_VERSION} (Automated Scientific Agent)",
    "Accept": "*/*",
    "Accept-Encoding": "gzip",
}
_RETRYABLE_STATUS_CODES = frozenset((429, 503))
_MAX_RETRIES = 3
_BASE_BACKOFF_S = 1.0
_REQUEST_TIMEOUT_S = 30

SEARCHABLE_ENDPOINTS = frozenset([
    "activity",
    "assay",
    "chembl_id_lookup",
    "document",
    "molecule",
    "protein_classification",
    "target",
])

ENDPOINT_MAP = {
    "activity": "activity",
    "activity_supp": "activity_supplementary_data_by_activity",
    "assay": "assay",
    "assay_class": "assay_class",
    "atc_class": "atc_class",
    "binding_site": "binding_site",
    "biotherapeutic": "biotherapeutic",
    "cell_line": "cell_line",
    "chembl_id_lookup": "chembl_id_lookup",
    "chembl_release": "chembl_release",
    "compound_record": "compound_record",
    "compound_structural_alert": "compound_structural_alert",
    "document": "document",
    "document_similarity": "document_similarity",
    "drug": "drug",
    "drug_indication": "drug_indication",
    "drug_warning": "drug_warning",
    "go_slim": "go_slim",
    "mechanism": "mechanism",
    "metabolism": "metabolism",
    "molecule": "molecule",
    "molecule_form": "molecule_form",
    "organism": "organism",
    "protein_classification": "protein_classification",
    "source": "source",
    "target": "target",
    "target_component": "target_component",
    "target_relation": "target_relation",
    "tissue": "tissue",
    "xref_source": "xref_source",
}

class StandardHttpClient:
  """Built-in polite HTTP client using standard library urllib."""

  def __init__(self, base_url: str, qps: float = 5.0):
    self.base_url = base_url.rstrip("/")
    self.min_interval = 1.0 / qps if qps > 0 else 0.0
    self._limiter = RateLimiter(self.min_interval)

  def _send_request(self, url: str) -> bytes:
    req = urllib.request.Request(url, headers=_REQUEST_HEADERS)
    with urllib.request.urlopen(req, timeout=_REQUEST_TIMEOUT_S) as resp:
      data = resp.read()
      encodings = {
          tok.strip().lower()
          for tok in (resp.headers.get("Content-Encoding") or "").split(",")
          if tok.strip()
      }
      if "gzip" in encodings and data:
        return gzip.decompress(data)
      return data

  def fetch_json(self, url: str) -> dict[str, Any]:
    return json.loads(self.fetch_bytes(url).decode("utf-8-sig"))

  def fetch_bytes(self, url: str) -> bytes:
    for attempt in range(_MAX_RETRIES + 1):
      self._limiter.wait()
      try:
        return self._send_request(url)
      except urllib.error.HTTPError as e:
        with contextlib.closing(e):
          if e.code in _RETRYABLE_STATUS_CODES and attempt < _MAX_RETRIES:
            time.sleep(_BASE_BACKOFF_S * (2**attempt) + random.uniform(0.1, 0.5))
            continue
          body = e.read(1024) if hasattr(e, "read") else b""
          raise RuntimeError(
              f"HTTP error {e.code}: {e.reason} ({body.decode('utf-8', errors='replace')[:200]})"
          ) from e
      except (urllib.error.URLError, TimeoutError, OSError) as e:
        if attempt < _MAX_RETRIES:
          time.sleep(_BASE_BACKOFF_S * (2**attempt))
          continue
        raise RuntimeError(f"Network error: {e}") from e
    raise RuntimeError(f"Max retries exceeded for {url}")


_CLIENT: Any = None


def _get_client() -> Any:
  """Lazily construct HTTP client; prefer polite_http when installed, else stdlib urllib."""
  global _CLIENT
  if _CLIENT is None:
    try:
      from polite_http import http_client
      _CLIENT = http_client.HttpClient(BASE_URL, qps=5.0)
    except Exception:
      _CLIENT = StandardHttpClient(BASE_URL, qps=5.0)
  return _CLIENT


def _load_sample_fixture(filename: str) -> Any:
  """Load a synthetic fixture file from sample_data/ or assets/."""
  root = get_project_root()
  candidates = (
      os.path.join(root, "sample_data", filename),
      os.path.join(root, "assets", filename),
  )
  for path in candidates:
    try:
      if filename.endswith(".json"):
        with open(path, "r", encoding="utf-8-sig") as f:
          return json.load(f)
      with open(path, "rb") as f:
        return f.read()
    except FileNotFoundError:
      continue
  return None


def _fail_error(result: dict[str, Any]) -> None:
  """Emit structured JSON error to stderr and exit non-zero."""
  print(json.dumps(result, indent=2), file=sys.stderr)
  sys.exit(1)


def _append_query_params(url: str, params: list[tuple[str, Any]]) -> str:
  """Append URL-encoded query parameters when non-empty."""
  return f"{url}?{urllib.parse.urlencode(params)}" if params else url


def _write_json(data: Any, output_path: str) -> None:
  """Write a Python object as indented JSON to output_path and emit status JSON."""
  if not output_path or not output_path.strip():
    raise ValueError("--output path must be non-empty")

  payload = {**data, "_license_notice": _FILE_LICENSE_NOTICE} if isinstance(data, dict) else data
  write_json_file(output_path, payload, trailing_newline=True)

  print(
      json.dumps(
          {
              "status": "success",
              "output_file": to_relative_path(output_path),
              "size_bytes": os.path.getsize(output_path),
              "license_notice": _LICENSE_NOTICE,
          },
          indent=2,
      )
  )


def _emit_json_result(result: Any, output_path: str) -> None:
  """Fail closed on JSON error payload, else write output JSON."""
  if isinstance(result, dict) and result.get("status") == "error":
    _fail_error(result)
  _write_json(result, output_path)


def _write_binary_file(output_path: str, content: bytes, message: str) -> dict[str, Any]:
  """Atomically write binary bytes to output_path and return status payload."""
  if not output_path or not output_path.strip():
    raise ValueError("--output path must be non-empty")
  write_bytes_file(output_path, content)
  return {
      "status": "success",
      "message": message,
      "size_bytes": len(content),
      "license_notice": _LICENSE_NOTICE,
  }


def _normalize_activity_records(data: dict[str, Any]) -> dict[str, Any]:
  """Normalize molar concentration activity values to nM (case-sensitive)."""
  if not isinstance(data, dict):
    return data
  activities = data.get("activities")
  if not isinstance(activities, list):
    return data
  for act in activities:
    if isinstance(act, dict):
      act["normalized_value_nM"] = normalize_value_to_nm(
          act.get("standard_value"), act.get("standard_units")
      )
  return data


def _make_request(url: str) -> dict[str, Any]:
  """Send HTTP GET request to url and return parsed JSON object."""
  try:
    client = _get_client()
    if hasattr(client, "fetch_json"):
      parsed = client.fetch_json(url)
    else:
      content = client.fetch_bytes(url)
      parsed = json.loads(content.decode("utf-8-sig"))
    if not isinstance(parsed, dict):
      return {
          "status": "error",
          "message": f"Expected JSON object from API, got {type(parsed).__name__}",
      }
    return parsed
  except Exception as e:
    return {
        "status": "error",
        "message": f"Request failed: {e}",
    }


def _download_binary(url: str, output_path: str) -> dict[str, Any]:
  """Download binary content from url and save to output_path."""
  try:
    content = _get_client().fetch_bytes(url)
    return _write_binary_file(
        output_path, content, f"Saved to {to_relative_path(output_path)}"
    )
  except Exception as e:
    return {"status": "error", "message": f"Download failed: {e}"}


def _build_url(
    endpoint: str,
    item_id: str | None = None,
    item_ids: list[str] | None = None,
    search_query: str | None = None,
    limit: int | None = None,
    offset: int | None = None,
    filters: list[str] | None = None,
) -> str:
  """Construct a ChEMBL API URL based on arguments."""
  api_name = ENDPOINT_MAP.get(endpoint, endpoint)
  params: list[tuple[str, Any]] = []

  selectors = sum(x is not None for x in (item_id, item_ids, search_query))
  if selectors > 1:
    raise ValueError("--id, --ids, and --search are mutually exclusive")

  if item_id is not None:
    clean_id = item_id.strip()
    if not clean_id:
      raise ValueError("--id must be a non-empty string")
    encoded_id = urllib.parse.quote(clean_id, safe="")
    url = f"{BASE_URL}/{api_name}/{encoded_id}.json"
  elif item_ids is not None:
    clean_ids = [i.strip() for i in item_ids if i.strip()]
    if not clean_ids:
      raise ValueError("--ids must contain at least one non-empty ID")
    ids_str = ";".join(urllib.parse.quote(i, safe="") for i in clean_ids)
    url = f"{BASE_URL}/{api_name}/set/{ids_str}.json"
  elif search_query is not None:
    clean_query = search_query.strip()
    if not clean_query:
      raise ValueError("--search must be a non-empty string")
    if api_name not in SEARCHABLE_ENDPOINTS:
      raise ValueError(f"Endpoint '{endpoint}' does not support --search")
    url = f"{BASE_URL}/{api_name}/search.json"
    params.append(("q", clean_query))
  else:
    url = f"{BASE_URL}/{api_name}.json"

  if limit is not None:
    if limit < 1:
      raise ValueError(f"--limit must be >= 1, got {limit}")
    params.append(("limit", limit))
  if offset is not None:
    if offset < 0:
      raise ValueError(f"--offset must be >= 0, got {offset}")
    params.append(("offset", offset))
  if filters:
    for raw_filter in filters:
      key, sep, val = raw_filter.partition("=")
      key = key.strip()
      if not sep or not key:
        raise ValueError(f"Invalid --filter '{raw_filter}': expected KEY=VALUE")
      params.append((key, val))

  return _append_query_params(url, params)


def cmd_status(args: argparse.Namespace) -> None:
  """Check ChEMBL API status."""
  if args.mock:
    result = {
        "status": "UP",
        "chembl_release": CHEMBL_RELEASE,
        "mock": True,
    }
  else:
    result = _make_request(f"{BASE_URL}/status.json")
  _emit_json_result(result, args.output)


def cmd_generic(args: argparse.Namespace) -> None:
  """Handle generic queries for standard ChEMBL endpoints."""
  cmd = args.command
  ids_list = args.ids.split(";") if args.ids is not None else None
  try:
    url = _build_url(
        endpoint=cmd,
        item_id=args.id,
        item_ids=ids_list,
        search_query=args.search,
        limit=args.limit,
        offset=args.offset,
        filters=args.filter,
    )
  except ValueError as e:
    _fail_error({"status": "error", "message": str(e)})

  if args.mock:
    result = _handle_generic_mock(args)
  else:
    result = _make_request(url)

  if isinstance(result, dict) and result.get("status") == "error":
    _fail_error(result)

  if cmd == "activity" and args.normalize:
    result = _normalize_activity_records(result)

  _write_json(result, args.output)


def _mock_molecule(args: argparse.Namespace, cid: str) -> dict[str, Any]:
  """Synthesize or load mock response for the molecule endpoint."""
  if args.search:
    clean_search = args.search.strip()
    q_lower = clean_search.lower()
    mol = None
    if "aspirin" in q_lower or "chembl25" in q_lower:
      mol = _load_sample_fixture("chembl25_aspirin.json")
    if not mol:
      mol = {
          "molecule_chembl_id": "CHEMBL_SEARCH_1",
          "pref_name": clean_search.upper(),
          "max_phase": 2,
          "molecule_structures": {
              "canonical_smiles": "c1ccccc1",
              "standard_inchi_key": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
          },
          "molecule_properties": {
              "full_mwt": 78.11,
              "full_molformula": "C6H6",
              "alogp": 1.69,
              "hbd": 0,
              "hba": 0,
              "psa": 0.0,
              "rtb": 0,
              "num_ro5_violations": 0,
          },
      }
    return {
        "molecules": [mol],
        "page_meta": {
            "limit": args.limit if args.limit is not None else 5,
            "offset": args.offset if args.offset is not None else 0,
            "total_count": 1,
        },
    }

  if cid == "CHEMBL25" or not cid:
    fixture = _load_sample_fixture("chembl25_aspirin.json")
    if fixture:
      return fixture

  return {
      "molecule_chembl_id": cid or "CHEMBL_MOCK_1",
      "pref_name": f"SYNTHETIC COMPOUND {cid}",
      "max_phase": 2,
      "molecule_structures": {
          "canonical_smiles": "CC(=O)Oc1ccccc1C(=O)O",
          "standard_inchi_key": "MOCK-INCHIKEY-SYNTHETIC",
      },
      "molecule_properties": {
          "full_mwt": 320.4,
          "alogp": 2.5,
          "hbd": 2,
          "hba": 4,
          "psa": 65.0,
          "rtb": 3,
          "num_ro5_violations": 0,
      },
  }


def _handle_generic_mock(args: argparse.Namespace) -> dict[str, Any]:
  """Synthesize or load mock response for generic endpoints."""
  cmd = args.command
  cid = (args.id or "").strip().upper()

  if cmd == "molecule":
    return _mock_molecule(args, cid)

  if cmd == "activity":
    fixture = _load_sample_fixture("egfr_activities.json")
    if fixture:
      return fixture
    return {
        "activities": [
            {
                "activity_id": 99901,
                "assay_chembl_id": "CHEMBL_ASSAY_MOCK",
                "target_chembl_id": "CHEMBL203",
                "target_pref_name": "Epidermal growth factor receptor erbB1",
                "target_organism": "Homo sapiens",
                "standard_type": "IC50",
                "standard_value": 42.0,
                "standard_units": "nM",
                "standard_relation": "=",
            }
        ],
        "page_meta": {"limit": 10, "offset": 0, "total_count": 1},
    }

  if cmd == "target":
    return {
        "target_chembl_id": cid or "CHEMBL203",
        "pref_name": "Epidermal growth factor receptor erbB1",
        "target_type": "SINGLE PROTEIN",
        "organism": "Homo sapiens",
        "target_components": [
            {
                "accession": "P00533",
                "component_id": 1,
                "component_name": "Epidermal growth factor receptor",
            }
        ],
    }

  if cmd == "mechanism":
    return {
        "mechanisms": [
            {
                "mechanism_of_action": "Cyclooxygenase-1 inhibitor",
                "action_type": "INHIBITOR",
                "target_chembl_id": "CHEMBL221",
                "target_name": "Cyclooxygenase-1",
                "direct_interaction": True,
                "disease_efficacy": True,
            }
        ]
    }

  if cmd == "drug_indication":
    return {
        "drug_indications": [
            {
                "efo_term": "pain",
                "mesh_heading": "Pain",
                "max_phase_for_ind": 4,
            },
            {
                "efo_term": "fever",
                "mesh_heading": "Fever",
                "max_phase_for_ind": 4,
            },
        ]
    }

  # Generic fallback for other endpoints
  plural = f"{cmd}s"
  return {
      plural: [],
      "page_meta": {"limit": args.limit or 5, "offset": args.offset or 0, "total_count": 0},
  }


def _run_smiles_search(args: argparse.Namespace, endpoint_path: str) -> None:
  """Execute a SMILES-based search (similarity or substructure) and write output JSON."""
  if args.mock:
    result = _load_sample_fixture("similarity_aspirin.json") or {
        "molecules": [],
        "page_meta": {"total_count": 0},
    }
  else:
    params: list[tuple[str, Any]] = []
    if args.limit is not None:
      params.append(("limit", args.limit))
    if args.offset is not None:
      params.append(("offset", args.offset))
    url = _append_query_params(f"{BASE_URL}/{endpoint_path}", params)
    result = _make_request(url)
  _emit_json_result(result, args.output)


def cmd_similarity(args: argparse.Namespace) -> None:
  """Run server-side similarity search by SMILES."""
  smiles_encoded = urllib.parse.quote(args.smiles.strip(), safe="")
  _run_smiles_search(args, f"similarity/{smiles_encoded}/{args.similarity}.json")


def cmd_substructure(args: argparse.Namespace) -> None:
  """Run server-side substructure search by SMILES."""
  smiles_encoded = urllib.parse.quote(args.smiles.strip(), safe="")
  _run_smiles_search(args, f"substructure/{smiles_encoded}.json")


def _emit_binary_result(result: dict[str, Any]) -> None:
  """Fail closed on binary download error, else emit JSON summary."""
  if result.get("status") == "error":
    _fail_error(result)
  print(json.dumps(result, indent=2))


def cmd_image(args: argparse.Namespace) -> None:
  """Download compound 2D structure image."""
  clean_id = args.id.strip()
  if args.mock:
    fixture_bytes = _load_sample_fixture("chembl25_aspirin.svg") if clean_id.upper() == "CHEMBL25" else None
    if not fixture_bytes:
      fixture_bytes = (
          _load_sample_fixture("structure_fallback.svg")
          or b"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 100 100'><text y='50'>Structure</text></svg>"
      )
    try:
      result = _write_binary_file(
          args.output,
          fixture_bytes,
          f"Saved mock image to {to_relative_path(args.output)}",
      )
    except (OSError, ValueError) as e:
      result = {"status": "error", "message": f"Download failed: {e}"}
  else:
    encoded_id = urllib.parse.quote(clean_id, safe="")
    params: list[tuple[str, Any]] = []
    if args.dimensions is not None:
      params.append(("dimensions", args.dimensions))
    if args.engine:
      params.append(("engine", args.engine.strip()))
    if args.img_format:
      params.append(("format", args.img_format))
    url = _append_query_params(f"{BASE_URL}/image/{encoded_id}", params)
    result = _download_binary(url, args.output)

  _emit_binary_result(result)


def cmd_molecule_download(args: argparse.Namespace) -> None:
  """Download molecule structure file in SDF or MOL format."""
  fmt = args.dl_format
  chembl_id = (args.id or "").strip()
  if not chembl_id:
    _fail_error({"status": "error", "message": "--id is required for --dl_format"})

  if args.mock:
    fixture_bytes = _load_sample_fixture("chembl25_aspirin.sdf") if chembl_id.upper() == "CHEMBL25" else None
    if not fixture_bytes:
      fixture_bytes = f"{chembl_id}\nMock 3D\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n".encode("utf-8")
    try:
      result = _write_binary_file(
          args.output,
          fixture_bytes,
          f"Saved mock {fmt.upper()} to {to_relative_path(args.output)}",
      )
    except (OSError, ValueError) as e:
      result = {"status": "error", "message": f"Download failed: {e}"}
  else:
    encoded_id = urllib.parse.quote(chembl_id, safe="")
    url = f"{BASE_URL}/molecule/{encoded_id}.{fmt}"
    result = _download_binary(url, args.output)

  _emit_binary_result(result)


def _add_pagination_args(parser: argparse.ArgumentParser) -> None:
  """Add --limit and --offset arguments to a subparser."""
  parser.add_argument(
      "--limit",
      type=int_range(1),
      default=5,
      help="Max results to return (default: 5, >= 1)",
  )
  parser.add_argument(
      "--offset",
      type=int_range(0),
      default=None,
      help="Pagination offset (>= 0)",
  )


def _add_output_mock_args(
    parser: argparse.ArgumentParser,
    output_help: str = "Output JSON file path (required)",
) -> None:
  """Add --output and --mock arguments to a subparser."""
  parser.add_argument(
      "--output",
      type=non_empty_str,
      required=True,
      help=output_help,
  )
  parser.add_argument(
      "--mock",
      action="store_true",
      help="Enable offline synthetic mock execution",
  )


def _add_common_args(parser: argparse.ArgumentParser) -> None:
  """Add shared arguments to a subparser."""
  query_group = parser.add_mutually_exclusive_group()
  query_group.add_argument("--id", type=non_empty_str, help="Single ChEMBL ID or numeric ID")
  query_group.add_argument(
      "--ids",
      type=non_empty_str,
      help="Semicolon-separated list of IDs for batch fetch",
  )
  query_group.add_argument(
      "--search",
      type=non_empty_str,
      help="Free-text search query (only for searchable endpoints)",
  )
  _add_pagination_args(parser)
  parser.add_argument(
      "--filter",
      type=str,
      nargs="+",
      action="extend",
      default=None,
      help="Filter as KEY=VALUE pairs",
  )
  _add_output_mock_args(parser)


def build_parser() -> argparse.ArgumentParser:
  """Build the top-level argparse parser with all subcommands."""
  parser = argparse.ArgumentParser(
      description=(
          "ChEMBL REST API client with offline mock mode. Query bioactive"
          " molecules, targets, activities, and more. All output is written to"
          " --output file."
      )
  )
  subparsers = parser.add_subparsers(
      dest="command", help="API endpoint to query"
  )

  for cmd_name in sorted(ENDPOINT_MAP.keys()):
    api_name = ENDPOINT_MAP[cmd_name]
    searchable = " (searchable)" if api_name in SEARCHABLE_ENDPOINTS else ""
    sp = subparsers.add_parser(
        cmd_name, help=f"Query {api_name} endpoint{searchable}"
    )
    _add_common_args(sp)
    if cmd_name == "activity":
      sp.add_argument(
          "--normalize",
          action="store_true",
          help="Normalize bioactivity values to nM",
      )
    if cmd_name == "molecule":
      sp.add_argument(
          "--dl_format",
          type=str,
          choices=["sdf", "mol"],
          help="Download molecule structure file (SDF or MOL)",
      )
    sp.set_defaults(func=cmd_generic)

  sp_status = subparsers.add_parser("status", help="Check ChEMBL API status")
  _add_output_mock_args(sp_status)
  sp_status.set_defaults(func=cmd_status)

  sp_sim = subparsers.add_parser(
      "similarity", help="Server-side similarity search by SMILES"
  )
  sp_sim.add_argument("--smiles", type=non_empty_str, required=True, help="SMILES string")
  sp_sim.add_argument(
      "--similarity",
      type=int_range(0, 100),
      required=True,
      help="Similarity threshold (0-100)",
  )
  _add_pagination_args(sp_sim)
  _add_output_mock_args(sp_sim)
  sp_sim.set_defaults(func=cmd_similarity)

  sp_sub = subparsers.add_parser(
      "substructure", help="Server-side substructure search by SMILES"
  )
  sp_sub.add_argument("--smiles", type=non_empty_str, required=True, help="SMILES string")
  _add_pagination_args(sp_sub)
  _add_output_mock_args(sp_sub)
  sp_sub.set_defaults(func=cmd_substructure)

  sp_img = subparsers.add_parser(
      "image", help="Download compound image (SVG by default)"
  )
  sp_img.add_argument(
      "--id",
      type=non_empty_str,
      required=True,
      help="ChEMBL ID or InChI Key",
  )
  sp_img.add_argument(
      "--dimensions",
      type=int_range(1, 500),
      help="Image size in pixels (1-500, default 500)",
  )
  sp_img.add_argument(
      "--engine",
      type=non_empty_str,
      default=None,
      help="Rendering engine (default: rdkit)",
  )
  sp_img.add_argument(
      "--img_format",
      type=str,
      choices=["svg", "png"],
      default=None,
      help="Image format: svg (default) or png",
  )
  _add_output_mock_args(sp_img, output_help="Output file path")
  sp_img.set_defaults(func=cmd_image)

  return parser


def main() -> None:
  configure_stdio()
  main_parser = build_parser()
  main_args = main_parser.parse_args()

  if not main_args.command:
    main_parser.print_help()
    sys.exit(1)

  if getattr(main_args, "dl_format", None):
    cmd_molecule_download(main_args)
  else:
    main_args.func(main_args)


if __name__ == "__main__":
  main()
