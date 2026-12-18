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

"""Shared zero-side-effect utilities for ChEMBL skill scripts."""

from __future__ import annotations

import argparse
from collections.abc import Callable
import datetime
import json
import math
import os
import sys
import tempfile
import time
from typing import Any

CHEMBL_RELEASE = "ChEMBL_34"
SKILL_VERSION = "2.0.0"

# Semantic 5-color data visualization palette (shared across Python renderers)
COLOR_TEAL = "#0D9488"
COLOR_AMBER = "#D97706"
COLOR_INDIGO = "#4F46E5"
COLOR_EMERALD = "#059669"
COLOR_ROSE = "#E11D48"

UNIT_CONVERSION_TO_NM: dict[str, float] = {
    "nM": 1.0,
    "uM": 1e3,
    "\u00b5M": 1e3,  # micro sign
    "\u03bcM": 1e3,  # Greek small letter mu
    "mM": 1e6,
    "M": 1e9,
    "pM": 1e-3,
    "fM": 1e-6,
}


class RateLimiter:
  """Enforce a minimum monotonic interval between consecutive operations."""

  def __init__(
      self,
      min_interval: float,
      sleep_fn: Callable[[float], None] = time.sleep,
  ) -> None:
    self._min_interval = min_interval
    self._sleep_fn = sleep_fn
    self._last_call: float | None = None

  def wait(self) -> None:
    if self._min_interval <= 0.0:
      return
    if self._last_call is not None:
      remaining = self._min_interval - (time.monotonic() - self._last_call)
      if remaining > 0.0:
        self._sleep_fn(remaining)
    self._last_call = time.monotonic()


def configure_stdio() -> None:
  """Prevent UnicodeEncodeError on non-UTF-8 consoles (e.g. Windows cp1252)."""
  for stream in (sys.stdout, sys.stderr):
    if hasattr(stream, "reconfigure"):
      try:
        stream.reconfigure(errors="replace")
      except Exception:
        pass


def int_range(min_val: int, max_val: int | None = None):
  """Create an argparse type validator enforcing inclusive integer bounds."""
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


def non_empty_str(raw: str) -> str:
  """Argparse validator rejecting empty or whitespace-only strings."""
  if not raw or not raw.strip():
    raise argparse.ArgumentTypeError("value must be a non-empty string")
  return raw


def get_project_root() -> str:
  """Resolve project root directory (parent of scripts/)."""
  return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def to_relative_path(path: str, root: str | None = None) -> str:
  """Convert path inside root to a relative path; reject sibling prefixes."""
  try:
    abs_root = os.path.abspath(root if root is not None else get_project_root())
    abs_p = os.path.abspath(path)
    if os.path.commonpath([abs_p, abs_root]) == abs_root:
      rel = os.path.relpath(abs_p, abs_root)
      return f"./{rel}" if not rel.startswith((".", "/")) else rel
  except (ValueError, OSError):
    pass
  return path


def parse_finite_float(val: Any) -> float | None:
  """Parse a finite float, rejecting booleans, None, NaN, and Inf."""
  if val is None or isinstance(val, bool):
    return None
  try:
    f = float(val)
    return f if math.isfinite(f) else None
  except (ValueError, TypeError):
    return None


def safe_float(val: Any, default: float = 0.0) -> float:
  """Parse a finite float or return default."""
  parsed = parse_finite_float(val)
  return parsed if parsed is not None else default


def safe_int(val: Any, default: int = 0) -> int:
  """Parse a finite number rounded to int, or return default."""
  parsed = parse_finite_float(val)
  return int(round(parsed)) if parsed is not None else default


def load_json_object_cli(
    parser: argparse.ArgumentParser,
    path: str | None,
    flag: str,
) -> dict[str, Any] | None:
  """Load a JSON object file for a CLI flag, failing closed via parser.error."""
  if path is None:
    return None
  if not path.strip():
    parser.error(f"{flag} file not found: {path!r}")
  try:
    with open(path, "r", encoding="utf-8-sig") as f:
      obj = json.load(f)
  except OSError as e:
    parser.error(f"{flag} could not be read ({e.strerror or e}): {path!r}")
  except (json.JSONDecodeError, UnicodeDecodeError) as e:
    parser.error(f"{flag} is not valid UTF-8 JSON: {e}")
  if not isinstance(obj, dict):
    parser.error(f"{flag} must contain a JSON object, got {type(obj).__name__}")
  return obj


def load_text_file_cli(
    parser: argparse.ArgumentParser,
    path: str | None,
    flag: str,
) -> str | None:
  """Load a UTF-8 text file for a CLI flag, failing closed via parser.error."""
  if path is None:
    return None
  if not path.strip():
    parser.error(f"{flag} file not found: {path!r}")
  try:
    with open(path, "r", encoding="utf-8-sig", errors="replace") as f:
      return f.read()
  except OSError as e:
    parser.error(f"{flag} could not be read ({e.strerror or e}): {path!r}")


def normalize_value_to_nm(raw_val: Any, raw_units: Any) -> float | None:
  """Convert a finite molar concentration value to nM (case-sensitive units)."""
  if not isinstance(raw_units, str):
    return None
  factor = UNIT_CONVERSION_TO_NM.get(raw_units.strip())
  if factor is None:
    return None
  val_float = parse_finite_float(raw_val)
  if val_float is None:
    return None
  norm_nm = val_float * factor
  return round(norm_nm, 4) if math.isfinite(norm_nm) else None


def parse_clinical_phase(raw_phase: Any) -> int:
  """Parse ChEMBL max_phase (e.g. 4 or '4.0') into an integer stage index."""
  parsed = parse_finite_float(raw_phase)
  return int(parsed) if parsed is not None else 0


def format_phase_label(raw_phase: Any, default: str = "Preclinical") -> str:
  """Format ChEMBL phase value (numeric or string like '4.0') for display."""
  if raw_phase is None:
    return default
  if isinstance(raw_phase, str) and not raw_phase.strip():
    return default
  phase_f = parse_finite_float(raw_phase)
  if phase_f is not None:
    phase_num = int(phase_f) if phase_f.is_integer() else phase_f
    return f"Phase {phase_num}"
  # Reject bool/NaN/Inf (which failed parse_finite_float above) back to default.
  return default if isinstance(raw_phase, (bool, int, float)) else f"Phase {str(raw_phase).strip()}"


def sanitize_json_payload(obj: Any) -> Any:
  """Replace non-finite floats (NaN/Inf) with None for strict RFC 8259 JSON."""
  if isinstance(obj, float):
    return obj if math.isfinite(obj) else None
  if isinstance(obj, dict):
    return {k: sanitize_json_payload(v) for k, v in obj.items()}
  if isinstance(obj, (list, tuple)):
    return [sanitize_json_payload(v) for v in obj]
  return obj


def write_bytes_file(path: str, content: bytes) -> None:
  """Atomically write bytes to path via a same-directory temp file (Windows-safe)."""
  abs_path = os.path.abspath(path)
  out_dir = os.path.dirname(abs_path)
  if out_dir:
    os.makedirs(out_dir, exist_ok=True)
  fd, tmp_path = tempfile.mkstemp(dir=out_dir or ".", prefix=".tmp_", suffix=".part")
  try:
    with os.fdopen(fd, "wb") as f:
      f.write(content)
    os.replace(tmp_path, abs_path)
  except BaseException:
    try:
      os.unlink(tmp_path)
    except OSError:
      pass
    raise


def write_text_file(path: str, content: str) -> None:
  """Atomically write UTF-8 text to path, creating parent directories if needed."""
  write_bytes_file(path, content.encode("utf-8"))


def write_json_file(path: str, payload: Any, *, trailing_newline: bool = False) -> None:
  """Atomically write strict indented UTF-8 JSON to path."""
  serialized = json.dumps(sanitize_json_payload(payload), indent=2, allow_nan=False)
  if trailing_newline:
    serialized += "\n"
  write_text_file(path, serialized)


def render_zoom_controls(target: str) -> str:
  """Render standard Zoom In / Zoom Out / Reset View button controls for an SVG viewport."""
  return (
      f'<button type="button" id="{target}-zoom-in" onclick="zoomView(\'{target}\', 1.25)" class="btn-control" title="Zoom In">Zoom In</button>\n'
      f'            <button type="button" id="{target}-zoom-out" onclick="zoomView(\'{target}\', 0.8)" class="btn-control" title="Zoom Out">Zoom Out</button>\n'
      f'            <button type="button" id="{target}-reset" onclick="resetView(\'{target}\')" class="btn-control" title="Reset View">Reset View</button>'
  )


def has_3d_sdf(sdf_content: str | None) -> bool:
  """Return True when sdf_content contains a V2000 or V3000 molblock."""
  return bool(sdf_content and ("V2000" in sdf_content or "V3000" in sdf_content))


def _as_dict_list(value: Any) -> list[dict[str, Any]]:
  """Return dict elements from a list/tuple, or an empty list for non-list inputs."""
  if not isinstance(value, (list, tuple)):
    return []
  return [item for item in value if isinstance(item, dict)]


def resolve_clinical_data(
    compound_data: dict[str, Any] | None,
    drug_data: dict[str, Any] | None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
  """Resolve mechanisms and indications from drug_data with compound_data fallback."""
  drug = drug_data if isinstance(drug_data, dict) else {}
  mol = compound_data if isinstance(compound_data, dict) else {}
  mechanisms = _as_dict_list(drug.get("mechanisms")) or _as_dict_list(mol.get("mechanisms"))
  indications = (
      _as_dict_list(drug.get("drug_indications"))
      or _as_dict_list(drug.get("indications"))
      or _as_dict_list(mol.get("indications"))
  )
  return mechanisms, indications


def utc_now_iso() -> str:
  """Return current UTC timestamp in ISO-8601 format."""
  return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def build_dashboard_payload(
    *,
    title: str,
    disclaimer: str,
    query_context: dict[str, Any] | None,
    compound_data: dict[str, Any] | None,
    sdf_content: str | None,
    svg_content: str | None,
    activity_data: dict[str, Any] | None,
    drug_data: dict[str, Any] | None,
    similarity_data: dict[str, Any] | None,
) -> dict[str, Any]:
  """Build the consolidated dashboard schema payload shared by data.json and #dashboard-data."""
  mechanisms, indications = resolve_clinical_data(compound_data, drug_data)
  bioactivities = (
      _as_dict_list(activity_data.get("activities"))
      if isinstance(activity_data, dict)
      else []
  )
  similarities = (
      _as_dict_list(similarity_data.get("molecules"))
      if isinstance(similarity_data, dict)
      else []
  )
  return {
      "metadata": {
          "title": title,
          "generated_at": utc_now_iso(),
          "chembl_release": CHEMBL_RELEASE,
          "skill_version": SKILL_VERSION,
          "disclaimer": disclaimer,
      },
      "query_context": query_context if isinstance(query_context, dict) else {},
      "molecule": compound_data if isinstance(compound_data, dict) else None,
      "structures": {
          "has_3d": has_3d_sdf(sdf_content),
          "sdf": sdf_content or "",
          "svg": svg_content or "",
      },
      "bioactivities": bioactivities,
      "mechanisms": mechanisms,
      "indications": indications,
      "similarities": similarities,
  }
