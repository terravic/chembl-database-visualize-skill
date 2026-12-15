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
import datetime
import json
import math
import os
import sys
from typing import Any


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
    with open(path, "r", encoding="utf-8") as f:
      obj = json.load(f)
  except OSError:
    parser.error(f"{flag} file not found: {path!r}")
  except json.JSONDecodeError as e:
    parser.error(f"{flag} is not valid JSON: {e}")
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
    with open(path, "r", encoding="utf-8", errors="replace") as f:
      return f.read()
  except OSError:
    parser.error(f"{flag} file not found: {path!r}")


def write_text_file(path: str, content: str) -> None:
  """Write UTF-8 text to path, creating parent directories if needed."""
  out_dir = os.path.dirname(path)
  if out_dir:
    os.makedirs(out_dir, exist_ok=True)
  with open(path, "w", encoding="utf-8") as f:
    f.write(content)


def has_3d_sdf(sdf_content: str | None) -> bool:
  """Return True when sdf_content contains a V2000 or V3000 molblock."""
  return bool(sdf_content and ("V2000" in sdf_content or "V3000" in sdf_content))


def resolve_clinical_data(
    compound_data: dict[str, Any] | None,
    drug_data: dict[str, Any] | None,
) -> tuple[list[Any], list[Any]]:
  """Resolve mechanisms and indications from drug_data with compound_data fallback."""
  drug = drug_data or {}
  mol = compound_data or {}
  mechanisms = drug.get("mechanisms") or mol.get("mechanisms") or []
  indications = (
      drug.get("drug_indications")
      or drug.get("indications")
      or mol.get("indications")
      or []
  )
  return mechanisms, indications


def utc_now_iso() -> str:
  """Return current UTC timestamp in ISO-8601 format."""
  return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
