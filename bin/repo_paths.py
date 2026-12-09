"""Path defaults for this repo.

Values come from config/paths.env; an environment variable with the same name overrides the file.
REPO_ROOT is the repository root, found from this file's real location (this file lives in bin/).
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
_CONFIG = REPO_ROOT / "config" / "paths.env"


def _read_config():
    vals = {}
    for line in _CONFIG.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        vals[key.strip()] = value.strip()
    return vals


_FILE_VALUES = _read_config()


def get(key):
    """Return the path for key: environment variable first, then config/paths.env."""
    value = os.environ.get(key) or _FILE_VALUES.get(key)
    if value is None:
        raise KeyError(f"{key} is not set in the environment or in {_CONFIG}")
    return value
