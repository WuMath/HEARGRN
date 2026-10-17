"""Portable data locations. Set environment variables before starting Python."""
import os
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[3]
DATA_ROOT = Path(os.environ.get("HEARGRN_DATA_ROOT", str(REPOSITORY / "data"))).expanduser().resolve()
CELLLINE_ROOT = Path(os.environ.get("HEARGRN_CELLLINE_ROOT", str(DATA_ROOT / "scenicplus_cell_lines"))).expanduser().resolve()

def data_path(relative=""):
    return DATA_ROOT / relative

def cellline_path(relative=""):
    return CELLLINE_ROOT / relative
