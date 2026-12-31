"""Private copy of the production (25a7ca4) backend for staged TAD runs."""
from pathlib import Path


CODE_DIR = Path(__file__).resolve().parent / "python3_3dnetmod"


def staged_code_dir(configured):
    """Redirect the stock legacy path only, preserving explicit custom backends."""
    path = Path(configured)
    if path == Path("scripts/python3_3dnetmod") or path.resolve() == CODE_DIR.parent.parent / CODE_DIR.name:
        return str(CODE_DIR)
    return configured
