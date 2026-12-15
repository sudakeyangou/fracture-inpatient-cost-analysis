"""Filesystem locations passed to the study scripts by the runner."""

import os
from pathlib import Path


REPOSITORY = Path(__file__).resolve().parents[1]
DATA = Path(os.environ.get("FRACTURE_DATA_DIR", "data"))
RUN = Path(os.environ.get("FRACTURE_RUN_DIR", "run"))
INTER = RUN / "intermediate"
RESULTS = RUN / "results"
MODELS = INTER / "adjusted_models"
METHODS = REPOSITORY / "docs" / "methods.md"
SOURCE_FILES = ("20-21.xls", "22-23.xls", "24-25.10.xls")
