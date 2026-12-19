import os
from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def fixture_dir():
    value = os.environ.get("TRANSIENTX_FIXTURE_DIR")
    if not value:
        pytest.skip("TRANSIENTX_FIXTURE_DIR is not set")
    path = Path(value)
    if not path.is_dir():
        pytest.skip(f"TRANSIENTX_FIXTURE_DIR does not exist: {path}")
    return path


@pytest.fixture(scope="session")
def transientx_fil():
    value = os.environ.get("TRANSIENTX_FIL")
    repository = Path(__file__).resolve().parents[2]
    path = Path(value) if value else repository / "src" / "singlepulse" / "transientx_fil"
    if not path.is_file():
        pytest.skip(f"TransientX binary not found: {path}")
    if not os.environ.get("YMW16_DIR"):
        pytest.skip("YMW16_DIR is not set")
    return path
