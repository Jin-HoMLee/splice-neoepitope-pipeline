import os
import sys
from pathlib import Path

import pytest

# Make workflow/scripts importable without installation
sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))


@pytest.fixture(scope="module")
def posix_shell():
    if os.name != "posix":
        pytest.skip("requires a POSIX host for Bash; use Linux Python (e.g. in WSL)")
