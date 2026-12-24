"""Root conftest: make repo-local tooling importable, then load the test-run recorder.

The recorder appends two lines per run to the main checkout's `.mc/test-runs.jsonl`
(Mission Control; see tools/test_record_pytest.py). It never fails a run.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

pytest_plugins = ["tools.test_record_pytest"]
