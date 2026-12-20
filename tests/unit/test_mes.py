"""Check each manufactured solution on the coarsest regression grid."""

import json
import re
import sys
import unittest
from pathlib import Path
from typing import Callable

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "regression"))
try:
    import mes
finally:
    sys.path.pop(0)

REFERENCE = json.loads(mes.REFERENCE.read_text())
CASES = mes.cases()


class TestMES(unittest.TestCase):
    """Run one compiled MES case per analytic input."""

    def test_inventory(self) -> None:
        """Reject missing, duplicate or unreferenced inputs."""
        self.assertTrue(CASES)
        self.assertCountEqual([name for name, _, _ in CASES], REFERENCE.keys())


def make_test(name: str, exe: Path, inp: Path) -> Callable[[TestMES], None]:
    """Bind one input to a separately selectable unittest method."""

    def check(self: TestMES) -> None:
        expected = REFERENCE[name][0]
        actual = mes.run_case(exe, inp, mes.RESOLUTIONS[0])
        if actual is None:
            self.fail(f"{name}: MES run failed")
        tolerance = mes.RTOL * abs(expected) + mes.ATOL
        self.assertLessEqual(
            abs(actual - expected), tolerance, f"{name}: {actual} vs {expected}"
        )

    return check


for name, exe, inp in CASES:
    method = "test_" + re.sub(r"\W", "_", name)
    if hasattr(TestMES, method):
        raise ValueError(f"Duplicate MES test name: {method}")
    setattr(TestMES, method, make_test(name, exe, inp))
