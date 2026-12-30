"""Run analytic checks against the compiled CELMA operators."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = (
    HERE.parents[1] / "MES/boundaries/1-yExtrapolation/gaussianWSinAndParabola/BOUT.inp"
)


class TestOperators(unittest.TestCase):
    """Exercise the cylindrical operators without a regression reference."""

    def test_operators_and_boundaries(self) -> None:
        """Require both successful checks and a clean BOUT++ exit."""
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(INPUT, Path(tmp) / "BOUT.inp")
            result = subprocess.run(
                [
                    str(HERE / "operatorTests"),
                    "-d",
                    tmp,
                    "mesh:nx=18",
                    "mesh:ny=8",
                    "mesh:nz=16",
                    "NXPE=1",
                    "input:error_on_unused_options=false",
                ],
                cwd=tmp,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
                timeout=120,
            )
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("CELMA analytic checks passed", result.stdout)
