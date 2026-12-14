"""Tests of ``reference_diff.py``, run on a temporary git repository."""

from __future__ import annotations

import gzip
import importlib.util
import json
import os
import subprocess  # nosec
import sys
from pathlib import Path
from types import ModuleType

import pytest

SCRIPT = Path(__file__).with_name("reference_diff.py")
MES = "tests/regression/mes-reference.json"
REFERENCE = "tests/regression/reference.json.gz"
FINGERPRINT = "tests/regression/fingerprint-reference.json"


def _load_module() -> ModuleType:
    """Load reference_diff.py from its path, as the workflow runs it."""
    spec = importlib.util.spec_from_file_location("reference_diff", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


reference_diff = _load_module()


def git(repo: Path, *args: str) -> str:
    """Run git in ``repo`` and return its stdout.

    Parameters
    ----------
    repo : Path
        The repository.
    *args : str
        Arguments to git.

    Returns
    -------
    str
        The output of git.
    """
    result = subprocess.run(  # nosec
        ["git", *args], cwd=repo, capture_output=True, text=True, check=True
    )
    return result.stdout


def write(repo: Path, path: str, value: object) -> None:
    """Write ``value`` as JSON to ``path``, gzipped for a ``.gz`` path.

    Parameters
    ----------
    repo : Path
        The repository.
    path : str
        Path relative to ``repo``.
    value : object
        The content.
    """
    file = repo / path
    file.parent.mkdir(parents=True, exist_ok=True)
    raw = json.dumps(value).encode()
    file.write_bytes(gzip.compress(raw) if path.endswith(".gz") else raw)


def run(repo: Path, base: str) -> subprocess.CompletedProcess[str]:
    """Run the script in ``repo`` against ``base``, without a step summary.

    Parameters
    ----------
    repo : Path
        The repository.
    base : str
        The base revision.

    Returns
    -------
    subprocess.CompletedProcess[str]
        The finished script.
    """
    env = {k: v for k, v in os.environ.items() if k != "GITHUB_STEP_SUMMARY"}
    return subprocess.run(  # nosec
        [sys.executable, str(SCRIPT), base],
        cwd=repo,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    """Return a git repository with one commit of every reference.

    Parameters
    ----------
    tmp_path : Path
        Temporary directory of the test.

    Returns
    -------
    Path
        The repository root.
    """
    git(tmp_path, "init", "-q")
    git(tmp_path, "config", "user.email", "test@example.com")
    git(tmp_path, "config", "user.name", "Test")
    write(tmp_path, MES, {"caseA": [1.0, 0.5, 0.25], "caseB": [2.0, 1.0, 0.5]})
    write(tmp_path, REFERENCE, {"celma": {"ddt(lnN)": [0.1, 0.2, 0.0]}})
    write(tmp_path, FINGERPRINT, {"celma/ddt(jPar)": [813.0, 1.0]})
    write(tmp_path, "tests/regression/known-orders.json", {"caseB": {"kind": "x"}})
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-q", "-m", "base")
    return tmp_path


def test_identical_references(repo: Path) -> None:
    """Unchanged references print ``No reference changed`` and exit 0."""
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert "No reference changed" in result.stdout
    assert "|" not in result.stdout


def test_changed_value(repo: Path) -> None:
    """A changed value is a row with old, new and relative change, exit 0."""
    write(repo, MES, {"caseA": [1.0, 0.5, 0.3], "caseB": [2.0, 1.0, 0.5]})
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert "No reference changed" not in result.stdout
    assert f"### `{MES}`" in result.stdout
    assert "| `caseA[2]` | 0.25 | 0.3 | +2.000e-01 |" in result.stdout
    assert "caseB" not in result.stdout


def test_added_and_removed_key(repo: Path) -> None:
    """An added and a removed key each get a row."""
    write(repo, MES, {"caseA": [1.0, 0.5, 0.25], "caseC": [3.0]})
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert "| `caseC[0]` | - | 3.0 | added |" in result.stdout
    assert "| `caseB[0]` | 2.0 | - | removed |" in result.stdout
    assert "0 changed, 1 added, 3 removed" in result.stdout


def test_gzipped_reference(repo: Path) -> None:
    """The gzipped reference is decompressed and compared value by value."""
    write(repo, REFERENCE, {"celma": {"ddt(lnN)": [0.1, 0.25, 0.0]}})
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert f"### `{REFERENCE}`" in result.stdout
    assert "| `celma/ddt(lnN)[1]` | 0.2 | 0.25 | +2.500e-01 |" in result.stdout


def test_moved_fingerprint_is_not_added(repo: Path) -> None:
    """The fingerprint reference at its former path counts as the same file."""
    old = "tests/numerics/fingerprint-reference.json"
    (repo / old).parent.mkdir(parents=True)
    git(repo, "mv", FINGERPRINT, old)
    git(repo, "commit", "-q", "-m", "old layout")
    git(repo, "mv", old, FINGERPRINT)
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert "No reference changed" in result.stdout


def test_rows_are_capped(repo: Path) -> None:
    """More changed entries than the cap end in a count of the rest."""
    write(repo, REFERENCE, {"celma": {"ddt(lnN)": [float(i) for i in range(80)]}})
    result = run(repo, "HEAD")
    assert result.returncode == 0, result.stderr
    assert "... and 30 more." in result.stdout


def test_step_summary(repo: Path, tmp_path_factory: pytest.TempPathFactory) -> None:
    """The section is appended to ``GITHUB_STEP_SUMMARY`` when it is set."""
    summary = tmp_path_factory.mktemp("summary") / "summary.md"
    summary.write_text("before\n")
    result = subprocess.run(  # nosec
        [sys.executable, str(SCRIPT), "HEAD"],
        cwd=repo,
        capture_output=True,
        text=True,
        check=False,
        env={**os.environ, "GITHUB_STEP_SUMMARY": str(summary)},
    )
    assert result.returncode == 0, result.stderr
    assert summary.read_text().startswith("before\n## Numerics references")
    assert "No reference changed" in summary.read_text()


def test_bad_base(repo: Path) -> None:
    """A base that is not a commit is an error of the script, not a change."""
    result = run(repo, "no-such-ref")
    assert result.returncode != 0
    assert "no-such-ref" in result.stderr
    assert "is not a commit" in result.stderr


def test_unreadable_reference(repo: Path) -> None:
    """A reference that does not parse is an error of the script."""
    (repo / MES).write_text("{not json")
    result = run(repo, "HEAD")
    assert result.returncode != 0
    assert "cannot read" in result.stderr


def test_a_null_added_or_removed_counts_once() -> None:
    """An entry that is a JSON null on one side is added or removed, not changed."""
    old = reference_diff.flatten({"a": 1.0})
    new = reference_diff.flatten({"a": 1.0, "b": None})
    lines = "\n".join(reference_diff.section("x.json", old, new))
    assert "0 changed, 1 added, 0 removed" in lines


def test_a_bool_turned_number_is_a_change() -> None:
    """True and 1 compare equal in Python but are different entries."""
    rows = reference_diff.compare({"a": True}, {"a": 1})
    assert rows == [("a", True, 1)]


def test_an_int_turned_float_is_no_change() -> None:
    """1 and 1.0 are the same number in a reference."""
    assert reference_diff.compare({"a": 1}, {"a": 1.0}) == []


def test_an_empty_top_level_reference_has_no_entries() -> None:
    """An empty object or list at the top has no entry, not one named ''."""
    assert reference_diff.flatten({}) == {}
    assert reference_diff.flatten([]) == {}
