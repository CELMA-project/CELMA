"""Before and after table of the committed numerics references.

Compares each reference file in ``tests/regression/`` at a base commit with the
working tree and prints a Markdown section: ``No reference changed`` when every
file is the same, otherwise one table per changed file with the old value, the
new value and the relative change of each changed, added or removed entry.
Nested objects and lists are flattened to keys such as ``celma/ddt(lnN)[3]``.

The section goes to stdout and, when ``GITHUB_STEP_SUMMARY`` is set, is
appended to that file, so the Test job summary of a pull request shows what a
rerecorded reference changed (``reference.json.gz`` is compressed, so the diff
of the pull request does not show its numbers).

It is information, not a check: it exits 0 whenever the comparison ran, with
or without changes. It exits 2 only on its own errors (a base that is not a
commit, a file it cannot read or parse).

Run from the repository as ``python3 tests/regression/reference_diff.py BASE``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import subprocess  # nosec
import sys
from pathlib import Path

# Path of each reference, with the paths it had before, newest first, so a
# moved file is compared with its old location instead of showing as added.
REFERENCES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("tests/regression/mes-reference.json", ()),
    ("tests/regression/reference.json.gz", ()),
    ("tests/regression/known-orders.json", ()),
    (
        "tests/regression/fingerprint-reference.json",
        ("tests/numerics/fingerprint-reference.json",),
    ),
)
MAX_ROWS = 50
TEXT_WIDTH = 40

Leaves = dict[str, object]


class _Missing:
    """Marks an entry absent on one side, distinct from a JSON null."""

    def __repr__(self) -> str:
        return "MISSING"


MISSING = _Missing()


class ReferenceDiffError(Exception):
    """An error of this script, not a changed reference."""


def git(root: Path, *args: str) -> subprocess.CompletedProcess[bytes]:
    """Run git in ``root`` and return the completed process.

    Parameters
    ----------
    root : Path
        Directory to run git in.
    *args : str
        Arguments to git.

    Returns
    -------
    subprocess.CompletedProcess[bytes]
        The finished process, with stdout and stderr captured.
    """
    return subprocess.run(  # nosec
        ["git", *args], cwd=root, capture_output=True, check=False
    )


def repository_root() -> Path:
    """Return the top directory of the git repository of the working directory.

    Returns
    -------
    Path
        The repository root.

    Raises
    ------
    ReferenceDiffError
        If the working directory is not in a git repository.
    """
    result = git(Path.cwd(), "rev-parse", "--show-toplevel")
    if result.returncode:
        raise ReferenceDiffError("not inside a git repository")
    return Path(result.stdout.decode().strip())


def resolve_base(root: Path, base: str) -> str:
    """Return the commit id of ``base``.

    Parameters
    ----------
    root : Path
        The repository root.
    base : str
        A commit id, branch or other git revision.

    Returns
    -------
    str
        The full commit id.

    Raises
    ------
    ReferenceDiffError
        If ``base`` does not name a commit in the repository.
    """
    result = git(root, "rev-parse", "--verify", "--quiet", f"{base}^{{commit}}")
    if result.returncode:
        raise ReferenceDiffError(f"base {base!r} is not a commit in this repository")
    return result.stdout.decode().strip()


def decode(raw: bytes, path: str) -> object:
    """Parse the bytes of a reference file, gunzipping a ``.gz`` file first.

    Parameters
    ----------
    raw : bytes
        Content of the file.
    path : str
        Path of the file, for the extension and the error message.

    Returns
    -------
    object
        The parsed JSON.

    Raises
    ------
    ReferenceDiffError
        If the content cannot be decompressed or parsed.
    """
    try:
        if path.endswith(".gz"):
            raw = gzip.decompress(raw)
        return json.loads(raw)
    except (OSError, EOFError, ValueError) as error:
        raise ReferenceDiffError(f"cannot read {path}: {error}") from error


def read_base(root: Path, commit: str, paths: tuple[str, ...]) -> object | None:
    """Return the parsed reference at ``commit`` from the first path it has.

    Parameters
    ----------
    root : Path
        The repository root.
    commit : str
        The base commit.
    paths : tuple[str, ...]
        Candidate paths, the current one first.

    Returns
    -------
    object | None
        The parsed JSON, or None if no path exists at ``commit``.
    """
    for path in paths:
        if git(root, "cat-file", "-e", f"{commit}:{path}").returncode:
            continue
        result = git(root, "show", f"{commit}:{path}")
        if result.returncode:
            message = result.stderr.decode().strip()
            raise ReferenceDiffError(f"cannot read {path} at the base: {message}")
        return decode(result.stdout, path)
    return None


def read_head(root: Path, path: str) -> object | None:
    """Return the parsed reference in the working tree.

    Parameters
    ----------
    root : Path
        The repository root.
    path : str
        Path of the reference, relative to ``root``.

    Returns
    -------
    object | None
        The parsed JSON, or None if the file does not exist.
    """
    file = root / path
    if not file.exists():
        return None
    try:
        raw = file.read_bytes()
    except OSError as error:
        raise ReferenceDiffError(f"cannot read {path}: {error}") from error
    return decode(raw, path)


def flatten(value: object, prefix: str = "") -> Leaves:
    """Flatten nested objects and lists to a map from key to scalar.

    Parameters
    ----------
    value : object
        Parsed JSON.
    prefix : str
        Key of ``value`` itself.

    Returns
    -------
    Leaves
        ``a/b[2]`` style keys and their scalar values; an empty object or
        list is kept as a leaf, except at the top, where it has no entry.
    """
    leaves: Leaves = {}
    if isinstance(value, dict) and value:
        for key, item in value.items():
            leaves.update(flatten(item, f"{prefix}/{key}" if prefix else str(key)))
    elif isinstance(value, list) and value:
        for index, item in enumerate(value):
            leaves.update(flatten(item, f"{prefix}[{index}]"))
    elif prefix:
        leaves[prefix] = value
    return leaves


def as_number(value: object) -> float | None:
    """Return ``value`` as a float if it is a JSON number.

    Parameters
    ----------
    value : object
        A scalar.

    Returns
    -------
    float | None
        The number, or None for anything else (bool included).
    """
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value)


def show(value: object) -> str:
    """Format a value for a Markdown table cell.

    Parameters
    ----------
    value : object
        A scalar, or MISSING for an absent entry.

    Returns
    -------
    str
        The cell text.
    """
    if value is MISSING:
        return "-"
    if as_number(value) is not None:
        return repr(value)
    text = json.dumps(value)
    if len(text) > TEXT_WIDTH:
        text = text[: TEXT_WIDTH - 3] + "..."
    return text.replace("|", "\\|").replace("`", "'")


def relative_change(old: object, new: object) -> tuple[float, str]:
    """Return the size and the text of the relative change from old to new.

    Parameters
    ----------
    old : object
        The base value, MISSING if the entry was added.
    new : object
        The working-tree value, MISSING if the entry was removed.

    Returns
    -------
    tuple[float, str]
        The absolute relative change, for sorting (infinite when it has no
        number), and its cell text.
    """
    if old is MISSING:
        return math.inf, "added"
    if new is MISSING:
        return math.inf, "removed"
    old_f, new_f = as_number(old), as_number(new)
    if old_f is not None and new_f is not None:
        if old_f == 0.0:
            return math.inf, "from 0"
        change = (new_f - old_f) / abs(old_f)
        return abs(change), f"{change:+.3e}"
    return math.inf, "changed"


def compare(old: Leaves, new: Leaves) -> list[tuple[str, object, object]]:
    """Return the changed, added and removed entries.

    Parameters
    ----------
    old : Leaves
        Flattened base reference.
    new : Leaves
        Flattened working-tree reference.

    Returns
    -------
    list[tuple[str, object, object]]
        Key, old value (MISSING if added) and new value (MISSING if removed), the
        largest relative change first.
    """
    rows = [
        (key, old.get(key, MISSING), new.get(key, MISSING))
        for key in sorted(old.keys() | new.keys())
        if key not in old
        or key not in new
        or isinstance(old[key], bool) is not isinstance(new[key], bool)
        or old[key] != new[key]
    ]
    rows.sort(key=lambda row: -relative_change(row[1], row[2])[0])
    return rows


def section(path: str, old: Leaves, new: Leaves) -> list[str]:
    """Return the Markdown lines of one changed reference.

    Parameters
    ----------
    path : str
        Path of the reference.
    old : Leaves
        Flattened base reference.
    new : Leaves
        Flattened working-tree reference.

    Returns
    -------
    list[str]
        The heading, a count and the table, or nothing if no entry changed.
    """
    rows = compare(old, new)
    if not rows:
        return []
    added = sum(1 for _, before, _ in rows if before is MISSING)
    removed = sum(1 for _, _, after in rows if after is MISSING)
    changed = len(rows) - added - removed
    lines = [
        f"### `{path}`",
        "",
        f"{changed} changed, {added} added, {removed} removed "
        f"(of {len(old)} entries before, {len(new)} after).",
        "",
        "| Key | Old | New | Relative change |",
        "| --- | --- | --- | --- |",
    ]
    for key, before, after in rows[:MAX_ROWS]:
        text = relative_change(before, after)[1]
        name = key.replace("|", "\\|").replace("`", "'")
        lines.append(f"| `{name}` | {show(before)} | {show(after)} | {text} |")
    if len(rows) > MAX_ROWS:
        lines.append("")
        lines.append(f"... and {len(rows) - MAX_ROWS} more.")
    lines.append("")
    return lines


def report(root: Path, base: str) -> str:
    """Compare every reference at ``base`` with the working tree.

    Parameters
    ----------
    root : Path
        The repository root.
    base : str
        The base revision.

    Returns
    -------
    str
        The Markdown section.
    """
    commit = resolve_base(root, base)
    lines: list[str] = []
    for path, former in REFERENCES:
        before = read_base(root, commit, (path, *former))
        after = read_head(root, path)
        if before is None and after is None:
            continue
        old = {} if before is None else flatten(before)
        new = {} if after is None else flatten(after)
        lines.extend(section(path, old, new))
    heading = f"## Numerics references against {commit[:12]}"
    if not lines:
        return f"{heading}\n\nNo reference changed.\n"
    return "\n".join([heading, "", *lines])


def main(argv: list[str] | None = None) -> int:
    """Print the comparison and append it to the GitHub step summary.

    Parameters
    ----------
    argv : list[str] | None
        Command-line arguments, ``sys.argv[1:]`` if None.

    Returns
    -------
    int
        0 when the comparison ran, 2 on an error of this script.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("base", help="commit to compare the working tree with")
    args = parser.parse_args(argv)
    try:
        text = report(repository_root(), args.base)
    except ReferenceDiffError as error:
        print(f"reference_diff: error: {error}", file=sys.stderr)
        return 2
    print(text)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as file:
            file.write(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
