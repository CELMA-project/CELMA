"""Guard that reports every semantic change of the CELMA numerics.

Compares two commits of a git repository and lists the changes in the guarded
content, which is what can change a number the model computes or weaken a check
that detects such a change: C++ sources anywhere in the repository (as token
streams, so formatting and comments do not count; header guards and every
``#include`` do, and only a reorder within a block of adjacent ``#include``
lines is ignored), every ``BOUT.inp`` (as options with every value in order, so
comments, spacing and the spelling of plain decimal numbers do not count),
every ``pyproject.toml`` without its ``tool.ruff`` and ``tool.mypy`` tables,
every ``setup.cfg`` without its ``mypy`` sections, the Python of the harness
(every ``.py`` under ``tests/regression/`` and ``tests/numerics/`` and every
``conftest.py``) as parsed code, so comments, formatting and the spelling of a
number do not count. Nothing else is left out, by a closed list (``inert``):
the annotations of a function that only name types (a call, a lambda or any
other code in one counts, as Python runs it when it defines the function), the
annotation of a local variable with a value, the type of a bare local
annotation (the annotation itself counts: it makes the name local), an import
without an alias of a name from ``TYPING_NAMES`` (or ``import typing``) that
nothing but a removed annotation uses or binds (any other name, a dunder and a
name that runs count) and, in a file that never reads ``__doc__`` or
``getdoc``, the docstrings and every bare string (an import before a docstring
that is kept counts). Annotations of a module or a class count: a dataclass
field depends on them. A ``#!`` line counts, and the bytes
are parsed as Python reads them, coding comment included), and a set of files
that are compared byte for byte: every other file
under ``tests/regression/`` and ``tests/numerics/`` (the references, the excuse
list of the convergence orders), the build image, compiler
flags, test runner configuration, everything under ``.github/``, every
``.gitattributes``, ``.gitmodules``, grid and data files, compiled modules
under ``tests/`` and every file a C++ file includes. Lint configuration
(``.pre-commit-config.yaml``, ``.clang-format``, the lint and type settings) is
not guarded: nothing that computes or checks the numbers runs it, and what a
hook writes lands in files the guard compares on their own. Neither are
``.github/workflows/lint.yml``, ``.github/dependabot.yml`` and the unit tests
of the guard (``test_*.py`` in ``tests/numerics/`` and ``tests/regression/``):
nothing that computes or compares numbers runs them, and the guard always runs
the base branch's copy.

Modified, deleted or added guarded content is a change, and so is a changed
file mode or symlink.
The files are read from the git object store only, so nothing of either commit
is checked out or executed.

Run as ``python3 tests/numerics/guard.py BASE HEAD``. The exit code is 1 if
anything changed, else 0. The summary says whether the numerics changed, or only
the checks of them (``.github/``, the harness folders, pytest and tox settings,
``conftest.py``, and a ``pyproject.toml`` or ``setup.cfg`` in which only the
pytest settings differ), or both.
"""

import argparse
import ast
import configparser
import difflib
import importlib
import math
import posixpath
import re
import subprocess  # nosec
import sys
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple, Union

# A path in git may hold a newline: "." matches it too
PATH_FLAGS = re.DOTALL
CPP_EXT = r"(cxx|hxx|cpp|hpp|cc|hh|h|c|ixx|ipp|tpp|txx|inl|inc)"
# C++ anywhere in the repository: any folder can hold a header that a model
# includes, or a source that CMake compiles
CPP_PATTERNS = (re.compile(rf"(.+/)?[^/]+\.{CPP_EXT}", PATH_FLAGS | re.IGNORECASE),)
INP_PATTERN = re.compile(r"(.+/)?BOUT\.inp", PATH_FLAGS)
# Every file of these folders, any extension, byte for byte, apart from the
# Python of the harness folders (PY_PATTERNS, matched first) and the files that
# UNGUARDED_PATTERNS excludes. .github holds the
# workflows, local actions, owners and dependabot. The harness folders hold the scripts
# and their tolerances, the references, the excuse list of the convergence
# orders (known-orders.json), the guard itself, and any file that shadows an
# import of a script (the folder of a script comes first on sys.path)
WHOLE_PATTERNS = (
    re.compile(r"\.github/.+", PATH_FLAGS),
    re.compile(r"tests/regression/.+", PATH_FLAGS),
    re.compile(r"tests/numerics/.+", PATH_FLAGS),
)
# The Python of the harness, compared as parsed code. Any other file of the
# harness folders is compared byte for byte (WHOLE_PATTERNS)
PY_PATTERNS = (
    re.compile(r"tests/regression/.+\.py", PATH_FLAGS),
    re.compile(r"tests/numerics/.+\.py", PATH_FLAGS),
    re.compile(r"(.+/)?conftest\.py", PATH_FLAGS),
)
# Compared without the settings of the lint and type tools only
TOML_PATTERN = re.compile(r"(.+/)?pyproject\.toml", PATH_FLAGS)
CFG_PATTERN = re.compile(r"(.+/)?setup\.cfg", PATH_FLAGS)
LINT_TOOLS = ("ruff", "mypy")
PYTEST_SECTIONS = ("tool:pytest", "pytest")
DATA_EXT = r"(nc|h5|hdf5|grd|dat|npy|npz)"
RAW_PATTERNS = (
    re.compile(r"docker/Dockerfile\.bout5", PATH_FLAGS),
    re.compile(r"(.+/)?CMakeLists\.txt", PATH_FLAGS),
    re.compile(r".+\.cmake", PATH_FLAGS),
    # What pytest reads
    re.compile(r"(.+/)?(pytest\.ini|tox\.ini)", PATH_FLAGS),
    # What git rewrites (line endings, encodings) or fetches at checkout
    re.compile(r"(.+/)?\.gitattributes", PATH_FLAGS),
    re.compile(r"(.+/)?\.gitmodules", PATH_FLAGS),
    # Grids and data a model run reads, anywhere
    re.compile(rf"(.+/)?[^/]+\.{DATA_EXT}", PATH_FLAGS | re.IGNORECASE),
    # Compiled modules that shadow an import of a test script
    re.compile(r"tests/(.+/)?[^/]+\.(pyc|so|pyd)", PATH_FLAGS | re.IGNORECASE),
)
# Not guarded although a folder above is: the unit tests of the guard and the
# lint workflow. Nothing that computes or compares numbers runs them, and the
# workflow always runs the base branch's copy of the guard.
UNGUARDED_PATTERNS = (
    re.compile(r"\.github/workflows/lint\.yml", PATH_FLAGS),
    re.compile(r"\.github/dependabot\.yml", PATH_FLAGS),
    re.compile(r"tests/(numerics|regression)/test_[^/]*\.py", PATH_FLAGS),
)
# The first that matches classifies a path
KINDS = (
    ("py", PY_PATTERNS),
    ("raw", WHOLE_PATTERNS),
    ("cpp", CPP_PATTERNS),
    ("inp", (INP_PATTERN,)),
    ("toml", (TOML_PATTERN,)),
    ("cfg", (CFG_PATTERN,)),
    ("raw", RAW_PATTERNS),
)
# The guarded files that check the numerics (the guard, the harness, its
# references, the workflows, what pytest reads); every other guarded file
# computes them
CHECK_PATTERNS = (
    re.compile(r"\.github/.+", PATH_FLAGS),
    re.compile(r"tests/(regression|numerics)/.+", PATH_FLAGS),
    re.compile(r"(.+/)?(pytest\.ini|tox\.ini|conftest\.py)", PATH_FLAGS),
)
# Git modes of a file whose content is its text; a symlink or a submodule is
# compared by its object id
REGULAR = ("100644", "100755")
OPERATORS = (
    "<<=",
    ">>=",
    "...",
    "->*",
    "<=>",
    "::",
    "->",
    "++",
    "--",
    "<<",
    ">>",
    "<=",
    ">=",
    "==",
    "!=",
    "&&",
    "||",
    "+=",
    "-=",
    "*=",
    "/=",
    "%=",
    "&=",
    "|=",
    "^=",
    ".*",
    "##",
)
# A C++11 raw string literal R"delim( ... )delim" with an optional encoding
# prefix. strip_comments writes its newlines as NUL so it stays on one line.
RAW_STRING = r'(?:u8|u|U|L)?R"(?P<delim>[^ ()\\\t\v\f\r\n]{0,16})\(.*?\)(?P=delim)"'
TOKEN = re.compile(
    RAW_STRING + "|"
    r'"(?:\\.|[^"\\])*"'
    r"|'(?:\\.|[^'\\])*'"
    r"|\.?\d(?:[eEpP][+-]|[\w.'])*"
    r"|[A-Za-z_]\w*"
    r"|" + "|".join(re.escape(op) for op in OPERATORS) + r"|\S"
)
INCLUDE = re.compile(r"\s*#\s*include\b")
INCLUDE_TARGET = re.compile(
    r"\s*#\s*(?P<directive>include_next|include|import)\s*"
    r'(?:"(?P<quoted>[^"\n]+)"|<(?P<angled>[^>\n]+)>)'
)
# Line breaks that str.splitlines (pytest's reader, setuptools) honours and a
# configparser reading a string does not; NUL can spell the hidden default
# section of the parser below
CFG_UNSAFE = re.compile("[\r\v\f\x1c\x1d\x1e\x85\u2028\u2029\x00]")
# configparser takes "[name] more" as the section "name"; pytest's reader takes
# a header only if the bracket closes the line, after it stripped a comment
# that starts with "#" or ";"
CFG_HEADER = re.compile(r"\[[^\]#;]+\]")
Token = Tuple[str, int]


class GitError(RuntimeError):
    """A git command failed."""


def git(repo: Path, *args: str) -> bytes:
    """Run a git command.

    Parameters
    ----------
    repo : Path
        Repository to run in.
    *args : str
        Arguments of the command.

    Returns
    -------
    bytes
        Standard output.

    Raises
    ------
    GitError
        If git exits with an error.
    """
    done = subprocess.run(  # nosec
        ["git", "-C", str(repo), *args],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if done.returncode != 0:
        raise GitError(f"git {' '.join(args)}: {done.stderr.decode().strip()}")
    return done.stdout


def list_tree(repo: Path, rev: str) -> Dict[str, Tuple[str, str]]:
    """List the files of a commit.

    Parameters
    ----------
    repo : Path
        Repository.
    rev : str
        Commit.

    Returns
    -------
    dict
        Path to the git file mode and the object id.
    """
    out = git(repo, "ls-tree", "-r", "-z", rev)
    files = {}
    for entry in out.split(b"\0"):
        if not entry:
            continue
        meta, path = entry.split(b"\t", 1)
        mode, _, blob = meta.decode().split()
        files[path.decode("utf-8", "surrogateescape")] = (mode, blob)
    return files


SPLICE = re.compile(r"\\[ \t]*\r?\n")


def splice(text: str) -> str:
    r"""Join backslash-newline pairs, as the first phases of C++ translation do.

    Every path that reads C++ (tokens, includes) goes through this first, so a
    directive split over lines (``#\`` newline ``include``) is seen whole.

    Parameters
    ----------
    text : str
        Source code or an input file.

    Returns
    -------
    str
        The text with every continued line joined.
    """
    return SPLICE.sub("", text)


def is_digit_separator(text: str, i: int) -> bool:
    """Tell whether the quote at ``text[i]`` is a C++14 digit separator.

    Parameters
    ----------
    text : str
        Source code.
    i : int
        Position of a single quote.

    Returns
    -------
    bool
        True if the quote sits inside a number such as ``100'000``, not at the
        start of a character literal (``L'a'`` starts with a letter).
    """
    start = i
    while start > 0 and (text[start - 1].isalnum() or text[start - 1] in "_'."):
        start -= 1
    return start < i and text[start : start + 2].lstrip(".")[:1].isdigit()


def raw_string_start(text: str, i: int) -> bool:
    """Tell whether the quote at ``text[i]`` opens a C++11 raw string literal.

    Parameters
    ----------
    text : str
        Source code.
    i : int
        Position of a double quote.

    Returns
    -------
    bool
        True if the quote follows ``R`` with an optional ``u8``, ``u``, ``U`` or
        ``L`` before it that does not belong to a longer identifier, and the
        delimiter that follows is valid and closed by an opening parenthesis.
    """
    if i == 0 or text[i - 1] != "R":
        return False
    start = i - 1
    for prefix in ("u8", "u", "U", "L"):
        if text[max(0, start - len(prefix)) : start] == prefix:
            start -= len(prefix)
            break
    if start > 0 and (text[start - 1].isalnum() or text[start - 1] == "_"):
        return False
    j = i + 1
    while j < len(text) and text[j] not in " ()\\\t\v\f\r\n" and j - i <= 16:
        j += 1
    return j < len(text) and text[j] == "("


def raw_string_end(text: str, i: int) -> int:
    """Find the end of the raw string literal whose quote is at ``text[i]``.

    Parameters
    ----------
    text : str
        Source code.
    i : int
        Position of the opening double quote.

    Returns
    -------
    int
        The index after the closing quote, or the end of the text if unclosed.
    """
    open_paren = text.index("(", i)
    marker = ")" + text[i + 1 : open_paren] + '"'
    end = text.find(marker, open_paren + 1)
    return len(text) if end < 0 else end + len(marker)


def strip_comments(text: str) -> str:
    """Remove C++ comments.

    Parameters
    ----------
    text : str
        Source code, already spliced.

    Returns
    -------
    str
        The code with every comment replaced by one space, as the compiler
        does, so a directive keeps its line, and the digraphs ``%:`` and
        ``%:%:`` outside literals spelled ``#`` and ``##``.
    """
    out: List[str] = []
    i, n = 0, len(text)
    while i < n:
        char = text[i]
        two = text[i : i + 2]
        if char == "'" and is_digit_separator(text, i):
            out.append(char)
            i += 1
        elif char == '"' and raw_string_start(text, i):
            end = raw_string_end(text, i)
            out.append(text[i:end].replace("\n", "\x00"))
            i = end
        elif char in "\"'":
            j = i + 1
            while j < n and text[j] != char and text[j] != "\n":
                j += 2 if text[j] == "\\" else 1
            out.append(text[i : j + 1])
            i = j + 1
        elif two == "//":
            while i < n and text[i] != "\n":
                i += 1
            out.append(" ")
        elif two == "/*":
            end = text.find("*/", i + 2)
            i = n if end < 0 else end + 2
            out.append(" ")
        elif text.startswith("%:%:", i):
            out.append("##")
            i += 4
        elif two == "%:":
            out.append("#")
            i += 2
        else:
            out.append(char)
            i += 1
    return "".join(out)


def preprocess(text: str) -> str:
    """Splice lines, strip comments and spell the digraph ``%:`` as ``#`` in code.

    Parameters
    ----------
    text : str
        Source code.

    Returns
    -------
    str
        The text every reader of C++ in this module works on.
    """
    return strip_comments(splice(text))


def line_tokens(number: int, line: str) -> List[Token]:
    """Tokenise one logical line, closing a preprocessor line with a marker.

    Parameters
    ----------
    number : int
        Line number.
    line : str
        The line, without comments.

    Returns
    -------
    list
        The tokens with their line number.
    """
    found = [(m.group(0), number) for m in TOKEN.finditer(line)]
    if found and found[0][0] == "#":
        found.append(("<eol>", number))
    return found


def cpp_tokens(text: str) -> List[Token]:
    """Tokenise C++ without comments and whitespace.

    Preprocessor lines stay, each closed by an end-of-line token, as their line
    structure carries meaning. A header guard is not special: a guard added,
    removed or renamed is a change, since a guard name that collides with a
    macro defined earlier switches the whole file off. The one reordering that
    passes is among ``#include`` lines directly after one another (clang-format
    sorts such blocks), so an include moved past other code or a blank line is a
    change. Line numbers are those of the spliced text.

    Parameters
    ----------
    text : str
        Source code.

    Returns
    -------
    list
        Tuples of the token and its line number.
    """
    tokens: List[Token] = []
    block: List[List[Token]] = []

    def flush() -> None:
        for item in sorted(block, key=lambda x: [t for t, _ in x]):
            tokens.extend(item)
        block.clear()

    for number, line in enumerate(preprocess(text).split("\n"), 1):
        found = line_tokens(number, line)
        if INCLUDE.match(line):
            block.append(found)
            continue
        flush()
        tokens.extend(found)
    flush()
    return tokens


def snippet(tokens: List[Token]) -> str:
    """Join tokens for a report line.

    Parameters
    ----------
    tokens : list
        Tokens with line numbers.

    Returns
    -------
    str
        The tokens as text, shortened if long.
    """
    text = " ".join(t for t, _ in tokens if t != "<eol>") or "(nothing)"
    return text if len(text) <= 160 else text[:157] + "..."


def compare_cpp(old: str, new: str) -> List[str]:
    """Compare two C++ sources by their token streams.

    Parameters
    ----------
    old : str
        Source at the base commit.
    new : str
        Source at the head commit.

    Returns
    -------
    list
        One line per changed stretch of tokens.
    """
    a, b = cpp_tokens(old), cpp_tokens(new)
    matcher = difflib.SequenceMatcher(
        a=[t for t, _ in a], b=[t for t, _ in b], autojunk=False
    )
    changes = []
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        where = a[i1][1] if i1 < len(a) else (a[-1][1] if a else 0)
        where_new = b[j1][1] if j1 < len(b) else (b[-1][1] if b else 0)
        changes.append(
            f"code near line {where} (head line {where_new}): "
            f"{snippet(a[i1:i2])} -> {snippet(b[j1:j2])}"
        )
    return changes


# Only plain decimals are numbers. float() also takes 1_000, inf, nan and
# stray spaces, which a reader of the input file may read differently or reject,
# so those are compared as the text they are. Option names are case-sensitive in
# BOUT++ 5, so keys are compared as written.
NUMBER = re.compile(r"[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?")
Value = Union[float, str]


def parse_inp(text: str, joined: bool = True) -> Dict[str, List[Value]]:
    """Parse a BOUT.inp into a map of ``section:key`` to its values.

    Comments, spacing and the order of keys are dropped, and a value that
    reads as a number is a float, so ``1.0`` and ``1e0`` are equal. Nothing is
    dropped silently: a key given twice keeps every value in order, and a line
    without ``=`` that is no section header continues the value of the option
    before it (or, with none before it in the section, is kept as a positional
    entry), so a multi-line expression is compared whole.

    Parameters
    ----------
    text : str
        Content of the input file.
    joined : bool
        Join lines that end in a backslash first. Whether a reader does is not
        certain, so the comparison reads the file both ways.

    Returns
    -------
    dict
        Option name to the list of its values, in order of appearance.
    """
    options: Dict[str, List[Value]] = {}
    section = ""
    last = ""
    for raw in (splice(text) if joined else text).split("\n"):
        line = strip_inp_comment(raw).strip()
        if not line:
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip()
            last = ""
            continue
        if "=" not in line:
            if last:
                options[last][-1] = f"{options[last][-1]} {line}"
            else:
                options.setdefault(f"{section}:<positional>", []).append(line)
            continue
        key, value = (x.strip() for x in line.split("=", 1))
        last = f"{section}:{key}" if section else key
        number: Value = value
        if NUMBER.fullmatch(value) and math.isfinite(float(value)):
            number = float(value)
        options.setdefault(last, []).append(number)
    return options


def strip_inp_comment(line: str) -> str:
    r"""Remove a ``#`` comment that is not inside quotes.

    A ``;`` is not taken as a comment start: if a reader does, the text after it
    shows as a changed value, which is the safe way round.

    A backslash inside quotes escapes the next character, so ``\"`` does not
    end the string.

    Parameters
    ----------
    line : str
        One line of an input file.

    Returns
    -------
    str
        The line without its comment.
    """
    quote = ""
    skip = False
    for i, char in enumerate(line):
        if skip:
            skip = False
        elif quote and char == "\\":
            skip = True
        elif quote:
            quote = "" if char == quote else quote
        elif char in "\"'":
            quote = char
        elif char == "#":
            return line[:i]
    return line


def show(value: Optional[List[Value]]) -> str:
    """Format the values of an option for a report line.

    Parameters
    ----------
    value : list or None
        The values, ``None`` for an absent option.

    Returns
    -------
    str
        Text for the report.
    """
    if value is None:
        return "(absent)"
    return str(value[0]) if len(value) == 1 else "[" + ", ".join(map(str, value)) + "]"


def compare_inp(old: str, new: str) -> List[str]:
    """Compare two input files by their options.

    Parameters
    ----------
    old : str
        Content at the base commit.
    new : str
        Content at the head commit.

    Returns
    -------
    list
        One line per added, removed or changed option.
    """
    found: List[str] = []
    for joined in (True, False):
        a, b = parse_inp(old, joined), parse_inp(new, joined)
        for name in sorted(set(a) | set(b)):
            line = f"{name} {show(a.get(name))} -> {show(b.get(name))}"
            if a.get(name) != b.get(name) and line not in found:
                found.append(line)
    return found


def compare_raw(old: str, new: str) -> List[str]:
    """Compare two files byte for byte.

    Parameters
    ----------
    old : str
        Content at the base commit.
    new : str
        Content at the head commit.

    Returns
    -------
    list
        One line if the content differs, else none.
    """
    if old == new:
        return []
    # The texts keep undecodable bytes as escapes: encode them back the same way
    size_old = len(old.encode("utf-8", "surrogateescape"))
    size_new = len(new.encode("utf-8", "surrogateescape"))
    sizes = f"{size_old} -> {size_new} bytes"
    diff = difflib.unified_diff(old.splitlines(), new.splitlines(), lineterm="", n=0)
    first = [x for x in diff if x[:1] in "+-" and x[:3] not in ("+++", "---")][:6]
    return [f"content changed ({sizes})"] + ["    " + x[:160] for x in first]


READERS = ("__doc__", "getdoc")
BODIES = ("body", "orelse", "finalbody")
FUNCTIONS = (ast.FunctionDef, ast.AsyncFunctionDef)


def reads_docstrings(tree: ast.AST) -> bool:
    """Tell whether code in a syntax tree can read a docstring.

    Parameters
    ----------
    tree : ast.AST
        Parsed file.

    Returns
    -------
    bool
        True if a name, an attribute, a string or an imported name is
        ``__doc__`` or ``getdoc``.
    """
    for node in ast.walk(tree):
        spelled = (
            node.id
            if isinstance(node, ast.Name)
            else node.attr
            if isinstance(node, ast.Attribute)
            else node.name
            if isinstance(node, ast.alias)
            else node.value
            if isinstance(node, ast.Constant) and isinstance(node.value, str)
            else None
        )
        if spelled in READERS:
            return True
    return False


def is_docstring(node: ast.stmt) -> bool:
    """Tell whether a statement is a string expression, which a body opens with."""
    return (
        isinstance(node, ast.Expr)
        and isinstance(node.value, ast.Constant)
        and isinstance(node.value.value, str)
    )


def is_pure_type(node: ast.expr, in_slice: bool = False) -> bool:
    """Tell whether an annotation is a type expression that only names things.

    Python evaluates the annotations of a function when it defines it, so one
    with a call, a lambda, an assignment expression or a comprehension can run
    code. What stays is names, attributes of names, constants, subscripts,
    tuples and lists inside a subscript, and ``|`` of these.

    Parameters
    ----------
    node : ast.expr
        The annotation or a part of it.
    in_slice : bool
        Inside the index of a subscript, where tuples and lists are types.

    Returns
    -------
    bool
        True if nothing in the expression can do more than look up names.
    """
    pure = False
    if isinstance(node, ast.Name):
        pure = True
    elif isinstance(node, ast.Attribute):
        pure = is_pure_type(node.value)
    elif isinstance(node, ast.Constant):
        pure = node.value is None or node.value is Ellipsis
        if isinstance(node.value, str):
            try:
                pure = is_pure_type(ast.parse(node.value, mode="eval").body)
            except (SyntaxError, ValueError):
                pure = False
    elif isinstance(node, ast.Subscript):
        pure = is_pure_type(node.value) and is_pure_type(node.slice, True)
    elif isinstance(node, (ast.Tuple, ast.List)):
        pure = in_slice and all(is_pure_type(x, True) for x in node.elts)
    elif isinstance(node, ast.BinOp):
        pure = (
            isinstance(node.op, ast.BitOr)
            and is_pure_type(node.left, in_slice)
            and is_pure_type(node.right, in_slice)
        )
    return pure


TYPING_NAMES = frozenset(
    (
        "Any",
        "Callable",
        "Dict",
        "FrozenSet",
        "Iterable",
        "Iterator",
        "List",
        "Mapping",
        "Optional",
        "Sequence",
        "Set",
        "Tuple",
        "Type",
        "Union",
    )
)


def is_typing_import(node: ast.stmt) -> bool:
    """Tell whether a statement may be removed in whole or in part as an import.

    Parameters
    ----------
    node : ast.stmt
        A statement.

    Returns
    -------
    bool
        True for exactly ``import typing`` and for ``from typing import`` at
        level 0; a relative import, an alias or a second name in an ``import``
        make it any other import.
    """
    if isinstance(node, ast.Import):
        alias = node.names[0]
        return len(node.names) == 1 and alias.name == "typing" and not alias.asname
    return (
        isinstance(node, ast.ImportFrom) and node.module == "typing" and not node.level
    )


def mentioned_names(tree: ast.AST) -> Set[str]:
    """Collect every name that a tree uses or binds.

    Parameters
    ----------
    tree : ast.AST
        Parsed file, without the annotations that are removed.

    Returns
    -------
    set
        Names read or bound as names, arguments, definitions, handlers,
        patterns, type parameters, ``global`` and ``nonlocal``, and by any
        import that is not a plain one from ``typing``.
    """
    names: Set[str] = set()
    for node in ast.walk(tree):
        found: List[Any] = []
        if isinstance(node, ast.Name):
            found = [node.id]
        elif isinstance(node, ast.arg):
            found = [node.arg]
        elif isinstance(node, (ast.Global, ast.Nonlocal)):
            found = node.names
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            plain = is_typing_import(node)
            found = [
                x.asname or x.name.split(".")[0]
                for x in node.names
                if x.asname or not plain
            ]
        elif not isinstance(node, ast.alias):
            # Definitions, handlers, patterns and type parameters
            found = [getattr(node, field, None) for field in ("name", "rest")]
        names.update(x for x in found if isinstance(x, str))
    return names


class Normalise(ast.NodeTransformer):
    """Remove from a syntax tree what cannot change what the code computes.

    Nothing goes unless ``inert`` approves it, by a closed list: the pure type
    annotations of a function, a plain import of names from the list
    ``TYPING_NAMES`` that nothing but a removed annotation uses, the annotation
    of a local variable (a bare one stays, with a placeholder, as it makes the
    name local) and, if asked, docstrings and every bare string. A module or a
    class keeps its annotated assignments: a dataclass field depends on them.

    Parameters
    ----------
    docstrings : bool
        Drop docstrings too.
    used : set, optional
        Names that the tree still uses after the annotations are removed. If
        absent, the annotations are removed; if given, the imports are.
    """

    def __init__(self, docstrings: bool, used: Optional[Set[str]] = None) -> None:
        self.docstrings = docstrings
        self.used = used
        self.local = False
        # Imports before a docstring that is kept: one more statement in front
        # of it turns ``__doc__`` into None
        self.first: Set[int] = set()

    def inert(self, node: ast.AST, parent: Optional[ast.stmt] = None) -> bool:
        """Decide whether removing or rewriting a node leaves the code as it is.

        Parameters
        ----------
        node : ast.AST
            An annotation, an imported name, an annotated assignment or a
            statement.
        parent : ast.stmt, optional
            The import that holds an imported name.

        Returns
        -------
        bool
            True only for the cases the class docstring lists.
        """
        if isinstance(node, ast.expr):
            return is_pure_type(node)
        if isinstance(node, ast.alias):
            names = {"typing"} if isinstance(parent, ast.Import) else TYPING_NAMES
            return bool(
                parent is not None
                and is_typing_import(parent)
                and self.used is not None
                and not node.asname
                and node.name in names
                and node.name not in self.used
            )
        if isinstance(node, ast.AnnAssign):
            return self.local and is_pure_type(node.annotation)
        return self.docstrings and isinstance(node, ast.Expr) and is_docstring(node)

    def generic_visit(self, node: ast.AST) -> ast.AST:
        """Visit the children and keep a body from emptying."""
        scope: Any = node
        filled = [x for x in BODIES if getattr(scope, x, None)]
        if (
            not self.docstrings
            and isinstance(node, (ast.Module, ast.ClassDef, *FUNCTIONS))
            and scope.body
        ):
            for stmt in scope.body:
                if not is_typing_import(stmt):
                    break
                self.first.add(id(stmt))
        super().generic_visit(node)
        for field in filled:
            if not getattr(scope, field) and not isinstance(node, ast.Module):
                setattr(scope, field, [ast.Pass()])
        return node

    def visit_Expr(self, node: ast.Expr) -> Optional[ast.AST]:
        """Drop a bare string, which does nothing if no code reads docstrings."""
        return None if self.inert(node) else node

    def visit_function(self, node: Any) -> ast.AST:
        """Drop the pure annotations of a function and read its body as local."""
        if self.used is None:
            args = node.args
            for arg in (
                *args.posonlyargs,
                *args.args,
                *args.kwonlyargs,
                args.vararg,
                args.kwarg,
            ):
                if arg is not None and arg.annotation and self.inert(arg.annotation):
                    arg.annotation = None
            if node.returns and self.inert(node.returns):
                node.returns = None
        outer, self.local = self.local, True
        try:
            return self.generic_visit(node)
        finally:
            self.local = outer

    visit_FunctionDef = visit_function
    visit_AsyncFunctionDef = visit_function

    def visit_ClassDef(self, node: ast.ClassDef) -> ast.AST:
        """Read the body of a class as a class body, even inside a function."""
        outer, self.local = self.local, False
        try:
            return self.generic_visit(node)
        finally:
            self.local = outer

    def visit_AnnAssign(self, node: ast.AnnAssign) -> ast.AST:
        """Turn an annotated assignment of a local into a plain one."""
        if self.used is not None or not self.local:
            return self.generic_visit(node)
        # The annotation of a local is never evaluated, but an expression in
        # it can still make the name local or the function a generator
        if not self.inert(node):
            return self.generic_visit(node)
        if node.value is not None:
            return self.generic_visit(
                ast.Assign(targets=[node.target], value=node.value)
            )
        # A bare one makes the name local and sits before a docstring: it
        # stays, and only the type in it is not compared
        node.annotation = ast.Name(id="annotation", ctx=ast.Load())
        return self.generic_visit(node)

    def visit_Import(self, node: ast.Import) -> Optional[ast.AST]:
        """Drop ``typing`` from an import that is inert."""
        return self.drop(node)

    def visit_ImportFrom(self, node: ast.ImportFrom) -> Optional[ast.AST]:
        """Drop the inert names of an import from ``typing``."""
        return self.drop(node)

    def drop(self, node: Union[ast.Import, ast.ImportFrom]) -> Optional[ast.AST]:
        """Drop the inert names of an import, and the import if none is left."""
        if self.used is None or id(node) in self.first:
            return node
        node.names = [x for x in node.names if not self.inert(x, node)]
        return node if node.names else None


def parse_python(text: str) -> Optional[ast.Module]:
    """Parse Python as the interpreter reads it.

    Parameters
    ----------
    text : str
        Content of the file, undecodable bytes kept as escapes.

    Returns
    -------
    ast.Module or None
        The syntax tree, or ``None`` if the file does not parse.
    """
    # The bytes, not the text: the interpreter honours a coding comment
    data = text.encode("utf-8", "surrogateescape")
    try:
        return ast.parse(data)
    except (SyntaxError, ValueError):
        return None


def python_code(text: str, docstrings: bool = False) -> Optional[str]:
    """Parse Python as the interpreter reads it and dump the normalised tree.

    Parameters
    ----------
    text : str
        Content of the file, undecodable bytes kept as escapes.
    docstrings : bool
        Drop the docstrings too (see ``Normalise``).

    Returns
    -------
    str or None
        The ``#!`` line, if any, and the syntax tree without comments,
        formatting, positions, annotations of functions and locals, plain
        ``typing`` imports and, if asked, docstrings. ``None`` if the file does
        not parse, so the caller compares bytes.
    """
    tree = parse_python(text)
    if tree is None:
        return None
    # The annotations go first: a name that only they use is no use
    tree = Normalise(docstrings).visit(tree)
    tree = Normalise(docstrings, mentioned_names(tree)).visit(tree)
    tree = ast.fix_missing_locations(tree)
    # The interpreter line chooses what runs a script started directly
    shebang = text.split("\n", 1)[0] if text.startswith("#!") else ""
    return shebang + "\n" + ast.dump(tree, include_attributes=False)


def compare_python(old: str, new: str) -> List[str]:
    """Compare two Python files as parsed code.

    Parameters
    ----------
    old : str
        Content at the base commit.
    new : str
        Content at the head commit.

    Returns
    -------
    list
        The byte comparison if the code differs or either side does not parse,
        else none. Docstrings count if code in either file can read them.
    """
    trees = parse_python(old), parse_python(new)
    if None in trees:
        return compare_raw(old, new)
    keep = any(reads_docstrings(tree) for tree in trees if tree is not None)
    a, b = python_code(old, not keep), python_code(new, not keep)
    if a == b:
        return []
    return compare_raw(old, new)


def lint_free_toml(text: str) -> Optional[Dict[str, Any]]:
    """Parse a ``pyproject.toml`` and drop the settings of the lint tools.

    Parameters
    ----------
    text : str
        Content of the file.

    Returns
    -------
    dict or None
        The parsed file without ``tool.ruff`` and ``tool.mypy`` (and without
        ``tool`` if nothing else is in it), or ``None`` if the runner has no
        ``tomllib`` or the file is no valid TOML, so the caller compares bytes.
    """
    try:
        tomllib = importlib.import_module("tomllib")
    except ImportError:
        return None
    try:
        text.encode("utf-8")
        data: Dict[str, Any] = tomllib.loads(text)
    except (ValueError, UnicodeError):
        return None
    tool = data.get("tool")
    if isinstance(tool, dict):
        for name in LINT_TOOLS:
            tool.pop(name, None)
        if not tool:
            del data["tool"]
    return data


def typed(value: Any) -> Any:
    """Tag every TOML value with its type, so ``true``, ``1`` and ``1.0`` differ.

    Parameters
    ----------
    value : Any
        A parsed TOML value.

    Returns
    -------
    Any
        Tables as dicts and arrays as lists of tagged values, every other value
        as its type name and ``repr``.
    """
    if isinstance(value, dict):
        return {key: typed(item) for key, item in value.items()}
    if isinstance(value, list):
        return [typed(item) for item in value]
    return (type(value).__name__, repr(value))


class Changes(List[str]):
    """Lines that describe a change, with whether only pytest settings differ."""

    checks = False


def compare_toml(old: str, new: str) -> Changes:
    """Compare two ``pyproject.toml`` files without the lint tool settings.

    Parameters
    ----------
    old : str
        Content at the base commit.
    new : str
        Content at the head commit.

    Returns
    -------
    list
        One line per changed table, or the byte comparison if either side
        cannot be read.
    """
    a, b = lint_free_toml(old), lint_free_toml(new)
    if a is None or b is None:
        return Changes(compare_raw(old, new))
    a, b = typed(a), typed(b)
    if a == b:
        return Changes()
    changed = []
    for key in sorted(set(a) | set(b)):
        x, y = a.get(key), b.get(key)
        # No lint table left makes the whole table absent on one side
        x, y = (
            (x, y)
            if key != "tool"
            else ({} if x is None else x, {} if y is None else y)
        )
        if key == "tool" and isinstance(x, dict) and isinstance(y, dict):
            changed += [
                f"tool.{name}"
                for name in sorted(set(x) | set(y))
                if x.get(name) != y.get(name)
            ]
        elif x != y:
            changed.append(key)
    lines = Changes([f"settings changed: {', '.join(changed) or 'values'}"])
    lines.checks = changed == ["tool.pytest"]
    return lines


class CaseConfig(configparser.ConfigParser):
    """A config parser that keeps the case of option names."""

    def optionxform(self, optionstr: str) -> str:
        """Keep an option name as written.

        Parameters
        ----------
        optionstr : str
            Option name.

        Returns
        -------
        str
            The same name.
        """
        return optionstr


def lint_free_cfg(text: str) -> Optional[Dict[str, Dict[str, str]]]:
    """Parse a ``setup.cfg`` and drop the sections of mypy.

    ``[DEFAULT]`` is an ordinary section here, not values merged into every
    other one, values are not interpolated, and a duplicate section or option
    is an error.

    Parameters
    ----------
    text : str
        Content of the file.

    Returns
    -------
    dict or None
        Section to its options, without ``[mypy]`` and ``[mypy-*]``, or
        ``None`` if the file cannot be read or holds a line break that another
        reader splits on but this one does not, a NUL, or a line that starts
        with ``[`` and is no whole section header, so the caller compares
        bytes.
    """
    parser = CaseConfig(
        interpolation=None,
        strict=True,
        default_section="\x00none",
        inline_comment_prefixes=None,
    )
    if CFG_UNSAFE.search(text):
        return None
    for line in text.split("\n"):
        stripped = line.strip()
        if stripped.startswith("[") and not CFG_HEADER.fullmatch(stripped):
            return None
    try:
        text.encode("utf-8")
        parser.read_string(text)
    except (configparser.Error, UnicodeError):
        return None
    return {
        section: dict(parser.items(section, raw=True))
        for section in parser.sections()
        if section != "mypy" and not section.startswith("mypy-")
    }


def compare_cfg(old: str, new: str) -> Changes:
    """Compare two ``setup.cfg`` files without the mypy sections.

    Parameters
    ----------
    old : str
        Content at the base commit.
    new : str
        Content at the head commit.

    Returns
    -------
    list
        One line naming the changed sections, or the byte comparison if
        either side cannot be read.
    """
    a, b = lint_free_cfg(old), lint_free_cfg(new)
    if a is None or b is None:
        return Changes(compare_raw(old, new))
    changed = [x for x in sorted(set(a) | set(b)) if a.get(x) != b.get(x)]
    lines = Changes([f"sections changed: {', '.join(changed)}"] if changed else [])
    lines.checks = bool(changed) and all(x in PYTEST_SECTIONS for x in changed)
    return lines


def blob_text(repo: Path, blob: str) -> str:
    """Read a blob as text.

    Parameters
    ----------
    repo : Path
        Repository.
    blob : str
        Blob id.

    Returns
    -------
    str
        Content decoded as UTF-8, undecodable bytes kept as escapes.
    """
    return git(repo, "cat-file", "blob", blob).decode("utf-8", "surrogateescape")


def read_blobs(repo: Path, blobs: Iterable[str]) -> Dict[str, str]:
    """Read many blobs as text with one git process.

    Parameters
    ----------
    repo : Path
        Repository.
    blobs : iterable
        Blob ids.

    Returns
    -------
    dict
        Blob id to its content, decoded as in ``blob_text``.
    """
    wanted = sorted(set(blobs))
    if not wanted:
        return {}
    done = subprocess.run(  # nosec
        ["git", "-C", str(repo), "cat-file", "--batch"],
        input="".join(f"{blob}\n" for blob in wanted).encode(),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if done.returncode != 0:
        raise GitError(f"git cat-file --batch: {done.stderr.decode().strip()}")
    out, pos, texts = done.stdout, 0, {}
    for blob in wanted:
        end = out.index(b"\n", pos)
        header = out[pos:end].decode().split()
        if len(header) != 3 or header[1] != "blob":
            raise GitError(f"git cat-file --batch: {blob} is not a blob")
        size = int(header[2])
        texts[blob] = out[end + 1 : end + 1 + size].decode("utf-8", "surrogateescape")
        pos = end + 2 + size
    return texts


def includes(text: str) -> List[Tuple[str, bool]]:
    """List the files a C++ source names in ``#include`` directives.

    Parameters
    ----------
    text : str
        Source code.

    Returns
    -------
    list
        The named path and whether it is looked up beside the including file
        first (a quoted ``#include`` or ``#import``, not ``#include_next``). An
        include through a macro names no file and is not listed; the macro is
        C++ and compared as such.
    """
    found = []
    for line in preprocess(text).split("\n"):
        match = INCLUDE_TARGET.match(line)
        if match:
            quoted = match.group("quoted")
            # include_next skips the folder of the including file
            first_beside = (
                quoted is not None and match.group("directive") != "include_next"
            )
            found.append((quoted or match.group("angled"), first_beside))
    return found


def resolve_include(
    paths: Dict[str, List[str]], including: str, target: str, first_beside: bool
) -> List[str]:
    """Find the files of a commit that an ``#include`` can name.

    A quoted include is looked up beside the including file first, as the
    compiler does (``#include_next`` skips that folder). Otherwise, or if no file is there, any file whose path ends
    in the named path counts, which covers every include folder a build could
    add without reading the build. Nothing found means a system or BOUT++
    header; a file added later at a matching path is found in that commit.

    Parameters
    ----------
    paths : dict
        File name to every path of the commit with that name.
    including : str
        Path of the file holding the directive.
    target : str
        The named path.
    first_beside : bool
        Whether the file beside the including file wins if it exists.

    Returns
    -------
    list
        Paths in the commit.
    """
    if first_beside:
        beside = posixpath.normpath(
            posixpath.join(posixpath.dirname(including), target)
        )
        if beside in paths.get(posixpath.basename(beside), []):
            return [beside]
    tail = posixpath.normpath(target)
    while tail.startswith("../"):
        tail = tail[3:]
    return [
        path
        for path in paths.get(posixpath.basename(tail), [])
        if path == tail or path.endswith("/" + tail)
    ]


def include_closure(
    tree: Dict[str, Tuple[str, str]], read: Callable[[str], str]
) -> Set[str]:
    """Find every file that the C++ of a commit includes, directly or not.

    Parameters
    ----------
    tree : dict
        The files of the commit, as ``list_tree`` gives them.
    read : callable
        Blob id to its text.

    Returns
    -------
    set
        Paths of the included files, C++ or not.
    """
    paths: Dict[str, List[str]] = {}
    for path in tree:
        paths.setdefault(posixpath.basename(path), []).append(path)
    todo = [p for p in tree if any(x.fullmatch(p) for x in CPP_PATTERNS)]
    seen, closure = set(todo), set()
    while todo:
        path = todo.pop()
        mode, blob = tree[path]
        if mode not in REGULAR:
            continue
        for target, first_beside in includes(read(blob)):
            for found in resolve_include(paths, path, target, first_beside):
                closure.add(found)
                if found not in seen:
                    seen.add(found)
                    todo.append(found)
    return closure


def kind_of(path: str) -> Optional[str]:
    """Classify a path.

    Parameters
    ----------
    path : str
        Path in the repository.

    Returns
    -------
    str or None
        ``"py"``, ``"cpp"``, ``"inp"``, ``"toml"``, ``"cfg"``, ``"raw"`` or ``None`` if
        unguarded. A file that C++ includes is guarded too, see ``compare``.
    """
    if any(p.fullmatch(path) for p in UNGUARDED_PATTERNS):
        return None
    for kind, patterns in KINDS:
        if any(p.fullmatch(path) for p in patterns):
            return kind
    return None


def lone_file(line: str, kind: Optional[str], mode: str, old: str, new: str) -> Changes:
    """Describe an added or deleted file, as a check if it is only pytest settings.

    Parameters
    ----------
    line : str
        The description, ``"file added"`` or ``"file deleted"``.
    kind : str or None
        Kind of the path, see ``kind_of``.
    mode : str
        Git file mode of the file that exists.
    old, new : str
        Content of the file on each side, empty where it does not exist.

    Returns
    -------
    Changes
        The description; a check if a regular ``pyproject.toml`` or
        ``setup.cfg`` differs from an empty one only in the pytest settings.
    """
    changes = Changes([line])
    if mode in REGULAR and kind == "toml":
        changes.checks = compare_toml(old, new).checks
    elif mode in REGULAR and kind == "cfg":
        changes.checks = compare_cfg(old, new).checks
    return changes


def compare(repo: Path, base: str, head: str) -> Dict[str, Changes]:
    """Find every semantic change in the guarded content between two commits.

    Parameters
    ----------
    repo : Path
        Repository holding both commits.
    base : str
        The commit before.
    head : str
        The commit after.

    Returns
    -------
    dict
        Path to the lines describing what changed in it; empty if nothing did.
    """
    old_tree, new_tree = list_tree(repo, base), list_tree(repo, head)
    texts: Dict[str, str] = {}

    def read(blob: str) -> str:
        """Read a blob as text, once."""
        if blob not in texts:
            texts.update(read_blobs(repo, [blob]))
        return texts[blob]

    # Every C++ file is read for its includes: fetch them with one process
    texts.update(
        read_blobs(
            repo,
            [
                blob
                for tree in (old_tree, new_tree)
                for path, (mode, blob) in tree.items()
                if mode in REGULAR and any(x.fullmatch(path) for x in CPP_PATTERNS)
            ],
        )
    )
    # A file a C++ file includes is part of the code whatever its extension
    included = include_closure(old_tree, read) | include_closure(new_tree, read)
    report: Dict[str, Changes] = {}
    for path in sorted(set(old_tree) | set(new_tree)):
        kind = kind_of(path)
        if path in included and kind != "cpp":
            kind = "raw"
        if kind is None or old_tree.get(path) == new_tree.get(path):
            continue
        old_mode, old_blob = old_tree.get(path, ("", ""))
        new_mode, new_blob = new_tree.get(path, ("", ""))
        changes = Changes()
        if path not in new_tree:
            changes = lone_file("file deleted", kind, old_mode, read(old_blob), "")
        elif path not in old_tree:
            # A new file in guarded scope is a change too: a new local header can
            # shadow an include, a new input or workflow changes what runs
            changes = lone_file("file added", kind, new_mode, "", read(new_blob))
        else:
            if old_mode != new_mode:
                changes.append(f"file mode {old_mode} -> {new_mode}")
            if "160000" in (old_mode, new_mode):
                changes.append("submodule changed")
            elif old_blob != new_blob:
                old, new = read(old_blob), read(new_blob)
                if old_mode not in REGULAR or new_mode not in REGULAR:
                    # A symlink's text is its target, not code
                    changes += compare_raw(old, new)
                elif kind == "cpp":
                    changes += compare_cpp(old, new)
                elif kind == "inp":
                    changes += compare_inp(old, new)
                elif kind == "py":
                    changes += compare_python(old, new)
                elif kind == "toml":
                    found = compare_toml(old, new)
                    changes += found
                    changes.checks = found.checks and len(changes) == len(found)
                elif kind == "cfg":
                    found = compare_cfg(old, new)
                    changes += found
                    changes.checks = found.checks and len(changes) == len(found)
                else:
                    changes += compare_raw(old, new)
        if changes:
            report[path] = changes
    return report


def printable(text: str) -> str:
    r"""Spell undecodable bytes and control characters as escapes (``\udc89``, ``\n``).

    Parameters
    ----------
    text : str
        A path or a report line, decoded with ``surrogateescape``.

    Returns
    -------
    str
        Text that any output encoding can write.
    """
    escaped = text.encode("ascii", "backslashreplace").decode("ascii")
    return "".join(
        char if char.isprintable() else char.encode("unicode_escape").decode("ascii")
        for char in escaped
    )


def is_check(path: str, changes: Changes) -> bool:
    """Tell whether a guarded path checks the numerics instead of computing them.

    Parameters
    ----------
    path : str
        Guarded path in the repository.
    changes : Changes
        What changed in it.

    Returns
    -------
    bool
        True for the workflows and other files of ``.github/``, the harness
        folders, pytest and tox settings, any ``conftest.py``, and a
        ``pyproject.toml`` or ``setup.cfg`` in which only pytest settings
        differ.
    """
    return changes.checks or any(p.fullmatch(path) for p in CHECK_PATTERNS)


def main(argv: Optional[List[str]] = None) -> int:
    """Print the changes between two commits.

    Parameters
    ----------
    argv : list, optional
        Command line arguments, ``sys.argv[1:]`` by default.

    Returns
    -------
    int
        1 if guarded content changed, 0 if not.
    """
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("base", help="commit before the change")
    parser.add_argument("head", help="commit after the change")
    parser.add_argument("--repo", type=Path, default=Path("."))
    args = parser.parse_args(argv)
    report = compare(args.repo, args.base, args.head)
    for path, changes in report.items():
        print(printable(path))
        for change in changes:
            print(f"  {printable(change)}")
    checks = sum(is_check(path, changes) for path, changes in report.items())
    if report:
        print()
        if len(report) > checks:
            print(
                f"Numerics changed in {len(report) - checks} file(s): consent needed."
            )
        if checks:
            print(
                f"The checks of the numerics changed in {checks} file(s) (the guard, "
                "the harness, its references or a workflow): consent needed."
            )
        return 1
    print("No change of the numerics.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
