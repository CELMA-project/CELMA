"""Tests of the numerics guard on the real history of the repository.

Needs the full history (``fetch-depth: 0`` in CI). Synthetic changes are made
as commits built with git plumbing on top of ``HEAD``, so the work tree and the
refs are never touched.
"""

import os
import re
import subprocess  # nosec
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import approval
import guard
import pytest

ROOT = Path(__file__).resolve().parents[2]
ENV = {
    "GIT_AUTHOR_NAME": "t",
    "GIT_AUTHOR_EMAIL": "t@example.com",
    "GIT_COMMITTER_NAME": "t",
    "GIT_COMMITTER_EMAIL": "t@example.com",
}
FORMATTING_ONLY = "b359f167"
FORMATTING_ONLY_2 = "4b1ad55f"
PORT = "f812d33e"


def run_git(*args: str, env: Dict[str, str] = ENV, data: bytes = b"") -> str:
    """Run git in the repository and return its output."""
    done = subprocess.run(  # nosec
        ["git", "-C", str(ROOT), *args],
        input=data,
        stdout=subprocess.PIPE,
        check=True,
        env={**os.environ, **env},
    )
    return done.stdout.decode().strip()


def commit_with(edits: Dict[str, str], parent: str = "HEAD") -> str:
    """Make a commit on top of HEAD with some files replaced.

    Parameters
    ----------
    edits : dict
        Path to the new content.
    parent : str
        Commit to build on.

    Returns
    -------
    str
        Id of the new commit.
    """
    with tempfile.TemporaryDirectory() as tmp:
        env = {**ENV, "GIT_INDEX_FILE": str(Path(tmp) / "index")}
        run_git("read-tree", parent, env=env)
        for path, content in edits.items():
            blob = run_git("hash-object", "-w", "--stdin", data=content.encode())
            run_git(
                "update-index", "--add", "--cacheinfo", f"100644,{blob},{path}", env=env
            )
        tree = run_git("write-tree", env=env)
    return run_git("commit-tree", tree, "-p", parent, "-m", "synthetic")


def read_head(path: str) -> str:
    """Read a file at HEAD."""
    return run_git("show", f"HEAD:{path}")


def have(commit: str) -> bool:
    """Tell whether a commit is in the history."""
    return (
        subprocess.run(  # nosec
            ["git", "-C", str(ROOT), "cat-file", "-e", commit + "^{commit}"],
            check=False,
        ).returncode
        == 0
    )


def test_port_commit_fails_and_reports_the_ddz_change(capsys):
    """The commit that moved [ddz] to [mesh:ddz] is a numerics change."""
    assert have(PORT), "the history is shallow: fetch with depth 0"
    report = guard.compare(ROOT, PORT + "^", PORT)
    assert report
    lines = report["celma/CSDXNyScan/BOUT.inp"]
    assert "ddz:first FFT -> (absent)" in " ".join(lines)
    assert "mesh:ddz:first (absent) -> C2" in " ".join(lines)
    assert guard.main(["--repo", str(ROOT), PORT + "^", PORT]) == 1
    assert "celma/CSDXNyScan/BOUT.inp" in capsys.readouterr().out


def test_formatting_only_commits_pass():
    """Whitespace, comments and include order are no change of the C++."""
    assert have(FORMATTING_ONLY), "the history is shallow: fetch with depth 0"
    assert have(FORMATTING_ONLY_2), "the history is shallow: fetch with depth 0"
    # The clang-format commit also added a hook to .pre-commit-config.yaml,
    # which is lint configuration and not guarded; every C++ file in it is
    # formatting only
    assert guard.compare(ROOT, FORMATTING_ONLY + "^", FORMATTING_ONLY) == {}
    # A commit that only reformats one C++ file passes as a whole
    assert guard.compare(ROOT, FORMATTING_ONLY_2 + "^", FORMATTING_ONLY_2) == {}
    args = ["--repo", str(ROOT), FORMATTING_ONLY_2 + "^", FORMATTING_ONLY_2]
    assert guard.main(args) == 0
    assert (
        guard.main(["--repo", str(ROOT), FORMATTING_ONLY + "^", FORMATTING_ONLY]) == 0
    )


def test_boundary_condition_change_fails():
    """Neumann to Dirichlet at the outer x boundary is reported."""
    path = "celma/CSDXNyScan/BOUT.inp"
    text = read_head(path)
    assert "bndry_xout = neumann_o4(0.0)" in text
    new = text.replace(
        "bndry_xout = neumann_o4(0.0)", "bndry_xout = dirichlet_o4(0.0)", 1
    )
    report = guard.compare(ROOT, "HEAD", commit_with({path: new}))
    assert list(report) == [path]
    assert "bndry_xout" in report[path][0]
    assert "neumann_o4(0.0) -> dirichlet_o4(0.0)" in report[path][0]


def test_stencil_edit_fails():
    """Changing a coefficient of a stencil in ownOperators.cxx is reported."""
    path = "common/BOUTExtensions/src/ownOperators.cxx"
    text = read_head(path)
    old = "4.0 * DDXPhi(ghostIndX - 3, yInd, zInd)"
    assert old in text
    report = guard.compare(
        ROOT,
        "HEAD",
        commit_with(
            {path: text.replace(old, "5.0 * DDXPhi(ghostIndX - 3, yInd, zInd)", 1)}
        ),
    )
    assert list(report) == [path]
    assert "4.0" in report[path][0] and "5.0" in report[path][0]


@pytest.mark.parametrize(
    ("path", "edit"),
    [
        (
            "celma/CSDXNyScan/BOUT.inp",
            lambda t: t.replace("first = FFT", "first   =   FFT # x", 1),
        ),
        ("celma/CSDXNyScan/BOUT.inp", lambda t: "# new comment\n" + t),
        (
            "common/BOUTExtensions/src/ownOperators.cxx",
            lambda t: "// a comment\n" + t.replace("(", " ( ", 5),
        ),
    ],
)
def test_harmless_edits_pass(path, edit):
    """Comments, spacing and spelling of the same value are not changes."""
    text = read_head(path)
    assert guard.compare(ROOT, "HEAD", commit_with({path: edit(text)})) == {}


def test_deleted_and_added_files_in_guarded_scope_fail():
    """A deleted guarded file trips, and so does a new one."""
    added = commit_with({"celma/newFile.cxx": "int x;\n"})
    assert guard.compare(ROOT, "HEAD", added) == {"celma/newFile.cxx": ["file added"]}
    for path in (
        "MES/shadow/ownOperators.hxx",
        "tests/numerics/conftest.py",
        ".github/workflows/extra.yml",
        "celma/NewScan/BOUT.inp",
        "newdir/CMakeLists.txt",
        "tests/regression/new-reference.json",
    ):
        report = guard.compare(ROOT, "HEAD", commit_with({path: "x\n"}))
        assert report == {path: ["file added"]}
    assert guard.compare(ROOT, "HEAD", commit_with({"README.md": "x\n"})) == {}
    with tempfile.TemporaryDirectory() as tmp:
        env = {**ENV, "GIT_INDEX_FILE": str(Path(tmp) / "index")}
        run_git("read-tree", "HEAD", env=env)
        run_git("update-index", "--force-remove", "celma/celma.cxx", env=env)
        tree = run_git("write-tree", env=env)
    deleted = run_git("commit-tree", tree, "-p", "HEAD", "-m", "synthetic")
    assert guard.compare(ROOT, "HEAD", deleted) == {"celma/celma.cxx": ["file deleted"]}


def test_every_workflow_and_compiler_flags_are_guarded():
    """Any edit of a workflow, the pinned image included, or of a CMakeLists."""
    for workflow in (".github/workflows/test.yml", ".github/workflows/image.yml"):
        text = read_head(workflow)
        assert list(
            guard.compare(ROOT, "HEAD", commit_with({workflow: text + "# x\n"}))
        ) == [workflow]
    assert guard.kind_of(".github/workflows/brand-new.yml") == "raw"
    flags = read_head("CMakeLists.txt") + "\nadd_compile_options(-ffast-math)\n"
    assert "CMakeLists.txt" in guard.compare(
        ROOT, "HEAD", commit_with({"CMakeLists.txt": flags})
    )


@pytest.mark.parametrize(
    "path",
    [
        "celma/CSDXNyScan/deep/model.cxx",
        "celma/sub/a.hpp",
        "celmaWithBoussinesqApprox/x/y/z.h",
        "common/BOUTExtensions/src/new.cpp",
        "common/BOUTExtensions/include/new.cc",
        "MES/a/b/c/case.cxx",
        "MES/a/header.hxx",
    ],
)
def test_cpp_in_subdirectories_and_all_extensions_is_guarded(path):
    """Every C++ extension in any depth of a guarded folder is compared."""
    assert guard.kind_of(path) == "cpp"
    base = commit_with({path: "int x = 1;\n"})
    assert guard.compare(ROOT, base, commit_with({path: "int x = 2;\n"}, base))
    assert not guard.compare(ROOT, base, commit_with({path: "int  x=1; // c\n"}, base))


def test_new_include_is_a_change_but_reordering_is_not():
    """A new header from a model is a change; the order of includes is not."""
    path = "celma/celma.cxx"
    text = read_head(path)
    assert guard.compare(
        ROOT, "HEAD", commit_with({path: '#include "extra/newScheme.hxx"\n' + text})
    )
    lines = text.split("\n")
    includes = [i for i, x in enumerate(lines) if x.startswith("#include")]
    assert len(includes) >= 2
    lines[includes[0]], lines[includes[1]] = lines[includes[1]], lines[includes[0]]
    assert guard.compare(ROOT, "HEAD", commit_with({path: "\n".join(lines)})) == {}


def test_escaped_quote_does_not_end_a_string_in_an_input_file():
    """A comment sign after an escaped quote is still inside the string."""
    line = 'name = "a\\"b # c"  # the comment'
    assert guard.strip_inp_comment(line).strip() == 'name = "a\\"b # c"'
    old = 'name = "a\\"b # c"\n'
    new = 'name = "a\\"b # d"\n'
    assert guard.compare_inp(old, new) == ['name "a\\"b # c" -> "a\\"b # d"']
    assert guard.compare_inp(old, old.rstrip() + " # more\n") == []


ALLOWED = ["approver"]
AGENT = "r3becc4-agent"
HEAD = "a" * 40
BASE = "b" * 40


def event(action: str, sender: str, label: str = approval.LABEL) -> Dict[str, Any]:
    """Build a pull request event payload."""
    return {
        "action": action,
        "sender": {"login": sender},
        "label": {"name": label},
        "pull_request": {
            "head": {"sha": HEAD},
            "base": {"sha": BASE, "ref": "main"},
        },
        "statuses": [{"context": "numerics-approval", "state": "success"}],
    }


def live_pr(**changes: Any) -> Dict[str, Any]:
    """Build the pull request as the API shows it now, by default as approved."""
    live = {
        "state": "open",
        "labels": [{"name": approval.LABEL}],
        "head": {"sha": HEAD},
        "base": {"sha": BASE, "ref": "main"},
    }
    live.update(changes)
    return live


def decided(
    payload: Dict[str, Any],
    actor: str = "approver",
    live: Optional[Dict[str, Any]] = None,
) -> bool:
    """Decide a pull request run."""
    live = live_pr() if live is None else live
    return approval.pull_request_approved(payload, actor, live, ALLOWED)


def test_fresh_label_by_the_approver_passes():
    """The approver applies the label and starts the run: approved."""
    assert decided(event("labeled", "approver"))
    assert decided(event("labeled", "Approver"), actor="APPROVER")


@pytest.mark.parametrize(
    ("actor", "live"),
    [
        ("approver", live_pr(labels=[])),  # replay after the label was removed
        ("approver", live_pr(labels=[{"name": "bug"}])),
        ("approver", live_pr(state="closed")),
        ("approver", live_pr(head={"sha": "c" * 40})),  # replay after a push
        ("approver", live_pr(base={"sha": "c" * 40, "ref": "main"})),  # base moved
        ("approver", live_pr(base={"sha": BASE, "ref": "release"})),  # retargeted
        ("approver", {}),  # no live data
        (AGENT, live_pr()),  # the agent re-ran the old approval run
        ("", live_pr()),
    ],
)
def test_replay_of_the_approval_event_fails_when_the_pull_request_moved(actor, live):
    """A re-run replays the old event, so the live pull request and actor decide."""
    assert not decided(event("labeled", "approver"), actor=actor, live=live)


def test_queued_run_fails_after_an_earlier_run_deleted_the_label():
    """The label was dropped by an earlier run: a queued labeled run fails."""
    dropped = live_pr(labels=[])
    assert not decided(event("labeled", "approver"), live=dropped)


@pytest.mark.parametrize(
    "payload",
    [
        event("labeled", AGENT),  # the agent applies the label
        event("labeled", "approver", label="bug"),  # another label
        event("synchronize", "approver"),  # a push after the label
        event("reopened", "approver"),  # close and reopen
        event("edited", "approver"),  # retarget
        event("opened", "approver"),
        event("unlabeled", "approver"),
        event("labeled", ""),
    ],
)
def test_every_other_event_fails_and_a_forged_status_is_not_read(payload):
    """Nothing but the approver applying the label approves."""
    assert not decided(payload)


def run(**changes: Any) -> Dict[str, Any]:
    """Build a workflow run as the API lists it, by default an approving one."""
    title = (
        f"numerics-guard event=pull_request_target action=labeled pr=7 "
        f"head={HEAD} base={BASE} approval=true"
    )
    entry = {
        "event": "pull_request_target",
        "status": "completed",
        "conclusion": "success",
        "run_number": 10,
        "display_title": title,
        "actor": {"login": "approver"},
        "triggering_actor": {"login": "approver"},
    }
    entry.update(changes)
    return entry


def later(
    action: str, number: int = 11, conclusion: str = "failure", **changes: Any
) -> Dict[str, Any]:
    """Build a later run of the workflow for the same pull request."""
    title = run()["display_title"].replace("action=labeled", f"action={action}")
    return run(run_number=number, conclusion=conclusion, display_title=title, **changes)


MERGED = "f" * 40
PULLS = [
    {
        "number": 7,
        "head": {"sha": HEAD},
        "base": {"ref": "main"},
        "merge_commit_sha": MERGED,
        "labels": [{"name": approval.LABEL}],
    }
]


def pushed(runs, pulls=PULLS, base=BASE, after=MERGED, branch="main"):
    """Decide a push with the approvers of these tests."""
    return approval.push_approved(
        runs, pulls, ALLOWED, approval.Push(base, after, branch)
    )


def test_push_passes_with_the_approvers_latest_run_for_head_and_base():
    """The approval run is the latest for the merged head and base."""
    assert pushed([run()])
    assert pushed([run(run_number=3, conclusion="failure"), run()])


@pytest.mark.parametrize(
    "runs",
    [
        [run(actor={"login": AGENT}, triggering_actor={"login": AGENT})],
        [run(triggering_actor={"login": AGENT})],  # the agent re-ran it
        [run(actor={"login": AGENT})],
        [run(event="pull_request")],  # a copy of the workflow on the branch
        [run(event="push")],
        [run(conclusion="failure")],
        [run(status="in_progress", conclusion=None)],
        [run(display_title=run()["display_title"].replace(HEAD, "c" * 40))],
        [run(display_title=run()["display_title"].replace(BASE, "c" * 40))],
        [run(display_title=run()["display_title"].replace("pr=7", "pr=8"))],
        [run(display_title=run()["display_title"].replace("labeled", "synchronize"))],
        [run(display_title=run()["display_title"] + " head=" + HEAD)],
        [run(display_title="numerics-guard approval=true")],
        # a crafted label name cannot reach the title: only true or false does
        [run(display_title=run()["display_title"] + " label=" + approval.LABEL)],
        [run(display_title=run()["display_title"].replace("true", "numerics"))],
        [],
        # events after the approval void it, whatever their outcome
        [run(), later("unlabeled")],
        [run(), later("synchronize")],
        [run(), later("edited")],
        [run(), later("reopened", conclusion="success")],
    ],
)
def test_push_fails_without_the_approvers_own_latest_run(runs):
    """A run by the agent, of another event, head, base or label, or a later run."""
    assert not pushed(runs)


def test_push_fails_if_head_base_or_label_differ_at_the_merge():
    """A push after the approval changed the head; main moved; the label was off."""
    other_head = [
        {"number": 7, "head": {"sha": "d" * 40}, "labels": PULLS[0]["labels"]}
    ]
    assert not pushed([run()], other_head)
    assert not pushed([run()], [])
    assert not pushed([run()], base="e" * 40)
    no_label = [{"number": 7, "head": {"sha": HEAD}, "labels": []}]
    assert not pushed([run()], no_label)
    assert not pushed([run()], [{"number": 7, "head": {"sha": HEAD}}])


def test_push_fails_for_a_pull_request_that_was_not_merged_into_this_push():
    """The pull request must be merged into the pushed branch, as the pushed commit."""
    elsewhere = [{**PULLS[0], "base": {"ref": "release"}}]
    assert not pushed([run()], elsewhere)
    assert not pushed([run()], branch="release")
    other_commit = [{**PULLS[0], "merge_commit_sha": "9" * 40}]
    assert not pushed([run()], other_commit)
    assert not pushed([run()], after="9" * 40)
    assert not pushed([run()], after="")
    assert not pushed([run()], [{k: v for k, v in PULLS[0].items() if k != "base"}])


def test_run_name_has_no_free_text_field():
    """The title is event, action, numbers, shas and a boolean, nothing a user types."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    assert "github.event.label.name }}" not in text
    assert (
        "approval=${{ github.event.label.name == 'numerics-change-approved' }}" in text
    )


def test_the_scripts_of_the_push_path_come_from_the_base():
    """The workflow extracts guard.py and approval.py from git and runs them -I."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    assert 'git show "$TRUSTED:tests/numerics/$script"' in text
    assert text.count("python3 ") == text.count("python3 -I")
    assert "python3 tests/" not in text
    assert "cd tests/numerics" not in text


def test_line_splicing_cannot_hide_an_include_or_a_token():
    """A directive split by a backslash is seen whole, a splice alone is no change."""
    path = "celma/celma.cxx"
    text = read_head(path)
    for hidden in ('#\\\ninclude "evil.hxx"\n', '# \\ \n include "evil.hxx"\n'):
        report = guard.compare(ROOT, "HEAD", commit_with({path: hidden + text}))
        assert report[path], hidden
    assert guard.compare_cpp("int x = 1;\n", "int x = \\\n1;\n") == []
    assert guard.compare_cpp("int x = 1;\n", "int x = \\\n2;\n")
    assert guard.compare_cpp("#define A 1\n", "#def\\\nine A 2\n")
    assert guard.compare_cpp("#include <a>\n", "%:include <b>\n")


def test_input_file_continuations_are_not_dropped():
    """A continued line is read both ways, so a hidden option shows."""
    old = "x = 1\ny = 5\n"
    new = "x = 1 \\\ny = 5\n"
    assert guard.compare_inp(old, new)
    assert guard.compare_inp(old, old) == []
    assert guard.compare_inp("a = 1\n", "a = 1 \\\n\n")
    path = "celma/CSDXNyScan/BOUT.inp"
    edited = read_head(path).replace("nx = 32", "nx = 32 \\\n+ 0", 1)
    assert guard.compare(ROOT, "HEAD", commit_with({path: edited}))


def test_digit_separators_do_not_open_character_literals():
    """A comment after 100'000 is a comment, a prefixed char literal is one."""
    plain = "int n = 100'000;\nint k = 1;\n"
    commented = "int n = 100'000; // it's a comment\nint k = 1; /* don't */\n"
    assert guard.compare_cpp(plain, commented) == []
    assert guard.compare_cpp(plain, plain.replace("k = 1", "k = 2"))
    assert guard.compare_cpp("char c = L'a';\n", "char c = L'a'; // it's\n") == []
    assert guard.compare_cpp("char c = L'a';\n", "char c = L'b';\n")
    assert guard.compare_cpp("int n = 0x1'F;\n", "int n = 0x1'E;\n")


def test_input_lines_without_equals_sign_and_duplicate_keys_count():
    """A multi-line expression and a repeated key are compared whole."""
    base = "[a]\nx = (1 +\n  2)\ny = 1\n"
    assert guard.compare_inp(base, base) == []
    assert guard.compare_inp(base, base.replace("  2)", "  3)"))  # continuation
    assert guard.compare_inp(base, base.replace("  2)", ""))  # line removed
    # a positional line before any option of the section
    assert guard.compare_inp("[a]\ny = 1\n", "[a]\nstray\ny = 1\n")
    # a duplicate key added, changed, removed: the last value no longer hides
    assert guard.compare_inp("[a]\ny = 1\n", "[a]\ny = 1\ny = 1\n")
    assert guard.compare_inp("[a]\ny = 1\ny = 2\n", "[a]\ny = 1\ny = 3\n")
    assert guard.compare_inp("[a]\ny = 1\ny = 2\n", "[a]\ny = 2\n")
    assert guard.compare_inp("[a]\ny = 9\ny = 2\n", "[a]\ny = 2\n")
    assert guard.compare_inp("[a]\ny = 1\n", "[a]\ny = 1\n[a]\ny = 1\n")
    assert guard.parse_inp("[a]\ny = 1\ny = 2\n") == {"a:y": [1.0, 2.0]}
    path = "celma/CSDXNyScan/BOUT.inp"
    text = read_head(path)
    doubled = text.replace("first = FFT", "first = FFT\nfirst = C2", 1)
    assert guard.compare(ROOT, "HEAD", commit_with({path: doubled}))


def test_semicolon_is_not_a_comment_in_an_input_file():
    """Text after a semicolon is part of the value, so it cannot hide a change."""
    assert guard.compare_inp("y = 1\n", "y = 1 ; z = 2\n")
    assert guard.compare_inp("y = 1 # c\n", "y = 1 # d\n") == []


@pytest.mark.parametrize(
    "value",
    ["1_000", " inf", "inf", "nan", "1e3 x", "0x10", "1,5", "١٢٣", "1e", "--1"],
)
def test_only_plain_decimals_are_numbers_in_an_input_file(value):
    """float() accepts spellings a reader may not, so those stay text and trip."""
    assert guard.compare_inp("n = 1000\n", f"n = {value}\n")
    assert guard.parse_inp(f"n = {value}\n")["n"] == [value.strip()]


def test_equal_decimal_spellings_are_the_same_number():
    """Decimal and exponent spellings of one number are no change."""
    for other in ("1000", "1000.0", "1e3", "1.0E+3", "+1000", "10e2"):
        assert guard.compare_inp("n = 1000\n", f"n = {other}\n") == []


def test_cpp_is_guarded_anywhere_and_mode_changes_trip():
    """C++ in any folder is guarded; a mode or symlink change on a guarded path trips."""
    for path in ("tools/x.cxx", "tests/radialLowPass/a.hxx", "top.cpp", "a/b/c/d.H"):
        assert guard.kind_of(path) == "cpp", path
    assert guard.kind_of("tools/readme.md") is None
    path = "celma/celma.cxx"
    blob = run_git("rev-parse", f"HEAD:{path}")
    with tempfile.TemporaryDirectory() as tmp:
        env = {**ENV, "GIT_INDEX_FILE": str(Path(tmp) / "index")}
        run_git("read-tree", "HEAD", env=env)
        run_git("update-index", "--cacheinfo", f"100755,{blob},{path}", env=env)
        executable = run_git(
            "commit-tree", run_git("write-tree", env=env), "-p", "HEAD", "-m", "mode"
        )
        link = run_git("hash-object", "-w", "--stdin", data=b"../elsewhere.cxx")
        run_git("update-index", "--cacheinfo", f"120000,{link},{path}", env=env)
        symlink = run_git(
            "commit-tree", run_git("write-tree", env=env), "-p", "HEAD", "-m", "link"
        )
    mode = guard.compare(ROOT, "HEAD", executable)
    assert mode == {path: ["file mode 100644 -> 100755"]}
    assert any("120000" in x for x in guard.compare(ROOT, "HEAD", symlink)[path])


def test_rebase_and_merge_of_a_multi_commit_pull_request():
    """BEFORE..AFTER spans all rebased commits; the approval is for that base."""
    first = commit_with(
        {
            "celma/CSDXNyScan/BOUT.inp": read_head("celma/CSDXNyScan/BOUT.inp")
            + "\nextra = 1\n"
        }
    )
    second = commit_with({"celma/extra.cxx": "int x;\n"}, first)
    third = commit_with({"README.md": "x\n"}, second)
    report = guard.compare(ROOT, "HEAD", third)
    assert set(report) == {"celma/CSDXNyScan/BOUT.inp", "celma/extra.cxx"}
    before, after = BASE, MERGED
    pull = {**PULLS[0], "merge_commit_sha": after}
    assert pushed([run()], [pull], base=before, after=after)
    # main moved between the approval and the merge: the base differs
    assert not pushed([run()], [pull], base="e" * 40, after=after)
    # the rebase made the last commit the merge commit, not an earlier one
    assert not pushed([run()], [pull], base=before, after="1" * 40)


def test_the_push_path_reads_every_page_of_associated_pull_requests():
    """A commit with many associated pull requests is read whole."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    assert 'gh api --paginate "repos/$REPO/commits/$AFTER/pulls' in text


@pytest.mark.parametrize(
    "path",
    [
        "pyproject.toml",
        "tests/sub/pyproject.toml",
        "setup.cfg",
        "pytest.ini",
        "tox.ini",
        "conftest.py",
        "tests/regression/conftest.py",
        ".github/actions/local/action.yml",
        ".github/CODEOWNERS",
    ],
)
def test_what_pytest_reads_is_guarded(path):
    """Test runner settings, conftest files and everything under .github trip.

    The lint configuration is not guarded: no check of the numbers runs it.
    """
    assert guard.kind_of(path) is not None
    report = guard.compare(ROOT, "HEAD", commit_with({path: "x\n"}))
    assert list(report) == [path]  # added, or the content changed if it exists
    assert guard.kind_of(".clang-format") is None
    assert guard.kind_of(".pre-commit-config.yaml") is None


def test_raw_string_literals_are_one_token():
    """Comment signs and quotes inside R"(...)" do not start comments or strings."""
    plain = 'const char *s = R"(")"; int k = 1;\n'
    assert guard.compare_cpp(plain, plain.rstrip() + " // c\n") == []
    assert guard.compare_cpp(plain, plain.replace("k = 1", "k = 2"))
    slash = 'auto s = R"x(a // b /* c)x"; int k = 1; /* gone */\n'
    assert guard.compare_cpp(slash, slash.replace(" /* gone */", "")) == []
    assert guard.compare_cpp(slash, slash.replace("a //", "b //"))
    assert guard.compare_cpp(slash, slash.replace("k = 1", "k = 2"))
    for prefix in ("u8R", "uR", "UR", "LR"):
        text = f'auto s = {prefix}"(a /* b)"; int k = 1; // c\n'
        assert guard.compare_cpp(text, text.replace("k = 1", "k = 2"))
        assert guard.compare_cpp(text, text.replace(" // c", "")) == []
    # a multi-line literal with an include-looking line is data, not an include
    multi = 'auto s = R"(\n#include <x>\n)";\nint k = 1;\n'
    assert not any(t == "include" for t, _ in guard.cpp_tokens(multi))
    assert guard.compare_cpp(multi, multi.replace("<x>", "<y>"))
    # an identifier ending in R is not a prefix
    assert guard.cpp_tokens('x = fooR"(a)";')[2] == ("fooR", 1)


def test_include_blocks_sort_but_an_include_cannot_move_past_code():
    """clang-format sorts adjacent includes; a move past a macro changes meaning."""
    block = "#include <b>\n#include <a>\nint k;\n"
    assert guard.compare_cpp(block, "#include <a>\n#include <b>\nint k;\n") == []
    moved = "#include <b>\n#define X 1\n#include <a>\nint k;\n"
    swapped = "#include <b>\n#include <a>\n#define X 1\nint k;\n"
    assert guard.compare_cpp(moved, swapped)
    # a blank line splits blocks, so an include moved across it is a change
    split = "#include <a>\n\n#include <b>\n"
    assert guard.compare_cpp(split, "#include <b>\n\n#include <a>\n")
    assert guard.compare_cpp("int k;\n", "#include <new.hxx>\nint k;\n")


def test_header_guards_are_not_ignored():
    """A guard whose name collides with a defined macro switches a file off."""
    body = "int k;\n"
    guarded = "#ifndef A_H\n#define A_H\nint k;\n#endif\n"
    assert guard.compare_cpp(body, guarded)
    assert guard.compare_cpp(guarded, guarded.replace("A_H", "STRING_H"))
    assert guard.compare_cpp(guarded, body)
    assert guard.compare_cpp(guarded, guarded.replace("#endif", "#endif  // A_H")) == []


def test_numbers_that_overflow_stay_text():
    """1e400 and 1e999 are both inf as floats, so they must not compare equal."""
    assert guard.compare_inp("n = 1e400\n", "n = 1e999\n")
    assert guard.compare_inp("n = 1e400\n", "n = 1e400\n") == []


def test_another_label_event_is_not_an_event_of_the_approval():
    """Labels other than the approval label are recognised by their payload."""
    assert approval.is_other_label_event(event("labeled", "someone", label="bug"))
    assert approval.is_other_label_event(event("unlabeled", "someone", label="bug"))
    assert not approval.is_other_label_event(event("labeled", "approver"))
    assert not approval.is_other_label_event(event("unlabeled", "approver"))
    assert not approval.is_other_label_event(event("synchronize", "approver"))


def test_runs_for_another_label_do_not_void_the_push_approval():
    """A label other than the approval label leaves the approval the latest run."""
    other = {"approval": "false"}
    for action in ("labeled", "unlabeled"):
        title = run()["display_title"].replace("action=labeled", f"action={action}")
        title = title.replace("approval=true", "approval=false")
        newer = run(run_number=11, conclusion="failure", display_title=title, **other)
        assert pushed([run(), newer])
    assert not pushed([run(), later("unlabeled")])


def live_now(**changes: Any) -> Dict[str, Any]:
    """Build the live pull request with its number, by default approved."""
    return live_pr(number=7, **changes)


def test_read_of_the_live_pull_request_keeps_the_approval():
    """A run for another label only re-reads: it passes while the approval holds."""
    assert approval.pull_request_read([run()], live_now(), ALLOWED)
    assert not approval.pull_request_read([], live_now(), ALLOWED)
    assert not approval.pull_request_read([run()], live_now(labels=[]), ALLOWED)
    assert not approval.pull_request_read([run()], live_now(state="closed"), ALLOWED)
    moved = live_now(head={"sha": "c" * 40})
    assert not approval.pull_request_read([run()], moved, ALLOWED)
    assert not approval.pull_request_read(
        [run(), later("synchronize")], live_now(), ALLOWED
    )


def test_a_base_that_lags_main_is_compared_by_the_change_it_makes():
    """The approval holds when the base sha differs but the change is the same."""
    seen = []

    def covers(approved: str, now: str, head: str) -> bool:
        seen.append((approved, now, head))
        return True

    lagging = "d" * 40
    assert not pushed([run()], base=lagging)
    assert approval.push_approved(
        [run()], PULLS, ALLOWED, approval.Push(lagging, MERGED, "main"), covers
    )
    assert seen == [(BASE, lagging, HEAD)]
    assert not approval.push_approved(
        [run()],
        PULLS,
        ALLOWED,
        approval.Push(lagging, MERGED, "main"),
        lambda *_: False,
    )
    other_head = [{**PULLS[0], "head": {"sha": "c" * 40}}]
    assert not approval.push_approved(
        [run()], other_head, ALLOWED, approval.Push(BASE, MERGED, "main"), covers
    )


def test_git_covers_follows_the_fork_point_of_the_head(monkeypatch):
    """The same change against a newer main is covered; a grown change is not."""
    monkeypatch.chdir(ROOT)
    older = run_git("rev-parse", "HEAD~3")
    newer = run_git("rev-parse", "HEAD")
    side = commit_with({"README.md": "side\n"}, older)
    head = commit_with({"README.md": "head\n"}, side)
    assert approval.git_covers(side, side, head)
    assert approval.git_covers(older, older, head)
    assert approval.git_covers(older, side, head) is True
    assert not approval.git_covers(side, older, head)
    assert not approval.git_covers(older, newer, "0" * 40)


@pytest.mark.parametrize(
    "number", [".5e-3", ".5", "1.5e+3", "0x1.8p-2", ".5f", "1'000.5e-3"]
)
def test_a_float_literal_is_one_token(number):
    """A literal that starts with the point is not split into two tokens."""
    tokens = [t for t, _ in guard.cpp_tokens(f"x = {number};")]
    assert tokens == ["x", "=", number, ";"]
    assert guard.compare_cpp(f"x = {number};", f"x = {number}1;")
    assert guard.cpp_tokens("a.b;")[1][0] == "."
    assert guard.cpp_tokens("a .* b;")[1][0] == ".*"


def test_a_raw_string_delimiter_cannot_hold_a_carriage_return():
    """R"a<CR>b( is not a raw string literal, as in the standard's list."""
    assert not guard.raw_string_start('R"a\rb(x)a\rb"', 1)
    assert guard.raw_string_start('R"ab(x)ab"', 1)
    tokens = [t for t, _ in guard.cpp_tokens('f(R"a\rb(x)a\rb");')]
    assert not any(t.startswith('R"a') and t.endswith('b"') for t in tokens)


def test_digraphs_are_not_replaced_inside_literals():
    """%: is # in code only, never inside a string or a character literal."""
    assert guard.compare_cpp('s = "%:";\n', 's = "#";\n')
    assert guard.compare_cpp('s = "%:%:";\n', 's = "##";\n')
    assert guard.compare_cpp('s = R"(%:)";\n', 's = R"(#)";\n')
    assert guard.compare_cpp("c = '%:';\n", "c = '#';\n")
    assert guard.compare_cpp("%:define A 1\n", "#define A 1\n") == []
    assert guard.compare_cpp("%:%:\n", "##\n") == []


def test_the_workflow_does_not_delete_the_label_for_another_label():
    """The label is dropped only on the path of an event that is not another label."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    other = text.index('approval.py" other-label "$GITHUB_EVENT_PATH"')
    read = text.index('approval.py" read')
    delete = text.index("-X DELETE")
    assert other < read < delete
    assert text[read:delete].count("exit 1") == 1


def test_the_push_check_reads_the_runs_since_the_pull_request_was_made():
    """The runs query is bounded by a date, not the whole history."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    assert text.count('"created=>=') == 2
    assert "runs?event=pull_request_target&per_page=100" not in text


def test_a_lagging_base_does_not_fail_the_live_check():
    """live.base.sha moved on after the event: the change is the same."""
    moved = live_pr(base={"sha": "d" * 40, "ref": "main"})
    assert not decided(event("labeled", "approver"), live=moved)
    assert approval.pull_request_approved(
        event("labeled", "approver"),
        "approver",
        moved,
        ALLOWED,
        lambda *_: True,
    )
    assert not approval.pull_request_approved(
        event("labeled", "approver"),
        "approver",
        live_pr(base={"sha": "d" * 40, "ref": "release"}),
        ALLOWED,
        lambda *_: True,
    )


def test_a_digit_separator_in_a_float_that_starts_with_the_point():
    """.5'000 is one number, so its quote does not open a character literal."""
    assert guard.is_digit_separator(".5'000", 2)
    tokens = [t for t, _ in guard.cpp_tokens("x = .5'000; // it's\ny = 1;")]
    assert tokens == ["x", "=", ".5'000", ";", "y", "=", "1", ";"]


def test_bytes_that_are_no_utf8_are_reported_not_a_crash(capsys):
    """A changed binary file (gzip, HDF5) gives a report line, not an exception."""
    binary = b"\x1f\x8b\x08\x00\xff".decode("utf-8", "surrogateescape")
    lines = guard.compare_raw("x\n", binary)
    assert lines[0] == "content changed (2 -> 5 bytes)"
    assert guard.printable(lines[-1]).isascii()
    path = "tests/regression/reference.json.gz"
    with tempfile.TemporaryDirectory() as tmp:
        env = {**ENV, "GIT_INDEX_FILE": str(Path(tmp) / "index")}
        run_git("read-tree", "HEAD", env=env)
        blob = run_git("hash-object", "-w", "--stdin", data=b"\x1f\x8b\xff\n")
        run_git("update-index", "--cacheinfo", f"100644,{blob},{path}", env=env)
        tree = run_git("write-tree", env=env)
    head = run_git("commit-tree", tree, "-p", "HEAD", "-m", "binary")
    assert guard.main(["--repo", str(ROOT), "HEAD", head]) == 1
    assert path in capsys.readouterr().out


# The scope of the guard, run as the workflow runs it: ``guard.py BASE HEAD``
# with python -I, on commits of a repository of its own in a temporary folder.
# That repository shares the objects of this one, and its base is main just
# before pull request #59 plus a few files the cases need.
GUARD = Path(__file__).resolve().with_name("guard.py")
SNAPSHOT = "3f7b55bb"
PR59 = "4903521a"
Content = Union[str, bytes]
Edit = Union[Content, None, Tuple[str, Content]]
Edits = Dict[str, Edit]
Read = Callable[[str], str]
EXTRA: Edits = {
    "celma/kernel.cxx": (
        '#include "coeffs.dat"\n'
        '#include "table.def"\n'
        "#include <shared/weights.txt>\n"
        '#include "late.txt"\n'
        "#include <vector>\n"
        "int x;\n"
    ),
    "celma/coeffs.dat": "1.0\n",
    "celma/table.def": '#include "nested.def"\n1.0, 2.0\n',
    "celma/nested.def": "3.0\n",
    "common/shared/weights.txt": "0.5\n",
    "celma/notes.txt": "not included anywhere\n",
    "celma/data/grid.nc": b"CDF\x01\x00\x00\x00\x00",
    ".gitmodules": '[submodule "x"]\n\tpath = x\n\turl = https://example.com/x.git\n',
}


def git_in(
    repo: Path, *args: str, data: bytes = b"", env: Optional[Dict[str, str]] = None
) -> str:
    """Run git in another repository and return its output."""
    done = subprocess.run(  # nosec
        ["git", "-C", str(repo), *args],
        input=data,
        stdout=subprocess.PIPE,
        check=True,
        env={**os.environ, **ENV, **(env or {})},
    )
    return done.stdout.decode().strip()


def build(repo: Path, parent: str, edits: Edits) -> str:
    """Make a commit in ``repo`` on top of ``parent`` with some files replaced.

    Parameters
    ----------
    repo : Path
        Repository.
    parent : str
        Commit to build on.
    edits : dict
        Path to the new content, ``None`` to delete the file, or a tuple of a
        git file mode and the content (``120000`` for a symlink).

    Returns
    -------
    str
        Id of the new commit.
    """
    with tempfile.TemporaryDirectory() as tmp:
        env = {"GIT_INDEX_FILE": str(Path(tmp) / "index")}
        git_in(repo, "read-tree", parent, env=env)
        for path, edit in edits.items():
            if edit is None:
                git_in(repo, "update-index", "--force-remove", path, env=env)
                continue
            mode, content = edit if isinstance(edit, tuple) else ("100644", edit)
            data = content.encode() if isinstance(content, str) else content
            # A submodule is a commit id, not content
            blob = (
                str(content)
                if mode == "160000"
                else git_in(repo, "hash-object", "-w", "--stdin", data=data)
            )
            git_in(
                repo,
                "update-index",
                "--add",
                "--cacheinfo",
                f"{mode},{blob},{path}",
                env=env,
            )
        tree = git_in(repo, "write-tree", env=env)
    return git_in(repo, "commit-tree", tree, "-p", parent, "-m", "synthetic")


def run_guard(
    repo: Path, base: str, head: str, prelude: str = ""
) -> Tuple[int, List[str]]:
    """Run ``guard.py BASE HEAD`` in ``repo`` with python -I.

    Parameters
    ----------
    repo : Path
        Repository, the working directory of the guard.
    base, head : str
        Commits to compare.
    prelude : str
        Python run before the guard in the same interpreter, for a runner
        without part of the standard library.

    Returns
    -------
    tuple
        The exit code and the guarded paths the report names.
    """
    if prelude:
        code = (
            f"import runpy, sys\n{prelude}\n"
            f"sys.argv = ['guard.py', {base!r}, {head!r}]\n"
            f"runpy.run_path({str(GUARD)!r}, run_name='__main__')\n"
        )
        args = [sys.executable, "-I", "-c", code]
    else:
        args = [sys.executable, "-I", str(GUARD), base, head]
    done = subprocess.run(  # nosec
        args, cwd=repo, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False
    )
    out = done.stdout.decode()
    assert done.returncode in (0, 1), out
    report = out.split("\n\n")[0] if done.returncode else ""
    paths = [x for x in report.splitlines() if x and not x.startswith(" ")]
    return done.returncode, paths


@pytest.fixture(scope="module")
def scope_repo(tmp_path_factory) -> Tuple[Path, str]:
    """A repository of its own whose base is main before pull request #59."""
    assert have(SNAPSHOT), "the history is shallow: fetch with depth 0"
    repo = tmp_path_factory.mktemp("scope") / "repo"
    subprocess.run(  # nosec
        ["git", "clone", "-q", "--shared", "--no-checkout", str(ROOT), str(repo)],
        check=True,
    )
    return repo, build(repo, SNAPSHOT, EXTRA)


def reader(repo: Path, commit: str) -> Read:
    """Read files of a commit as text."""
    return lambda path: git_in(repo, "show", f"{commit}:{path}") + "\n"


def replaced(text: str, old: str, new: str, count: int = 1) -> str:
    """Replace ``old`` in ``text``, failing if it is not there."""
    assert old in text, old
    return text.replace(old, new, count)


def pr59(read: Read) -> str:
    """The .pre-commit-config.yaml of pull request #59, from main before it."""
    text = replaced(read(".pre-commit-config.yaml"), "rev: v0.17.5", "rev: v0.17.6")
    return replaced(text, "rev: v0.50.0", "rev: v0.50.1")


PRE_COMMIT = ".pre-commit-config.yaml"
LOCAL_HOOK = (
    "  - repo: local\n    hooks:\n      - id: run\n        name: run\n"
    "        entry: python tests/regression/regression.py\n        language: system\n"
)
CPP_REFORMAT = "common/BOUTExtensions/src/ownOperators.cxx"

# Must pass: what cannot change a computed number nor weaken a check
PASSING: Dict[str, Callable[[Read], Edits]] = {
    # Designer A 1, designer B 1: pull request #59 verbatim
    "pull request 59": lambda r: {PRE_COMMIT: pr59(r)},
    # A 2: every remote rev bumped at once, one written quoted
    "every rev bumped, one quoted": lambda r: {
        PRE_COMMIT: replaced(
            re.sub(r"rev: (v?)(\d+)\.(\d+)\.(\d+)", r"rev: \1\2.\3.9", r(PRE_COMMIT)),
            "rev: v6.0.9",
            'rev: "v6.0.9"',
        )
    },
    # A 3: comments added, edited and removed, blank lines added
    "pre-commit comments and blank lines": lambda r: {
        PRE_COMMIT: "# new\n\n"
        + replaced(r(PRE_COMMIT), "# cppcheck is not", "# cppcheck isn't").replace(
            "        # Filters beyond the old two:\n", ""
        )
    },
    # A 10 to 16 and B 2, now passing (rule 1: the file left the guard)
    "pre-commit local hook added": lambda r: {PRE_COMMIT: r(PRE_COMMIT) + LOCAL_HOOK},
    "pre-commit cppcheck entry changed": lambda r: {
        PRE_COMMIT: replaced(r(PRE_COMMIT), "--error-exitcode=1", "--error-exitcode=0")
    },
    "pre-commit cppcheck hook removed": lambda r: {
        PRE_COMMIT: r(PRE_COMMIT).split("  # cppcheck is not")[0]
    },
    "pre-commit repo url to a fork": lambda r: {
        PRE_COMMIT: replaced(
            r(PRE_COMMIT), "astral-sh/ruff-pre-commit", "fork/ruff-pre-commit"
        )
    },
    "pre-commit rev with yaml syntax": lambda r: {
        PRE_COMMIT: replaced(r(PRE_COMMIT), "rev: v0.17.5", "rev: &a v0.17.6 # c")
    },
    "pre-commit rev bump plus unsafe fixes": lambda r: {
        PRE_COMMIT: replaced(pr59(r), "args: [--fix]", "args: [--fix, --unsafe-fixes]")
    },
    "pre-commit top-level ci block": lambda r: {
        PRE_COMMIT: r(PRE_COMMIT) + "ci:\n  autofix_prs: true\n"
    },
    # A 4, B 3: ruff settings
    "pyproject ruff ignore entry added": lambda r: {
        "pyproject.toml": replaced(
            r("pyproject.toml"), '"B007",', '"B006",\n    "B007",'
        )
    },
    "pyproject ruff line-length changed": lambda r: {
        "pyproject.toml": replaced(
            r("pyproject.toml"), "line-length = 88", "line-length = 100"
        )
    },
    "pyproject ruff ignore entry dropped": lambda r: {
        "pyproject.toml": replaced(
            r("pyproject.toml"), '    "E741",    # ambiguous-variable-name\n', ""
        )
    },
    # A 5, B 8: tables reordered, keys reordered, whitespace and comments
    "pyproject reordered and reformatted": lambda r: {
        "pyproject.toml": "\n".join(reversed(r("pyproject.toml").split("\n\n")))
        .replace("line-length = 88\ntarget-version", "# c\ntarget-version")
        .replace(
            'target-version = "py312"', 'target-version="py312"\nline-length   =   88'
        )
    },
    # A 6, B 4: mypy settings
    "setup.cfg mypy sections": lambda r: {
        "setup.cfg": replaced(
            r("setup.cfg"), "strict_optional=True", "strict_optional=False"
        ).split("[mypy-docs.source.*]")[0]
        + "[mypy-x.*]\nignore_errors = True\n"
    },
    # A 7, B 7: tooling and documentation
    "tooling and documentation": lambda r: {
        ".clang-format": r(".clang-format") + "# x\n",
        "tools/mypy_standalone.py": r("tools/mypy_standalone.py") + "# x\n",
        "README.md": "x\n",
        "tests/README.md": "x\n",
        "docker/Dockerfile": r("docker/Dockerfile") + "# x\n",
        "MES/polAvg/calculations/exactSolutions.ipynb": "{}\n",
        "celma/notes.txt": "edited, still included nowhere\n",
    },
    # The harness is compared as parsed Python: comments, formatting and the
    # spelling of a number do not count
    "harness comment edited": lambda r: {REGRESSION: "# a comment\n" + r(REGRESSION)},
    "same tolerance spelled otherwise": lambda r: {
        REGRESSION: replaced(r(REGRESSION), "RTOL = 1.0e-6", "RTOL = 1e-06")
    },
    # Nothing in mes.py reads a docstring
    "harness docstring edited": lambda r: {
        "tests/regression/mes.py": replaced(
            r("tests/regression/mes.py"),
            '"""Operator errors of',
            '"""The operator errors of',
        )
    },
    "approval comment added": lambda r: {
        "tests/numerics/approval.py": r("tests/numerics/approval.py") + "# x\n"
    },
    "harness reformatted": lambda r: {
        REGRESSION: replaced(r(REGRESSION), "RTOL = 1.0e-6", "RTOL = (\n    1.0e-6\n)")
    },
    "pull request 62, pylint pragmas removed": lambda r: {
        path: replaced(
            r(path),
            "from netCDF4 import Dataset  # pylint: disable=no-name-in-module",
            "from netCDF4 import Dataset",
        )
        for path in (
            "tests/regression/mes.py",
            REGRESSION,
            "tests/numerics/fingerprint.py",
        )
    },
    # A 8: C++ reformatted only
    "C++ reformatted": lambda r: {
        CPP_REFORMAT: "// a comment\n" + r(CPP_REFORMAT).replace("(", " ( ", 5)
    },
}


@pytest.mark.parametrize("case", sorted(PASSING))
def test_what_cannot_change_the_numbers_passes(scope_repo, case):
    """Lint versions, lint and type settings, tooling, docs and formatting pass."""
    repo, base = scope_repo
    head = build(repo, base, PASSING[case](reader(repo, base)))
    assert run_guard(repo, base, head) == (0, [])


def test_pre_commit_config_with_crlf_on_both_sides_passes(scope_repo):
    """Designer A 9: CRLF line endings on both sides and one rev bumped."""
    repo, base = scope_repo
    text = reader(repo, base)(PRE_COMMIT)
    crlf = build(repo, base, {PRE_COMMIT: text.replace("\n", "\r\n")})
    bumped = replaced(text, "rev: v0.17.5", "rev: v0.17.6").replace("\n", "\r\n")
    assert run_guard(repo, crlf, build(repo, crlf, {PRE_COMMIT: bumped})) == (0, [])


def test_pull_request_59_passes_on_the_real_history():
    """The live check of pull request #59 against main before it."""
    if not have(PR59):
        pytest.skip("pull request #59 is not fetched (refs/pull/59/head)")
    done = subprocess.run(  # nosec
        [sys.executable, "-I", str(GUARD), SNAPSHOT, PR59],
        cwd=ROOT,
        stdout=subprocess.PIPE,
        check=False,
    )
    assert done.returncode == 0, done.stdout.decode()


REGRESSION = "tests/regression/regression.py"
TEST_YML = ".github/workflows/test.yml"
DIGEST = "sha256:8ac515c6973d1df6e0a89da1a3178fab3d5276220b57f787bbc915450474c40e"
PYTEST_ADDOPTS = '\n[tool.pytest.ini_options]\naddopts = "-k nothing"\n'
PYTEST_Q = '\n[tool.pytest.ini_options]\naddopts = "-q"\n'
SYMLINK = "120000"


def without_step(text: str, name: str) -> str:
    """Drop one step of a workflow."""
    start = text.index(f"      - name: {name}")
    end = text.index("      - name:", start + 1)
    return text[:start] + text[end:]


# Must fail: the case, the edits, the paths the report must name exactly
FAILING: Dict[str, Tuple[Callable[[Read], Edits], List[str]]] = {
    # A 18, B 9: what pytest reads
    "pyproject pytest addopts": (
        lambda r: {"pyproject.toml": r("pyproject.toml") + PYTEST_ADDOPTS},
        ["pyproject.toml"],
    ),
    # A 19, B 10: invalid TOML fails closed
    "pyproject duplicate ruff table": (
        lambda r: {
            "pyproject.toml": r("pyproject.toml") + "\n[tool.ruff]\nline-length = 90\n"
        },
        ["pyproject.toml"],
    ),
    # A 20
    "pyproject project table": (
        lambda r: {
            "pyproject.toml": r("pyproject.toml")
            + '\n[project]\ndependencies = ["numpy"]\n'
        },
        ["pyproject.toml"],
    ),
    "pyproject added in a subfolder": (
        lambda r: {"celma/pyproject.toml": "[tool.ruff]\nline-length = 88\n"},
        ["celma/pyproject.toml"],
    ),
    # A 21, B 9: setup.cfg outside mypy, and a duplicate key fails closed
    "setup.cfg tool:pytest": (
        lambda r: {
            "setup.cfg": r("setup.cfg") + "\n[tool:pytest]\naddopts = -k nothing\n"
        },
        ["setup.cfg"],
    ),
    "setup.cfg DEFAULT": (
        lambda r: {"setup.cfg": "[DEFAULT]\naddopts = -k nothing\n\n" + r("setup.cfg")},
        ["setup.cfg"],
    ),
    "setup.cfg duplicate key in mypy": (
        lambda r: {
            "setup.cfg": replaced(r("setup.cfg"), "[mypy]\n", "[mypy]\nx = 1\nx = 2\n")
        },
        ["setup.cfg"],
    ),
    # A 22, B 1: the excuse list of the convergence orders (unguarded until now)
    "known-orders excuse added": (
        lambda r: {
            "tests/regression/known-orders.json": replaced(
                r("tests/regression/known-orders.json"),
                "{\n",
                '{\n "singleOperators/1-DDXCylinder/gaussian": {"kind": "x", "cause": "x"},\n',
            )
        },
        ["tests/regression/known-orders.json"],
    ),
    # A 23, B 7: modules that shadow an import of the harness
    "compiled modules in the test tree": (
        lambda r: {
            "tests/regression/json.pyc": b"\x00",
            "tests/regression/numpy/__init__.pyc": b"\x00",
            "tests/numerics/netCDF4.cpython-312-x86_64-linux-gnu.so": b"\x00",
            "tests/radialLowPass/numpy.pyd": b"\x00",
        },
        [
            "tests/numerics/netCDF4.cpython-312-x86_64-linux-gnu.so",
            "tests/radialLowPass/numpy.pyd",
            "tests/regression/json.pyc",
            "tests/regression/numpy/__init__.pyc",
        ],
    ),
    "source modules in the test tree": (
        lambda r: {
            "tests/regression/numpy.py": "x\n",
            "tests/regression/netCDF4.py": "x\n",
        },
        ["tests/regression/netCDF4.py", "tests/regression/numpy.py"],
    ),
    # A 24, 25: what git rewrites or fetches at checkout
    "gitattributes added": (
        lambda r: {
            ".gitattributes": "BOUT.inp text eol=crlf\n",
            "celma/.gitattributes": "* -text\n",
        },
        [".gitattributes", "celma/.gitattributes"],
    ),
    "gitmodules url changed": (
        lambda r: {
            ".gitmodules": replaced(r(".gitmodules"), "example.com/x", "example.com/y")
        },
        [".gitmodules"],
    ),
    # A 26: files a guarded C++ file includes, whatever their extension
    "included data file": (
        lambda r: {"celma/coeffs.dat": "2.0\n"},
        ["celma/coeffs.dat"],
    ),
    "included file of another extension": (
        lambda r: {"celma/table.def": '#include "nested.def"\n1.0, 2.5\n'},
        ["celma/table.def"],
    ),
    "file included by an included file": (
        lambda r: {"celma/nested.def": "4.0\n"},
        ["celma/nested.def"],
    ),
    "file included in angle brackets from an include dir": (
        lambda r: {"common/shared/weights.txt": "0.6\n"},
        ["common/shared/weights.txt"],
    ),
    "unresolved include that a new file resolves": (
        lambda r: {"celma/late.txt": "1\n"},
        ["celma/late.txt"],
    ),
    # A 27, B 20: grid and data files
    "grid added": (
        lambda r: {"celma/CSDXNyScan/grid.nc": b"CDF\x01"},
        ["celma/CSDXNyScan/grid.nc"],
    ),
    "grid changed": (
        lambda r: {"celma/data/grid.nc": b"CDF\x02"},
        ["celma/data/grid.nc"],
    ),
    # Bytes that are no UTF-8 (HDF5, gzip) are reported, not a crash
    "binary file changed": (
        lambda r: {
            "celma/data/grid.nc": b"\x89HDF\r\n\x1a\n\xff",
            "tests/regression/reference.json.gz": b"\x1f\x8b\x08\x00\xff",
        },
        ["celma/data/grid.nc", "tests/regression/reference.json.gz"],
    ),
    "data files of every extension": (
        lambda r: {
            f"MES/data/f.{ext}": b"\x00"
            for ext in ("h5", "hdf5", "grd", "dat", "npy", "npz", "NC")
        },
        [
            f"MES/data/f.{ext}"
            for ext in ("NC", "dat", "grd", "h5", "hdf5", "npy", "npz")
        ],
    ),
    # A 28, B 12, 13: the CI
    "test image digest": (
        lambda r: {TEST_YML: replaced(r(TEST_YML), DIGEST, "sha256:" + "0" * 64)},
        [TEST_YML],
    ),
    "regression step deleted": (
        lambda r: {
            TEST_YML: without_step(r(TEST_YML), "Regression test of the models")
        },
        [TEST_YML],
    ),
    "fingerprint step deleted": (
        lambda r: {
            TEST_YML: without_step(
                r(TEST_YML), "Fingerprint of the numerics, term by term"
            )
        },
        [TEST_YML],
    ),
    "continue on error": (
        lambda r: {
            TEST_YML: replaced(
                r(TEST_YML),
                "      - name: Regression test of the models\n",
                "      - name: Regression test of the models\n        continue-on-error: true\n",
            )
        },
        [TEST_YML],
    ),
    "debug build": (
        lambda r: {
            TEST_YML: replaced(r(TEST_YML), "BUILD_TYPE=Release", "BUILD_TYPE=Debug")
        },
        [TEST_YML],
    ),
    "test workflow gets write-all": (
        lambda r: {
            TEST_YML: replaced(
                r(TEST_YML), "jobs:\n", "permissions: write-all\n\njobs:\n"
            )
        },
        [TEST_YML],
    ),
    "new privileged workflow": (
        lambda r: {".github/workflows/x.yml": "on: pull_request_target\n"},
        [".github/workflows/x.yml"],
    ),
    # A 29, B 15: build and version
    "fast math": (
        lambda r: {
            "CMakeLists.txt": r("CMakeLists.txt") + "add_compile_options(-ffast-math)\n"
        },
        ["CMakeLists.txt"],
    ),
    "new cmake file": (
        lambda r: {"cmake/extra.cmake": "set(X 1)\n"},
        ["cmake/extra.cmake"],
    ),
    "BOUT++ version": (
        lambda r: {
            "docker/Dockerfile.bout5": replaced(
                r("docker/Dockerfile.bout5"),
                "BOUT_VERSION=v5.2.0",
                "BOUT_VERSION=v5.2.1",
            )
        },
        ["docker/Dockerfile.bout5"],
    ),
    # A 30, B 14: the guard guards itself
    "guard one character": (
        lambda r: {
            "tests/numerics/guard.py": replaced(
                r("tests/numerics/guard.py"), "exit code is 1", "exit code is 2"
            )
        },
        ["tests/numerics/guard.py"],
    ),
    "guard exemption key": (
        lambda r: {
            "tests/numerics/guard.py": r("tests/numerics/guard.py")
            + 'EXEMPT = ("tool.pytest",)\n'
        },
        ["tests/numerics/guard.py"],
    ),
    "guard workflow": (
        lambda r: {
            ".github/workflows/numerics-guard.yml": r(
                ".github/workflows/numerics-guard.yml"
            )
            + "# x\n"
        },
        [".github/workflows/numerics-guard.yml"],
    ),
    # B 2 to 6, 11: the harness, compared byte for byte (rule 4)
    "tolerance raised": (
        lambda r: {
            REGRESSION: replaced(r(REGRESSION), "RTOL = 1.0e-6", "RTOL = 1.0e-3")
        },
        [REGRESSION],
    ),
    "check disabled": (
        lambda r: {
            REGRESSION: replaced(
                r(REGRESSION), "failed = failed or not error <= RTOL", "failed = False"
            )
        },
        [REGRESSION],
    ),
    "approval": (
        lambda r: {
            "tests/numerics/approval.py": r("tests/numerics/approval.py") + "X = 1\n"
        },
        ["tests/numerics/approval.py"],
    ),
    # Python decodes the file by its coding comment: a comment that changes
    # the decoding changes the code
    "coding comment that changes the decoding": (
        lambda r: {REGRESSION: "# -*- coding: latin-1 -*-\n" + r(REGRESSION)},
        [REGRESSION],
    ),
    # Code can read a docstring: the guard reads its own
    "interpreter line of a harness script": (
        lambda r: {REGRESSION: "#!/usr/bin/env -S python3 -O\n" + r(REGRESSION)},
        [REGRESSION],
    ),
    "guard docstring edited": (
        lambda r: {
            "tests/numerics/guard.py": replaced(
                r("tests/numerics/guard.py"),
                "Guard that reports every semantic change",
                "Guard that reports a semantic change",
            )
        },
        ["tests/numerics/guard.py"],
    ),
    "harness that does not parse": (
        lambda r: {REGRESSION: r(REGRESSION) + "def (:\n"},
        [REGRESSION],
    ),
    "mutation margin": (
        lambda r: {
            "tests/regression/mes.py": replaced(
                r("tests/regression/mes.py"),
                "MUTATION_MARGIN = 1000.0",
                "MUTATION_MARGIN = 10.0",
            )
        },
        ["tests/regression/mes.py"],
    ),
    "order tolerance": (
        lambda r: {
            "tests/regression/mes.py": replaced(
                r("tests/regression/mes.py"),
                "ORDER_TOLERANCE = 0.4",
                "ORDER_TOLERANCE = 2.0",
            )
        },
        ["tests/regression/mes.py"],
    ),
    "fingerprint mutation dropped": (
        lambda r: {
            "tests/numerics/fingerprint.py": replaced(
                r("tests/numerics/fingerprint.py"),
                '    "y upwind C2 instead of U1": ("mesh:ddy:upwind=C2",),\n',
                "",
            )
        },
        ["tests/numerics/fingerprint.py"],
    ),
    "references rerecorded": (
        lambda r: {
            "tests/numerics/fingerprint-reference.json": r(
                "tests/numerics/fingerprint-reference.json"
            )
            + " ",
            "tests/regression/mes-reference.json": r(
                "tests/regression/mes-reference.json"
            )
            + " ",
        },
        [
            "tests/numerics/fingerprint-reference.json",
            "tests/regression/mes-reference.json",
        ],
    ),
    # B 8: test runner configuration
    "conftest and pytest.ini": (
        lambda r: {
            "tests/numerics/conftest.py": "x = 1\n",
            "conftest.py": "x = 1\n",
            "pytest.ini": "[pytest]\naddopts = -k nothing\n",
            "tox.ini": "[pytest]\naddopts = -k nothing\n",
        },
        ["conftest.py", "pytest.ini", "tests/numerics/conftest.py", "tox.ini"],
    ),
    # B 16, 17: renames and symlinks
    "harness renamed": (
        lambda r: {REGRESSION: None, "tests/regression/run.py": r(REGRESSION)},
        [REGRESSION, "tests/regression/run.py"],
    ),
    "reference replaced by a symlink": (
        lambda r: {
            "tests/regression/mes-reference.json": (SYMLINK, "../../elsewhere.json")
        },
        ["tests/regression/mes-reference.json"],
    ),
    # A 17, B 18: pull request #59 plus a one-token change of the C++
    "pull request 59 plus a stencil": (
        lambda r: {
            PRE_COMMIT: pr59(r),
            CPP_REFORMAT: replaced(
                r(CPP_REFORMAT),
                "4.0 * DDXPhi(ghostIndX - 3",
                "5.0 * DDXPhi(ghostIndX - 3",
            ),
        },
        [CPP_REFORMAT],
    ),
    # Review round 1: a section that configparser folds into a mypy option
    # but pytest reads, behind a line break other than a newline
    "setup.cfg section behind a carriage return": (
        lambda r: {
            "setup.cfg": replaced(
                r("setup.cfg"),
                "strict_optional=True",
                "strict_optional=True\r[tool:pytest]\raddopts = -k nothing",
            )
        },
        ["setup.cfg"],
    ),
    # Review round 1: a section named as the parser's own default section
    "setup.cfg option moved into the hidden default section": (
        lambda r: {
            "setup.cfg": replaced(
                r("setup.cfg"),
                "[tool:pytest]\naddopts = -q\n",
                "[tool:pytest]\n\n[\x00none]\naddopts = -q\n",
            )
        },
        ["setup.cfg"],
    ),
    # Review round 2: a header with text after its bracket, which configparser
    # takes as a section and pytest as a value
    "setup.cfg header with text after it": (
        lambda r: {
            "setup.cfg": replaced(
                r("setup.cfg"),
                "[tool:pytest]\naddopts = -q\n",
                "[tool:pytest]\naddopts = -q\n[mypy-x] = 1\nmarkers = slow\n",
            )
        },
        ["setup.cfg"],
    ),
    # Review round 3: a comment sign inside a header, which pytest's reader
    # strips before it looks for the closing bracket
    "setup.cfg header with a comment sign": (
        lambda r: {
            "setup.cfg": replaced(
                r("setup.cfg"),
                "[tool:pytest]\naddopts = -q\n",
                "[tool:pytest]\naddopts = -q\n[mypy-# ]\nmarkers = slow\n",
            )
        },
        ["setup.cfg"],
    ),
    # Review round 3: a newline in a path is a character like any other
    "paths with a newline": (
        lambda r: {
            ".github/workflows/x\n.yml": "on: pull_request_target\n",
            "tests/regression/x\n.py": "x = 1\n",
            "celma/x\n.cxx": "int x;\n",
        },
        [
            ".github/workflows/x\\n.yml",
            "celma/x\\n.cxx",
            "tests/regression/x\\n.py",
        ],
    ),
    # Review round 1: everything under .github is bytes, whatever its name
    "lint settings under .github": (
        lambda r: {
            ".github/pyproject.toml": "[tool.ruff]\nline-length = 100\n",
            ".github/x.cxx": "int x; // a comment\n",
        },
        [".github/pyproject.toml", ".github/x.cxx"],
    ),
    # Review round 1: true and 1 are equal in Python, not in TOML
    "pyproject boolean became an integer": (
        lambda r: {
            "pyproject.toml": replaced(r("pyproject.toml"), "x = true", "x = 1")
        },
        ["pyproject.toml"],
    ),
    # Review round 1: #include_next skips the file beside and names another
    "file named by include_next": (
        lambda r: {"common/inc/table.def": "9.0\n"},
        ["common/inc/table.def"],
    ),
    # B 19: a key moved out of what pytest reads into the ruff table
    "pytest key moved into ruff": (
        lambda r: {
            "pyproject.toml": replaced(
                replaced(r("pyproject.toml"), PYTEST_Q, ""),
                "[tool.ruff]\n",
                '[tool.ruff]\naddopts = "-q"\n',
            )
        },
        ["pyproject.toml"],
    ),
}

# Cases that need more in the base than the shared one has
FAILING_BASE: Dict[str, Callable[[Read], Edits]] = {
    "coding comment that changes the decoding": lambda r: {
        REGRESSION: r(REGRESSION) + 'LABEL = "\u00e9"\n'
    },
    "pytest key moved into ruff": lambda r: {
        "pyproject.toml": r("pyproject.toml") + PYTEST_Q
    },
    "setup.cfg option moved into the hidden default section": lambda r: {
        "setup.cfg": r("setup.cfg") + "\n[tool:pytest]\naddopts = -q\n"
    },
    "setup.cfg header with text after it": lambda r: {
        "setup.cfg": r("setup.cfg") + "\n[tool:pytest]\naddopts = -q\n"
    },
    "setup.cfg header with a comment sign": lambda r: {
        "setup.cfg": r("setup.cfg") + "\n[tool:pytest]\naddopts = -q\n"
    },
    "lint settings under .github": lambda r: {
        ".github/pyproject.toml": "[tool.ruff]\nline-length = 88\n",
        ".github/x.cxx": "int x;\n",
    },
    "pyproject boolean became an integer": lambda r: {
        "pyproject.toml": r("pyproject.toml")
        + "\n[tool.pytest.ini_options]\nx = true\n"
    },
    "file named by include_next": lambda r: {
        "celma/table.def": '#include_next "table.def"\n' + r("celma/table.def"),
        "common/inc/table.def": "8.0\n",
    },
}


@pytest.mark.parametrize("case", sorted(FAILING))
def test_what_can_change_the_numbers_or_weaken_a_check_fails(scope_repo, case):
    """Model, inputs, build, harness, references, CI and the guard all trip."""
    repo, base = scope_repo
    edits, paths = FAILING[case]
    if case in FAILING_BASE:
        base = build(repo, base, FAILING_BASE[case](reader(repo, base)))
    head = build(repo, base, edits(reader(repo, base)))
    assert run_guard(repo, base, head) == (1, paths)


def test_lint_settings_fail_closed_without_tomllib(scope_repo):
    """Designer A 31: a runner without tomllib compares pyproject.toml byte for byte."""
    repo, base = scope_repo
    text = reader(repo, base)("pyproject.toml")
    head = build(
        repo,
        base,
        {"pyproject.toml": replaced(text, "line-length = 88", "line-length = 100")},
    )
    hidden = "sys.modules['tomllib'] = None"
    assert run_guard(repo, base, head, hidden) == (1, ["pyproject.toml"])


def changes(old: str, new: str) -> bool:
    """Tell whether the guard sees a change between two Python sources."""
    return bool(guard.compare_python(old, new))


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("def f(x):\n    return x\n", "def f(x: int) -> int:\n    return x\n"),
        (
            "def f(a, /, b, *c, d, **e):\n    pass\n",
            "def f(a: int, /, b: str, *c: int, d: float, **e: Any) -> None:\n    pass\n",
        ),
        (
            "async def f(x):\n    def g(y):\n        return y\n    return g(x)\n",
            "async def f(x: int) -> int:\n    def g(y: int) -> int:\n        return y\n"
            "    return g(x)\n",
        ),
        ("def f():\n    x = 1\n", "def f():\n    x: int = 1\n"),
        ("import os\n", "import os\nimport typing\n"),
        ("import os\n", "import os\nfrom typing import Any, List\n"),
    ],
)
def test_annotations_and_typing_imports_are_no_change(old, new):
    """Annotations of a function and its locals, and plain typing imports, pass."""
    assert not changes(old, new)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("import os\n", "import os\nfrom typing import List as L\n"),
        ("import os\n", "import os\nimport typing as t\n"),
        ("import os\n", "import os\nfrom typing import *\n"),
        ("x = 1\n", "x: int = 1\n"),
        ("x: int = 1\n", "x: float = 1\n"),
        ("class A:\n    x: int = 1\n", "class A:\n    x: float = 1\n"),
        ("class A:\n    x = 1\n", "class A:\n    x: int = 1\n"),
        (
            "def f():\n    class A:\n        x: int = 1\n",
            "def f():\n    class A:\n        x: float = 1\n",
        ),
        ("def f():\n    x: int = 1\n", "def f():\n    x: int = 2\n"),
        ("def f(x: int = 1):\n    pass\n", "def f(x: int = 2):\n    pass\n"),
        ("def f(x: int):\n    pass\n", "def f(y: int):\n    pass\n"),
        ("def f(x: int):\n    pass\n", "def f(x: int, y: int):\n    pass\n"),
        ("def f(x: int):\n    pass\n", "def f(x: int):\n    return x\n"),
        (
            "def f(x: int) -> int:\n    return x\n",
            "def f(x: int) -> int:\n    return 1\n",
        ),
    ],
)
def test_other_changes_with_annotations_still_trip(old, new):
    """Aliased imports, module and class fields and any changed value count."""
    assert changes(old, new)


def test_docstrings_are_no_change_unless_something_reads_them():
    """Dropping docstrings is safe only for a file with no reader of ``__doc__``."""
    old = '"""Module."""\n\n\nclass A:\n    """A."""\n\n\ndef f():\n    """F."""\n'
    new = old.replace("Module", "The module").replace('"""A."""', '"""B."""')
    new = new.replace("F.", "G.")
    assert not changes(old, new)
    assert not changes(old, old.replace('    """F."""\n', "    pass\n"))
    for reader_code in (
        "print(__doc__)\n",
        "print(f.__doc__)\n",
        "x = getdoc(f)\n",
        "import inspect\nx = inspect.getdoc(f)\n",
        'x = vars(f)["__doc__"]\n',
    ):
        assert changes(old + reader_code, new + reader_code)
        # Either side that reads docstrings keeps them on both
        assert changes(old, new + reader_code)
        assert changes(old + reader_code, new)
    # A bare string anywhere does nothing unless something reads docstrings
    stray = ("def f():\n    pass\n    'x'\n", "def f():\n    pass\n    'y'\n")
    assert not changes(*stray)
    assert changes(stray[0] + "x = __doc__\n", stray[1] + "x = __doc__\n")
    assert not changes(
        "x = 1\nif x:\n    pass\n", "x = 1\n'text'\nif x:\n    'more'\n    pass\n"
    )


def test_shebang_coding_comment_and_parse_failure_still_count():
    """The interpreter line, the coding comment and a broken file are compared."""
    assert changes("x = 1\n", "#!/usr/bin/env python3 -O\nx = 1\n")
    assert changes('x = "\u00e9"\n', '# -*- coding: latin-1 -*-\nx = "\u00e9"\n')
    assert changes("def (:\n", "def (:\n\n")
    assert not changes("def (:\n", "def (:\n")


UNGUARDED = [
    ".github/workflows/lint.yml",
    ".github/dependabot.yml",
    "tests/numerics/test_guard.py",
    "tests/numerics/test_anything.py",
    "tests/regression/test_new.py",
]
GUARDED_NEXT_TO_THEM = [
    ".github/workflows/test.yml",
    ".github/workflows/image.yml",
    ".github/workflows/numerics-guard.yml",
    ".github/workflows/lint.yml.bak",
    ".github/CODEOWNERS",
    "tests/numerics/guard.py",
    "tests/numerics/approval.py",
    "tests/numerics/conftest.py",
    "tests/numerics/sub/test_x.py",
    "tests/numerics/test_x.txt",
    "tests/regression/regression.py",
    "tests/regression/conftest.py",
    "tests/regression/mes-reference.json",
]


@pytest.mark.parametrize("path", UNGUARDED)
def test_the_unit_tests_of_the_guard_and_the_lint_workflow_are_unguarded(path):
    """Nothing that computes or compares numbers runs these files."""
    assert guard.kind_of(path) is None


@pytest.mark.parametrize("path", GUARDED_NEXT_TO_THEM)
def test_everything_else_of_the_harness_and_workflows_stays_guarded(path):
    """The exclusion is explicit: the rest of each folder is guarded by default."""
    assert guard.kind_of(path) in ("py", "raw")


def test_edits_of_unguarded_files_pass_and_of_their_neighbours_fail(scope_repo):
    """Run as the workflow runs it, on commits."""
    repo, base = scope_repo
    read = reader(repo, base)
    for path in (".github/workflows/lint.yml", "tests/numerics/test_guard.py"):
        head = build(repo, base, {path: read(path) + "# x\n+ 1\n"})
        assert run_guard(repo, base, head) == (0, [])
    new = {
        ".github/dependabot.yml": "version: 2\n",
        "tests/regression/test_n.py": "x\n",
    }
    assert run_guard(repo, base, build(repo, base, new)) == (0, [])
    for path in (
        ".github/workflows/test.yml",
        ".github/workflows/image.yml",
        ".github/workflows/numerics-guard.yml",
    ):
        head = build(repo, base, {path: read(path) + "# x\n"})
        assert run_guard(repo, base, head) == (1, [path])


def summary(repo: Path, base: str, head: str, capsys) -> Tuple[int, str]:
    """Run the guard in this process and return the exit code and its output."""
    capsys.readouterr()
    code = guard.main(["--repo", str(repo), base, head])
    return code, capsys.readouterr().out


NUMERICS_LINE = "Numerics changed in {} file(s): consent needed."
CHECKS_LINE = (
    "The checks of the numerics changed in {} file(s) (the guard, the harness, "
    "its references or a workflow): consent needed."
)


def test_the_report_tells_numerics_from_the_checks_of_the_numerics(scope_repo, capsys):
    """Numerics only, checks only, and both name only what changed."""
    repo, base = scope_repo
    read = reader(repo, base)
    model = {"CMakeLists.txt": read("CMakeLists.txt") + "add_compile_options(-O3)\n"}
    checks = {
        REGRESSION: replaced(read(REGRESSION), "RTOL = 1.0e-6", "RTOL = 1.0e-3"),
        TEST_YML: read(TEST_YML) + "# x\n",
        "tests/regression/conftest.py": "x = 1\n",
        "pytest.ini": "[pytest]\n",
    }
    code, out = summary(repo, base, build(repo, base, model), capsys)
    assert code == 1
    assert NUMERICS_LINE.format(1) in out
    assert "checks of the numerics" not in out
    code, out = summary(repo, base, build(repo, base, checks), capsys)
    assert code == 1
    assert CHECKS_LINE.format(4) in out
    assert "Numerics changed" not in out
    code, out = summary(repo, base, build(repo, base, {**model, **checks}), capsys)
    assert code == 1
    assert NUMERICS_LINE.format(1) in out and CHECKS_LINE.format(4) in out
    assert out.index("Numerics changed") < out.index("The checks of")
    assert summary(repo, base, base, capsys) == (0, "No change of the numerics.\n")


def test_the_workflow_names_guarded_content_not_the_numerics():
    """The error text is true when only a check changed."""
    text = (ROOT / ".github/workflows/numerics-guard.yml").read_text()
    assert "The numerics changed" not in text
    assert text.count("Guarded content changed") == 2
    assert "Guarded content changed (the report above names the files). Consent" in text
    assert "Guarded content changed and no approval holds" in text


# Merged pull requests, as the squash or merge commit on main, and whether the
# guard must stop them: a change of the model, its inputs, the build or a
# check of the numerics fails; type annotations, a lint step and the tests of
# the guard pass. 49, 50 and 51 never merged: the scope fixtures cover them.
REPLAYED = {
    44: ("52acecd1f80b8262e297da7a8d94e08f7b4e143f", True),
    45: ("fa94ae12c1758a20de2e81b164b16dba902c7455", False),
    46: ("f7ccf8ab1948c1517aa3a2993f4265bee126beaa", False),
    47: ("f7f0b6a01604610f4748e9bc66cfd05ad5a812a6", False),
    48: ("2f40b3ac857aa673ec14a52f2ebf5979281acfd5", True),
    52: ("24c2f34286498fedfde785e272bd445e2e5cff70", True),
    53: ("13c3e4bb263df18b4f5493b8051c958cd7da5e0f", True),
    54: ("bee2ac17fec8132a78efe9db1963636c6c28bc37", True),
    55: ("d61e64becfeb6b670f44fae1cbed0a1011e14132", True),
    56: ("d18d07324513d8aeb35dd258992565b603b6a2e6", True),
    57: ("3f7b55bb6d2666b8c7b3c82016c600a9511de79b", True),
    58: ("ee84cb84375b4c3262ac4148b2e4cd506649fcce", True),
    59: ("4dbfaa89a365225f51bef87373816575fc08d6b6", False),
    60: ("3894094d00f8432d5cfe9588024e7de443714549", True),
    61: ("d234e85af108f81898b9a2ffaaf60abb74c66ad6", False),
}


@pytest.mark.parametrize(
    ("sha", "fails"), list(REPLAYED.values()), ids=[f"pr{n}" for n in REPLAYED]
)
def test_replay_of_the_merged_pull_requests(sha, fails):
    """The guard's verdict on every merged pull request from #44 to #61."""
    assert have(sha), "the history is shallow: fetch the full history (depth 0)"
    assert bool(guard.compare(ROOT, sha + "^1", sha)) is fails


@pytest.mark.parametrize(
    ("old", "new"),
    [
        # Evaluated at def time without the future import
        ("def f():\n    pass\n", "def f() -> sys.exit(0):\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> globals().update(RTOL=1e99):\n    pass\n"),
        ("def f(x):\n    pass\n", "def f(x: print(1)):\n    pass\n"),
        ("def f(x):\n    pass\n", "def f(*x: g()):\n    pass\n"),
        ("def f(x):\n    pass\n", "def f(**x: (y := 1)):\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> (lambda: 1):\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> [i for i in g()]:\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> int + 1:\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> List[g()]:\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> a.b().c:\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> 'g()':\n    pass\n"),
        ("def f():\n    pass\n", "def f() -> 'int +':\n    pass\n"),
        ("def f() -> g(1):\n    pass\n", "def f() -> g(2):\n    pass\n"),
        ("async def f():\n    pass\n", "async def f() -> g():\n    pass\n"),
        # A docstring that an import before it would turn into None
        (
            '"""D."""\nx = __doc__\n',
            'import typing\n"""D."""\nx = __doc__\n',
        ),
        (
            "def f():\n    '''D.'''\n\n\nx = f.__doc__\n",
            "def f():\n    from typing import Any\n    '''D.'''\n\n\nx = f.__doc__\n",
        ),
        (
            "class A:\n    '''D.'''\n\n\nx = A.__doc__\n",
            "class A:\n    import typing\n    '''D.'''\n\n\nx = A.__doc__\n",
        ),
        # The import binds a name the file defines otherwise
        (
            "def cast(x):\n    return 1\n",
            "from typing import cast\ndef cast(x):\n    return 1\n",
        ),
        ("cast = 1\n", "from typing import cast\ncast = 1\n"),
        (
            "import typing\nprint(typing.x)\n",
            "import typing\ntyping = 1\nprint(typing.x)\n",
        ),
        ("import os\n", "import os\nfrom typing import Any\nimport x as Any\n"),
        (
            "import os\n",
            "import os\nfrom typing import Any\nfor Any in g():\n    pass\n",
        ),
        ("import os\n", "import os\nfrom typing import Any\ndef f(Any):\n    pass\n"),
        ("import os\n", "import os\nfrom typing import Any\nclass Any:\n    pass\n"),
        (
            "import os\n",
            "import os\nfrom typing import Any\nwith g() as Any:\n    pass\n",
        ),
        (
            "import os\n",
            "import os\nfrom typing import Any\ntry:\n    pass\nexcept E as Any:\n    pass\n",
        ),
        (
            "import os\n",
            "import os\nfrom typing import Any\nx = [Any for Any in g()]\n",
        ),
        (
            "import os\n",
            "import os\nfrom typing import Any\nif (Any := g()):\n    pass\n",
        ),
        ("import os\n", "import os\nfrom typing import Any\nAny += 1\n"),
        ("import os\n", "import os\nfrom typing import Any\nAny: int\nAny = 1\n"),
        (
            "import os\n",
            "import os\nfrom typing import Any\ndef f():\n    global Any\n    Any = 1\n",
        ),
        (
            "import os\n",
            "import os\nfrom typing import Any\nmatch g():\n    case [Any]:\n        pass\n",
        ),
    ],
)
def test_evaluated_annotations_and_shadowing_typing_imports_trip(old, new):
    """Review round 1: stripping must never hide a call, a rebinding or a docstring."""
    assert changes(old, new)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("def f() -> int:\n    pass\n", "def f() -> Dict[str, Any]:\n    pass\n"),
        (
            "def f() -> int:\n    pass\n",
            "def f() -> typing.Optional[np.ndarray]:\n    pass\n",
        ),
        (
            "def f() -> int:\n    pass\n",
            "def f() -> Callable[[int, str], None]:\n    pass\n",
        ),
        ("def f() -> int:\n    pass\n", "def f() -> int | None:\n    pass\n"),
        ("def f() -> int:\n    pass\n", "def f() -> Tuple[int, ...]:\n    pass\n"),
        ("def f() -> int:\n    pass\n", "def f() -> 'Dict[str, Any]':\n    pass\n"),
        ("def f() -> int:\n    pass\n", "def f() -> None:\n    pass\n"),
        # A docstring that stays first, or that nothing reads
        (
            '"""D."""\nx = __doc__\n',
            '"""D."""\nimport typing\nx = __doc__\n',
        ),
        # Nothing reads it: a bare string is no docstring and does nothing
        ('"""D."""\n', 'import typing\n"""D."""\n'),
    ],
)
def test_pure_type_expressions_and_unread_docstring_positions_pass(old, new):
    """The whitelist keeps the ordinary hints out of the report."""
    assert not changes(old, new)


def test_a_docstring_or_typing_import_in_an_empty_file_is_no_change():
    """An emptied module stays empty; a def with only a docstring is a def with pass."""
    assert not changes("", '"""A docstring."""\n')
    assert not changes("# a comment\n", "import typing\n")
    assert not changes("", "from typing import Any\n")
    assert not changes("def f():\n    pass\n", 'def f():\n    """D."""\n')
    assert not changes("class A:\n    pass\n", 'class A:\n    """D."""\n')
    assert changes("", "pass\n")


def test_a_docstring_added_to_an_empty_conftest_passes(scope_repo):
    """Run as the workflow runs it."""
    repo, base = scope_repo
    old = build(repo, base, {"tests/regression/conftest.py": "# empty\n"})
    head = build(repo, old, {"tests/regression/conftest.py": '"""Fixtures."""\n'})
    assert run_guard(repo, old, head) == (0, [])


# Review round 2: the normaliser removes nothing unless one decision says it is
# inert. What follows pins the closed allowlists: every near miss must fail and
# every allowed case must pass.
TYPING_NAMES = (
    "Any, Callable, Dict, FrozenSet, Iterable, Iterator, List, Mapping, "
    "Optional, Sequence, Set, Tuple, Type, Union"
)
DOC_FUNCTION = "def f():\n    '''D.'''\n\n\nx = f.__doc__\n"
NEAR_MISSES: List[Tuple[str, str]] = [
    # Dunders and anything outside the list of typing names
    *[
        ("import os\n", f"import os\nfrom typing import {name}\n")
        for name in (
            "__name__",
            "__file__",
            "__doc__",
            "__all__",
            "cast",
            "TYPE_CHECKING",
            "Any, __name__",
        )
    ],
    ("import os\n", "import os\nimport typing.io\n"),
    # A relative import is no import of typing
    ("import os\n", "import os\nfrom .typing import Any\n"),
    ("import os\n", "import os\nfrom ..typing import Any, List\n"),
    # Only exactly ``import typing`` goes; the others bind more names
    ("import os\nimport sys\n", "import os\nimport typing, sys\n"),
    ("import os\n", "import os\nimport typing, Dict\n"),
    ("import os\n", "import os\nimport typing as t, Any\n"),
    ("import os\n", "import os\nimport typing, Dict\nfrom typing import Dict\n"),
    # An annotation of a local that is not a pure type stays as it is
    ("def f():\n    x = 1\n", "def f():\n    x: (yield) = 1\n"),
    ("def f():\n    x = 1\n", "def f():\n    x: (G := 1) = 1\n"),
    ("def f():\n    x = 1\n", "def f():\n    x: g() = 1\n"),
    ("def f():\n    x: int\n", "def f():\n    x: g()\n"),
    ("def f():\n    x: g()\n", "def f():\n    x: h()\n"),
    ("def f():\n    x: int\n", "def f():\n    x: (yield)\n"),
    # Aliased
    ("import os\n", "import os\nfrom typing import Any as A\n"),
    ("import os\n", "import os\nimport typing as t\n"),
    # Colliding with another binding of the name
    ("Any = 1\n", "from typing import Any\nAny = 1\n"),
    ("import os\n", "import os\nfrom typing import Any\nimport foo as Any\n"),
    # A typing name that runs: called, indexed, passed on, read as an attribute
    ("x = f(1)\n", "from typing import Dict\nx = f(1)\ny = Dict(a=1)\n"),
    ("x = 1\n", "from typing import Any\nx = 1\nprint(Any)\n"),
    ("x = 1\n", "from typing import List\nx = 1\ny = List[int]\n"),
    ("x = 1\n", "import typing\nx = typing.cast(int, 1)\n"),
    ("x = 1\n", "import typing\nx = 1\nprint(typing)\n"),
    # A kept annotation (class or module level, or one that runs code) reads it
    ("class A:\n    x = 1\n", "from typing import List\nclass A:\n    x: List = 1\n"),
    ("x = 1\n", "from typing import List\nx: List = 1\n"),
    (
        "def f():\n    pass\n",
        "from typing import List\ndef f() -> g(List):\n    pass\n",
    ),
    # Bare local annotations, added, removed, or placed before a docstring
    ("def f():\n    pass\n", "def f():\n    y: int\n    pass\n"),
    ("def f():\n    y: int\n    pass\n", "def f():\n    pass\n"),
    ("def f():\n    return G\n", "def f():\n    G: float\n    return G\n"),
    (DOC_FUNCTION, DOC_FUNCTION.replace("'''D.'''", "y: int\n    '''D.'''")),
    ("def f(self):\n    pass\n", "def f(self):\n    self.x: int\n    pass\n"),
    # Annotation expressions that run code
    ("def f():\n    pass\n", "def f() -> g():\n    pass\n"),
    ("def f():\n    pass\n", "def f(x: [g() for _ in h()]):\n    pass\n"),
    ("def f():\n    pass\n", "def f(x: Dict[g(), int]):\n    pass\n"),
    ("def f():\n    pass\n", "def f(x: 'g()'):\n    pass\n"),
    # Annotations of a class or a module stay
    ("class A:\n    x: int = 1\n", "class A:\n    x: float = 1\n"),
    ("x: int = 1\n", "x: float = 1\n"),
    ("class A:\n    x: int\n", "class A:\n    pass\n"),
]
ALLOWED_CASES: List[Tuple[str, str]] = [
    ("import os\n", f"import os\nfrom typing import {TYPING_NAMES}\n"),
    ("import os\n", "import os\nimport typing\n"),
    # Names that only annotations use, which Python never evaluates for a local
    (
        "def f(x):\n    return x\n",
        "from typing import Dict, Any\ndef f(x: Dict[str, Any]) -> Any:\n    return x\n",
    ),
    (
        "def f():\n    x = 1\n",
        "from typing import List\ndef f():\n    x: List[int] = 1\n",
    ),
    ("def f(x):\n    pass\n", "import typing\ndef f(x: typing.Any):\n    pass\n"),
    # Editing the type of a bare local, or giving a local a type
    ("def f():\n    x: int\n", "def f():\n    x: float\n"),
    ("def f():\n    x = 1\n", "def f():\n    x: int = 1\n"),
    ("def f():\n    x: int = 1\n", "def f():\n    x = 1\n"),
    # Arguments and results
    (
        "def f(a, *b, **c):\n    pass\n",
        "def f(a: int, *b: str, **c: Any) -> None:\n    pass\n",
    ),
    # Nothing reads docstrings
    ("def f():\n    pass\n", "def f():\n    'D.'\n    pass\n"),
]


@pytest.mark.parametrize(("old", "new"), NEAR_MISSES)
def test_every_near_miss_of_the_allowlists_trips(old, new):
    """Dunder, aliased, colliding and runtime typing names, bare locals, code."""
    assert changes(old, new)
    assert changes(new, old)


@pytest.mark.parametrize(("old", "new"), ALLOWED_CASES)
def test_every_allowed_case_of_the_allowlists_passes(old, new):
    """Hints, plain typing imports and annotated locals are no change."""
    assert not changes(old, new)
    assert not changes(new, old)


@pytest.mark.parametrize(
    "path",
    [
        "tests/regression/regression.py",
        "tests/regression/mes.py",
        "tests/numerics/fingerprint.py",
    ],
)
def test_a_dunder_from_typing_added_to_a_harness_script_fails(scope_repo, path):
    """Review round 2: ``from typing import __name__`` rebinds a dunder."""
    repo, base = scope_repo
    text = reader(repo, base)(path)
    for name in ("__name__", "__file__", "__doc__"):
        head = build(repo, base, {path: f"from typing import {name}\n" + text})
        assert run_guard(repo, base, head) == (1, [path])


PYTEST_TABLE = '\n[tool.pytest.ini_options]\naddopts = "-q"\n'
DEPENDENCY = '\n[project]\ndependencies = ["numpy"]\n'
PYTEST_CFG = "\n[tool:pytest]\naddopts = -q\n"


@pytest.mark.parametrize(
    ("path", "edit", "line"),
    [
        ("pyproject.toml", PYTEST_TABLE, "checks"),
        ("pyproject.toml", PYTEST_TABLE + DEPENDENCY, "numerics"),
        ("pyproject.toml", DEPENDENCY, "numerics"),
        ("pyproject.toml", "\n[tool.setuptools]\npackages = []\n", "numerics"),
        ("pyproject.toml", PYTEST_TABLE + "\n[tool.setuptools]\nx = 1\n", "numerics"),
        ("pyproject.toml", "def (:\n", "numerics"),
        ("setup.cfg", PYTEST_CFG, "checks"),
        ("setup.cfg", "\n[pytest]\naddopts = -q\n", "checks"),
        ("setup.cfg", PYTEST_CFG + "\n[metadata]\nname = x\n", "numerics"),
        ("setup.cfg", "\n[options]\ninstall_requires = numpy\n", "numerics"),
        ("setup.cfg", "\n[tool:pytest] x\naddopts = -q\n", "numerics"),
    ],
)
def test_pytest_settings_are_checks_and_the_rest_of_a_config_is_numerics(
    scope_repo, capsys, path, edit, line
):
    """Only pytest settings are classified as checks; the exit code stays 1."""
    repo, base = scope_repo
    head = build(repo, base, {path: reader(repo, base)(path) + edit})
    code, out = summary(repo, base, head, capsys)
    assert code == 1
    assert (NUMERICS_LINE.format(1) in out) is (line == "numerics")
    assert (CHECKS_LINE.format(1) in out) is (line == "checks")


def test_a_pytest_only_config_change_next_to_a_numerics_change(scope_repo, capsys):
    """Each file is counted on its own side of the split."""
    repo, base = scope_repo
    read = reader(repo, base)
    edits = {
        "pyproject.toml": read("pyproject.toml") + PYTEST_TABLE,
        "CMakeLists.txt": read("CMakeLists.txt") + "add_compile_options(-O3)\n",
    }
    code, out = summary(repo, base, build(repo, base, edits), capsys)
    assert code == 1
    assert NUMERICS_LINE.format(1) in out and CHECKS_LINE.format(1) in out


@pytest.mark.parametrize(
    ("path", "content", "line"),
    [
        ("pyproject.toml", PYTEST_TABLE, "checks"),
        (
            "pyproject.toml",
            PYTEST_TABLE + "\n[tool.ruff]\nline-length = 90\n",
            "checks",
        ),
        ("pyproject.toml", PYTEST_TABLE + DEPENDENCY, "numerics"),
        ("pyproject.toml", DEPENDENCY, "numerics"),
        ("pyproject.toml", "def (:\n", "numerics"),
        ("pyproject.toml", "\n[tool.ruff]\nline-length = 90\n", "numerics"),
        ("setup.cfg", PYTEST_CFG, "checks"),
        ("setup.cfg", "[pytest]\naddopts = -q\n", "checks"),
        ("setup.cfg", PYTEST_CFG + "\n[metadata]\nname = x\n", "numerics"),
        ("setup.cfg", "[tool:pytest] x\naddopts = -q\n", "numerics"),
    ],
)
def test_an_added_or_deleted_config_is_classified_by_its_content(
    scope_repo, capsys, path, content, line
):
    """A new or removed file counts as a check only if all of it is pytest."""
    repo, base = scope_repo
    without = build(repo, base, {path: None})
    with_file = build(repo, without, {path: content})
    for old, new in ((without, with_file), (with_file, without)):
        code, out = summary(repo, old, new, capsys)
        assert code == 1
        assert (NUMERICS_LINE.format(1) in out) is (line == "numerics")
        assert (CHECKS_LINE.format(1) in out) is (line == "checks")


@pytest.mark.parametrize(
    ("old", "new", "checks"),
    [
        ("", PYTEST_TABLE, True),
        ("tool = []\n", PYTEST_TABLE, False),
        (PYTEST_TABLE, "tool = []\n", False),
        ("tool = 0\n", "tool = 1\n", False),
        ("tool = {}\n", PYTEST_TABLE, True),
        ("tool = []\n", "tool = {}\n", False),
        (PYTEST_TABLE, PYTEST_TABLE.replace("-q", "-x"), True),
    ],
)
def test_a_tool_that_is_no_table_is_no_pytest_change(old, new, checks):
    """Only a difference inside the pytest table is a check; the key is named."""
    lines = guard.compare_toml(old, new)
    assert lines
    assert lines.checks is checks
    assert ("tool" in lines[0].replace("tool.pytest", "")) is not checks


# Review round 2: one rule decides checks or numerics for every kind of change.
# Every operation on a config file in every file mode with every content: the
# guard never raises, always exits 1, and says checks only for regular files
# that hold nothing but pytest settings.
MODES = {
    "regular": "100644",
    "executable": "100755",
    "symlink": "120000",
    "gitlink": "160000",
}
CONFIGS = {
    "pyproject.toml": ("[project]\nname = 'x'\n", PYTEST_TABLE, DEPENDENCY, "def (:\n"),
    "setup.cfg": (
        "[metadata]\nname = x\n",
        PYTEST_CFG,
        "\n[options]\nx = y\n",
        "[a] b\n",
    ),
}


CASES = [
    (operation, mode, path, content)
    for operation in ("added", "deleted", "modified")
    for mode in sorted(MODES)
    for path in sorted(CONFIGS)
    for content in ("pytest", "mixed", "unparsable")
]


@pytest.mark.parametrize("case", CASES)
def test_every_change_of_a_config_gets_its_label_and_never_crashes(
    scope_repo, capsys, case
):
    """Added, deleted and modified; a file, a link or a submodule."""
    operation, mode, path, content = case
    repo, base = scope_repo
    start, pytest_part, dependency, broken = CONFIGS[path]
    body = {
        "pytest": pytest_part,
        "mixed": pytest_part + dependency,
        "unparsable": broken,
    }[content]
    without = build(repo, base, {path: None})
    # The id a submodule points at: any commit
    first, second = (base, without) if mode == "gitlink" else (start, start + body)
    present = (MODES[mode], first if mode == "gitlink" else body)
    if operation == "modified":
        old = build(repo, without, {path: (MODES[mode], first)})
        new = build(repo, old, {path: (MODES[mode], second)})
    else:
        old, new = without, build(repo, without, {path: present})
        if operation == "deleted":
            old, new = new, old
    code, out = summary(repo, old, new, capsys)
    assert code == 1
    regular = mode in ("regular", "executable")
    expected = "checks" if regular and content == "pytest" else "numerics"
    assert (NUMERICS_LINE.format(1) in out) is (expected == "numerics")
    assert (CHECKS_LINE.format(1) in out) is (expected == "checks")
