"""The diagnosis commenter, the tree sweep and the drift check."""

import pathlib

import check_submission_tree as T
import check_upstream_drift as D
import pr_diagnosis_comment as P


def test_diagnosis_quotes_only_the_summary_and_neutralises_it():
    log = ("checks\tstep\t2026-12-19T10:00:00.1Z ::error::@someone said <script>x</script> [a](http://e)\n"
           "checks\tstep\t2026-12-19T10:00:00.2Z noise that is not a check line\n"
           "checks\tstep\t2026-12-19T10:00:00.3Z   duplicates           FAILED (exit 1)\n")
    lines = P.summary(log)
    assert len(lines) == 2
    assert "@​someone" in lines[0] and "<script>" not in lines[0] and "](" not in lines[0]
    body = P.render(lines, "a" * 40, "https://example.org/run")
    assert P.MARKER in body and "duplicates" in body
    assert "resolved" in P.render([], "b" * 40, "", resolved=True)


def test_diagnosis_captures_verifier_fail_and_check_reasons():
    log = (
        "checks\tverify\t2026-12-19T10:00:00.1Z FAIL  my-sub: error 2.3e-03 + margin 1.0e-10 > epsilon 1.0e-03\n"
        "checks\tverify\t2026-12-19T10:00:00.1Z TIMEOUT  my-sub: interrupted by time limit (infrastructure failure)\n"
        "checks\tchecks\t2026-12-19T10:00:00.2Z FAIL: the trusted validation stack drifted from its pin:\n"
        "checks\tchecks\t2026-12-19T10:00:00.3Z   - verify/verify.py: changed\n"
        "checks\tchecks\t2026-12-19T10:00:00.4Z Authorship mismatch: PR author must be listed\n"
        "checks\tchecks\t2026-12-19T10:00:00.5Z   submissions/my-sub: authors ['@alice'] do not include @bob\n"
        "checks\tchecks\t2026-12-19T10:00:00.6Z Prose check failed: the text points at things a reviewer cannot open.\n"
        "checks\tchecks\t2026-12-19T10:00:00.7Z   PR body: absolute local path\n"
        "checks\tchecks\t2026-12-19T10:00:00.8Z     /tmp/secret.py\n"
        "checks\tchecks\t2026-12-19T10:00:00.9Z     unrelated indented noise\n"
    )
    lines = P.summary(log)
    joined = "\n".join(lines)
    assert "FAIL  my-sub: error 2.3e-03" in joined
    assert "TIMEOUT  my-sub: interrupted by time limit" in joined
    assert "verify/verify.py: changed" in joined
    assert "submissions/my-sub: authors" in joined
    assert "/tmp/secret.py" in joined
    assert "unrelated indented noise" not in joined


def test_diagnosis_find_pr_falls_back_to_open_pulls_for_forks(monkeypatch):
    import json
    import subprocess

    assert P.find_pr("o/r", "abc", [{"number": 12}]) == 12

    calls = []

    def fake_gh(*args, input_text=None):
        calls.append(args)
        if args[1].endswith("/commits/deadbeef/pulls"):
            return "[]"
        if "pulls?state=open" in args[2]:
            return "\n".join([
                json.dumps({"number": 49, "sha": "0000"}),
                json.dumps({"number": 50, "sha": "deadbeef"}),
            ]) + "\n"
        raise AssertionError(f"unexpected gh call: {args}")

    monkeypatch.setattr(P, "gh", fake_gh)
    assert P.find_pr("o/r", "deadbeef", []) == 50
    assert len(calls) == 2

    def fake_gh_422(*args, input_text=None):
        if "/commits/" in args[1]:
            raise subprocess.CalledProcessError(1, "gh")
        return json.dumps({"number": 51, "sha": "cafebabe"}) + "\n"

    monkeypatch.setattr(P, "gh", fake_gh_422)
    assert P.find_pr("o/r", "cafebabe", []) == 51


def test_diagnosis_find_pr_uses_the_fork_branch_first(monkeypatch):
    import json

    calls = []

    def fake_gh(*args, input_text=None):
        calls.append(args)
        if "head=alice%3Afix%2Fx" in args[1]:
            return json.dumps([{"number": 7, "head": {"sha": "old"}}, {"number": 8, "head": {"sha": "abc"}}])
        return "" if args[1] == "--paginate" else "[]"

    monkeypatch.setattr(P, "gh", fake_gh)
    # Exact match on owner:branch, and only at the commit that ran.
    assert P.find_pr("o/r", "abc", [], "alice", "fix/x") == 8
    assert len(calls) == 1
    # The branch has moved on: fall through to the other lookups (which find nothing here).
    calls.clear()
    assert P.find_pr("o/r", "gone", [], "alice", "fix/x") is None
    assert len(calls) == 3


def test_tree_sweep_finds_strays_symlinks_and_duplicates(tmp_path):
    s = tmp_path / "submissions"
    (s / "good").mkdir(parents=True)
    (s / "good" / "circuit.txt").write_text("circuit-a\n")
    (s / "good" / "submission.json").write_text("{}")
    assert T.problems(tmp_path) == []
    (s / "dup").mkdir()
    (s / "dup" / "circuit.txt").write_text("circuit-a\n")
    (s / "dup" / "submission.json").write_text("{}")
    (s / "linked").mkdir()
    (s / "linked" / "circuit.txt").symlink_to(s / "good" / "circuit.txt")
    (s / "linked" / "submission.json").write_text("{}")
    (s / "bad").mkdir()
    (s / "bad" / "circuit.txt").write_text("circuit-b\n")
    (s / "bad" / "notes.md").write_text("x")
    (s / "loose.txt").write_text("x")
    found = T.problems(tmp_path)
    assert any("bad" in f and "unexpected" in f and "missing" in f for f in found)
    assert any("loose.txt" in f for f in found)
    assert any("linked/circuit.txt" in f and "symlink" in f for f in found)
    assert any("good/circuit.txt" in f and "duplicate" in f for f in found)


def test_drift_check_finds_headers_and_reports_changes(tmp_path, monkeypatch):
    f = tmp_path / "verify" / "copied.py"
    f.parent.mkdir()
    f.write_text("# Provenance: copied from unitaryfoundation/qldpc-challenge\n#   path: verify/x.py\n"
                 "#   commit: " + "1" * 40 + "\n#   adapted: nothing\n")
    assert [c[0] for c in D.copied_files(tmp_path)] == ["verify/copied.py"]
    monkeypatch.setattr(D, "fetch", lambda repo, ref, path: b"old" if ref != "HEAD" else b"new")
    assert D.main(["--root", str(tmp_path)]) == 1
    monkeypatch.setattr(D, "fetch", lambda repo, ref, path: b"same")
    assert D.main(["--root", str(tmp_path)]) == 0


def test_every_copied_file_in_this_tree_has_a_parsable_header():
    root = pathlib.Path(__file__).resolve().parent.parent
    found = {c[0] for c in D.copied_files(root)}
    for p in root.rglob("*.py"):
        if ".venv" in p.parts:
            continue
        if p.read_text(errors="replace").startswith("# Provenance: copied from"):
            assert p.relative_to(root).as_posix() in found, p
