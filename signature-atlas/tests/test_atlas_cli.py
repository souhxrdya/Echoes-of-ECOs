"""The atlas command line (python -m eco_atlas) and its write guard: the outputs verify compares, a rebuilt atlas tree
compared with the stored one, the guard that keeps stage 4 out of the stage-3 results, the library and the baseline,
and the identity check of the stage-3 inputs (check; atlas refuses stale inputs).  The comparison functions shared
with stage 3 (eco_signatures.compare) are tested in signatures/tests/test_closure_controls.py (Verify)."""
import contextlib
import hashlib
import io
import json
import tempfile
from pathlib import Path

import pytest

from eco_atlas import __main__ as cli
from eco_atlas import atlas, figures
from eco_atlas import paths as atlas_paths
from eco_signatures import compare, paths
from test_closure_atlas import cat, repo, world  # noqa: F401 (fixtures)


def test_compared_files_are_the_current_outputs():
    """re-audit F4: verify covers the figures too (figures_status.json and every PNG drawn by figures.FIGURES)."""
    figs = {f"figures/{n}" for n, _ in figures.FIGURES}
    assert len(figs) == 9 and cli.FIGURE_FILES == tuple(n for n, _ in figures.FIGURES)
    assert set(cli.COMPARED) == {"atlas.json", "atlas_entries.csv", "CLAIMS.md", "figures/figures_status.json"} | figs
    assert [f[0] for f in cli.compared_files(Path("s"), Path("r"))] == [f"signature-atlas/{n}" for n in cli.COMPARED]
    for n in cli.COMPARED:
        assert (atlas_paths.ATLAS_ROOT / n).is_file(), n
    ident = figures.drawn_by()
    assert set(ident) == {"version", "rules_version", "code_sha256", "figures_py_sha256_lf", "atlas_py_sha256_lf"}
    assert ident["figures_py_sha256_lf"] == paths.source_sha256(Path(figures.__file__))
    assert ident["atlas_py_sha256_lf"] == paths.source_sha256(Path(atlas.__file__))
    assert ident["code_sha256"] == paths.code_sha256()


def test_rebuilt_atlas_tree_compares_equal(tmp_path):
    """A rebuilt atlas differs from the stored one in its timestamps only; any other value is a difference."""
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    s = tmp_path / "signatures.json"
    s.write_text(json.dumps({"v": 1.0}), encoding="utf8")

    def tree(root, stamp, value=1.0):
        (root / "figures").mkdir(parents=True)
        (root / "atlas.json").write_text(json.dumps({"generated_utc": stamp, "inputs": {"signatures_sha256": sha(s)},
                                                     "v": value}), encoding="utf8")
        (root / "atlas_entries.csv").write_text(f"k,v\nx,{value}\n", encoding="utf8")
        (root / "CLAIMS.md").write_text(f"# Claim table (generated {stamp})\ninputs {sha(s)[:16]}\n", encoding="utf8")
        (root / "figures" / "figures_status.json").write_text(json.dumps(
            {"signatures_sha256": sha(s), "figures": {"fig1_residuals.png": {"status": "DRAWN"}}}), encoding="utf8")
        for n in cli.FIGURE_FILES:
            (root / "figures" / n).write_bytes(b"\x89PNG same bytes " + n.encode())

    tree(tmp_path / "stored", "2026-01-01T00:00:00Z")
    tree(tmp_path / "regen", "2026-12-03T00:00:00Z")
    with contextlib.redirect_stdout(io.StringIO()):
        assert compare.compare_outputs(cli.compared_files(tmp_path / "stored", tmp_path / "regen")) == 0
    tree(tmp_path / "regen2", "2026-12-03T00:00:00Z", value=2.0)
    (tmp_path / "regen2" / "figures" / "fig9_qh_long.png").unlink()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert compare.compare_outputs(cli.compared_files(tmp_path / "stored", tmp_path / "regen2")) == 3
    assert "DIFFERENT signature-atlas/atlas.json" in buf.getvalue()
    assert "DIFFERENT signature-atlas/atlas_entries.csv" in buf.getvalue()
    assert "DIFFERENT signature-atlas/figures/fig9_qh_long.png: regenerated file missing" in buf.getvalue()


def test_write_guard():
    """Stage 4 writes its own outputs only: never under baseline/, response-library/ or signatures/ (the stage-3
    results, raw runs and code), and not its own code, tests or documents."""
    a = atlas_paths.ATLAS
    for p in (paths.BASELINE / "x.txt", paths.LIBRARY_ROOT / "results" / "x.json", paths.STAGE_ROOT / "results" /
              "signatures.json", paths.EXTRA_RUNS / "x.npz", paths.STAGE_ROOT / "eco_signatures" / "x.py",
              a / "eco_atlas" / "x.py", a / "tests" / "x.py", a / "README.md", a / "NARRATIVE.md", a / "x.json",
              Path(tempfile.gettempdir()) / "x"):
        with pytest.raises(atlas_paths.ForbiddenWrite):
            atlas_paths.assert_writable(p)
    for n in ("atlas.json", "atlas_entries.csv", "CLAIMS.md", "figures/fig1_residuals.png",
              "figures/figures_status.json"):
        assert atlas_paths.assert_writable(a / n) == (a / n).resolve()
    with pytest.raises(atlas_paths.ForbiddenWrite):      # an allowed extra root inside stage 3 stays refused
        atlas_paths.assert_writable(paths.RESULTS / "x.json", extra_roots=[paths.RESULTS])
    assert atlas_paths.assert_writable(Path(tempfile.gettempdir()) / "x", extra_roots=[tempfile.gettempdir()])


def _run(*argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        code = cli.main(list(argv))
    return code, buf.getvalue()


def test_check_and_atlas_refuse_stale_or_missing_inputs(world, monkeypatch):
    """check reports each stage-3 result; atlas and figures refuse a stale input (exit status 1, nothing written)."""
    monkeypatch.setattr(atlas_paths, "checkout_problems", lambda: [])
    code, out = _run("check")
    assert code == 0 and out.count("ok       ") == 4, out
    (world.runs / "O120-B0" / "records" / "BS.npz").write_bytes(b"BS O999")      # a raw control run changed
    code, out = _run("check")
    assert code == 1 and "STALE    controls.json" in out and "BS.npz" in out, out
    code, out = _run("atlas")
    assert code == 1 and "refuses stale stage-3 inputs" in out and "BS.npz" in out, out
    assert not (world.atl / "atlas.json").exists()
    code, out = _run("figures")
    assert code == 1 and "not drawn from stale stage-3 inputs" in out and "BS.npz" in out, out
    assert not (world.atl / "figures").exists()
    (world.res / "unlisted_poles.json").unlink()
    code, out = _run("check")
    assert code == 1 and "MISSING  unlisted_poles.json" in out, out


def test_consistent_inputs_build(world, monkeypatch):
    monkeypatch.setattr(atlas_paths, "checkout_problems", lambda: [])
    code, out = _run("atlas")
    assert code == 0, out
    for n in ("atlas.json", "atlas_entries.csv", "CLAIMS.md"):
        assert (world.atl / n).is_file()
    assert json.loads((world.atl / "atlas.json").read_text(encoding="utf8"))["inputs"]["signatures_json"] == \
        "signatures/results/signatures.json"


def test_checkout_problems_name_a_foreign_library(monkeypatch):
    assert atlas_paths.checkout_problems() == []
    monkeypatch.setattr(paths, "LIBRARY_ROOT", Path(tempfile.gettempdir()) / "other-checkout" / "response-library")
    probs = atlas_paths.checkout_problems()
    assert len(probs) == 1 and "not from this checkout" in probs[0]
    code, out = _run("check")
    assert code == 2 and "cannot run" in out
