"""The read-only audit of the committed outputs (python -m eco_atlas audit; eco_atlas.audit), the check a fresh clone
can run without the raw runs: both stages list the same recorded raw-run files, only an absent raw-run file is
excused, the committed outputs pass (RAW_INPUTS_VERIFIED with the raw runs, RAW_INPUTS_NOT_VERIFIED without them),
and tampered copies of the stage-3 results or of the atlas outputs fail."""
import contextlib
import io
import json
import shutil

import pytest
from PIL import Image

from eco_atlas import __main__ as cli
from eco_atlas import atlas, audit
from eco_atlas import paths as atlas_paths
from eco_signatures import __main__ as stage3
from eco_signatures import paths

RESULTS = paths.STAGE_ROOT / "results"
RUNS_PRESENT = (paths.EXTRA_RUNS / "E0-B0" / "plan.json").is_file()


def _audit(**kw):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        code = audit.audit(**kw)
    return code, out.getvalue()


@pytest.fixture(scope="module")
def rebuilt(tmp_path_factory):
    """The atlas rebuilt from the committed stage-3 results by the audit's own rebuild (about half a minute)."""
    dest = tmp_path_factory.mktemp("rebuilt")
    assert audit.rebuild(dest) == 0
    return dest


@pytest.fixture
def clone(monkeypatch):
    """As in a fresh clone: every recorded raw-run file is absent (every other recorded input is checked as usual)."""
    real = atlas._input_problems

    def without_runs(files):
        gone = {f for f, h in files.items() if f.startswith(audit.RAW) and h}
        rest = {f: h for f, h in files.items() if f not in gone}
        return [f"{f}: recorded input missing" for f in sorted(gone)] + (real(rest) if rest or not files else [])
    monkeypatch.setattr(atlas, "_input_problems", without_runs)


@pytest.fixture
def copies(tmp_path):
    """Copies of the committed stage-3 results and atlas outputs, to tamper with."""
    res, atl = tmp_path / "results", tmp_path / "signature-atlas"
    shutil.copytree(RESULTS, res)
    for n in cli.COMPARED:
        (atl / n).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(atlas_paths.ATLAS_ROOT / n, atl / n)
    return res, atl


def test_both_stages_list_the_same_recorded_raw_runs():
    """The raw-run files the stage-3 driver checks (eco_signatures runs and verify) are those whose SHA-256 the atlas
    re-checks (staleness_report) and the audit counts: 323 files, with the same hashes."""
    d = {n: json.loads((RESULTS / n).read_text(encoding="utf8")) for n in audit.STAGE3_FILES}
    mine = {f: h for f, h in atlas._signatures_raw_records(d["signatures.json"]) if f.startswith(audit.RAW)}
    mine.update({f: h for f, h in atlas._control_run_files(d["controls.json"]).items() if f.startswith(audit.RAW)})
    mine.update(d["qh_long_packets.json"]["inputs"])
    assert stage3.recorded_raw_inputs() == mine and len(mine) == 323


def test_only_an_absent_raw_run_is_excused():
    f = "signatures/runs/E0-B0/records/gs-0cf9a22d8afe8914a27da6ab.h5"
    assert audit.absent_raw_run(f"{f}: recorded input missing") == f
    assert audit.absent_raw_run(f"controls.json: {f}: recorded input missing") == f
    for p in (f"{f}: changed since it was recorded", f"{f}: no sha256 recorded",
              f"signatures.json: {f}: recorded with 2 different sha256", "no input file hashes recorded",
              "response-library/results/entries.json: recorded input missing",
              "signatures/runs/../baseline/x.json: recorded input missing",
              "signatures/runs/S3-B0/<archive of BS_coarse in BS@S3 not recorded>: recorded input missing"):
        assert audit.absent_raw_run(p) is None, p
    problems = lambda files: [f"{f}: recorded input missing", "response-library/x.json: recorded input missing",
                              f"{f}: changed since it was recorded"]
    assert audit.excusing_absent_raw_runs(problems)({}) == problems({})[1:]


def test_committed_outputs_pass(rebuilt):
    code, out = _audit(rebuilt=rebuilt)
    assert code == 0 and "audit: PASS" in out, out
    assert (f"{audit.VERIFIED}: all 323" if RUNS_PRESENT else f"{audit.NOT_VERIFIED}: 323 of the 323") in out, out


def test_committed_outputs_pass_without_the_raw_runs(rebuilt, clone):
    """As in a fresh clone: the audit passes, says RAW_INPUTS_NOT_VERIFIED and leaves fig9 (drawn from the long-QH
    records) out of the comparison."""
    code, out = _audit(rebuilt=rebuilt)
    assert code == 0 and "audit: PASS" in out and "the 12 atlas outputs compared" in out, out
    assert f"{audit.NOT_VERIFIED}: 323 of the 323" in out and "not redrawn signature-atlas/figures/fig9_qh_long.png" in out
    assert "PNG bytes, pixels and remaining status-entry details NOT_VERIFIED" in out


def test_tampered_atlas_outputs_fail(rebuilt, clone, copies):
    """A claim status in atlas.json and in CLAIMS.md, a number of the entries table, a note of the figure manifest,
    one pixel of a figure and a truncated figure: each is reported, and the audit fails."""
    res, atl = copies
    a = json.loads((atl / "atlas.json").read_text(encoding="utf8"))
    claim = a["claims"][0]
    status, other = claim["status"], "NEGATIVE" if claim["status"] != "NEGATIVE" else "ESTABLISHED"
    claim["status"] = other
    (atl / "atlas.json").write_text(json.dumps(a, indent=1), encoding="utf8")
    lines = (atl / "CLAIMS.md").read_text(encoding="utf8").splitlines(keepends=True)
    i = next(i for i, x in enumerate(lines) if x.startswith(f"| {claim['id']} | {status} |"))
    lines[i] = lines[i].replace(f"| {status} |", f"| {other} |", 1)
    (atl / "CLAIMS.md").write_text("".join(lines), encoding="utf8")
    lines = (atl / "atlas_entries.csv").read_text(encoding="utf8").splitlines(keepends=True)
    fields = lines[1].split(",")
    j = next(j for j, x in enumerate(fields) if "." in x and x.replace(".", "").replace("e-", "").isdigit())
    fields[j] = repr(float(fields[j]) * (1 + 1e-6))
    lines[1] = ",".join(fields)
    (atl / "atlas_entries.csv").write_text("".join(lines), encoding="utf8")
    st = json.loads((atl / "figures" / "figures_status.json").read_text(encoding="utf8"))
    st["figures"]["fig1_residuals.png"]["notes"].append("edited by hand")
    (atl / "figures" / "figures_status.json").write_text(json.dumps(st, indent=1), encoding="utf8")
    with Image.open(atl / "figures" / "fig1_residuals.png") as im:
        im.load()
        px = im.getpixel((0, 0))
        im.putpixel((0, 0), tuple(255 - c for c in px) if isinstance(px, tuple) else 255 - px)
        im.save(atl / "figures" / "fig1_residuals.png")
    png = atl / "figures" / "fig2_modes_complex_plane.png"
    png.write_bytes(png.read_bytes()[:2000])
    code, out = _audit(results=res, atlas_dir=atl, rebuilt=rebuilt)
    assert code == 1 and "audit: FAIL (6 of 12 atlas output(s) differ" in out, out
    for n in ("atlas.json", "CLAIMS.md", "atlas_entries.csv", "figures/figures_status.json",
              "figures/fig1_residuals.png", "figures/fig2_modes_complex_plane.png"):
        assert f"DIFFERENT signature-atlas/{n}" in out, n


def _perturb_first_float(doc):
    """Change the first non-zero float found (depth first) by one part in a million."""
    stack = [doc]
    while stack:
        d = stack.pop()
        for k, v in (d.items() if isinstance(d, dict) else enumerate(d) if isinstance(d, list) else ()):
            if isinstance(v, float) and v:
                d[k] = v * (1 + 1e-6)
                return
            stack.append(v)
    raise AssertionError("no float to change")


ZERO = "0" * 64
TAMPERED = [   # (file, change, what the audit reports)
    ("results/signatures.json", _perturb_first_float, "controls.json was computed from a different signatures.json"),
    ("results/controls.json", lambda d: d["computed_from"].update(code_sha256=ZERO),
     "controls.json computed_from code_sha256"),
    ("results/unlisted_poles.json", _perturb_first_float, "atlas.json records unlisted_poles.json"),
    ("results/qh_long_packets.json", _perturb_first_float, "atlas.json records qh_long_packets.json"),
    # a recorded raw-run hash: with the raw runs, "changed since it was recorded"; without them, the hash link
    ("results/qh_long_packets.json", lambda d: d["inputs"].update({next(iter(d["inputs"])): ZERO}),
     "atlas.json records qh_long_packets.json"),
    ("signature-atlas/atlas.json", lambda d: d["inputs"].update(analysis_code_sha256=ZERO),
     "atlas.json analysis_code_sha256 is not the current code's"),
    ("signature-atlas/figures/figures_status.json",
     lambda d: d["figures"]["fig1_residuals.png"]["inputs"].update({"signatures.json": ZERO}),
     "figures_status.json fig1_residuals.png: input signatures.json recorded as 000000000000"),
]


@pytest.mark.parametrize("name,change,reported", TAMPERED, ids=[f"{t[0]}-{i}" for i, t in enumerate(TAMPERED)])
def test_tampered_results_and_links_fail(clone, copies, tmp_path, name, change, reported):
    """A changed stage-3 result is caught by the hashes the other results and the atlas record of it, a changed
    identity by the current code's; the audit then stops before rebuilding anything."""
    res, atl = copies
    path = (res if name.startswith("results/") else atl) / name.split("/", 1)[1]
    doc = json.loads(path.read_text(encoding="utf8"))
    change(doc)
    path.write_text(json.dumps(doc, indent=1), encoding="utf8")
    code, out = _audit(results=res, atlas_dir=atl, rebuilt=tmp_path / "never-used")
    assert code == 1 and reported in out and "the atlas was not rebuilt" in out, out


def test_command_line(monkeypatch, tmp_path):
    monkeypatch.setattr(audit, "audit", lambda: 7)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        assert cli.main(["audit"]) == 7
        assert cli.main(["compare"]) == 2
        assert cli.main(["compare", str(tmp_path)]) == 2 and stage3.main(["compare", str(tmp_path)]) == 2
    assert out.getvalue().count("lacks some of") == 2
