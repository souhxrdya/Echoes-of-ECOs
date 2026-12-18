"""Atlas figures (PNG, 150 dpi) in ``signature-atlas/figures``.  Units: G = c = M = 1 (times in M, frequencies as M
omega); amplitudes over A_ref, the BH prompt peak max|psi_BH| on [100, 190) M.  Accepted entries are drawn
solid/filled; library-inconclusive entries dashed/hollow and labelled display-only.  Family colours (validated
categorical palette, fixed order): GS blue, WH orange, BS aqua, QH yellow; marker shapes repeat the identity for print
and colour-vision deficiency.  The figures display computed fields; none of them decides a status.

Rules (closure pass):

* Inputs belong together.  A targeted figure (fig8 from results/controls.json, fig9 from results/qh_long_packets.json)
  is drawn only when ``atlas.staleness(sig, sha256 of results/signatures.json, {name: data})`` is empty: the atlas's
  own guard (rules, version, analysis code and library catalogue of signatures.json; analysis code, rules, version,
  source signatures.json and every recorded raw input of the targeted result).  Otherwise, and when the input is
  missing or its raw records are refused, a placeholder listing the reasons replaces the figure under its own file
  name, so a figure left over from an earlier run never survives.  A figure drawn from a signatures.json that does not
  match the current rules, version, analysis code or catalogue carries a STALE INPUT stamp with the reasons.  The
  outcome of every figure is kept in ``STATUS`` and written by ``make_all`` to figures/figures_status.json.
* Unknown is never zero: a None or non-finite value is not drawn (the panel notes list what was not drawn), an unknown
  uncertainty draws no error bar, a NON_ASYMPTOTIC level spread is drawn dotted (descriptive, not an uncertainty), a
  refinement-only uncertainty is drawn dashed (REFINEMENT_ONLY), and Re and Im terms are kept apart.
* A component that is not found is "not recovered above A_thr" (ringing.recoverability: a calibration of the analysis
  method in that signal and window, not detector injection-recovery); with threshold_bracketed False every tested
  amplitude was recovered and A_thr is only an upper bound on the method's threshold.
* A finding is drawn on the evidence the atlas decides it on (the atlas function is named at each figure).  A search is
  a completed search only when the ringing extraction is OK against a quantified floor (atlas._ringing_clause) or the
  packet search is COMPLETED: otherwise nothing found or not found in it is drawn as a finding ("not analysed", the
  status named).  A non-detection is qualified by the weaker of its threshold's and its extraction's floor
  (REFINEMENT_ONLY: A_thr can only be too low; unquantified: no limit).  A positive finding on a floor without the
  controls term is drawn hollow and labelled NOT_RUN; a TENSION decides only on a COMPLETE basis
  (atlas._match_clause); a controls row is drawn in WARN exactly where atlas CTL-1 fails on it (ctl_decisive), each
  sub-state with its own marker; a forward prediction is decided from its mismatch levels as atlas QH-2 / QH-3 decide
  it (an excess without the control term decides nothing; a stored status that disagrees with its levels is not
  judged), the long-record one on a REFINEMENT_ONLY basis and only for supported packets after the first (supported
  as atlas QH-3 reads the support test, qh_support, never the stored flag alone).
* Refinement (evidence.decide, as the atlas decides): a NON_ASYMPTOTIC level spread never enters a bar or a ratio as an
  uncertainty.  A comparison made on the three refinement levels of a NON_ASYMPTOTIC ladder that changes with
  resolution decides nothing: a ringing match SEEN_LEVEL_DEPENDENT, a root check ROOT_FOUND_LEVEL_DEPENDENT, the
  BH-ringing residual comparison LEVEL_DEPENDENT (fig2) and a controls row LEVEL_DEPENDENT (fig8) each have their own
  marker and legend entry, are noted on the panel and are listed under ``level_dependent`` in figures_status.json; a
  controls row compared on the levels is drawn at its worst level with the span of its per-level z; a bar of an
  observable on a NON_ASYMPTOTIC ladder (fig7 slowest decay time, fig9 packet amplitude and peak time) holds the other
  terms only (dash-dot), its level values beside it as ticks (the fig9 table marks such a column L).  A long-QH packet
  is supported as atlas QH-3 reads it (qh_support): a support test made on the levels of a NON_ASYMPTOTIC local ladder
  must reach K_FLOOR on every level, a packet of the older layout tested against such a ladder is not supported, and a
  support test that changes with resolution decides nothing (noted on fig9 and listed under ``level_dependent``).
* QH: the stored correction is drawn directly; the loop applied to the whole record is a construction identity, never a
  prediction; the forward prediction uses the record before the valley only; no mode spectrum is computed for QH (the
  implementation has no validated complex-frequency continuation of its reflectivity).
* Readability (fig2, fig8, fig9): the figure keeps its markers, legend, uncertainty bars and scope line; the per-item
  audit notes (states, thresholds, terms, what was not drawn, the full fig9 packet table) are not drawn but recorded
  with the figure's outcome (``STATUS[name]["notes"]``, figures_status.json), so that the figures stay legible at
  document size and no note is lost.  The other figures still draw their notes.
"""
from __future__ import annotations

import functools
import hashlib
import json
import math
import textwrap
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

from eco_signatures import cavity, delays, measures, qh, rules, spectral  # noqa: E402
from eco_signatures.paths import RESULTS  # noqa: E402
from eco_signatures.pulses import crest_envelope  # noqa: E402
from eco_signatures.ringing import BH_QNM  # noqa: E402

from .paths import ATLAS, assert_writable  # noqa: E402

COL = {"GS": "#2a78d6", "WH": "#eb6834", "BS": "#1baf7a", "QH": "#eda100", "BH": "#52514e"}
MRK = {"GS": "o", "WH": "s", "BS": "^", "QH": "D"}
INK, MUTED, GRID, WARN = "#0b0b0b", "#898781", "#e1e0d9", "#9c3a10"
RAMP = {"GS": ["#86b6ef", "#3987e5", "#1c5cab", "#0d366b"], "WH": ["#f3a27f", "#eb6834", "#b8461a", "#7a2c0e"],
        "BS": ["#7fd6b4", "#1baf7a", "#127a55", "#0b4f37"], "QH": ["#f6c95e", "#eda100", "#b37900", "#7a5300"]}
TAU_BH = 1.0 / abs(BH_QNM.imag)
BS_EXAMPLE = "bs-sigma_c-0.22-E0"     # the BS B0 point (controls.B0["BS"]): fig6 draws its records when present
QH_REFERENCE_EPLM = 1e8               # fig5/fig7 reference hierarchy (the long record's E_Pl M) when present

COMPLETE, REFINEMENT_ONLY, UNQUANTIFIED = "COMPLETE", "REFINEMENT_ONLY", "UNQUANTIFIED"
_RANK = {COMPLETE: 0, REFINEMENT_ONLY: 1, UNQUANTIFIED: 2}


def fp_terms(fp: dict) -> tuple:
    """(u, basis, why) of a forward prediction as atlas QH-2 and QH-3 read it (atlas._fp_terms, the atlas's own rule):
    u = its control sensitivity + its comparison-window edge term; ``why`` names an unknown term that decides nothing
    (then u is None and no verdict is drawn)."""
    from . import atlas
    return atlas._fp_terms(fp)

DRAWN, DRAWN_STALE = "DRAWN", "DRAWN_FROM_STALE_SIGNATURES"
NOT_DRAWN_STALE, NOT_DRAWN_MISSING = "NOT_DRAWN_STALE_INPUT", "NOT_DRAWN_MISSING_INPUT"
NOT_DRAWN_REFUSED, NOT_DRAWN_ERROR = "NOT_DRAWN_INPUT_REFUSED", "NOT_DRAWN_ERROR"
STATUS: dict = {}                     # figure file -> {"state", "reasons", "inputs", "level_dependent", "notes"}
READABLE = {"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11.5, "xtick.labelsize": 10.5,
            "ytick.labelsize": 10.5, "legend.fontsize": 10, "legend.title_fontsize": 10.5}   # fig2, fig8, fig9

plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "figure.facecolor": "white", "axes.titlesize": 9})


# ------------------------------------------------------------------------------------------------ helpers
def _readable(f):
    """Draw a figure with the READABLE font sizes (fig2, fig8, fig9: legible at document size)."""
    @functools.wraps(f)
    def wrapped(*a, **k):
        with plt.rc_context(READABLE):
            return f(*a, **k)
    return wrapped


def _num(x):
    """A finite real number as float; None for None, NaN, infinities, booleans and non-numbers (unknown, never 0)."""
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, float, np.integer, np.floating)):
        return None
    x = float(x)
    return x if math.isfinite(x) else None


def _cplx(v):
    """[re, im] as a complex number; None when either part is unknown."""
    if isinstance(v, (list, tuple)) and len(v) == 2:
        a, b = _num(v[0]), _num(v[1])
        if a is not None and b is not None:
            return complex(a, b)
    return None


def _pos(y):
    """Values for a log axis: anything not finite and positive becomes NaN (not drawn), never a floor value."""
    y = np.asarray(y, float)
    return np.where(np.isfinite(y) & (y > 0), y, np.nan)


def _g(x, nd=3):
    v = _num(x)
    return "unknown" if v is None else f"{v:.{nd}g}"


def _w(w):
    return "unknown" if w is None else f"{w.real:.4f}{w.imag:+.4f}i"


def _wl(w):
    """A stored [Re, Im] pair as a complex number whose damping may be tiny (Im to three significant digits)."""
    re, im = (_num(x) for x in (list(w or ()) + [None, None])[:2])
    return "unknown" if re is None or im is None else f"{re:.4f}{im:+.3g}i"


def _ramp(model, i):
    r = RAMP.get(model) or [COL.get(model, INK)]
    return r[i % len(r)]


def _entries(sig, model):
    """The signatures.json entries of one model, by parameter value."""
    rows = [s for s in (sig.get("entries") or {}).values() if s.get("model") == model]
    return sorted(rows, key=lambda s: (_num(s.get("value")) is None, _num(s.get("value")) or 0.0))


def _lib_entry(lib, eid):
    return (getattr(lib, "entries", None) or {}).get(eid)


def _usable(s) -> bool:
    return s.get("usable_for_claims") is True


def _fill(s, width, **kw):
    """textwrap.fill that never splits a hyphenated word (labels such as REFINEMENT_ONLY or refinement-only)."""
    return textwrap.fill(s, width, break_on_hyphens=False, **kw)


def _text_block(ax, lines, size=6.5, width=150, max_lines=30, y=1.0):
    """Notes in an axis without frame (wrapped; truncated with a count, never silently)."""
    ax.axis("off")
    out = []
    for ln in lines:
        out.extend(textwrap.wrap(str(ln), width, subsequent_indent="   ", break_on_hyphens=False) or [""])
    if len(out) > max_lines:
        out = out[:max_lines - 1] + [f"... {len(out) - max_lines + 1} more lines (see the result files)"]
    ax.text(0.0, y, "\n".join(out), transform=ax.transAxes, va="top", ha="left", fontsize=size, color=INK)


def _vbar(ax, x, y, s, style="-", color=INK, lw=1.0, gid=None, log=True, notes=None, tag=""):
    """Vertical uncertainty bar y +- s (s None: nothing drawn, None returned).  On a log axis a lower end <= 0 cannot
    be drawn: the bar stops at 1e-3 y (open at the bottom) and that is noted."""
    s = _num(s)
    if s is None:
        return None
    lo = y - s
    if log and lo <= 0:
        lo = 1e-3 * y
        if notes is not None:
            notes.append(f"{tag}: uncertainty {s:.2g} exceeds the value; the bar is open at the bottom")
    return ax.vlines(x, lo, y + s, colors=color, linestyles=style, lw=lw, gid=gid)


def _worst(*bases) -> str:
    """Weakest evidence basis, the rule of atlas.worst: COMPLETE < REFINEMENT_ONLY < UNQUANTIFIED; anything else (None,
    a missing or unknown label) counts as UNQUANTIFIED, never as COMPLETE; no argument gives UNQUANTIFIED."""
    return max((b if b in _RANK else UNQUANTIFIED for b in bases), key=_RANK.get, default=UNQUANTIFIED)


def _limit_usable(p, rec_key) -> bool:
    """atlas._limit_usable: an ABOVE_LIMIT controls row decides only with a threshold on a COMPLETE floor and
    limit_usable True (on a REFINEMENT_ONLY floor a threshold can only be too low)."""
    return (p.get(rec_key) or {}).get("floor_state") == COMPLETE and p.get("limit_usable", True) is True


def _extraction(ring) -> tuple:
    """(searched, status, floor) of a ringing extraction.  searched: status OK against a quantified floor (COMPLETE or
    REFINEMENT_ONLY), the test of atlas._ringing_clause; otherwise no search against a quantified floor was completed,
    so what it found or did not find is no finding (the atlas makes its comparisons UNTESTED)."""
    ring = ring if isinstance(ring, dict) else {}
    st, fl = ring.get("status"), ring.get("floor_state")
    return st == "OK" and fl in (COMPLETE, REFINEMENT_ONLY), st or "not recorded", fl or "not recorded"


def recoverability_text(rec, floor=None) -> str:
    """The statement a ringing.recoverability dict supports: "not recovered above A_thr", never more (a calibration of
    the analysis method in that signal and window, not detector injection-recovery).  A_thr holds on the weaker of
    the calibration's own floor and ``floor`` (the floor of the extraction whose non-detection it calibrates; the
    basis of atlas WH-1): as stated on a COMPLETE floor; on a REFINEMENT_ONLY floor it can only be too low (said so);
    on an unquantified or unrecorded floor no limit is stated."""
    if not isinstance(rec, dict) or not rec.get("state"):
        return "no injection calibration recorded"
    st, thr = rec["state"], _num(rec.get("A_thr_over_A_ref"))
    if st == "CALIBRATED" and thr is not None:
        b = _worst(rec.get("floor_state"), *(() if floor is None else (floor,)))
        if b == UNQUANTIFIED:
            fls = f"calibration floor {rec.get('floor_state') or 'not recorded'}" + (
                "" if floor is None else f", extraction floor {floor}")
            return f"A_thr = {thr:.2g} A_ref on a floor that is not quantified ({fls}): no limit stated"
        q = "" if b == COMPLETE else f"; floor {b}: A_thr can only be too low"
        if rec.get("threshold_bracketed") is True:
            return f"not recovered above A_thr = {thr:.2g} A_ref (threshold bracketed{q})"
        return (f"not recovered above A_thr = {thr:.2g} A_ref (an upper bound on the method's threshold: every tested "
                f"amplitude was recovered{q})")
    if st == "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE":
        return f"not recovered at any tested amplitude (up to {max(rules.RECOVERY_AMPLITUDES):.2g} A_ref): no limit"
    if st == "FLOOR_UNKNOWN":
        return "no calibration (floor unknown): no limit"
    if st == "NOT_ANALYSED":
        return f"no calibration ({rec.get('reason') or 'not analysed'}): no limit"
    return f"calibration state {st}: no limit stated"


def not_seen_label(rec, floor=None) -> str:
    """Short in-plot label of a verified pole that a completed extraction did not recover (the note carries
    recoverability_text): A_thr qualified on a REFINEMENT_ONLY floor (the weaker of the calibration's and
    ``floor``), no limit on an unquantified one, none without a calibration."""
    rec = rec if isinstance(rec, dict) else {}
    st, thr = rec.get("state"), _num(rec.get("A_thr_over_A_ref"))
    if st == "CALIBRATED" and thr is not None:
        b = _worst(rec.get("floor_state"), *(() if floor is None else (floor,)))
        return (f"not recovered above A_thr = {thr:.0e}" if b == COMPLETE else
                f"not recovered above A_thr = {thr:.0e}\n({b} floor: A_thr may be too low)" if b == REFINEMENT_ONLY else
                "not recovered; floor not quantified: no limit")
    if st == "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE":
        return "not recovered at any tested amplitude: no limit"
    return f"not recovered; no calibration ({st}): no limit" if st else "not recovered; no calibration"


# ------------------------------------------------------------------------------------------------ staleness and saving
def _jsonable(x):
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, complex):
        return [x.real, x.imag]
    raise TypeError(type(x))


def _sig_sha(sig):
    """sha256 of results/signatures.json when that file holds ``sig``; None when it is missing or holds another
    analysis (a targeted result can then not be matched to the analysis drawn)."""
    p = RESULTS / "signatures.json"
    if not p.is_file():
        return None
    raw = p.read_bytes()
    try:
        same = json.loads(raw) == json.loads(json.dumps(sig, default=_jsonable))
    except (TypeError, ValueError):
        same = False
    return hashlib.sha256(raw).hexdigest() if same else None


def _staleness(sig, sig_sha, targeted) -> list:
    """atlas.staleness, the atlas's own guard.  A guard that cannot be evaluated is a reason, never consistency."""
    try:
        from . import atlas
        return [str(r) for r in atlas.staleness(sig, sig_sha, targeted)]
    except Exception as exc:          # noqa: BLE001 - an unevaluated guard must never read as "consistent"
        return [f"staleness guard not evaluated ({type(exc).__name__}: {exc})"]


def _save(fig, name, state=DRAWN, reasons=(), inputs=None, level_dependent=(), notes=()):
    """Write the figure and record its outcome in STATUS: state, reasons, inputs, ``level_dependent``, the drawn
    comparisons that change with resolution (decided on the refinement levels of a NON_ASYMPTOTIC ladder: not
    decisive), and ``notes``, the figure's audit notes that are recorded rather than drawn (fig2, fig8, fig9)."""
    reasons = [str(r) for r in reasons]
    if state == DRAWN_STALE:
        fig.text(0.0, 1.0, _fill("STALE INPUT - drawn for inspection only; signatures.json does not match the "
                                         "current analysis: " + "; ".join(reasons), 190),
                 color=WARN, fontsize=8, weight="bold", va="bottom", ha="left")
    p = assert_writable(ATLAS / "figures" / name)
    p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(p, dpi=150, bbox_inches="tight")
    plt.close(fig)
    STATUS[name] = {"state": state, "reasons": reasons, "inputs": dict(inputs or {}),
                    "level_dependent": [str(x) for x in level_dependent], "notes": [str(x) for x in notes]}
    return p


def _finish(fig, name, sig, level_dependent=(), notes=()):
    """Save a figure drawn from signatures.json, stamped STALE INPUT when that file is stale (atlas.staleness)."""
    probs = _staleness(sig, None, {})
    return _save(fig, name, DRAWN_STALE if probs else DRAWN, probs, {"signatures.json": _sig_sha(sig)},
                 level_dependent, notes)


def _axis_modes(x) -> list:
    """[mode_re, mode_im] of a stored refinement_mode (atlas._modes): a list or tuple of two, a dict with "re"/"im",
    or one string for both axes; [None, None] when not recorded."""
    if isinstance(x, (list, tuple)) and len(x) == 2:
        return [x[0], x[1]]
    if isinstance(x, dict):
        return [x.get("re"), x.get("im")]
    if isinstance(x, str):
        return [x, x]
    return [None, None]


def _level_diff_text(rec: dict, sigma_key: str, us=None) -> str:
    """The per-level differences of a comparison decided on the refinement levels, per axis in LEVELS mode, with the
    record's ``sigma_key`` term (the other terms; a NON_ASYMPTOTIC spread is never one of them), or the per-axis values
    ``us`` labelled ``sigma_key``: "Re levels a/b/c (sigma_key u)"; "levels not recorded" when no axis carries three
    finite values."""
    ld = rec.get("level_differences") if isinstance(rec.get("level_differences"), dict) else {}
    if not isinstance(us, (list, tuple)):
        us = rec.get(sigma_key) if isinstance(rec.get(sigma_key), (list, tuple)) else [None, None]
    out = []
    for k, (ax, mode) in enumerate(zip(("re", "im"), _axis_modes(rec.get("refinement_mode")))):
        lv = ld.get(ax)
        if mode != "LEVELS" or not isinstance(lv, (list, tuple)) or len(lv) != 3:
            continue
        u = us[k] if len(us) == 2 else None
        out.append(f"{ax.capitalize()} level differences {'/'.join(_g(v) for v in lv)} ({sigma_key} {_g(u)})")
    return "; ".join(out) or "levels not recorded"


def root_other_terms(rc: dict) -> list:
    """Per-axis other terms of a root check decided on the refinement levels, as rootcheck.decide_part uses them: the
    component's method + controls + interpolation (component_sigma; on a REFINEMENT_ONLY row, where a control or
    interpolation term was not assessed, component_sigma_known_terms) plus the root's own sigma_num; None on an axis
    where a term is unknown."""
    key = "component_sigma_known_terms" if rc.get("basis") == "REFINEMENT_ONLY" else "component_sigma"
    cs = rc.get(key) if isinstance(rc.get(key), (list, tuple)) and len(rc.get(key)) == 2 else [None, None]
    rs = _num(rc.get("root_sigma_num"))
    return [None if (_num(c) is None or rs is None) else _num(c) + rs for c in cs]


def _placeholder(name, title, state, reasons, inputs=None):
    """The figure's file replaced by the reasons why it is not drawn (a left-over figure never survives)."""
    reasons = [str(r) for r in reasons]
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.axis("off")
    ax.text(0.0, 1.0, f"{title}\nNOT DRAWN ({state}): nothing from these inputs is shown", transform=ax.transAxes,
            fontsize=10, color=WARN, weight="bold", va="top")
    shown = [_fill(f"- {r}", 150, subsequent_indent="  ") for r in reasons[:14]]
    if len(reasons) > 14:
        shown.append(f"- ... and {len(reasons) - 14} more (figures_status.json)")
    ax.text(0.0, 0.74, "\n".join(shown), transform=ax.transAxes, fontsize=7, va="top", family="monospace")
    return _save(fig, name, state, reasons, inputs)


def _guarded(sig, key, fname, name, title):
    """(data, inputs, None) for a targeted result that belongs with signatures.json; otherwise (None, None, path of
    the placeholder drawn under ``name`` with the reasons)."""
    p = RESULTS / fname
    if not p.is_file():
        return None, None, _placeholder(name, title, NOT_DRAWN_MISSING,
                                        [f"results/{fname} does not exist (python -m eco_signatures controls)"])
    raw = p.read_bytes()
    inputs = {"signatures.json": _sig_sha(sig), fname: hashlib.sha256(raw).hexdigest()}
    try:
        data = json.loads(raw)
    except ValueError as exc:
        return None, None, _placeholder(name, title, NOT_DRAWN_REFUSED, [f"results/{fname} is not JSON ({exc})"], inputs)
    probs = _staleness(sig, inputs["signatures.json"], {key: data})
    if probs:
        return None, None, _placeholder(name, title, NOT_DRAWN_STALE, probs, inputs)
    return data, inputs, None


# ------------------------------------------------------------------------------------------------ fig1
def _class_text(s) -> str:
    c = s.get("class") or {}
    lab = c.get("label")
    if lab is None:
        return "class not computed"
    out = str(lab).replace("_", " ").lower()
    if lab == "INCONCLUSIVE" and c.get("reason"):
        out += f" ({str(c['reason']).split(':')[0]})"
    return out


def fig_residuals(lib, sig):
    models = ("GS", "WH", "BS", "QH")
    ncol = max([len(lib.by_model(m)) for m in models] + [1])
    fig, axes = plt.subplots(4, ncol, figsize=(3.3 * ncol, 10), sharex=True, sharey=True, squeeze=False)
    ents = sig.get("entries") or {}
    for row, model in enumerate(models):
        es = lib.by_model(model)
        for col in range(ncol):
            ax = axes[row, col]
            if col >= len(es):
                ax.axis("off")
                continue
            e = es[col]
            s = ents.get(e.entry_id)
            t, a = e.t, e.A_ref
            m = t >= 20
            ax.semilogy(t[m], _pos(np.abs(e.bh[2][m]) / a), color=MUTED, lw=0.5, ls=":", label="|BH| / A_ref")
            ax.semilogy(t[m], _pos(np.abs(e.res[2][m]) / a), color=COL[model], lw=0.7,
                        ls="-" if e.usable_for_claims else "--",
                        label="|stored correction| / A_ref (graded directly)" if model == "QH" else "|residual| / A_ref")
            ax.semilogy(t[m], _pos(np.abs(e.res[1][m] - e.res[2][m]) / a), color=INK, lw=0.4, alpha=0.6,
                        label="|medium - fine| / A_ref")
            tc = measures.causal_onset(e, rules.ONSET_N_DEFAULT)
            if tc is not None:
                ax.axvline(tc, color=INK, lw=0.6, ls="--")
            ax.set_ylim(1e-14, 2)
            cls = "not in signatures.json" if s is None else _class_text(s)
            if not e.usable_for_claims:
                cls = "inconclusive (library) - display only"
                ax.set_facecolor("#f4f3ef")
            ax.set_title(f"{e.label}\n{cls}", color=INK if e.usable_for_claims else MUTED)
            if row == 3:
                ax.set_xlabel("t at r* = 95 M  [M]")
            if col == 0:
                ax.set_ylabel("amplitude / A_ref")
                ax.legend(fontsize=6, loc="lower left")
    fig.suptitle("Residual observables of the library entries (fine level), numerical indicator |r_m - r_f| (not an "
                 f"uncertainty), and the causal onset t_c({rules.ONSET_N_DEFAULT}) (dashed)", fontsize=10)
    fig.tight_layout()
    return _finish(fig, "fig1_residuals.png", sig)


# ------------------------------------------------------------------------------------------------ fig2
KIND = {   # display kind of a stable ringing component: (marker, fillstyle, size, legend text)
    "consistent": ("o", "full", 5, "matched a verified library pole: CONSISTENT"),
    "tension": ("o", "left", 6, "matched a verified pole: TENSION on a COMPLETE basis (decisive)"),
    "tension_incomplete": ("h", "bottom", 6.5, "matched a verified pole: TENSION within incomplete terms (REFINEMENT_ONLY "
                                               "or unquantified basis of the row or the extraction floor, or an "
                                               "extraction that is not OK): decides nothing"),
    "matched_level_dependent": ("v", "none", 6.5, "matched a verified pole: the comparison, made on each refinement level "
                                                  "(a NON_ASYMPTOTIC ladder: its spread is descriptive), changes with "
                                                  "resolution (SEEN_LEVEL_DEPENDENT): decides nothing"),
    "matched_unquantified": ("o", "none", 6, "matched a verified pole: comparison unquantified (SEEN_UNQUANTIFIED)"),
    "unlisted_confirmed": ("p", "full", 7, "unlisted, root check CONFIRMED_POLE (cavity pole)"),
    "unlisted_level_dependent": ("P", "left", 7, "unlisted, a root found, but its comparison, made on each refinement "
                                                 "level, changes with resolution (ROOT_FOUND_LEVEL_DEPENDENT): decides "
                                                 "nothing"),
    "unlisted_undecided": ("P", "none", 7, "unlisted, undecided (cavity_pole None: root check NOT_CONFIRMED = a failed "
                                           "search, unquantified, ambiguous or missing)"),
    "unlisted_not_pole": ("x", "full", 6, "unlisted, not a cavity pole (nearby root in tension, or no cavity)"),
    "bh_like": ("s", "none", 6, "BH-like: the subtracted Schwarzschild n = 0 mode"),
    "bh_like_level_dependent": ("s", "left", 6, "BH-like, the subtracted Schwarzschild n = 0 mode, whose amplitude "
                                                "comparison with the BH reference's own ringing, made on each "
                                                "refinement level, changes with resolution (LEVEL_DEPENDENT): BHQ-1 "
                                                "decides nothing there"),
    "bh_likeness_undecided": ("s", "bottom", 6, "BH-likeness not decided: within the Schwarzschild n = 0 acceptance on "
                                                "some refinement level and not on another (bh_qnm_like_state "
                                                "LEVEL_DEPENDENT), or left open by an unknown term or missing levels "
                                                "(UNQUANTIFIED): neither the subtracted mode nor an object pole, "
                                                "decides nothing"),
    "tail": ("|", "full", 9, f"tail approximant (Re w < {rules.TAIL_RE_MAX:g}): not a pole"),
    "other": ("d", "none", 5, "other stable component"),
}


def component_kind(c: dict, floor=None, bh_level_dependent: bool = False) -> str:
    """Display kind of a stable ringing component, in the precedence of signatures._cavity_pole: tail (never matched),
    matched CONSISTENT, BH-like, matched in TENSION / SEEN_LEVEL_DEPENDENT / unquantified, unlisted (cavity_pole True /
    False / None, the last split into a root check ROOT_FOUND_LEVEL_DEPENDENT and the other undecided states).  A
    TENSION is decisive ("tension") only when the weaker of the match's basis and ``floor`` (the extraction's
    floor_state) is COMPLETE, as atlas._match_clause decides; on any other basis, a missing one or a missing floor
    included, it decides nothing ("tension_incomplete").  A match or root check whose comparison changes with
    resolution decides nothing (its own kind), and so does an unmatched component whose BH-likeness is not decided
    (bh_qnm_like_state LEVEL_DEPENDENT or UNQUANTIFIED) unless a verified pole identifies it (cavity_pole True:
    bh_likeness_undecided, as signatures._cavity_pole and controls.category).  ``bh_level_dependent``: this BH-like
    component is the one whose
    amplitude comparison with the BH reference (bh_ringing.residual_vs_bh_reference) is LEVEL_DEPENDENT."""
    if c.get("tail_like") or c.get("non_oscillatory"):
        return "tail"
    m = c.get("matched_mode")
    m = m if isinstance(m, dict) else None
    if (m is not None and m.get("state") == "CONSISTENT") or (m is None and c.get("verified_mode")):
        return "consistent"
    if c.get("bh_qnm_like"):
        return "bh_like_level_dependent" if bh_level_dependent else "bh_like"
    if m is not None:
        if m.get("state") == "TENSION":
            return "tension" if _worst(m.get("basis"), floor) == COMPLETE else "tension_incomplete"
        if m.get("state") == "SEEN_LEVEL_DEPENDENT":
            return "matched_level_dependent"
        return "matched_unquantified"
    if c.get("bh_qnm_like_state") in ("LEVEL_DEPENDENT", "UNQUANTIFIED") and c.get("cavity_pole") is not True:
        return "bh_likeness_undecided"
    if c.get("unlisted"):
        cp = c.get("cavity_pole")
        if cp is None and (c.get("root_check") or {}).get("state") == "ROOT_FOUND_LEVEL_DEPENDENT":
            return "unlisted_level_dependent"
        return "unlisted_confirmed" if cp is True else "unlisted_not_pole" if cp is False else "unlisted_undecided"
    return "other"


def _bh_level_dependent_index(ring: dict):
    """Index (in stable_components) of the BH-like component whose amplitude comparison with the BH reference is
    LEVEL_DEPENDENT (residual_vs_bh_reference state), identified by its a(190) amplitude, or the only BH-like
    component; None otherwise."""
    rv = (ring.get("bh_ringing") or {}).get("residual_vs_bh_reference") or {}
    if rv.get("state") != "LEVEL_DEPENDENT":
        return None
    comps = ring.get("stable_components") or []
    bh = [k for k, c in enumerate(comps) if isinstance(c, dict) and c.get("bh_qnm_like")]
    hit = [k for k in bh if rv.get("residual_a190") is not None and comps[k].get("a190_over_A_ref") == rv["residual_a190"]]
    return hit[0] if hit else (bh[0] if len(bh) == 1 else None)


LABEL_ROOM = 0.14   # fraction of the log-|Im| axis kept free above a labelled point (two lines of 9.5 pt; display)


def _pad_limits(ax, pts, labelled=()):
    """Axis limits around the drawn points (log |Im|): a span of at least 0.1 in Re and a decade in |Im|, so that a
    single point or coincident points never produce a degenerate axis.  Above each point of ``labelled`` (a pole whose
    label is drawn above it) LABEL_ROOM of the axis height is kept inside the axes, so the label never reaches the
    panel title."""
    xs = [p[0] for p in pts] + [BH_QNM.real]
    ys = [p[1] for p in pts if p[1] > 0] + [abs(BH_QNM.imag)]
    x0, x1 = min(xs), max(xs)
    pad = max(0.05, 0.08 * (x1 - x0))
    ax.set_xlim(x0 - pad, x1 + pad)
    lo, hi = min(ys) / 3, max(ys) * 3
    for _, y in labelled:
        if y > 0:   # log10(hi) - log10(y) >= LABEL_ROOM * (log10(hi) - log10(lo))
            hi = max(hi, 10 ** ((np.log10(y) - LABEL_ROOM * np.log10(lo)) / (1 - LABEL_ROOM)))
    ax.set_ylim(lo, hi)


FAMILY = {"GS": "Gravastar (GS)", "WH": "Thin-shell wormhole (WH)", "BS": "Mini boson star (BS)",
          "QH": "Quantum-horizon prescription (QH)"}


@_readable
def fig_modes(lib, sig):
    fig = plt.figure(figsize=(12.5, 7.2))
    gs = GridSpec(2, 3, height_ratios=[3.0, 1.05], figure=fig)
    axes = [fig.add_subplot(gs[0, k]) for k in range(3)]
    ax_leg = fig.add_subplot(gs[1, :])
    notes, used, n_ns, lvd, n_na = [], set(), 0, [], 0
    for ax, model in zip(axes, ("GS", "WH", "BS")):
        ents, n_lib, kinds, pts, labelled = _entries(sig, model), 0, Counter(), [], []
        for i, s in enumerate(ents):
            ring = s.get("ringing") or {}
            searched, est, efl = _extraction(ring)
            c, eid, lab = _ramp(model, i), s.get("entry_id"), s.get("label")
            al = 1.0 if _usable(s) and searched else 0.45
            if not searched:
                notes.append(f"{lab}: ringing extraction {est} (floor {efl}): not a completed search against a quantified "
                             "floor (atlas: its comparisons are UNTESTED); its components are drawn faint for display "
                             "only and its verified poles are not analysed")
            for mo in s.get("modes") or []:
                w = _cplx(mo.get("omega"))
                if w is None or not w.imag < 0:
                    notes.append(f"{lab} {mo.get('branch_id')}: library pole frequency unknown (not drawn)")
                    continue
                ax.plot(w.real, abs(w.imag), "o", fillstyle="none", color=c, ms=12, mew=1.0, alpha=al, ls="none",
                        gid=f"mode:{eid}:{mo.get('branch_id')}")
                if not searched:
                    n_na += 1
                    ax.annotate(f"not analysed (ringing extraction {est})", (w.real, abs(w.imag)), xytext=(7, -9),
                                textcoords="offset points", fontsize=9, color=c,
                                gid=f"notanalysed:{eid}:{mo.get('branch_id')}")
                pts.append((w.real, abs(w.imag)))
                n_lib += 1
            bh_ld = _bh_level_dependent_index(ring)
            rv = (ring.get("bh_ringing") or {}).get("residual_vs_bh_reference") or {}
            if rv.get("state") == "LEVEL_DEPENDENT":
                lvd.append(f"{lab}: BH-ringing residual comparison LEVEL_DEPENDENT")
                if bh_ld is None:
                    notes.append(f"{lab}: the BH-ringing residual comparison, made on each refinement level, changes "
                                 "with resolution (LEVEL_DEPENDENT: BHQ-1 decides nothing); its BH-like component is "
                                 "not identified, so no marker carries it")
            for k, comp in enumerate(ring.get("stable_components") or []):
                # an extraction that is not OK against a quantified floor decides no match (atlas._ringing_clause)
                w, kind = _cplx(comp.get("omega")), component_kind(comp, ring.get("floor_state") if searched else None,
                                                                   bh_level_dependent=k == bh_ld)
                kinds[kind] += 1
                if kind == "tension_incomplete":
                    mm = comp.get("matched_mode") or {}
                    notes.append(f"{lab} component {k} at {_w(w)}: TENSION with {mm.get('branch_id')} within incomplete "
                                 f"terms (row basis {mm.get('basis') or 'not recorded'}, extraction {est} on floor "
                                 f"{efl}): decides nothing")
                elif kind == "matched_level_dependent":
                    mm = comp.get("matched_mode") or {}
                    lvd.append(f"{lab} component {k}: SEEN_LEVEL_DEPENDENT ({mm.get('branch_id')})")
                    notes.append(f"{lab} component {k} at {_w(w)}: matched {mm.get('branch_id')}, compared on each "
                                 "refinement level with the other terms only (a NON_ASYMPTOTIC ladder: its spread is "
                                 f"descriptive; {_level_diff_text(mm, 'combined_sigma')}): the comparison changes with "
                                 "resolution (SEEN_LEVEL_DEPENDENT): decides nothing")
                elif kind == "unlisted_level_dependent":
                    rc = comp.get("root_check") or {}
                    lvd.append(f"{lab} component {k}: ROOT_FOUND_LEVEL_DEPENDENT")
                    notes.append(f"{lab} component {k} at {_w(w)}: unlisted; the library solver finds a root at "
                                 f"{_w(_cplx(rc.get('root')))}, compared on each refinement level with the other terms "
                                 f"only ({_level_diff_text(rc, 'other terms', root_other_terms(rc))}): the comparison changes with "
                                 "resolution (ROOT_FOUND_LEVEL_DEPENDENT): cavity pole undecided")
                elif kind == "bh_likeness_undecided":
                    bst = comp.get("bh_qnm_like_state")
                    lvd.append(f"{lab} component {k}: BH-likeness {bst}")
                    notes.append(f"{lab} component {k} at {_w(w)}: "
                                 + ("within the acceptance of the Schwarzschild n = 0 mode on some refinement level and "
                                    "not on another (bh_qnm_like_state LEVEL_DEPENDENT)" if bst == "LEVEL_DEPENDENT" else
                                    "BH-likeness left open by an unknown term or missing levels (bh_qnm_like_state "
                                    f"{bst})")
                                 + ": neither the subtracted mode nor an object pole, decides nothing")
                elif kind == "bh_like_level_dependent":
                    notes.append(f"{lab} component {k} at {_w(w)}: the subtracted Schwarzschild n = 0 mode; its amplitude "
                                 "comparison with the BH reference's own ringing, made on each refinement level of a "
                                 "NON_ASYMPTOTIC a(190) ladder with the other terms only, changes with resolution "
                                 "(LEVEL_DEPENDENT): BHQ-1 decides nothing there")
                if w is None or not w.imag < 0:
                    notes.append(f"{lab} component {k} ({kind}): frequency unknown or not damped (not drawn)")
                    continue
                mk, fs, ms, _ = KIND[kind]
                ax.plot(w.real, abs(w.imag), marker=mk, fillstyle=fs, color=c, ms=ms + 1.5, mew=1.3, alpha=al,
                        ls="none", zorder=3, gid=f"component:{eid}:{k}:{kind}")
                pts.append((w.real, abs(w.imag)))
                used.add(kind)
            for r in (ring.get("mode_comparison") or []) if searched else []:
                if r.get("state") != "NOT_SEEN":
                    continue
                n_ns += 1
                w, rec = _cplx(r.get("mode")), r.get("recoverability")
                if w is not None and w.imag < 0:
                    ax.annotate(_fill(f"n{n_ns}: {not_seen_label(rec, efl)}", 30), (w.real, abs(w.imag)),
                                xytext=(-8, 6), textcoords="offset points", ha="right", va="bottom", fontsize=9.5,
                                color=c, gid=f"notseen:{eid}:{r.get('branch_id')}")
                    labelled.append((w.real, abs(w.imag)))
                notes.append(f"n{n_ns} {lab} {r.get('branch_id')} at {_w(w)}: no stable component assigned "
                             f"({r.get('not_seen_reason') or 'reason not recorded'}); {recoverability_text(rec, efl)}")
            ax.plot([], [], "o", color=c, label=f"{lab}" + ("" if _usable(s) else " (display only)")
                    + ("" if searched else f" (extraction {est}: not analysed)"))
        ax.plot(BH_QNM.real, abs(BH_QNM.imag), "*", color="#a9a8a0", ms=15, ls="none", zorder=1.5,
                label="Schwarzschild l = 2, n = 0")
        ax.set_yscale("log")
        _pad_limits(ax, pts, labelled)
        ax.set_xlabel("Re Mω")
        ax.set_ylabel("|Im Mω|  (damping rate × M)")
        head = FAMILY.get(model, model)
        if n_lib == 0:
            st = sorted({str(s.get("modes_status")) for s in ents if s.get("modes_status")})
            msg = "no verified library pole" + (f" (library: {st[0][:48]})" if st else "")
            notes.append(f"{model}: {msg}")
            head += "\n" + _fill(msg, 52)
        ax.set_title(head)
        ax.legend(fontsize=9.5, loc="lower right")
        if kinds:
            notes.append(f"{model}: stable components by kind: " + ", ".join(f"{k} {n}" for k, n in sorted(kinds.items())))
    handles = [Line2D([], [], marker="o", fillstyle="none", color=INK, ms=11, ls="none",
                      label="verified library pole (complex-plane root)")]
    if n_ns:
        handles.append(Line2D([], [], marker="$n$", color=INK, ls="none", label=_fill(
            "nK: verified pole with no stable component assigned by an extraction OK against a quantified floor "
            "(NOT_SEEN): not recovered above A_thr of a method calibration (not absence; the threshold and its floor: "
            "figures_status.json notes)", 64)))
    if n_na:
        handles.append(Line2D([], [], color=INK, ls="none", label=_fill(
            "'not analysed' at a pole: the entry's ringing extraction is not OK against a quantified floor (status "
            "named; faint markers, display only)", 64)))
    handles += [Line2D([], [], marker=KIND[k][0], fillstyle=KIND[k][1], color=INK, ms=KIND[k][2] + 1.5, ls="none",
                       label=_fill(KIND[k][3], 64)) for k in KIND if k in used]
    ax_leg.axis("off")
    ax_leg.legend(handles=handles, loc="upper center", handlelength=1.5, ncol=2,
                  title=_fill("rings: verified library poles; markers: stable components of the late residual "
                              "(ECO - BH) after 190 M, by kind; star: Schwarzschild l = 2, n = 0", 120))
    fig.suptitle("Late residual of experiment E0 (axial l = 2) in the complex frequency plane: library poles and "
                 "time-domain components", fontsize=12.5)
    fig.tight_layout()
    return _finish(fig, "fig2_modes_complex_plane.png", sig, level_dependent=lvd,
                   notes=notes or ["every verified pole has a stable component; nothing left undrawn"])


# ------------------------------------------------------------------------------------------------ fig3
EXACT = {"LOOP_ROOT": ("o", "full"), "NOT_A_LOOP_ROOT": ("X", "full")}   # any other exact_state: hollow, no verdict


def _exact_z(ex, sigma_num):
    """(z_re, z_im) = |Newton root - omega| / (sigma_num + continuation spread), Re and Im separately; None where a
    term is unknown.  cavity.root_state calls a frequency a LOOP_ROOT when both are <= K_SIG."""
    off, spr, sn = ex.get("offset"), ex.get("spread"), _num(sigma_num)
    if sn is None or not (isinstance(off, (list, tuple)) and isinstance(spr, (list, tuple))):
        return None, None
    out = []
    for o, s in zip(off[:2], spr[:2]):
        o, s = _num(o), _num(s)
        out.append(None if (o is None or s is None or sn + s <= 0) else abs(o) / (sn + s))
    return tuple(out) if len(out) == 2 else (None, None)


def fig_cavity(lib, sig):
    fig = plt.figure(figsize=(15.5, 8.6))
    gs = GridSpec(2, 3, figure=fig)
    ax_l = {"GS": fig.add_subplot(gs[0, 0]), "WH": fig.add_subplot(gs[0, 1])}
    ax_ex, ax_im, ax_ph, ax_nt = (fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]),
                                  fig.add_subplot(gs[1, 2]))
    notes, labels, states, qs = [], Counter(), Counter(), []
    for model in ("GS", "WH"):
        ax = ax_l[model]
        for i, s in enumerate(_entries(sig, model)):
            c, eid, ok = _ramp(model, i), s.get("entry_id"), _usable(s)
            e = _lib_entry(lib, eid)
            if e is not None and getattr(e, "reflectivity", None) is not None:
                lp = cavity.loop(e.reflectivity)
                ax.plot(lp["omega"], np.where(lp["ok"], lp["absL"], np.nan), color=c, lw=1.0, ls="-" if ok else "--",
                        label=f"{s.get('label')}" + ("" if ok else " (display only)"))
            for m in (s.get("cavity") or {}).get("modes") or []:
                w, q, fo, bid = _cplx(m.get("omega")), _num(m.get("quality")), m.get("first_order") or {}, m.get("branch_id")
                st, tag = m.get("exact_state") or "NOT_RUN", f"{s.get('label')} {bid}"
                states[st] += 1
                labels[m.get("first_order_label") or "not recorded"] += 1
                a = _num(fo.get("absL"))
                mk, fs = EXACT.get(st, ("o", "none"))
                if w is not None and a is not None:
                    ax.plot(w.real, a, marker=mk, fillstyle=fs, color=c, ms=6, ls="none", gid=f"cavity:{eid}:{bid}:absL")
                else:
                    notes.append(f"{tag}: direct |L| unknown (not drawn)")
                ex = m.get("exact") or {}
                z = _exact_z(ex, m.get("sigma_num"))
                if st in EXACT and w is not None and None not in z:
                    for zz, mk2, part in ((z[0], "<", "re"), (z[1], ">", "im")):
                        if zz > 0:
                            ax_ex.plot(w.real, zz, marker=mk2, color=c, fillstyle=EXACT[st][1], ms=6, ls="none",
                                       gid=f"exact:{eid}:{bid}:{part}")
                        else:
                            notes.append(f"{tag}: exact loop condition {st}, {part} offset 0 (off the log scale)")
                else:
                    why = ex.get("reason") or ("a term of the comparison is unknown" if st in EXACT else "")
                    notes.append(f"{tag}: exact loop condition {st}" + (f" ({why})" if why else "") + " - not drawn")
                for axq, key, akey, tol, ctr in ((ax_im, "im_ratio", "im_ratio", rules.CAVITY_RATIO_TOL, 1.0),
                                                 (ax_ph, "phase_residual", "phase", rules.CAVITY_PHASE_TOL, 0.0)):
                    v = _num(fo.get(key))
                    if q is None or v is None:
                        notes.append(f"{tag}: first-order {key} unknown (not drawn)")
                        continue
                    axq.plot(q, v, MRK[model], color=c, fillstyle="full" if q >= rules.CAVITY_Q_MIN else "none", ms=6,
                             ls="none", gid=f"first_order:{eid}:{bid}:{key}")
                    qs.append(q)
                    ae = (fo.get("approximation_error_estimate") or {}).get(akey)
                    ds = (fo.get("derivative_spread") or {}).get(key)
                    if _vbar(axq, q, v, ae, color=c, lw=4, log=False, gid=f"approx:{eid}:{bid}:{key}") is None:
                        notes.append(f"{tag}: second-order estimate of the neglected terms of {key} unknown (no bar)")
                    if _vbar(axq, q * 1.03, v, ds, color=INK, lw=0.8, log=False, gid=f"deriv:{eid}:{bid}:{key}") is None:
                        notes.append(f"{tag}: derivative spread of {key} unknown (no bar)")
                    gv = _num((m.get("grid") or {}).get(key))
                    if gv is not None:
                        axq.plot(q * 1.1, gv, ".", color=MUTED, ms=5, ls="none", gid=f"grid:{eid}:{bid}:{key}")
        ax.set_xlim(0.05, 0.8)
        ax.set_xlabel("M omega")
        ax.set_ylabel("|R_barrier R_interface|  (seam plane)")
        ax.set_title(f"{model}: |L| on the exported grid (RESOLVED only; display)\nmarkers: |L| evaluated directly at "
                     "Re of each verified pole")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=6.5)
        else:
            ax.text(0.5, 0.5, "no exported reflectivity", transform=ax.transAxes, ha="center", fontsize=7,
                    color=MUTED)
    ax_ex.axhline(rules.K_SIG, color=INK, lw=0.8, ls="--")
    ax_ex.set_yscale("log")
    ax_ex.set_xlabel("Re M omega of the verified pole")
    ax_ex.set_ylabel("|root - omega| / (sigma_num + spread)")
    ax_ex.set_title("exact loop condition L(omega) = 1 (analytic continuation):\nLOOP_ROOT when Re (<) and Im (>) are "
                    f"both <= K_SIG = {rules.K_SIG:g} (dashed)")
    q_lo, q_hi = min([1.0] + [q for q in qs if q > 0]) / 2, max([10 * rules.CAVITY_Q_MIN] + qs) * 2
    for axq, tol, ctr, lab in ((ax_im, rules.CAVITY_RATIO_TOL, 1.0, "(ln|L| / tau_loop) / Im omega  (direct)"),
                               (ax_ph, rules.CAVITY_PHASE_TOL, 0.0, "resonance phase residual [rad]  (direct)")):
        axq.set_xscale("log")
        axq.axvspan(q_lo, rules.CAVITY_Q_MIN, color=GRID, alpha=0.5, lw=0)
        axq.axhspan(ctr - tol, ctr + tol, color=COL["BS"], alpha=0.12, lw=0)
        axq.set_xlabel("quality factor Q of the verified pole")
        axq.set_ylabel(lab)
        axq.set_xlim(q_lo, q_hi)
    dom = (f"shaded and hollow: Q < {rules.CAVITY_Q_MIN:g}: below the Q gate (not tested)")
    ax_im.set_title(f"first-order damping ratio (band: 1 +- {rules.CAVITY_RATIO_TOL:g}; display label only)\n{dom}")
    ax_ph.set_title(f"first-order resonance phase (band: +-{rules.CAVITY_PHASE_TOL:g} rad; display label only)\n{dom}")
    key = [Line2D([], [], marker="o", color=INK, ls="none", label="exact_state LOOP_ROOT (filled)"),
           Line2D([], [], marker="X", color=INK, ls="none", label="exact_state NOT_A_LOOP_ROOT"),
           Line2D([], [], marker="o", fillstyle="none", color=INK, ls="none",
                  label="UNQUANTIFIED / NOT_RUN / NOT_CONVERGED (no verdict)"),
           Line2D([], [], color=INK, lw=4, alpha=0.4, label="second-order estimate of the neglected terms of the "
                                                             "tested formula (first-order panels)"),
           Line2D([], [], color=INK, lw=0.8, label="derivative spread over three steps (numerical)"),
           Line2D([], [], marker=".", color=MUTED, ls="none", label="exported-grid value (display; offset = "
                                                                     "interpolation term)")]
    ax_nt.axis("off")
    ax_nt.legend(handles=key, loc="upper left", fontsize=6.5)
    _text_block(ax_nt, [f"exact_state per verified pole: {dict(sorted(states.items())) or 'none'}; first-order labels "
                        f"(display only, never a pole criterion): {dict(sorted(labels.items())) or 'none'}.  The two "
                        "error bars are separate terms, never summed."] + notes, width=95, y=0.55, max_lines=24)
    fig.tight_layout()
    return _finish(fig, "fig3_cavity.png", sig)


# ------------------------------------------------------------------------------------------------ fig4
def fig_spectra(lib, sig):
    lo, hi, _ = rules.WINDOWS["L"]
    band, taper = rules.SPECTRUM_BAND, rules.TAPERS[0]
    ents = sig.get("entries") or {}
    w0 = next((v for v in (_num(((s.get("spectral") or {}).get("L") or {}).get("taper_fwhm")) for s in ents.values())
               if v is not None), None)
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
    skipped = []
    for ax, model in zip(axes, ("GS", "WH", "BS", "QH")):
        for i, e in enumerate(lib.by_model(model)):
            s = ents.get(e.entry_id) or {}
            om, P = spectral.window_power(e.t, e.res[2], lo, min(hi, float(e.t[-1])), taper)
            sel = (om > band[0]) & (om < band[1]) & np.isfinite(P)
            pm = float(np.max(P[sel])) if np.any(sel) else 0.0
            if not pm > 0:
                skipped.append(e.label)
                continue
            ax.semilogy(om[sel], _pos(P[sel] / pm), color=_ramp(model, i), lw=0.9,
                        ls="-" if e.usable_for_claims else "--",
                        label=e.label + ("" if e.usable_for_claims else " (display)"))
            for mo in s.get("modes") or []:
                w = _cplx(mo.get("omega"))
                if w is not None:
                    ax.axvline(w.real, ymin=0.92, ymax=1.0, color=_ramp(model, i), lw=1.2)
        ax.axvline(BH_QNM.real, color=COL["BH"], lw=0.6, ls=":")
        ax.set_ylim(1e-8, 2)
        ax.set_xlabel("M omega")
        ax.set_title(f"{model}: late window [{lo:g}, {hi:g}] M power ({taper})")
        ax.legend(fontsize=6, loc="lower left")
    axes[0].set_ylabel("|r~(omega)|^2 / max")
    fw = f" ({w0:.3g})" if w0 is not None else ""
    fig.text(0.5, -0.04, "ticks at top: verified library poles; dotted: Re of the Schwarzschild n = 0 mode; widths below "
             f"{rules.WIDTH_RESOLVED:g}x the taper's own FWHM{fw} are window-limited, not linewidths"
             + (f"\nnot drawn (no finite positive power in the band): {', '.join(skipped)}" if skipped else ""),
             ha="center", va="top", color=MUTED)
    fig.tight_layout()
    return _finish(fig, "fig4_late_spectra.png", sig)


# ------------------------------------------------------------------------------------------------ fig5
QH_CAVEAT = ("Scope: the implemented OWA reflection prescription (not a spacetime) with gamma = 1 fixed.  |R_QH| = "
             "exp(-4 pi |omega|) does not depend on E_Pl M; the phase depends on E_Pl M and gamma only through "
             "E_Pl M / gamma (an extra 8 omega ln(E_Pl M / gamma)), so E_Pl M enters as a frequency-independent delay of "
             "8 ln(E_Pl M / gamma) M.  Absolute packet timing also depends on the source and the conventions "
             "(source-width and observer controls: fig8).  This is not parameter estimation, and no statement about "
             "identification or observability is made.  No mode spectrum is computed for QH: this implementation has no "
             "validated complex-frequency continuation of its reflectivity.")


def qh2_fp_text(fp) -> str:
    """The E0 forward prediction of the second QH packet as atlas QH-2 decides it (_fp_text): from its mismatch levels
    with their control sensitivity and comparison-window edge term (fp_terms; without the control sensitivity a PASS
    within the levels and the edge term, on a REFINEMENT_ONLY basis, and an excess not decisive; an unknown edge term
    decides nothing); a stored status that disagrees with its own levels is not judged."""
    return _fp_text(fp)[1]


def _fp_title(pu, fp, n_listed, tcut, t1) -> str:
    """What fig5 states about the E0 forward prediction of the second QH packet, built from the data.  Judged
    (qh2_fp_text) only where atlas QH-2 judges it: two separated packets (pulses n_separated; not recorded: not judged)
    after a COMPLETED packet search.  Otherwise a recorded prediction is drawn for display (or not drawn, its unknown
    t_cut or first-packet time named, or fewer than two packets listed) and its stored status is not judged, with the
    reason (COMPLETED_REFINEMENT_ONLY: the second packet is a positive finding NOT_RUN; FLOOR_UNKNOWN or unrecorded:
    nothing concluded).  Without a prediction: nothing concluded after a search that did not complete; 'fewer than two
    separated packets' only after a completed one (a negative finding, which stands on a REFINEMENT_ONLY floor)."""
    pu = pu if isinstance(pu, dict) else {}
    ss, ns = pu.get("search_state"), pu.get("n_separated")
    sst, done = ss or "state not recorded", str(ss or "").startswith("COMPLETED")
    two = None if not isinstance(ns, int) or isinstance(ns, bool) else ns >= 2
    drawn = fp is not None and tcut is not None and t1 is not None and n_listed >= 2
    unk = [n for n, v in (("t_cut", tcut), ("first-packet time", t1)) if v is None]
    nd = (f"its {' and '.join(unk)} {'is' if len(unk) == 1 else 'are'} unknown" if unk else
          "fewer than two packets are listed")
    if fp is not None and two is True and ss == "COMPLETED":
        return f"forward prediction of the second packet {qh2_fp_text(fp)}" + ("" if drawn else f" (not drawn: {nd})")
    if fp is not None:
        why = (f"packet search {sst}: nothing concluded" if not done else
               "fewer than two separated packets" if two is False else
               "number of separated packets not recorded" if two is None else
               "the second packet is a positive finding NOT_RUN")
        head = "forward prediction drawn for display only" if drawn else f"forward prediction recorded, not drawn ({nd})"
        return (f"{head} ({why}); its stored status {fp.get('status') or 'not recorded'} (basis "
                f"{fp.get('basis') or 'not recorded'}) is not judged")
    if not done:
        return f"no forward prediction (packet search {sst}: nothing concluded)"
    if two is False:
        return f"no forward prediction (fewer than two separated packets; search {ss})"
    return "forward prediction not recorded" + ("" if two else " (number of separated packets not recorded)")


def fig_qh(lib, sig):
    name = "fig5_qh.png"
    q = lib.by_model("QH")
    if not q:
        return _placeholder(name, "fig5 QH", NOT_DRAWN_MISSING, ["no QH entry in the library"])
    from eco_signatures import qhlong
    from eco_signatures.signatures import QH_ENV_OMEGA
    ents = sig.get("entries") or {}
    ref = (next((e for e in q if e.params.get("EplM") == QH_REFERENCE_EPLM), None)
           or next((e for e in q if e.usable_for_claims), q[0]))
    E_ref = float(ref.params["EplM"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.1))
    ax = axes[0]
    for i, e in enumerate(q):
        ax.plot(e.t, e.res[2] / e.A_ref, color=_ramp("QH", i), lw=0.8, ls="-" if e.usable_for_claims else "--",
                label=e.label + ("" if e.usable_for_claims else " (display only)"))
    ax.set_xlim(200, float(max(e.t[-1] for e in q)))
    ax.set_xlabel("t [M]")
    ax.set_ylabel("stored correction / A_ref")
    ax.set_title("QH stored correction (fine level; graded directly)")
    ax.legend(fontsize=7)
    ax = axes[1]
    s = ents.get(ref.entry_id) or {}
    pu = s.get("pulses") or {}
    ps = [p for p in pu.get("pulses") or [] if isinstance(p, dict)]
    t1 = _num(ps[0].get("t")) if ps else None
    for i, e in enumerate(q):
        d = 8 * math.log(e.params["EplM"] / E_ref)
        ax.plot(e.t - d, e.res[2] / e.A_ref, color=_ramp("QH", i), lw=0.8, ls="-" if e.usable_for_claims else "--",
                label=f"{e.label} shifted by {0.0 - d:+.2f} M" if d else f"{e.label} (reference)")
    ax.set_xlim(*((t1 - 70.0, t1 + 70.0) if t1 is not None else (200.0, float(ref.t[-1]))))
    ax.set_xlabel(f"t - 8 ln(E_Pl M / {E_ref:g})  [M]   (gamma = 1)")
    lv = [[_num(x) for x in (r.get("levels") or [])] for r in (sig.get("qh_hierarchy_shifts") or [])]
    full = [max(x) for x in lv if len(x) == 3 and None not in x]
    ax.set_title(("hierarchy shift: shifted-shape mismatch <= " + f"{max(full):.1g} on every level of {len(full)} pairs"
                  if full else "hierarchy shift: shape mismatch not computed")
                 + (f" ({len(lv) - len(full)} pairs without three levels)" if len(full) < len(lv) else "")
                 + f"\n(QH-1 rule <= {rules.QH_SHIFT_MISMATCH_MAX:g}; a consequence of the prescription)", fontsize=8)
    ax.legend(fontsize=6)
    ax = axes[2]
    t, c, a = ref.t, ref.res[2], ref.A_ref
    width = int(round(2 * math.pi / QH_ENV_OMEGA / (t[1] - t[0])))
    Lc = qhlong._loop_conv(t, c, E_ref, delays.N_FFT_QH)
    env = crest_envelope(c, width) / a
    loop = s.get("qh_loop") or {}
    ids = (loop.get("identity_check") or {}).get("status")
    ax.semilogy(t, _pos(env), color=COL["QH"], lw=1.0, label="record (crest envelope)")
    ax.semilogy(t, _pos(crest_envelope(Lc, width) / a), color=INK, lw=0.8, ls="--",
                label="L * record: construction identity (uses the whole record; not a prediction)"
                      + (f"; identity check {ids}" if ids else ""))
    ax.semilogy(t, _pos(crest_envelope(c - Lc, width) / a), color=MUTED, lw=0.8,
                label="record - L * record (the direct term c_1, by construction)")
    fp = loop.get("forward_prediction")
    fp = fp if isinstance(fp, dict) else None
    tcut = _num((fp or {}).get("t_cut"))
    if fp and tcut is not None and t1 is not None and len(ps) >= 2:
        pred = qh.predict_next_packet(t, c, t1, tcut, E_ref)["c2_pred"]
        mm = t >= tcut
        mx = ", ".join(_g(x, 2) for x in fp.get("max_mismatch_levels") or []) or "unknown"
        ax.semilogy(t[mm], _pos(crest_envelope(pred, width)[mm] / a), color=RAMP["QH"][3], lw=1.1, ls=":",
                    label=f"forward prediction from the record before {tcut:.0f} M only (max|c - L c_1| / max|c| on the "
                          f"levels: {mx}; rule <= {rules.LOOP_IDENTITY_MAX:g})")
    title = f"{ref.label}: " + _fp_title(pu, fp, len(ps), tcut, t1)
    late = env[t >= 250.0]
    top = float(np.nanmax(_pos(late))) if np.any(np.isfinite(_pos(late))) else 1.0
    ax.set_xlim(250, float(t[-1]))
    ax.set_ylim(top * 1e-6, top * 1e3)            # the top three decades hold the legend
    ax.set_xlabel("t [M]")
    ax.set_ylabel("envelope / A_ref")
    ax.set_title(_fill(title, 70), fontsize=8)
    hs, ls = ax.get_legend_handles_labels()
    ax.legend(hs, [_fill(x, 62) for x in ls], fontsize=6, loc="upper right")
    fig.text(0.5, -0.02, _fill(QH_CAVEAT, 210), ha="center", va="top", fontsize=7.5, color=INK)
    fig.tight_layout()
    return _finish(fig, name, sig)


# ------------------------------------------------------------------------------------------------ fig6
def _meas_bar(ax, x, y, meas, color, notes, tag, gid):
    """Uncertainty bar of a measures.per_level measurement: solid COMPLETE, dashed REFINEMENT_ONLY, dotted when the
    refinement ladder is not CONVERGED (descriptive spread); none when unknown (noted)."""
    s = _num(meas.get("sigma_total"))
    if s is None:
        notes.append(f"{tag}: uncertainty unknown ({meas.get('basis') or 'not recorded'}): no bar")
        return
    style = ":" if meas.get("state") != "CONVERGED" else ("-" if meas.get("basis") == "COMPLETE" else "--")
    if style != "-":
        notes.append(f"{tag}: bar is " + ("a descriptive level spread" if style == ":" else "REFINEMENT_ONLY"))
    _vbar(ax, x, y, s, style, color, gid=gid, log=False)


def _recov_point(ax, r, dx, color, gid, notes, tag, floor=None):
    """One injection calibration (ringing.recoverability) as a threshold marker: filled circle when bracketed, a hollow
    down-triangle when A_thr is only an upper bound, a hollow up-triangle at the largest tested amplitude when nothing
    was recovered (no limit).  A_thr holds on the weaker of the calibration's floor and ``floor`` (the floor of the
    extraction it calibrates): on a REFINEMENT_ONLY floor it is framed by a grey square (it can only be too low;
    noted), on an unquantified or unrecorded floor it is not drawn (no limit; noted).  A component already recovered
    at the probe before injection (component_before_injection) is no non-detection: on a COMPLETE floor a finding
    there (marker crossed in WARN), on any other a positive finding NOT_RUN (crossed in grey), as atlas BS-1 decides;
    noted.  FLOOR_UNKNOWN / NOT_ANALYSED / missing are not drawn (noted).  Returns the point drawn or None."""
    r = r if isinstance(r, dict) else {}
    w, st, thr = _cplx(r.get("omega")), r.get("state"), _num(r.get("A_thr_over_A_ref"))
    b = _worst(r.get("floor_state"), *(() if floor is None else (floor,)))
    txt = recoverability_text(r, floor)
    cal = st == "CALIBRATED" and thr is not None
    pre = r.get("component_before_injection")
    found = b == COMPLETE
    if pre is not None:
        notes.append(f"{tag}: a component was already recovered at {_w(_cplx(pre))} before injection: "
                     + ("a finding there, not a non-detection" if found else
                        f"on a {b} floor a positive finding NOT_RUN, and no non-detection either"))
    if w is None or not (cal or st == "NOT_RECOVERED_AT_ANY_TESTED_AMPLITUDE") or (cal and b == UNQUANTIFIED):
        notes.append(f"{tag}: {txt} (not drawn)")
        return None
    x = w.real + dx
    if cal:
        br = r.get("threshold_bracketed") is True
        y, mk, fs, kind = thr, "o" if br else "v", "full" if br else "none", "bracketed" if br else "upper_bound"
    else:
        y, mk, fs, kind = max(rules.RECOVERY_AMPLITUDES), "^", "none", "none_recovered"
    ax.plot(x, y, mk, color=color, fillstyle=fs, ms=7, ls="none", gid=f"{gid}:{kind}")
    if cal and b != COMPLETE:
        ax.plot(x, y, "s", color=MUTED, fillstyle="none", ms=12, mew=0.8, ls="none", gid=f"{gid}:incomplete_floor")
        notes.append(f"{tag}: {txt}")
    if pre is not None:
        ax.plot(x, y, "x", color=WARN if found else MUTED, ms=10, mew=1.2, ls="none",
                gid=f"{gid}:component_before_injection" + ("" if found else "_incomplete_floor"))
    return x, y


def _bh_total(ax, et, dx, color, eid, tag, notes, label_point=False):
    """The Schwarzschild n = 0 mode in the ECO total (bh_ringing.eco_total), drawn as atlas BHQ-1 reads it: an
    extraction that is not OK is not analysed (neither star nor threshold; noted); a component found against a
    COMPLETE floor is a detected feature (filled star at its amplitude), one found on another floor a positive finding
    NOT_RUN (hollow star; noted); a component there whose BH-likeness is not decided (found_state UNDECIDED), or a
    record without the reading, is neither a finding nor a non-detection (no marker; noted); otherwise the injection
    threshold on the weaker of the extraction's and the calibration's floor (_recov_point)."""
    et = et if isinstance(et, dict) else {}
    st, fl = et.get("status"), et.get("floor_state")
    if not et:
        notes.append(f"{tag}: not computed (not drawn)")
        return None
    if st != "OK":
        notes.append(f"{tag}: ringing extraction of the total {st or 'not recorded'}: not analysed, no limit (not drawn)")
        return None
    if et.get("found") is not None:
        fa, ok = _num(et.get("found_amplitude")), _worst(fl) == COMPLETE
        what = "" if ok else f" on a {fl or 'not recorded'} floor: a positive finding NOT_RUN (BHQ-1 UNTESTED)"
        if fa is None:
            notes.append(f"{tag}: found at {_w(_cplx(et.get('found')))}{what}; amplitude unknown (not drawn)")
            return None
        ax.plot(BH_QNM.real + dx, fa, "*", color=color, fillstyle="full" if ok else "none", ms=10, ls="none",
                gid=f"bh_total:{eid}:{'found' if ok else 'found_incomplete_floor'}")
        notes.append(f"{tag}: found, amplitude {fa:.2g} A_ref{what}")
        return None
    if et.get("found_state") != "NOT_FOUND":
        und = [u for u in (et.get("undecided") or []) if isinstance(u, dict)]
        notes.append(f"{tag}: " + (
            "a component at the n = 0 frequency whose BH-likeness is not decided ("
            + ", ".join(f"{_w(_cplx(u.get('omega')))} {u.get('state')}" for u in und)
            + "): neither a finding nor a non-detection, no limit (not drawn)" if et.get("found_state") == "UNDECIDED"
            else f"reading at the n = 0 frequency {et.get('found_state') or 'not recorded'}: no non-detection, no "
                 "limit (not drawn)"))
        return None
    pt = _recov_point(ax, et.get("recoverability"), dx, color, f"bh_total:{eid}", notes, tag, floor=fl)
    if pt is not None and label_point:
        ax.annotate("BH n = 0 (BS total)", pt, xytext=(6, -10), textcoords="offset points", fontsize=6, color=INK)
    return pt


def fig_bs(lib, sig):
    name = "fig6_bs.png"
    ents = _entries(sig, "BS")
    if not ents:
        return _placeholder(name, "fig6 BS", NOT_DRAWN_MISSING, ["no BS entry in signatures.json"])
    fig = plt.figure(figsize=(16, 6.2))
    gs = GridSpec(2, 3, height_ratios=[3.0, 1.0], figure=fig)
    axes = [fig.add_subplot(gs[0, k]) for k in range(3)]
    ax_nt = fig.add_subplot(gs[1, :])
    notes = []
    ex = next((s for s in ents if s.get("entry_id") == BS_EXAMPLE), None) or next((s for s in ents if _usable(s)), ents[0])
    ax, e = axes[0], _lib_entry(lib, ex.get("entry_id"))
    if e is not None:
        m = e.t >= 150
        ax.semilogy(e.t[m], _pos(np.abs(e.res[2][m]) / e.A_ref), color=COL["BS"], lw=0.9, label="|BS - BH| / A_ref")
        ax.semilogy(e.t[m], _pos(np.abs(e.bh[2][m]) / e.A_ref), color=COL["BH"], lw=0.7, ls=":", label="|BH| / A_ref")
        ax.semilogy(e.t[m], _pos(np.abs(e.eco[2][m]) / e.A_ref), color=INK, lw=0.5, alpha=0.6, label="|BS| / A_ref")
        ax.set_ylim(1e-14, 2)
        ax.legend(fontsize=7)
    else:
        ax.text(0.5, 0.5, "records not loaded", transform=ax.transAxes, ha="center", color=MUTED)
    w = (ex.get("warnings") or {}).get("BH_DEFICIT_L") or {}
    f0, u = _num(w.get("f_0")), _num(w.get("f_0_uncertainty"))
    f0t = "f_0 unknown" if f0 is None else f"f_0 = {f0:.4g} " + (f"+- {u:.2g}" if u is not None else "(uncertainty unknown)")
    ax.set_xlabel("t [M]")
    ax.set_ylabel("amplitude / A_ref")
    ax.set_title(f"{ex.get('label')}: BH_DEFICIT_L {w.get('state') or 'not computed'} ({f0t})", fontsize=8)
    ax, vals = axes[1], []
    for i, s in enumerate(ents):
        a = (s.get("amplitudes") or {}).get("A_res_PR") or {}
        v, x, tag = _num(a.get("value")), _num(s.get("value")), f"{s.get('label')} prompt residual peak"
        if v is None or x is None:
            notes.append(f"{tag}: value unknown (not drawn)")
            continue
        ax.plot(x, v, MRK["BS"], color=COL["BS"], fillstyle="full" if _usable(s) else "none", ms=8, ls="none",
                gid=f"bs_prompt:{s.get('entry_id')}")
        vals.append(v)
        _meas_bar(ax, x, v, a, INK, notes, tag, f"bs_prompt_unc:{s.get('entry_id')}")
        if not _usable(s):
            ax.annotate("display only", (x, v), textcoords="offset points", xytext=(-30, 8), fontsize=7, color=MUTED)
    if vals and max(vals) > 0:
        ax.set_ylim(0.0, 1.15 * max(vals))
    ax.ticklabel_format(axis="y", useOffset=False)
    ax.set_xlabel("central field sigma_c")
    ax.set_ylabel("prompt residual peak / A_ref  ([100, 190) M)")
    ax.set_title("BS prompt modification (sampled stars; hollow: display only)")
    ax = axes[2]
    amps = rules.RECOVERY_AMPLITUDES
    ax.axhspan(min(amps), max(amps), color=GRID, alpha=0.35, lw=0)
    labelled = None
    for i, s in enumerate(ents):
        c, eid, ring = _ramp("BS", i), s.get("entry_id"), s.get("ringing") or {}
        dx = (i - (len(ents) - 1) / 2) * 0.006
        recs = ring.get("bs_recoverability")
        if not recs:
            notes.append(f"{s.get('label')}: no injection calibration at the test poles (not drawn)")
        for k, r in enumerate(recs or []):
            _recov_point(ax, r, dx, c, f"recov:{eid}:{k}", notes, f"{s.get('label')} test pole {k + 1}")
        labelled = _bh_total(ax, (ring.get("bh_ringing") or {}).get("eco_total"), dx, c, eid,
                             f"{s.get('label')} BH n = 0 mode in the BS total", notes, not labelled) or labelled
        ax.plot([], [], "o", color=c, label=s.get("label"))
    ax.set_yscale("log")
    ax.set_ylim(min(amps) / 3, max(amps) * 1e5)       # the top decades hold the legend
    ax.set_xlabel("Re M omega of the injected damped pole")
    ax.set_ylabel("A_thr / A_ref   (shaded: tested amplitudes)")
    ax.set_title("Injection calibration of the ringing analysis: BS late residual at three test poles, and the BS total\n"
                 "at the BH n = 0 mode.  A non-detection there is 'not recovered above A_thr' only", fontsize=7.5)
    ax.legend(handles=ax.get_legend_handles_labels()[0] + [
        Line2D([], [], marker="o", color=INK, ls="none", label="A_thr, threshold bracketed"),
        Line2D([], [], marker="v", fillstyle="none", color=INK, ls="none",
               label="A_thr upper bound (every tested amplitude recovered)"),
        Line2D([], [], marker="^", fillstyle="none", color=INK, ls="none",
               label="not recovered at any tested amplitude (no limit)"),
        Line2D([], [], marker="s", fillstyle="none", color=MUTED, ms=9, ls="none",
               label="grey frame: A_thr on a REFINEMENT_ONLY floor (can only be too low)"),
        Line2D([], [], marker="x", color=WARN, ls="none",
               label="a component already recovered at the probe before injection (a finding, not a non-detection; "
                     "grey: on an incomplete floor, a positive finding NOT_RUN)"),
        Line2D([], [], marker="*", color=INK, ls="none",
               label="BH n = 0 mode found in the BS total against a COMPLETE floor (its amplitude)"),
        Line2D([], [], marker="*", fillstyle="none", color=INK, ls="none",
               label="found on an incomplete floor: a positive finding NOT_RUN")],
        fontsize=6, loc="upper right")
    _text_block(ax_nt, ["Calibration of the analysis method in this signal and window (ringing.recoverability), not "
                        "detector injection-recovery."] + notes, width=210)
    fig.tight_layout()
    return _finish(fig, name, sig)


# ------------------------------------------------------------------------------------------------ fig7
def t1_uncertainty(pu) -> tuple:
    """(uncertainty, basis, unknown terms) of the first packet's peak time, with the terms atlas._amp_sigma uses for
    its amplitude: refinement (t_levels sigma_num of a CONVERGED ladder; a NON_ASYMPTOTIC spread is descriptive, not a
    term), timing method |t - t_crest| (the two envelope estimators of pulses.detect) and, when the entry's packet
    controls are ASSESSED, their sensitivity sum_abs_dt[0], and, when assessed, the interpolation term abs_dt[0]
    (re-audit I2-F4).  Basis COMPLETE with both terms, REFINEMENT_ONLY when either is not assessed; (None,
    UNQUANTIFIED, names) when a term is unknown (never replaced by zero)."""
    pu = pu if isinstance(pu, dict) else {}
    ps = pu.get("pulses") or []
    p = ps[0] if ps and isinstance(ps[0], dict) else {}
    lad = p.get("t_levels") or {}
    t, tc = _num(p.get("t")), _num(p.get("t_crest"))
    terms = {"refinement": _num(lad.get("sigma_num")) if lad.get("state") == "CONVERGED" else None,
             "timing method": None if t is None or tc is None else abs(t - tc)}
    ctl, itp = pu.get("controls") or {}, pu.get("interpolation") or {}
    if ctl.get("state") == "ASSESSED":
        dts = ctl.get("sum_abs_dt") or []
        terms["controls"] = _num(dts[0]) if dts else None
    if itp.get("state") == "ASSESSED":
        dts = itp.get("abs_dt") or []
        terms["interpolation"] = _num(dts[0]) if dts else None
    missing = [k for k, v in terms.items() if v is None]
    if missing:
        return None, UNQUANTIFIED, missing
    full = "controls" in terms and "interpolation" in terms
    return float(sum(terms.values())), COMPLETE if full else REFINEMENT_ONLY, []


def _qh_t1(ax, s, notes):
    """One QH entry's first-packet time in fig7 (see t1_uncertainty); returns (x, t1, E, anchor) or None.  The point
    is filled only for an accepted entry whose packet search is COMPLETED (atlas QH-1 uses first packets only then):
    after COMPLETED_REFINEMENT_ONLY the packet is a positive finding NOT_RUN, after FLOOR_UNKNOWN (or an unrecorded
    state) it is listed and nothing is concluded; such a point is hollow and its search state is written beside it.
    Bar: solid COMPLETE, dashed REFINEMENT_ONLY, dotted a descriptive level spread; none when a term is unknown."""
    E, lab, eid = _num((s.get("params") or {}).get("EplM")), s.get("label"), s.get("entry_id")
    pu = s.get("pulses") or {}
    ps = pu.get("pulses") or []
    p0 = ps[0] if ps and isinstance(ps[0], dict) else {}
    t1 = _num(p0.get("t"))
    if E is None or E <= 0 or t1 is None:
        notes.append(f"{lab}: no first packet time (not drawn)")
        return None
    ss, x = pu.get("search_state"), math.log10(E)
    done = ss == "COMPLETED"
    ax.plot(x, t1, "D", color=COL["QH"], fillstyle="full" if _usable(s) and done else "none", ms=7, ls="none",
            gid=f"trend:{eid}")
    if not done:
        ax.annotate(f"search {ss or 'state not recorded'}", (x, t1), textcoords="offset points", xytext=(6, -10),
                    fontsize=6, color=WARN, gid=f"trend_search:{eid}")
        notes.append(f"{lab}: packet search {ss or 'state not recorded'}: the first packet is "
                     + ("a positive finding NOT_RUN (floor without the controls term)" if ss == "COMPLETED_REFINEMENT_ONLY"
                        else "listed, nothing concluded") + " (atlas QH-1 uses COMPLETED searches only); drawn hollow")
    u, basis, missing = t1_uncertainty(pu)
    lad = p0.get("t_levels") or {}
    if u is not None:
        _vbar(ax, x, t1, u, "-" if basis == COMPLETE else "--", COL["QH"], log=False, gid=f"trend_unc:{eid}:{basis}")
        if basis != COMPLETE:
            notes.append(f"{lab}: first-packet time bar REFINEMENT_ONLY (dashed): refinement + timing method; the controls "
                         f"term is not included (packet controls {(pu.get('controls') or {}).get('state') or 'not recorded'})")
    elif lad.get("state") == "NON_ASYMPTOTIC" and _num(lad.get("sigma_num")) is not None:
        _vbar(ax, x, t1, lad["sigma_num"], ":", COL["QH"], log=False, gid=f"trend_spread:{eid}")
        notes.append(f"{lab}: first-packet time: dotted = descriptive level spread (NON_ASYMPTOTIC ladder), not an "
                     f"uncertainty" + (f"; unknown terms: {', '.join(m for m in missing if m != 'refinement')}"
                                       if len(missing) > 1 else ""))
    else:
        notes.append(f"{lab}: first-packet time uncertainty unknown ({', '.join(missing)} unknown) (no bar)")
    return x, t1, E, done and _usable(s)


def fig_trends(lib, sig):
    fig = plt.figure(figsize=(14, 5.0))
    gs = GridSpec(2, 3, height_ratios=[3.0, 0.8], figure=fig)
    axes = [fig.add_subplot(gs[0, k]) for k in range(3)]
    ax_nt = fig.add_subplot(gs[1, :])
    notes = []
    for ax, model in zip(axes[:2], ("GS", "WH")):
        for s in _entries(sig, model):
            v, tq = _num(s.get("value")), (s.get("class") or {}).get("trapping")
            y = _num((tq or {}).get("slowest_decay_time"))
            x = None if v is None else (v - 2.0 if model == "WH" else v)
            if isinstance(tq, dict) and tq.get("slowest_state") == "UNDETERMINED":
                # classify._trapping: a component whose cavity-pole status is unknown decays more slowly than every
                # confirmed pole, so the slowest confirmed pole's decay time is a lower limit (no bar)
                yc = _num(tq.get("slowest_confirmed_decay_time"))
                drawn = yc is not None and x is not None and not (model == "WH" and x <= 0)
                if drawn:
                    ax.plot(x, yc, "^", color=COL[model], fillstyle="none", ms=7, ls="none",
                            gid=f"trend_lower:{s.get('entry_id')}")
                    ax.annotate("", xy=(x, yc * 4), xytext=(x, yc),
                                arrowprops=dict(arrowstyle="->", color=COL[model], lw=0.8))
                    ax.annotate("lower limit", (x, yc), textcoords="offset points", xytext=(5, -10), fontsize=6.5,
                                color=INK)
                notes.append(f"{s.get('label')}: slowest cavity pole UNDETERMINED: a component whose cavity-pole status "
                             f"is unknown ({', '.join(_wl(c) for c in tq.get('slowest_undecided_components') or [])}) "
                             "decays more slowly than every confirmed pole; "
                             + (f"open triangle and arrow: the slowest confirmed pole's decay time {_g(yc)} M, a lower "
                                "limit (no bar)" if drawn else "not drawn"))
                continue
            why = ("no trapping summary (class.trapping not computed)" if not isinstance(tq, dict) else
                   "no pole with cavity_pole True (slowest decay time not computed)" if y is None else
                   "parameter value unknown or outside the axis" if x is None or (model == "WH" and x <= 0) else None)
            if why:
                notes.append(f"{s.get('label')}: {why} (not drawn)")
                continue
            ax.plot(x, y, MRK[model], color=COL[model], fillstyle="full" if _usable(s) else "none", ms=7, ls="none",
                    gid=f"trend:{s.get('entry_id')}")
            sr = _num(tq.get("slowest_over_bh_decay_time_sigma"))
            levels = tq.get("lifetime_refinement_mode") == "LEVELS"
            # LEVELS (a NON_ASYMPTOTIC Im ladder, classify._lifetime): the stored sigma is the other terms only (method +
            # controls); the level spread is descriptive, so the level values are drawn beside the bar, never as one
            if _vbar(ax, x, y, None if sr is None else sr * TAU_BH, "-." if levels else "-", color=COL[model],
                     notes=notes, tag=f"{s.get('label')} decay time", gid=f"trend_unc:{s.get('entry_id')}") is None:
                notes.append(f"{s.get('label')}: decay-time uncertainty unknown (no bar)"
                             + ("; its Im refinement ladder is NON_ASYMPTOTIC (a descriptive spread, never an "
                                "uncertainty) and another term is unknown" if levels else ""))
            if levels:
                lv = [_num(v) for v in (tq.get("slowest_over_bh_decay_time_levels") or [])]
                lv = [v * TAU_BH for v in lv if v is not None and v > 0]
                if lv:
                    ax.plot([x] * len(lv), lv, "_", color=COL[model], ms=7, ls="none",
                            gid=f"trend_levels:{s.get('entry_id')}")
                notes.append(f"{s.get('label')}: slowest decay time on a NON_ASYMPTOTIC Im ladder: dash-dot bar = method + "
                             "controls only (the level spread is descriptive), level values "
                             + ("/".join(_g(v) for v in lv) if lv else "not recorded") + " M beside it; lifetime per "
                             f"level {tq.get('lifetime_level_states') or 'not recorded'}"
                             + (" (changes with resolution: unresolved)"
                                if len(set(tq.get("lifetime_level_states") or [])) > 1 else ""))
            ax.annotate(str(tq.get("lifetime_state") or "lifetime not stated").lower().replace("_", "-"), (x, y),
                        textcoords="offset points", xytext=(5, 6), fontsize=6.5, color=INK)
        ax.axhline(TAU_BH, color=COL["BH"], ls=":", lw=0.8, label="BH n = 0 decay time")
        ax.axhline(rules.LONG_LIVED_FACTOR * TAU_BH, color=COL["BH"], ls="--", lw=0.6,
                   label=f"{rules.LONG_LIVED_FACTOR:g}x BH decay time (lifetime qualifier)")
        ax.set_yscale("log")
        ax.set_ylabel("decay time of the slowest cavity pole [M]")
        ax.set_title(_fill(f"{model}: slowest pole with cavity_pole True (hollow: display only; dash-dot bar: other "
                           "terms of a NON_ASYMPTOTIC ladder, its levels as ticks)", 55))
        ax.legend(fontsize=6.5)
    axes[0].set_xlabel("GS compactness M/a")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("WH r0/M - 2")
    ends = [float(e.t[-1]) for e in (lib.by_model("WH") if lib is not None else [])]
    if ends:
        axes[1].axhline(max(ends), color=MUTED, ls="--", lw=0.8)
        axes[1].text(0.02, 0.9, f"record length {max(ends):.0f} M (dashed)", transform=axes[1].transAxes, fontsize=7,
                     color=MUTED)
    ax, pts = axes[2], []
    for s in _entries(sig, "QH"):
        pt = _qh_t1(ax, s, notes)
        if pt is not None:
            pts.append(pt)
    if pts:     # guide anchored on an accepted COMPLETED-search point when there is one (the reference one first)
        x0, t0, E0, ok = (next((p for p in pts if p[2] == QH_REFERENCE_EPLM and p[3]), None)
                          or next((p for p in pts if p[3]), None) or pts[0])
        xs = np.array([min(p[0] for p in pts) - 0.5, max(p[0] for p in pts) + 0.5])
        ax.plot(xs, t0 + 8 * math.log(10.0) * (xs - x0), color=MUTED, lw=0.8,
                label=f"8 ln 10 = {8 * math.log(10.0):.2f} M per decade through E_Pl M = {E0:g}"
                      + ("" if ok else " (anchor: no accepted COMPLETED search; guide only)"))
        ax.legend(fontsize=7)
    ax.set_xlabel("log10 E_Pl M")
    ax.set_ylabel("first packet peak time [M]")
    ax.set_title(_fill("QH: first packet time (prescription delay 8 ln(E_Pl M / gamma), gamma = 1; hollow: display "
                       "only or search not COMPLETED); bar: refinement + timing method + controls + interpolation (solid "
                       "COMPLETE, dashed REFINEMENT_ONLY, dotted descriptive spread)", 62))
    _text_block(ax_nt, ["QH absolute timing also depends on the source and the conventions (fig8); this is not "
                        "parameter estimation."] + notes, width=200)
    fig.tight_layout()
    return _finish(fig, "fig7_trends.png", sig)


# ------------------------------------------------------------------------------------------------ fig8
CTL_CATEGORIES = (   # controls.category, drawn in separate panels
    ("object_pole", "object poles\n(GS, WH: matched to a verified mode, unlisted,\nor cavity_pole True)"),
    ("subtracted_bh_mode", "subtracted Schwarzschild n = 0 mode\n(the BH reference's mode, not an object pole;\n"
                           "BS components here are this mode)"),
    ("tail_approximant", f"tail approximants\n(Re Mω < {rules.TAIL_RE_MAX:g}: power-law tail fits,\nnot poles)"),
    ("other_component", "other components\n(no category, or none of the above)"))
CTL_STATE = {"UNCHANGED": ("o", "full"), "CHANGED": ("X", "full"), "LEVEL_DEPENDENT": ("h", "none"),
             "UNQUANTIFIED": ("d", "none"), "MOVED": (">", "full")}
CTL_STATE_READING = {   # controls._compare_pair states (evidence.decide per axis), as the fig8 legend reads them
    "UNCHANGED": "UNCHANGED: within on both axes (on every refinement level where a ladder is NON_ASYMPTOTIC)",
    "CHANGED": "CHANGED: beyond on an axis (on every refinement level where a ladder is NON_ASYMPTOTIC)",
    "LEVEL_DEPENDENT": "LEVEL_DEPENDENT: compared on each refinement level of a NON_ASYMPTOTIC ladder with the other "
                       "terms only, the comparison changes with resolution: decides nothing",
    "UNQUANTIFIED": "UNQUANTIFIED: a term unknown (drawn against its known terms when they are known)",
    "MOVED": "MOVED: matched only in the wider window (hollow unless its comparison is UNCHANGED or CHANGED)"}
CTL_EDGE = {   # top edge: a component without a counterpart on the other side, by its sub-state: (marker, fillstyle,
    # size, reading).  An ABOVE state that does not decide CTL-1 is its _NOT_DECISIVE variant; the colour is WARN
    # exactly when atlas CTL-1 fails on the row (ctl_decisive), the family's otherwise.
    "NOT_SEEN_ABOVE_LIMIT": ("v", "full", 7.5, "the control would have recovered it (threshold on a COMPLETE floor): the "
                                               "pole or its excitation changed (decisive)"),
    "NOT_SEEN_ABOVE_LIMIT_NOT_DECISIVE": ("v", "top", 6.5, "above a threshold that decides nothing (not usable: an "
                                                           "incomplete floor can only make it too low; or not a GS/WH "
                                                           "object pole)"),
    "NOT_SEEN_BELOW_LIMIT": ("v", "none", 6.5, "whole expected amplitude range at or below the control's A_none (no "
                                               "phase recovered there nor below): an unobserved component, not a "
                                               "changed pole"),
    "NOT_SEEN_UNCALIBRATED": ("1", "full", 9, "no usable limit (no bracket, no expected range, or a range reaching "
                                              "amplitudes recovered at some phases only or untested): unexplained, "
                                              "not decisive"),
    "NOT_SEEN": ("$\\downarrow$", "full", 8, "no threshold evaluated: an unobserved component"),
    "NEW_ABOVE_E0_LIMIT": ("^", "full", 7.5, "E0 would have recovered it (E0 threshold and control floor COMPLETE): a new "
                                             "pole (decisive)"),
    "NEW_ABOVE_E0_LIMIT_NOT_DECISIVE": ("^", "bottom", 6.5, "above an E0 threshold, deciding nothing (threshold not "
                                                            "usable, found against a control floor without the controls "
                                                            "term, or not a GS/WH object pole)"),
    "NEW_BELOW_E0_LIMIT": ("^", "none", 6.5, "whole expected E0 amplitude range at or below E0's A_none (no phase "
                                             "recovered there nor below): unobserved in E0, not a changed pole"),
    "NEW_UNCALIBRATED": ("2", "full", 9, "no usable E0 limit (no bracket, no expected range, or a range reaching "
                                         "amplitudes recovered at some phases only or untested): not decisive"),
    "NEW": ("$\\uparrow$", "full", 8, "no threshold evaluated"),
}


def ctl_decisive(p: dict, new: bool = False, model: str = None, floor=None) -> bool:
    """Whether atlas CTL-1 fails on this controls row (drawn in WARN; no other row decides anything).  ``model`` is the
    B0 point's family, ``floor`` the state of the control record's L floor (row control_floor_L; None: not recorded,
    never COMPLETE).  GS/WH object poles: an E0 pole as atlas._ctl_pole_clause fails it (NOT_SEEN_ABOVE_LIMIT with a
    usable threshold; CHANGED, or MOVED compared CHANGED, with the controls term on both sides and a COMPLETE control
    floor), a new control pole NEW_ABOVE_E0_LIMIT with a usable E0 threshold found against a COMPLETE control floor.
    BS: an object or other component recovered in the control (not the subtracted mode), found against a COMPLETE
    control floor.  Other rows are not judged by CTL-1."""
    st, cat = p.get("state"), p.get("category")
    if model == "BS":
        other = cat in ("object_pole", "other_component") if new else (
            p.get("control") is not None and p.get("control_category") in ("object_pole", "other_component"))
        return bool(other) and _worst(floor) == COMPLETE
    from .atlas import _limit_shown
    if model not in ("GS", "WH") or cat != "object_pole":
        return False
    if new:
        return (st == "NEW_ABOVE_E0_LIMIT" and _limit_usable(p, "e0_recovery") and _worst(floor) == COMPLETE
                and _limit_shown(p, "e0_recovery", "expected_e0_amplitude_range", below=False))
    if p.get("control") is not None and p.get("control_category") not in (None, cat):
        return False             # category changed in the control: atlas CTL-1 decides nothing on it
    if st == "NOT_SEEN_ABOVE_LIMIT":
        return _limit_usable(p, "control_recovery") and _limit_shown(p, "control_recovery",
                                                                     "expected_control_amplitude_range", below=False)
    cs = st if st == "CHANGED" else p.get("comparison_state") if st == "MOVED" else None
    cb = p.get("controls_basis") or [None, None]
    return cs == "CHANGED" and _worst(COMPLETE if all(x == "ASSESSED" for x in cb) else REFINEMENT_ONLY,
                                      floor) == COMPLETE


def ctl_edge_kind(p: dict, new: bool = False, decisive: bool = False) -> str:
    """CTL_EDGE key of a controls row without a counterpart: its state, an ABOVE state that does not decide CTL-1
    (``decisive`` False, the default: never decisive unless ctl_decisive says so) as its _NOT_DECISIVE variant; a
    state that is not listed reads as the plain NOT_SEEN / NEW (no threshold evaluated)."""
    st, base = str(p.get("state") or ""), "NEW" if new else "NOT_SEEN"
    if not st.startswith(base) or st not in CTL_EDGE or st.endswith("_NOT_DECISIVE"):
        return base
    return st + "_NOT_DECISIVE" if "ABOVE" in st and decisive is not True else st


def _ctl_ladders_not_converged(p) -> bool:
    """True when the row records a Re or Im ladder (either side) that is not CONVERGED (``ladders``; a row without
    them records nothing to the contrary)."""
    lads = p.get("ladders") if isinstance(p.get("ladders"), dict) else {}
    return any(isinstance(x, dict) and x.get("state") != "CONVERGED"
               for side in lads.values() if isinstance(side, dict) for x in side.values())


def _ctl_axes(p):
    """(per-axis z values, basis) of a compared controls row, each axis with its own sigma (never a modulus): an axis
    decided on the estimate (refinement_mode ESTIMATE, or a row recorded without refinement_mode) has one value
    |difference| / (K_SIG sigma); an axis decided on the levels (LEVELS: a NON_ASYMPTOTIC ladder, its spread descriptive
    and never a sigma) has three, |control_l - E0_l| / (K_SIG u_other) from the decision's own level_differences, as
    controls._decide_pair decides them.  sigma, the modes and the levels are the complete decision's, or for an
    UNQUANTIFIED row its known terms' (basis "known terms only": the controls term unknown).  (None, None) when a term
    or a level is unknown, and for a row recorded without refinement_mode whose ladders are not all CONVERGED (its
    sigma may hold a descriptive spread)."""
    d = p.get("difference")
    rec, basis = p, "complete"
    if p.get("combined_sigma") is None:
        rec, basis = (p.get("known_terms") or {}), "known terms only"
    s = rec.get("combined_sigma")
    if not (isinstance(d, (list, tuple)) and isinstance(s, (list, tuple)) and len(d) == len(s) == 2):
        return None, None
    if "refinement_mode" not in rec and _ctl_ladders_not_converged(p):
        return None, None
    modes = _axis_modes(rec.get("refinement_mode"))
    lds = rec.get("level_differences") if isinstance(rec.get("level_differences"), dict) else {}
    out = []
    for k, part in enumerate(("re", "im")):
        ss = _num(s[k])
        if ss is None or ss <= 0:
            return None, None
        if modes[k] == "LEVELS":
            lv = lds.get(part)
            lv = [_num(v) for v in lv] if isinstance(lv, (list, tuple)) and len(lv) == 3 else [None]
        else:
            lv = [_num(d[k])]
        if None in lv:
            return None, None
        out.append([abs(v) / (rules.K_SIG * ss) for v in lv])
    return out, basis


def _ctl_z(p):
    """(z, basis) of a compared controls row: z = max over Re and Im (and, on an axis decided on the levels, over its
    three levels: the worst level) of |difference| / (K_SIG x sigma) (``_ctl_axes``).  (None, None) when a term is
    unknown."""
    axes, basis = _ctl_axes(p)
    if axes is None:
        return None, None
    return max(max(a) for a in axes), basis


def _ctl_z_levels(p):
    """[z_coarse, z_medium, z_fine] of a controls row with an axis decided on the levels: per level the larger of the
    two axes (an axis on the estimate contributes its one value to each level); None when no axis is decided on the
    levels or a term is unknown."""
    axes, _ = _ctl_axes(p)
    if axes is None or all(len(a) == 1 for a in axes):
        return None
    return [max(a[l] if len(a) == 3 else a[0] for a in axes) for l in range(3)]


def _ctl_limit(p, new):
    """The deciding numbers of a NOT_SEEN / NEW controls row: its expected amplitude range (or why there is none), the
    injection bracket of the record it was not recovered in (A_thr: recovered at every phase from there up;
    A_first_failed; A_none: recovered at no phase there nor below) and the range's centre, labelled descriptive."""
    rec = p.get("e0_recovery" if new else "control_recovery")
    if not isinstance(rec, dict):
        return ""
    rng = p.get("expected_e0_amplitude_range" if new else "expected_control_amplitude_range")
    exp = p.get("expected_e0_amplitude" if new else "expected_control_amplitude")
    basis = p.get("expected_amplitude_basis") if isinstance(p.get("expected_amplitude_basis"), dict) else {}
    rtxt = (f"expected [{_g(rng[0], 2)}, {_g(rng[1], 2)}] (centre {_g(exp, 2)}, descriptive)"
            if isinstance(rng, list) and len(rng) == 2 else
            f"no expected range ({basis.get('reason') or 'not recorded'})")
    g = lambda k: _g(_num(rec.get(k)), 2) if _num(rec.get(k)) is not None else "-"
    btxt = (f"bracket: all phases from A_thr = {g('A_thr_over_A_ref')}, first failed {g('A_first_failed_over_A_ref')}, "
            f"no phase at or below A_none = {g('A_none_over_A_ref')} A_ref ({rec.get('state')}, floor "
            f"{rec.get('floor_state') or 'not recorded'})")
    return (f"; {rtxt}; {btxt}; limit usable {p.get('limit_usable')}"
            + (f" ({p.get('reason')})" if p.get("reason") else ""))


def _ctl_point(cax, p, key, i, x, color, notes, new=False, slots=None, used=None, floor=None):
    """Draw one controls row in the panel of its category; returns (category panel, z) when drawn on the scale.  A row
    without a counterpart (NOT_SEEN*, NEW*) is drawn at the top edge in its CTL_EDGE style (E0 rows left of the tick,
    control rows right of it; its kind is added to ``used``), a row whose difference or uncertainty is unknown at the
    tick; markers sharing a place are offset, five per line, further lines above (``slots`` counts them per point,
    panel and side), so no two share a place.  A row on which atlas CTL-1 fails (ctl_decisive, ``floor`` the control
    record's L floor state) is drawn in WARN; a GS/WH object pole CHANGED or MOVED that does not decide is noted."""
    cat = p.get("category")
    panel = cat if cat in cax else "other_component"
    ax = cax[panel]
    st = str(p.get("state") or "STATE_NOT_RECORDED")
    w = _cplx(p.get("control" if new else "e0"))
    tag = f"{key} {cat or 'category not recorded'}"
    gid = f"row:{key}:{panel}:{st}:{'new' if new else 'e0'}{i}"
    top = blended_transform_factory(ax.transData, ax.transAxes)
    model = key.split("@")[0]
    dec = ctl_decisive(p, new, model, floor)
    col = WARN if dec else color
    if dec and used is not None:
        used.add("warn")
    edge = new or st.startswith("NOT_SEEN")
    z, basis = (None, None) if edge else _ctl_z(p)
    if not edge and not dec and model in ("GS", "WH") and cat == "object_pole" and st in ("CHANGED", "MOVED"):
        cs = st if st == "CHANGED" else p.get("comparison_state")       # the reason atlas._ctl_pole_clause gives
        why = ("found and compared without the controls term" if cs == "UNQUANTIFIED" else
               f"found without the controls term: controls basis {p.get('controls_basis') or 'not recorded'}, control "
               f"floor {floor or 'not recorded'}" if cs == "CHANGED" else
               "compared on each refinement level of a NON_ASYMPTOTIC ladder, the comparison changes with resolution"
               if cs == "LEVEL_DEPENDENT" else f"comparison {cs or 'not recorded'}")
        notes.append(f"{tag}: {st} at {_w(w)} decides nothing ({why}; atlas CTL-1 UNTESTED)")
    if not edge and st == "LEVEL_DEPENDENT":
        notes.append(f"{tag}: LEVEL_DEPENDENT at {_w(w)}: compared on each refinement level of a NON_ASYMPTOTIC ladder "
                     f"with the other terms only ({_level_diff_text(p, 'combined_sigma')}), the comparison changes with "
                     "resolution: decides nothing" + ("; atlas CTL-1 UNTESTED" if cat == "object_pole" else ""))
    kt = p.get("known_terms") if isinstance(p.get("known_terms"), dict) else {}
    if not edge and st == "UNQUANTIFIED" and kt.get("state") == "LEVEL_DEPENDENT":
        notes.append(f"{tag}: UNQUANTIFIED at {_w(w)}: within the known terms (the controls term unknown), compared on "
                     f"each refinement level ({_level_diff_text(kt, 'combined_sigma')}), the comparison changes with "
                     "resolution: decides nothing")
    if edge or z is None or not z > 0:
        slots = Counter() if slots is None else slots
        side = ("right" if new else "left") if edge else "centre"
        k = slots[(key, panel, side)]
        slots[(key, panel, side)] += 1
        j, y = k % 5, 1.03 + 0.045 * (k // 5)
        dx = (0.14 + 0.08 * j) * (1 if new else -1) if edge else 0.05 * ((j + 1) // 2) * (-1) ** j
        if edge:
            kind = ctl_edge_kind(p, new, dec)
            mk, fs, ms, reading = CTL_EDGE[kind]
            ax.plot([x + dx], [y], marker=mk, fillstyle=fs, color=col, ms=ms, ls="none", transform=top, clip_on=False,
                    gid=gid)
            if used is not None:
                used.add(kind)
            notes.append(f"{tag}: {st} at {_w(w)}" + _ctl_limit(p, new) + f": {reading}"
                         + ("; atlas CTL-1 fails on it" if dec else ""))
        else:
            ax.plot([x + dx], [y], "d", color=col, fillstyle="none", ms=6, ls="none", transform=top, clip_on=False,
                    gid=gid)
            if used is not None:
                used.add("unknown_edge")
            notes.append(f"{tag}: {st} at {_w(w)}: difference or uncertainty unknown (top edge, not on the scale)")
        return None
    mk, fs = CTL_STATE.get(st, ("o", "none"))
    if used is not None and st in CTL_STATE:
        used.add(st)
    if basis != "complete":
        fs = "none"
        notes.append(f"{tag}: {st} at {_w(w)}: drawn against the known terms only (the controls term unknown; known "
                     f"terms {kt.get('state') or 'state not recorded'}): not a complete comparison")
    if st == "MOVED":
        cs = p.get("comparison_state")
        if cs not in ("UNCHANGED", "CHANGED"):
            fs = "none"
        notes.append(f"{tag}: MOVED from {_w(w)} (relative Re shift {_g(p.get('relative_re_shift'), 2)}; comparison "
                     f"{cs or 'not recorded'}"
                     + (": compared on each refinement level, the comparison changes with resolution"
                        if cs == "LEVEL_DEPENDENT" else "") + ")")
    ax.plot([x], [z], marker=mk, fillstyle=fs, color=col, ms=6, ls="none", gid=gid)
    zl = _ctl_z_levels(p)
    if zl is not None:
        pos = [v for v in zl if v > 0]
        if pos:
            ax.vlines(x, min(pos), max(pos), colors=col, linestyles=":", lw=0.8, gid=f"{gid}:levels")
            if used is not None:
                used.add("levels_span")
        notes.append(f"{tag}: {st} at {_w(w)}: decided on each refinement level (a NON_ASYMPTOTIC ladder: its spread is "
                     f"descriptive, never a sigma); z per level {'/'.join(_g(v, 2) for v in zl)}, drawn at the worst "
                     "level with the span dotted")
    return panel, z


def ctl_floor_note(rows: dict) -> str:
    """fig8's note on the control records' own systematic controls, built from the rows (re-audit I5-3): every row
    whose L floor is not COMPLETE is named with its controls state and reason."""
    inc = []
    for k, r in sorted(rows.items()):
        f = r.get("control_floor_L") or {}
        if f.get("state") != "COMPLETE":
            inc.append(f"{k} ({f.get('state') or 'not recorded'}: controls {f.get('controls') or 'not recorded'}"
                       + (f", {f['controls_reason']}" if f.get("controls_reason") else "") + ")")
    if not rows:
        return "No control record."
    return ("Every control record carries its own systematic controls (COMPLETE L floors)." if not inc else
            "Control records without a COMPLETE L floor (their components are not decisive): " + "; ".join(inc) + ".")


def _changes_text(ch: dict) -> str:
    """'S3: sigma = 3; ...' from controls.json experiment_changes ({experiment: {setting: value}})."""
    return "; ".join(f"{k}: " + (", ".join(f"{kk} = {_g(vv)}" for kk, vv in v.items()) if isinstance(v, dict) else str(v))
                     for k, v in (ch or {}).items())


@_readable
def fig_controls(lib, sig):
    name, title = "fig8_controls.png", "fig8 source-width and observer controls (targeted addition, not version 1)"
    ctl, inputs, ph = _guarded(sig, "controls", "controls.json", name, title)
    if ph is not None:
        return ph
    pts, exps = list(ctl.get("points") or {}), list(ctl.get("experiments") or {})
    xpos = {f"{m}@{t}": a * (len(exps) + 1) + b for a, m in enumerate(pts) for b, t in enumerate(exps)}
    known = dict(CTL_CATEGORIES)
    n_cat = Counter(p.get("category") if p.get("category") in known else "other_component"
                    for row in (ctl.get("rows") or {}).values()
                    for p in list(row.get("poles") or []) + list(row.get("new_in_control") or []))
    fig = plt.figure(figsize=(14, 10.2))
    gs = GridSpec(2, 4, height_ratios=[1.0, 0.95], width_ratios=[1.3 if n_cat[c] else 0.42 for c, _ in CTL_CATEGORIES],
                  figure=fig)
    cax = {}
    for k, (cat, text) in enumerate(CTL_CATEGORIES):
        ax = cax[cat] = fig.add_subplot(gs[0, k])
        ax.set_gid(f"category:{cat}")
        ax.set_title(text, fontsize=10.5, pad=18)
    ax_amp, ax_key = fig.add_subplot(gs[1, :2]), fig.add_subplot(gs[1, 2:])
    notes, zs, uncat, slots, used, lvd = [], {cat: [] for cat in cax}, 0, Counter(), set(), []
    for key, row in sorted((ctl.get("rows") or {}).items()):
        model, x = key.split("@")[0], xpos.get(key)
        if x is None:
            notes.append(f"{key}: not a recorded point and experiment (not drawn)")
            continue
        c, fl_c = COL.get(model, INK), (row.get("control_floor_L") or {}).get("state")
        for i, p in enumerate(row.get("poles") or []):
            uncat += p.get("category") not in cax
            r = _ctl_point(cax, p, key, i, x, c, notes, slots=slots, used=used, floor=fl_c)
            if r is not None:
                zs[r[0]].append(r[1])
            lds = [f"comparison {p.get('comparison_state')}" if p.get("state") == "MOVED" else p.get("state"),
                   f"known terms {(p.get('known_terms') or {}).get('state')}" if isinstance(p.get("known_terms"), dict)
                   else None]
            lds = [s for s in lds if s and str(s).endswith("LEVEL_DEPENDENT")]
            if lds:
                lvd.append(f"{key} {p.get('category') or 'category not recorded'} e0{i} {_w(_cplx(p.get('e0')))}: "
                           + ", ".join(lds))
        for i, p in enumerate(row.get("new_in_control") or []):
            uncat += p.get("category") not in cax
            _ctl_point(cax, p, key, i, x, c, notes, new=True, slots=slots, used=used, floor=fl_c)
        ar = (row.get("amplitude_ratios") or {}).get("A_res_L") or {}
        v = _num(ar.get("value"))
        ru, lb = _num(ar.get("relative_uncertainty")), _num(ar.get("relative_uncertainty_lower_bound"))
        if v is None:
            notes.append(f"{key}: late residual peak ratio unknown (not drawn)")
        else:
            ax_amp.bar(x, v, width=0.8, color=c if ru is not None else "none", edgecolor=c,
                       hatch=None if ru is not None else "///", gid=f"amp:{key}")
            if ru is not None:
                _vbar(ax_amp, x, v, ru * v, "-", INK, log=False, gid=f"amp_unc:{key}")
            elif lb is not None:
                _vbar(ax_amp, x, v, lb * v, ":", INK, log=False, gid=f"amp_lb:{key}")
                notes.append(f"{key}: ratio uncertainty unknown; dotted bar = refinement-only lower bound (not an "
                             "uncertainty)")
            else:
                notes.append(f"{key}: ratio uncertainty unknown (hatched, no bar)")
            vl = [_num(y) for y in (ar.get("value_levels") or [])]
            if ar.get("refinement_mode") == "LEVELS" and len(vl) == 3 and None not in vl:
                ax_amp.plot([x] * 3, vl, "_", color=INK, ms=8, ls="none", gid=f"amp_levels:{key}")
                notes.append(f"{key}: a side's amplitude ladder is NON_ASYMPTOTIC (a descriptive spread, no estimate): "
                             f"the ratio on each refinement level {'/'.join(_g(y, 4) for y in vl)} is drawn as ticks "
                             "(a descriptive record: it decides nothing)")
        qf = row.get("qh_first_packet")
        if isinstance(qf, dict):
            sl = [_num(y) for y in (qf.get("shift_levels") or [])]
            notes.append(f"{key}: first QH packet shifted by {_g(qf.get('shift'), 3)} M ("
                         + (f"on each refinement level {'/'.join(_g(y, 3) for y in sl)} M: an arrival ladder is "
                            "NON_ASYMPTOTIC, a descriptive spread, no estimate"
                            if qf.get("shift_refinement_mode") == "LEVELS" and len(sl) == 3 and None not in sl else
                            f"sigma_num {_g(qf.get('shift_sigma_num'), 2)}")
                         + f"), amplitude ratio {_g(qf.get('amplitude_ratio'), 4)}")
        if row.get("class_e0") != row.get("class_control"):
            notes.append(f"{key}: class {row.get('class_e0')} in E0, {row.get('class_control')} in the control")
        if row.get("flips_on_incomplete_floor"):
            notes.append(f"{key}: differs only on an incomplete floor: {', '.join(row['flips_on_incomplete_floor'])}")
    if uncat:
        notes.insert(0, f"{uncat} component(s) record no controls.category (drawn under other components)")
    ticks = sorted(xpos.values())
    # tick labels: the experiment at every tick, the model once under the middle tick of its group
    mid = len(exps) // 2
    labels = [f"{t}\n{m if b == mid else ''}" for a, m in enumerate(pts) for b, t in enumerate(exps)]
    for ax in list(cax.values()) + [ax_amp]:
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels, fontsize=10 if ax is ax_amp else 9)
        ax.set_xlim(-1, max(ticks + [0]) + 1)
    for k, (cat, ax) in enumerate(cax.items()):
        ax.set_yscale("log")
        ax.set_ylim(min(zs[cat] + [0.1]) / 3, max(zs[cat] + [10.0]) * 3)
        if k == 0:
            ax.set_ylabel(f"z = max(|ΔRe| / {rules.K_SIG:g}σ_Re, |ΔIm| / {rules.K_SIG:g}σ_Im)")
        if any((ln.get_gid() or "").startswith("row:") for ln in ax.get_lines()):
            ax.axhline(1.0, color=INK, lw=0.7, ls="--")
            continue
        # nothing in this category in these records: its name and 'none' (no scale, no grid; narrow panel)
        ax.set_title(_fill(dict(CTL_CATEGORIES)[cat].split("\n")[0], 12), fontsize=10.5, pad=18)
        ax.text(0.5, 0.75, "none in\nthese records", transform=ax.transAxes, ha="center", fontsize=10, color=MUTED)
        ax.tick_params(axis="both", which="both", left=False, bottom=False, labelleft=False, labelbottom=False)
        ax.grid(False)
    ax_amp.axhline(1.0, color=INK, lw=0.6)
    ax_amp.set_ylabel("late residual peak, control / E0")
    chs = _changes_text(ctl.get("experiment_changes") or {})
    ax_amp.set_title("late residual amplitude, control / E0: it depends on the source and observer"
                     + (f"\n({chs})" if chs else "")
                     + "\nbar: relative uncertainty; dotted: lower bound only; hatched: unknown", fontsize=11)
    ax_key.axis("off")
    wrap = 64
    keys = [Line2D([], [], marker=CTL_STATE[k][0], fillstyle=CTL_STATE[k][1], color=INK, ls="none",
                   label=_fill(CTL_STATE_READING[k], wrap)) for k in CTL_STATE if k in used]
    keys += [Line2D([], [], marker=CTL_EDGE[k][0], fillstyle=CTL_EDGE[k][1], color=INK, ls="none",
                    label=_fill(f"{k.replace('_NOT_DECISIVE', ' (not decisive)')} (top edge, "
                                f"{'right' if k.startswith('NEW') else 'left'} of the tick): {CTL_EDGE[k][3]}", wrap))
             for k in CTL_EDGE if k in used]
    if "unknown_edge" in used:
        keys.append(Line2D([], [], marker="d", fillstyle="none", color=INK, ls="none", label=_fill(
            "top edge at the tick, any state: difference or uncertainty unknown (not on the scale)", wrap)))
    if "warn" in used:
        keys.append(Line2D([], [], marker="s", color=WARN, ls="none", label=_fill(
            "WARN colour: atlas CTL-1 fails on the row (decisive); every other row decides nothing", wrap)))
    keys.append(Line2D([], [], color=INK, ls="--", label=f"dashed line: z = 1 (|difference| = {rules.K_SIG:g}σ on "
                                                          "the larger axis)"))
    if "levels_span" in used:
        keys.append(Line2D([], [], color=INK, ls=":", label=_fill(
            "dotted span: z on each refinement level of a row decided on the levels (marker at the worst level)",
            wrap)))
    ax_key.legend(handles=keys, loc="upper left", fontsize=10,
                  title=_fill("hollow: not decisive (level-dependent, unquantified, or drawn against the known "
                              "terms only: the controls term unknown); NOT_SEEN*: an E0 component without a control "
                              "counterpart; NEW*: a control component without an E0 one; every row is listed in the "
                              "notes of figures_status.json", wrap + 6))
    fig.suptitle("Source-width and observer controls at the B0 points (targeted addition, not version 1): "
                 "each control against E0", fontsize=13)
    fig.tight_layout()
    return _save(fig, name, DRAWN, [], inputs, level_dependent=lvd,
                 notes=[ctl_floor_note(ctl.get("rows") or {})] + notes)


# ------------------------------------------------------------------------------------------------ fig9
def _levels_text(d) -> str:
    """Worst mismatch level of a check: the maximum of three known levels; otherwise every level, the unknown ones
    named (an unknown level is never dropped from the worst)."""
    v = [_num(x) for x in (d.get("max_mismatch_levels") or [])]
    if len(v) == 3 and None not in v:
        return _g(max(v), 2)
    return ("/".join(_g(x, 2) for x in v) + " (worst unknown)") if v else "levels unknown"


def _check_text(d, basis=None) -> str:
    """'<status> [(<basis>)] <worst level>' of a check; a status other than PASS or FAIL carries no number."""
    st = d.get("status")
    if st not in ("PASS", "FAIL"):
        return str(st or "status not recorded")
    return f"{st}" + (f" ({basis})" if basis else "") + f" {_levels_text(d)}"


def _tol_verdict(levels, u, tol, basis) -> tuple:
    """(verdict, basis) of a mismatch tolerance 'x <= tol on every level', the rule of atlas._levels_tol: PASS when
    max(levels) + u <= tol (u None, a term not computed: max(levels) <= tol within the known terms, at best
    REFINEMENT_ONLY); FAIL only on a COMPLETE basis with every level beyond tol by more than u; otherwise NOT_DECISIVE;
    without three finite levels or with a non-finite u UNTESTED (UNQUANTIFIED)."""
    lv = [_num(x) for x in levels] if isinstance(levels, (list, tuple)) else []
    uu = _num(u)
    if len(lv) != 3 or None in lv or (u is not None and uu is None):
        return "UNTESTED", UNQUANTIFIED
    b = _worst(basis) if u is not None else _worst(basis, REFINEMENT_ONLY)
    if max(lv) + (uu if u is not None else 0.0) <= tol:
        return "PASS", b
    if b == COMPLETE and min(lv) - uu > tol:
        return "FAIL", b
    return "NOT_DECISIVE", b


def _fp_text(fp) -> tuple:
    """(short, full) text of a forward prediction as the atlas judges it (atlas._fp_clause): its terms read by fp_terms;
    an unknown term (edge term unknown or not recorded, a non-finite control sensitivity) decides nothing and draws no
    verdict; otherwise _judged on u = control sensitivity + edge term."""
    u, b, why = fp_terms(fp)
    if why:
        head = str(fp.get("status") or "status not recorded")
        return f"{head}\n(not judged)", f"{head}: not judged ({why})"
    return _judged(fp, u, b)


def _judged(d, u, basis) -> tuple:
    """(short, full) text of a forward prediction ``d`` decided from its numbers as the atlas decides it (_tol_verdict
    against rules.LOOP_IDENTITY_MAX, checked against the stored status as atlas._checked does: a stored status that
    disagrees with its own levels is an inconsistent input, not judged).  Only a verdict carries numbers: the worst
    level, then the terms of u as recorded (control sensitivity, comparison-window edge term; u itself where the
    record names neither).  A NOT_DECISIVE test is 'above tolerance' only when its worst level is; levels within the
    tolerance that only their terms carry beyond it are 'within tolerance only without its terms'."""
    st = d.get("status")
    v, b = _tol_verdict(d.get("max_mismatch_levels"), u, rules.LOOP_IDENTITY_MAX, basis)
    c, m = _num(d.get("max_mismatch_controls")), _num(d.get("max_mismatch_method"))
    lv = (_levels_text(d) + ("" if c is None else f" + control sensitivity {_g(c, 2)}")
          + ("" if m is None else f" + window-edge term {_g(m, 2)}")
          + (f" + other terms {_g(u, 2)}" if c is None and m is None and _num(u) is not None else ""))
    if st is not None and (st == "PASS") != (v == "PASS"):
        return f"stored {st}\ndisagrees with its levels", f"stored {st} disagrees with its levels {lv} (not judged)"
    if v in ("PASS", "FAIL"):
        return f"{v}\n({b})", f"{v} ({b}) {lv}"
    if v == "NOT_DECISIVE":
        if max(_num(x) for x in d["max_mismatch_levels"]) <= rules.LOOP_IDENTITY_MAX:   # only its terms reach it
            return (f"within tolerance only\nwithout its terms (not decisive, {b})",
                    f"within tolerance only without its terms, not decisive ({b}) {lv}")
        return f"above tolerance\n(not decisive, {b})", f"above tolerance, not decisive ({b}) {lv}"
    head = str(st or "status not recorded")
    return f"{head}\n(not judged)", head + (f" with levels {lv}" if st == "FAIL" else "") + ": not judged"


def qh_support(p) -> tuple:
    """(supported, note) of a long-QH packet as atlas QH-3 reads its support test (atlas._qh_support, the atlas's own
    rule): the stored flag counts only where the packet's own record shows it.  A NON_ASYMPTOTIC local ladder (LEVELS)
    needs every level's peak / other local terms at or above K_FLOOR; a packet of the older layout (no local refinement
    mode) tested against a NON_ASYMPTOTIC local ladder, whose local total may hold the descriptive spread, and a support
    test that changes with resolution are not supported.  ``note``: the atlas's qualification in words, without its
    brackets ('' when there is none)."""
    from . import atlas
    ok, note = atlas._qh_support(p)
    note = (note or "").strip()
    return ok, note[1:-1] if note.startswith("(") and note.endswith(")") else note


def _fp_judgement(p, first=False) -> tuple:
    """(short, full) text of a packet's long-record forward prediction as atlas QH-3 judges it: none for the first
    packet; 'not judged' for a packet that is not supported as QH-3 reads its support test (qh_support: QH-3 makes no
    clause for it, whatever flag is stored); 'not recorded' without a record; otherwise decided from its mismatch levels
    with their control sensitivity and comparison-window edge term on its recorded basis (_fp_text: without the
    sensitivity a PASS holds within the levels and the edge term on a REFINEMENT_ONLY basis and an excess decides
    nothing; an unknown edge term decides nothing).  Why a packet is not supported is listed under the fig9 table
    (_support_reason)."""
    fp = p.get("forward_prediction")
    if first:
        return "-", "- (first packet)"
    if not qh_support(p)[0]:
        return "not judged\n(packet not supported)", "not judged (packet not supported)"
    if not isinstance(fp, dict) or not fp:
        return "not recorded", "not recorded"
    return _fp_text(fp)


def fp_status_text(p, first=False) -> str:
    """The long-record forward-prediction status of a packet as atlas QH-3 judges it (_fp_judgement)."""
    return _fp_judgement(p, first)[1]


def _support_reason(p):
    """Why a long-QH packet is not supported as atlas QH-3 reads it (qh_support), in words; None for a supported one.
    A stored 'not supported' gives its recorded reason (and the atlas's note, e.g. a support that changes with
    resolution); a stored 'supported' that the atlas does not accept says so with the atlas's reason."""
    ok, note = qh_support(p)
    if ok:
        return None
    if p.get("supported") is True:
        return f"stored as supported, not used by atlas QH-3 ({note or 'reason not recorded'})"
    return (p.get("reason") or "reason not recorded") + (f"; {note}" if note else "")


def _pk_row(p, first=False):
    """One line of the packet table (unknowns printed as such; '-' only where a column does not apply, the first
    packet).  'sup' is the support as atlas QH-3 reads it (qh_support), not the stored flag alone."""
    win = p.get("window") or [None, None]
    sup = "yes" if qh_support(p)[0] else "no"
    ar, sp = p.get("amplitude_ratio_to_previous") or {}, p.get("spacing_t_peak") or {}
    idc, fp, na = p.get("identity_check"), p.get("forward_prediction"), "-" if first else "not recorded"
    idt = _check_text(idc) if isinstance(idc, dict) else na
    fpt = fp_status_text(p, first)
    if isinstance(fp, dict) and fpt.startswith(("PASS (", "FAIL (")):          # a verdict only
        fpt += f" (data < {_g(fp.get('uses_data_before_M'), 4)} M)"
    lv = lambda d: " L" if d.get("refinement_mode") == "LEVELS" else ""     # footnote L: other terms only
    sp_t = na if not sp else f"{_g(sp.get('value'), 5)} +- {_g(sp.get('uncertainty'), 2)}{lv(sp)}"
    ar_t = na if not ar else f"{_g(ar.get('value'), 3)} (rel {_g(ar.get('relative_uncertainty'), 2)}){lv(ar)}"
    au = _g(p.get("amplitude_uncertainty_over_A_ref"), 2) + lv({"refinement_mode": p.get("amplitude_refinement_mode")})
    return (f"{str(p.get('index')):>2}  {_g(win[0], 4):>6}-{_g(win[1], 4):<6} {sup:<4} "
            f"{_g(p.get('amplitude_over_A_ref'), 3):>9} +- {au:<8} "
            f"{ar_t:<22} {sp_t:<18} {idt:<15} {fpt}")


def _pk_has_levels(p) -> bool:
    """Whether a packet's table rows (the full _pk_row, the compact _pk_cells) carry an L mark: a NON_ASYMPTOTIC
    ladder decided on its levels."""
    return p.get("amplitude_refinement_mode") == "LEVELS" or any(
        isinstance(d, dict) and d.get("refinement_mode") == "LEVELS"
        for d in (p.get("amplitude_ratio_to_previous"), p.get("spacing_t_peak"),
                  (p.get("observables") or {}).get("t_peak")))


def _fp_cell(p, first=False) -> str:
    """The forward-prediction cell of the compact fig9 table, as atlas QH-3 judges it (_fp_judgement; the full text is
    in the figure's notes): a decided test reads '<verdict> (<basis>): worst level + its terms' against the tolerance
    (the terms: control sensitivity + comparison-window edge term, fp_terms); any other outcome its short words."""
    short = " ".join(_fp_judgement(p, first)[0].split())
    fp = p.get("forward_prediction")
    if first or not qh_support(p)[0] or not isinstance(fp, dict) or not fp:
        return short
    u, b, why = fp_terms(fp)
    if why:
        return short
    v, bb = _tol_verdict(fp.get("max_mismatch_levels"), u, rules.LOOP_IDENTITY_MAX, b)
    st = fp.get("status")
    if v == "UNTESTED" or (st is not None and (st == "PASS") != (v == "PASS")):
        return short
    worst = max(_num(x) for x in fp["max_mismatch_levels"])
    word = "not decisive" if v == "NOT_DECISIVE" else v
    return (f"{word} ({bb}): {_g(worst, 2)} + {_g(u, 2)} {'≤' if v == 'PASS' else '>'} "
            f"{rules.LOOP_IDENTITY_MAX:g}")


def _pk_cells(p, first=False) -> list:
    """The cells of a packet in the compact fig9 table (the full line, _pk_row, is in the figure's notes): index,
    window, support as atlas QH-3 reads it, peak time and peak amplitude with their total uncertainties, amplitude
    ratio to the previous packet (relative uncertainty), spacing of the peak times, forward prediction (_fp_cell).
    Unknowns are printed as such and '-' only where a column does not apply (the first packet); ' L' marks a
    NON_ASYMPTOTIC ladder decided on its levels (its uncertainty holds the other terms only)."""
    win = p.get("window") or [None, None]
    lv = lambda d: " L" if isinstance(d, dict) and d.get("refinement_mode") == "LEVELS" else ""
    ar, sp = p.get("amplitude_ratio_to_previous") or {}, p.get("spacing_t_peak") or {}
    tp = (p.get("observables") or {}).get("t_peak") or {}
    na = "-" if first else "not recorded"
    return [str(p.get("index")), f"{_g(win[0], 4)}–{_g(win[1], 4)}", "yes" if qh_support(p)[0] else "no",
            f"{_g(tp.get('value'), 5)} ± {_g(tp.get('total'), 2)}{lv(tp)}",
            f"{_g(p.get('amplitude_over_A_ref'), 3)} ± {_g(p.get('amplitude_uncertainty_over_A_ref'), 2)}"
            + lv({"refinement_mode": p.get("amplitude_refinement_mode")}),
            na if not ar else f"{_g(ar.get('value'), 3)} (rel. {_g(ar.get('relative_uncertainty'), 2)}){lv(ar)}",
            na if not sp else f"{_g(sp.get('value'), 5)} ± {_g(sp.get('uncertainty'), 2)}{lv(sp)}",
            _fp_cell(p, first)]


def _cell_table(ax, header, rows, size=9.0, gap=11.0, line=1.55, gid="table", x0=0.0) -> float:
    """Rows of text cells in an axis without frame, columns aligned on their widest cell; each cell a Text placed in
    points from the axis' top-left corner (the table does not depend on the axis size: draw it after tight_layout).
    ``x0``: the left edge in points from the axis' left.  Returns the table's height in points."""
    ax.axis("off")
    r, k, x = ax.figure.canvas.get_renderer(), 72.0 / ax.figure.dpi, x0
    for j, col in enumerate(zip(*([header] + rows))):
        ts = [ax.annotate(c, (0.0, 1.0), xycoords="axes fraction", xytext=(x, -i * line * size),
                          textcoords="offset points", ha="left", va="top", fontsize=size, color=INK,
                          weight="bold" if i == 0 else "normal", annotation_clip=False, gid=f"{gid}:{i}:{j}")
              for i, c in enumerate(col)]
        x += max(t.get_window_extent(r).width for t in ts) * k + gap
    return (1 + len(rows)) * line * size


@_readable
def fig_qh_long(lib, sig):
    """fig9: the correction of the long QH record (QH total - BH waveform, as stored) with its packets as atlas QH-3
    reads them.  Drawn: its envelope, the construction identity, the refinement indicator, the packet markers with their
    total uncertainties and forward-prediction verdicts, the packet search interval (qhlong endpoints (c)) and the
    record's edge zone, and a compact packet table with the key to its marks.  The full table, every per-packet audit
    note, the reasons a packet is not supported and the footnotes are recorded with the figure's outcome
    (STATUS[name]["notes"], figures_status.json)."""
    name, title = "fig9_qh_long.png", "fig9 long QH record (targeted addition, not version 1)"
    lng, inputs, ph = _guarded(sig, "qh_long", "qh_long_packets.json", name, title)
    if ph is not None:
        return ph
    from eco_signatures import qhlong
    rec = lng.get("record") or {}
    st, prm, ends = rec.get("settings") or {}, rec.get("params") or {}, rec.get("endpoints") or {}
    aref, EplM = _num(lng.get("A_ref")), _num(prm.get("EplM"))
    cov = ends.get("envelope_samples_M") or []                # qhlong endpoints (b): the analysis grid
    t_hi = _num(cov[1]) if len(cov) == 2 else None
    srch = [_num(x) for x in (ends.get("packet_search_M") or [])]   # qhlong endpoints (c): the packet search interval
    srch = srch if len(srch) == 2 and None not in srch else None
    probs = [m for m, bad in (("A_ref unknown", aref is None or aref <= 0), ("E_Pl M not recorded", EplM is None),
                              ("endpoints (envelope samples) not recorded", t_hi is None)) if bad]
    recs = {}
    if not probs:
        t = qhlong.DT * np.arange(int(round(t_hi / qhlong.DT)) + 1)
        for lv in ("medium", "fine"):
            try:
                r = qhlong._load(qhlong.PROD[lv], t, expect_settings=qhlong.EXPECTED, level=lv)
            except Exception as exc:          # noqa: BLE001 - a refused raw input is a reason, never a figure
                probs.append(f"production {lv} record refused by qhlong._load ({type(exc).__name__}: {exc})")
                continue
            if (lng.get("inputs") or {}).get(r["file"]) != r["sha256"]:
                probs.append(f"{r['file']} is not a recorded input of qh_long_packets.json (sha256)")
            recs[lv] = r
    if probs:
        return _placeholder(name, title, NOT_DRAWN_REFUSED, probs, inputs)
    c = recs["fine"]["corr"]
    width = int(round(qhlong.CARRIER / qhlong.DT))
    Lc = qhlong._loop_conv(t, c, EplM, 1 << 16)
    pk, notes, amps, drawn = lng.get("packets") or [], [], [], []
    sup_ids = [p.get("index") for p in pk if qh_support(p)[0]]        # supported as atlas QH-3 reads it
    stored_ids = lng.get("supported_packets")
    if stored_ids is not None and stored_ids != sup_ids:
        notes.append(f"stored supported_packets {stored_ids}; supported as atlas QH-3 reads each packet's own record: "
                     f"{sup_ids or 'none'} (filled markers, the table's supported column and the title follow the "
                     "atlas)")
        drawn.append(notes[-1])
    reasons = [f"packet {p.get('index')} not supported: {_support_reason(p)}" for p in pk if not qh_support(p)[0]]
    if reasons:
        drawn.append("Hollow: packet(s) " + ", ".join(str(p.get("index")) for p in pk if not qh_support(p)[0])
                     + " not supported as atlas QH-3 reads the support test; their reasons are in the figure's notes "
                     "(figures_status.json).")
    if any(_pk_has_levels(p) for p in pk):      # the key to the table's L marks sits under the table (never cut)
        drawn.append("L: a NON_ASYMPTOTIC refinement ladder (LEVELS): ± holds the other terms only; decided on its "
                     "level values (its spread is descriptive).")
    drawn += [f"Forward prediction: each packet after the first predicted from the record before the valley preceding "
              f"it only, compared on every refinement level; its worst level + its terms (control sensitivity + "
              f"comparison-window edge term) against {rules.LOOP_IDENTITY_MAX:g}; judged only for supported packets. "
              "Peak time and amplitude: total uncertainties.",
              "Scope: internal consistency of the prescription's construction on this one record (E_Pl M and gamma "
              "as in the title), not an independent validation and no statement about other E_Pl M, gamma or sources; "
              "no mode spectrum is computed for QH (no validated complex-frequency continuation in this "
              "implementation)."]
    head = ["#", "window [M]", "supported", "peak time [M]", "peak / A_ref", "ratio to previous", "spacing [M]",
            "forward prediction"]
    cells = [_pk_cells(p, j == 0) for j, p in enumerate(pk)]
    if not cells:
        head, cells = ["no packet found in the search interval"], []
    foot = [ln for x in drawn for ln in textwrap.wrap(x, 150, subsequent_indent="   ", break_on_hyphens=False)]
    tb_in = ((1 + len(cells)) * 1.55 * 9.0 + 10.0 + len(foot) * 1.2 * 8.5) / 72.0 + 0.15
    fig = plt.figure(figsize=(11.5, 5.6 + 1.2 + tb_in))
    gs = GridSpec(3, 1, height_ratios=[5.6, 1.2, tb_in], figure=fig)
    ax, ax_leg, ax_tb = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])
    env = crest_envelope(c, width) / aref
    ax.semilogy(t, _pos(env), color=COL["QH"], lw=1.2,
                label="residual QH - BH (the stored correction), fine level: crest envelope")
    ax.semilogy(t, _pos(crest_envelope(Lc, width) / aref), color=INK, lw=0.8, ls="--",
                label="L * record: construction identity (whole record; not a prediction)")
    ax.semilogy(t, _pos(np.abs(recs["medium"]["corr"] - c) / aref), color=MUTED, lw=0.5,
                label="|medium - fine| (refinement indicator)")
    nf = _num(lng.get("noncausal_floor_over_A_ref"))
    if nf is not None:
        ax.axhline(nf, color=MUTED, lw=0.8, ls=":", label="pre-onset non-causal floor of the construction")
    t_on = _num(lng.get("T_onset"))
    if t_on is not None:
        ax.axvline(t_on, color=INK, lw=0.7, ls="--")
    t_end = _num(st.get("t_end"))
    if srch is not None:
        ax.axvline(srch[1], color=WARN, lw=1.0, ls="-", label=f"end of the packet search ({_g(srch[1], 4)} M)")
        if t_end is not None and t_end > srch[1]:
            ax.axvspan(srch[1], t_end, color=WARN, alpha=0.12, lw=0,
                       label=f"record edge zone ({_g(t_end - srch[1], 3)} M): not searched")
    qref = next((e for e in (lib.by_model("QH") if lib is not None else []) if e.params.get("EplM") == EplM), None)
    if qref is not None:
        ax.axvline(float(qref.t[-1]), color=MUTED, lw=0.8)
        ax.text(float(qref.t[-1]) - 4, 0.03, "E0 record ends", fontsize=9, color=MUTED, rotation=90, ha="right",
                va="bottom", transform=blended_transform_factory(ax.transData, ax.transAxes))
    lvd = []                     # support tests made on the levels of a NON_ASYMPTOTIC local ladder that change with them
    any_lv = any_local = False
    for j, p in enumerate(pk):
        k, sup = p.get("index"), qh_support(p)[0]
        if p.get("local_support_state") == "LEVEL_DEPENDENT":
            lvd.append(f"packet {k}: local support LEVEL_DEPENDENT")
        win = [_num(x) for x in (p.get("window") or [])]
        if len(win) == 2 and None not in win:
            ax.axvspan(*win, color=GRID, alpha=0.35 if j % 2 == 0 else 0.15, lw=0)
        tobs = (p.get("observables") or {}).get("t_peak") or {}
        tp, a = _num(tobs.get("value")), _num(p.get("amplitude_over_A_ref"))
        if tp is None or a is None or a <= 0:
            notes.append(f"packet {k}: peak time or amplitude unknown (not drawn)")
            continue
        amps.append(a)
        ax.plot(tp, a, "D", color=COL["QH"], mec=INK, fillstyle="full" if sup else "none", ms=8, ls="none",
                gid=f"packet{k}:{'supported' if sup else 'unsupported'}")
        # a NON_ASYMPTOTIC ladder (refinement_mode LEVELS, qhlong._totals): the stored total holds the other terms only
        # and is drawn dash-dot; the level values are drawn beside it (the level spread is descriptive, never a bar)
        a_lv = p.get("amplitude_refinement_mode") == "LEVELS"
        if _vbar(ax, tp, a, p.get("amplitude_uncertainty_over_A_ref"), "-." if a_lv else "-", color=INK,
                 gid=f"packet{k}:yerr", notes=notes, tag=f"packet {k} amplitude") is None:
            notes.append(f"packet {k}: amplitude uncertainty unknown (no bar)")
        if a_lv:
            any_lv = True
            alv = [_num(v) for v in (p.get("amplitude_levels_over_A_ref") or [])]
            alv = [v for v in alv if v is not None and v > 0]
            if alv:
                ax.plot([tp] * len(alv), alv, "_", color=COL["QH"], ms=7, ls="none", gid=f"packet{k}:amp_levels")
            notes.append(f"packet {k}: amplitude ladder NON_ASYMPTOTIC: dash-dot bar = the other terms only (the level "
                         "spread is descriptive), levels " + ("/".join(_g(v, 3) for v in alv) if alv else "not recorded"))
        ut = _num(tobs.get("total"))
        t_lv = tobs.get("refinement_mode") == "LEVELS"
        if ut is not None:
            ax.hlines(a, tp - ut, tp + ut, colors=INK, lw=1.0, linestyles="-." if t_lv else "-", gid=f"packet{k}:xerr")
        else:
            notes.append(f"packet {k}: peak-time uncertainty unknown (no bar)")
        if t_lv:
            any_lv = True
            tlv = [_num(v) for v in ((tobs.get("refinement") or {}).get("levels") or [])]
            tlv = [v for v in tlv if v is not None]
            if tlv:
                ax.plot(tlv, [a] * len(tlv), "|", color=COL["QH"], ms=7, ls="none", gid=f"packet{k}:t_levels")
            notes.append(f"packet {k}: peak-time ladder NON_ASYMPTOTIC: dash-dot bar = the other terms only, levels "
                         + ("/".join(_g(v, 6) for v in tlv) if tlv else "not recorded") + " M")
        lt = _num(p.get("local_total_over_A_ref"))
        if lt is not None and lt > 0:
            any_local = True
            ax.plot(tp, lt, "_", color=INK, ms=10, ls="none", gid=f"packet{k}:local")
        if p.get("local_refinement_mode") == "LEVELS":
            sl = [_num(v) for v in (p.get("peak_over_local_uncertainty_levels") or [])]
            notes.append(f"packet {k}: local refinement NON_ASYMPTOTIC: the local total holds the other local terms only; "
                         "peak / local uncertainty on each level "
                         + ("/".join(_g(v, 3) for v in sl) if sl else "not recorded")
                         + f" against {rules.K_FLOOR:g} (local support {p.get('local_support_state') or 'not recorded'}"
                         + (": changes with resolution, not decisive" if p.get("local_support_state") == "LEVEL_DEPENDENT"
                            else "") + ")")
        ax.annotate(f"{k}\nFP {_fp_judgement(p, j == 0)[0]}", (tp, a), xytext=(0, 11), textcoords="offset points",
                    ha="center", fontsize=9, gid=f"packet{k}:fp",
                    bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})
    ax.set_xlim((t_on or 190.0) - 10, t_end or float(t[-1]))
    lows = [v for v in [nf] + amps if v is not None and v > 0]
    ax.set_ylim(10 ** (math.floor(math.log10(min(lows))) - 2) if lows else 1e-14, 30 * float(np.nanmax(_pos(env))))
    ax.set_xlabel("t [M]")
    ax.set_ylabel("envelope / A_ref")
    ax.set_title(f"Long QH record (targeted addition, not version 1): E_Pl M = {_g(EplM)}, gamma = "
                 f"{_g(prm.get('gamma'))}, record to {_g(t_end, 5)} M\nplane-wave Jost start x_R = "
                 f"{_g(st.get('scattering_x_right'), 5)} M; packets searched "
                 + (f"{_g(srch[0], 4)}-{_g(srch[1], 4)} M" if srch else "(interval not recorded)")
                 + f": {len(pk)} packet(s) found, supported {sup_ids if sup_ids else 'none'}")
    hs = [Line2D([], [], marker="D", color=COL["QH"], mec=INK, ms=8, ls="none",
                 label="packet supported (QH-3 support test); FP: forward-prediction verdict")]
    if reasons:
        hs.append(Line2D([], [], marker="D", color=COL["QH"], mec=INK, fillstyle="none", ms=8, ls="none",
                         label="packet not supported"))
    hs.append(Line2D([], [], color=INK, lw=1.0, label="bars: total uncertainty (amplitude, peak time)"))
    if any_lv:
        hs.append(Line2D([], [], color=INK, lw=1.0, ls="-.", label="dash-dot bar: other terms only, "
                                                                   "NON_ASYMPTOTIC ladder (levels: ticks)"))
    if any_local:
        hs.append(Line2D([], [], marker="_", color=INK, ms=10, ls="none",
                         label="local total uncertainty at the peak"))
    h0, l0 = ax.get_legend_handles_labels()
    ax_leg.axis("off")
    ax_leg.legend(h0 + hs, l0 + [h.get_label() for h in hs], fontsize=9, loc="upper left", ncol=2,
                  handlelength=2.2, columnspacing=1.5)
    n_leg = (len(h0) + len(hs) + 1) // 2                     # legend rows: the legend's slot fits them
    leg_in = (n_leg * 1.75 * 9.0 + 6.0) / 72.0
    fig.set_size_inches(11.5, 5.6 + leg_in + tb_in)
    gs.set_height_ratios([5.6, leg_in, tb_in])
    ax_tb.axis("off")
    fig.tight_layout()
    rows = ([f"{'#':>2}  {'window [M]':<13} {'sup':<4} {'peak/A_ref':>9}    {'+- unc':<8} {'ratio to previous':<22} "
             f"{'spacing [M]':<18} {'identity*':<15} forward prediction**"] + [_pk_row(p, j == 0) for j, p in enumerate(pk)]
            if pk else ["no packet found after the onset"])
    if any(_pk_has_levels(p) for p in pk):
        rows.append("L: a NON_ASYMPTOTIC refinement ladder (LEVELS): +- holds the other terms only; decided on its level "
                    "values (its spread is descriptive).")
    full = ["* construction identity: L applied to the whole record (c - L*c = c_1 by construction; uses the packet "
            "itself; not a prediction); max|c - L*c| / max|c| in the window, worst level (every level when one is "
            "unknown).",
            f"** forward prediction from the record before the preceding valley only: max|c - prediction| / max|c| "
            f"<= {rules.LOOP_IDENTITY_MAX:g} on every level, decided as atlas QH-3 decides it from the levels, the "
            "mismatch's control sensitivity (construction controls, start variants, independent solver, interpolation) "
            "and its comparison-window edge term (the window's edges moved by "
            f"+-{rules.QH_FP_EDGE_SHIFT_CARRIER:g} carrier period): PASS when every level plus both terms is within the "
            "tolerance, FAIL only when every level exceeds it by more than both, otherwise not decisive; a record "
            f"without the sensitivity passes at best on a {REFINEMENT_ONLY} basis, and an unknown edge term decides "
            "nothing; a stored status that disagrees with its own levels is not judged; judged only for supported "
            "packets after the first; its peak-time shift and amplitude ratio are descriptive.",
            "Internal consistency of the prescription's construction on one record, not an independent validation; "
            "one parameter point (no statement about other E_Pl M, gamma or sources).  No mode spectrum is computed for "
            "QH: this implementation has no validated complex-frequency continuation of its reflectivity."]
    h = _cell_table(ax_tb, head, cells, x0=-40.0)   # after tight_layout: its texts stay inside the saved bbox
    ax_tb.annotate("\n".join(foot), (0.0, 1.0), xycoords="axes fraction", xytext=(-40.0, -(h + 6.0)),
                   textcoords="offset points", ha="left", va="top", fontsize=8.5, color=INK, annotation_clip=False)
    return _save(fig, name, DRAWN, [], inputs, lvd, notes=notes + reasons + ["packet table:"] + rows + full)


# ------------------------------------------------------------------------------------------------ all
FIGURES = (("fig1_residuals.png", fig_residuals), ("fig2_modes_complex_plane.png", fig_modes),
           ("fig3_cavity.png", fig_cavity), ("fig4_late_spectra.png", fig_spectra), ("fig5_qh.png", fig_qh),
           ("fig6_bs.png", fig_bs), ("fig7_trends.png", fig_trends), ("fig8_controls.png", fig_controls),
           ("fig9_qh_long.png", fig_qh_long))


def drawn_by() -> dict:
    """The identity of the code that draws the figures (re-audit F4): package version, rules, the analysis code
    (paths.code_sha256) and the sha256 of the LF-normalized sources of figures.py and atlas.py (whose clause logic
    the figures read; line-ending independent, paths.source_sha256), which the analysis code hash leaves out."""
    from pathlib import Path as _P
    from eco_signatures import RULES_VERSION, __version__, paths
    here = _P(__file__).resolve().parent
    return {"version": __version__, "rules_version": RULES_VERSION, "code_sha256": paths.code_sha256(),
            "figures_py_sha256_lf": paths.source_sha256(here / "figures.py"),
            "atlas_py_sha256_lf": paths.source_sha256(here / "atlas.py")}


def make_all(lib, sig=None):
    """Draw every figure (``sig`` default: results/signatures.json).  A figure that cannot be drawn is replaced by a
    placeholder with the reason; the outcome of each is written to figures/figures_status.json.  A figure function
    that raised is re-raised afterwards (RuntimeError naming every one), after the others were drawn."""
    STATUS.clear()
    if sig is None:
        sig = json.loads((RESULTS / "signatures.json").read_text(encoding="utf8"))
    out, failed = [], []
    for name, f in FIGURES:
        try:
            out.append(f(lib, sig))
        except Exception as exc:          # noqa: BLE001 - recorded, drawn as a placeholder, re-raised below
            plt.close("all")
            failed.append((f"{name} ({f.__name__})", exc))
            out.append(_placeholder(name, f"{name} ({f.__name__})", NOT_DRAWN_ERROR, [f"{type(exc).__name__}: {exc}"]))
    p = assert_writable(ATLAS / "figures" / "figures_status.json")
    p.parent.mkdir(parents=True, exist_ok=True)
    doc = {"note": "outcome of each atlas figure (figures.py): DRAWN; DRAWN_FROM_STALE_SIGNATURES (stamped STALE "
                   "INPUT); NOT_DRAWN_* (a placeholder with the reasons replaces the figure).  level_dependent lists "
                   "the drawn comparisons that were decided on the refinement levels of a NON_ASYMPTOTIC ladder and "
                   "change with resolution (not decisive; each is noted on its figure, with its own marker on fig2 and "
                   "fig8; on fig9 a long-QH packet support test, drawn as not supported)",
           "signatures_sha256": _sig_sha(sig), **drawn_by(), "figures": {k: STATUS[k] for k in sorted(STATUS)}}
    p.write_text(json.dumps(doc, indent=1, allow_nan=False) + "\n", encoding="utf8")
    if failed:
        raise RuntimeError("figures not drawn: " + "; ".join(f"{n}: {type(e).__name__}: {e}" for n, e in failed)) \
            from failed[0][1]
    return [q for q in out if q is not None]
