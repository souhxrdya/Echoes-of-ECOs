"""Compares the numbers in the text of report 3 with the stored results of the seven studies.  python check_numbers.py

Every check forms a piece of text from the stored results, or tests a stated bound against them, and looks for that piece in the report.
Not covered: statements that rest on a proof, numbers quoted from other papers, and the outcomes of tests that were not stored."""
import collections
import html
import json
import math
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
A, B, C, D, E, F, G = "boundary-tests radiative-response close-encounter interior-response hidden-structure conversion-rate horizon-tests".split()


def load(study, name):
    return json.loads((HERE.parents[1]/study/"results"/f"{name}.json").read_text(encoding="utf-8"))


def plain(s):
    """Text without mark-up; cells of a table are separated by |."""
    s = re.sub(r"</t[dh]>\s*<t[dh]>", " | ", s)
    s = html.unescape(re.sub(r"<[^>]+>", "", s))
    for a, b in ((r"\cdot", "·"), (r"\Lambda", "Λ"), ("\\omega ", "ω"), (r"\omega", "ω"), (r"\varepsilon", "ε"), (r"\Xi", "Ξ"), ("\u2011", "-"), ("$", "")):
        s = s.replace(a, b)
    return re.sub(r"\s+", " ", re.sub(r"\\[,!]|[{}]", "", s))


TEXT = plain((HERE/"report.html").read_text(encoding="utf-8"))
wrong, count = [], 0


def says(text, holds=True):
    """The report contains this text, and the stored results support it."""
    global count
    count += 1
    if text not in TEXT:
        wrong.append(f"not in the report: {text}")
    elif not holds:
        wrong.append(f"not supported: {text}")


def bound(stated, value):
    """A stated bound is true and not much wider than necessary."""
    return value <= stated <= 1.45*value


def sig(x, n):
    """x with n significant digits, trailing zeros kept."""
    return f"{x:.{max(n - 1 - math.floor(math.log10(abs(float(f'{x:.{n - 1}e}')))), 0)}f}"


def ten(x, n=2):
    """7.2·10^-5"""
    m, e = f"{x:.{n - 1}e}".split("e")
    return f"{m}·10^{int(e)}"


# ---- 2.1 the two moments
d = load(A, "c_moments")
rows, held = list(d.values()), [r for r in d.values() if r["withheld"]]
objects = {k.split("|")[0] for k in d}
says(f"For {len(objects)} gravastars, wormholes and walls", len(rows) == 2*len(objects))
says("to 7.2·10^-5N", bound(7.2e-5, max(abs(r["M0_difference"]) for r in rows)))
says("to 0.02N", bound(.02, max(abs(r["M1_difference"]) for r in rows)))
says("four walls that absorb", len({r["slope"] for r in rows}) == 5)
says("12.8 for everything that absorbs nothing", sum(abs(r["slope"] - 12.8) < 1e-9 for r in rows) == 24)
first = collections.Counter(r["M0_verdict_first_rule"] for r in held)
second = load(B, "audit")
near = [min((r[m] for m in ("moments", "transform at small s")), key=lambda x: x["B uncertainty"]) for r in second.values()]
says("confirms both statements for three objects within 0.005N and 0.2N", len(near) == 3 and all(x[f"{q} uncertainty"] <= s and abs(x[q] - r[q]) <= x[f"{q} uncertainty"] for x, r in zip(near, second.values()) for q, s in (("B", .005), ("alpha", .2))))
says("All ten first moments agree", len(held) == 10 and all(r["M1_verdict_first_rule"] == "agreement" for r in held))
says("three agree and seven stayed undecided", (first["agreement"], sum(first.values())) == (3, 10))
says("all 32 cases agree", len(rows) == 32 and all(r[f"{m}_verdict"] == "agreement" for r in rows for m in ("M0", "M1")))
q = load(A, "c_stored")
says(f"gave {q[0]['observed_M0']:.3f} instead of {q[0]['B']:.3f}", q[0]["average"] == "pilot taper" and q[0]["r0"] == 2.0005)
says(f"({q[0]['predicted_M0']:.4f})")
says(f"gives {q[1]['observed_M0']:.5f} from the same record", q[1]["average"] == "two endpoints")
long = load(A, "c_long")["2.0005"]
says("settles at B to 5·10^-5N from an end at 640M on", all(abs(y - long["B"]) <= 5e-5 for x, y in zip(long["end"], long["observed_dx0.05"][0]) if x >= 640) and abs(long["needed_end"] - 640) < 10)
s = load(A, "c_stars").values()
says("to 2 parts in a million", bound(2e-6, max(abs(r["M0"]/r["B"] - 1) for r in s)))
says("came out as {:.3f} and {:.3f}; with the tail that the record cuts off, calculated afterwards, {:.3f} and {:.3f} are expected".format(*[r["M1"] for r in s], *[r["predicted_M1"] for r in s]))

k = next(r["static k"] for r in load(G, "inspiral_library")["surfaces"] if r["object"] == "wormhole, r0 = 2.05")
says(f"(At 2.05M this formula already gives -{abs(16/5/(25 + 12*math.log(.025))):.3f} instead of -{abs(k):.3f}.)")

# ---- 2.2 the gravastar tuned to the hole
p, demo, sg = load(A, "a_pair"), load(A, "a_demo"), load(A, "a_signals")
says(f"compactness {p['C']:.9f} and mass ratio {p['eta']:.9f}")
says("to 6·10^-16", bound(6e-16, p["mismatch_common"]))
z = {k: complex(*p["poles"][k]["common_units"][1]) for k in ("BH", "GS")}
says(f"differ by {100*abs(z['GS']/z['BH'] - 1):.1f} %")
points = sorted((a["coincidence"]["C"], a["coincidence"]["eta"]) for v in load(A, "a_locus").values() for a in v["against"] if a.get("coincidence"))
says("Isolated points: " + ", ".join(f"({c:.5f}, {m:.4f})" for c, m in points), len(points) == 3)
m = load(A, "a_matrix")["pairs"]
hole, star = m["BH:E0|GS:E0"], m["GS:E0|BH:E0"]
says(f"the squared error relative to the signal is {100*hole['E_ring']:.3f} % in the ringdown and {100*hole['E_early']:.1f} % before it. In the other direction it is {100*star['E_ring']:.3f} % and {100*star['E_early']:.0f} %")
says(f"without any fit: {100*hole['E_no_fit']:.0f} and {100*star['E_no_fit']:.0f} %")
says(f"ring {float(np.ravel(demo['locked']['k'])[0]):.1f} times louder")
pulses = ("E0", "bump", "closer", "narrow", "packet", "wide")
pairs = [m[f"{a}:{x}|{a}:{y}"]["E_early"] >= m[f"{a}:{x}|{b}:{x}"]["E_early"] for a, b in (("BH", "GS"), ("GS", "BH")) for x in pulses for y in pulses if x != y]
says(f"In {sum(pairs)} of {len(pairs)} comparisons")
off = demo["direct_evolution_error"]["all"]
says(f"returns the gravastar’s signal with a squared error of 0.15 %, about {100*math.sqrt(off):.0f} % in amplitude", bound(.0015, off))
says(f"a longer pulse with {demo['energy']:.1f} times the energy")
says(f"built from {len(demo['delays'])} delayed copies")
says(f"{load(A, 'a_exact')['GS by BH']['energy']:.0f} times as much for a perfect copy")
im = load(A, "a_imitation")["0.403730968"]
says(f"only twice as much for an error of {100*im['results']['GS by BH']['symmetric']['24'][im['budgets'].index(2)]:.1f} % with a pulse of 24M")
sums = load(A, "a_overtones")
says(f"from its peak on to {100*sums['GS from peak+0']['BH n=0,1,2']:.2f} %, almost as well as the hole’s own ({100*sums['BH from peak+0']['BH n=0,1,2']:.2f} %)")
r, f = sg["residue prediction b"][0], demo["locked"]
fit = sg["pilot windows b"][0]
says(f"Predicted gain {r['k']:.3f} and delay {r['d']:.2f}M; fitted {fit['k']:.3f} and {fit['d']:.2f}M")
ob = load(A, "a_checks")["observer"]
says("early error 42 to 44 %", all(.42 <= x <= .44 for x in (ob["75.0"]["E_early"], hole["E_early"], ob["140.0"]["E_early"])))

# ---- 2.3 the designed pulse
b, j, h = load(A, "b_filters")["2.005"], load(A, "b_jitter"), load(A, "b_histories")
says(f"three copies over {b['shortest_span_on_grid']:.1f}M", len(b["delays"]) == 3)
evolved = load(A, "b_evolution")
modes = [evolved[k]["difference_over_unfiltered"] for k in ("E0 designed", "E0 equal", "E0 single", "near designed", "near equal", "near single")]
says("Its three slowest modes agree with the residues to 0.5 % of the uncancelled amplitude", bound(.005, max(max(m[:3]) for m in modes)))
says("the fourth, strongly damped, only to 26 %", bound(.26, max(m[3] for m in modes)))
says(f"falls from {100*evolved['E0 single']['single_mode_error_late']:.1f} % for a single pulse to {100*evolved['E0 designed']['single_mode_error_late']:.4f} %")
says(f"falls from {100*j['single']['E_late']:.0f} to {100*j['designed']['E_late']:.3f} %")
says("raise the misfit to {:.3f}, {:.2f} and {:.2f} % (medians). The worst of 40 trials at 1 % gives {:.0f} %".format(*(100*j[f"jitter {x}%"]["median"] for x in ("0.1", "0.3", "1")), 100*j["jitter 1%"]["largest"]))
moved = load(A, "b_withheld")
says(f"leave {100*moved['E0 transferred']['one_mode_error_measured']:.1f} % of the late signal in unwanted modes, and {100*moved['near transferred']['one_mode_error_measured']:.0f} % if the base pulse is more compact")
left = j["designed"]["late_norm2"]/j["single"]["late_norm2"]
says(f"Only {100*left:.0f} % of the late power is left")
says("removes about 90 % of the late power", abs(1 - left - .9) < .02)
w = load(A, "b_whole")
says(f"rises from {100*w['single']['whole']['E']:.1f} to {100*w['designed']['whole']['E']:.1f} %")
one, all3 = w["single"]["late"], w["designed"]["late"]
says(f"norm \\int\\Psi^2dt {one['signal_norm2']:.4f} and {all3['signal_norm2']:.4f}M, difference {one['difference_norm2']:.4f} and {ten(all3['difference_norm2'])}M", abs(all3["signal_norm2"]/one["signal_norm2"] - left) < .002)
says(f"falls from {w['single']['whole']['difference_norm2']:.3f} to {w['designed']['whole']['difference_norm2']:.3f}M")
says("Among thirteen source histories", len(h) == 14)
says(f"the second slow mode ({2*math.pi/b['slow_poles'][1][0]:.1f}M). It leaves {100*h['constant for one period of slow mode 2 (20.3 M)']['one_mode_error']:.2f} % in unwanted modes")
t, e = (np.array(h["steady source"][k]) for k in ("duration", "one_mode_error"))
near = t[(e < .05) & (abs(t - 20.33) < 1)]
says("right to about 2 % to stay below 5 %", .015 < (near.max() - near.min())/2/20.33 < .025)

# ---- 3 the distant observer
found = {}
for name in ("withheld", "withheld_more", "withheld_second", "withheld_third", "withheld_transform", "withheld_more_transform"):
    for part, table in load(B, name).items():
        for case, rows in table.items():
            for key, r in rows.items():
                if "verdict" in r:
                    found.setdefault((", ".join(part.split(", ")[:2]), case, key), []).append(("transform" in name + part, r["verdict"], r["measured"], r["predicted"]))
kinds = collections.Counter()
for v in found.values():
    own = [x[1] for x in v if not x[0]]
    kinds[0 if own[0] == "agreement" else 1 if "agreement" in own else 2 if any(x[1] == "agreement" for x in v) else 3] += 1
says(f"{len(found)} moments of pulses")
says(f"{kinds[0]} agree by the procedure fixed beforehand, {kinds[1]} more with shorter time steps, {kinds[2]} only with a second way of reading the records that was added later. {kinds[3]} never became precise enough. None disagrees by the fixed procedure, one by the second.",
     [sum(x[1] == "disagreement" and x[0] == late for v in found.values() for x in v) for late in (False, True)] == [0, 1])


moments = [v for k, v in load(B, "withheld")["object minus hole, l=2"].items() if k in ("GS 0.4273 | in", "GS 0.4273 | out", "GS 0.4273 | kick")]
says("confirm the second moment to 5·10^-5 and the third to 10^-3", bound(5e-5, max(abs(r["q0"]["measured"]/r["q0"]["predicted"] - 1) for r in moments)) and bound(1e-3, max(abs(r["q1"]["measured"]/r["q1"]["predicted"] - 1) for r in moments)))
second = [v for k, v in load(B, "withheld_second")["object minus hole, l=2, transform at small s"].items() if k in ("WH 2.337 | in", "WH 2.337 | out", "WH 2.337 | kick")]
says("it is 2·10^-4 and 7·10^-3", max(abs(r["q0"]["measured"]/r["q0"]["predicted"] - 1) for r in second) < 2e-4 and bound(7e-3, max(abs(r["q1"]["measured"]/r["q1"]["predicted"] - 1) for r in second)))
near = [100*(r["ratio"] - 1) for v in load(B, "extraction").values() for r in v if r["r"] == 100]
says(f"At a distance of 100M the second moment is still {min(near):.0f} to {max(near):.0f} % too large", len(near) == 4)
g = {r["r"]: abs(r["share"]) for r in load(B, "checks")["source_distance"]["GS 0.4273"]}
says(f"changes by {100*g['2.5']:.0f} % if the pulse starts at 2.5M, by {100*g['4']:.1f} % at 4M and by {100*g['10']:.4f} % at 10M")
share = [r["share below omega"]["0.05"] for r in load(B, "budget").values()]
says("hold between 1.3·10^-14 and 1.2·10^-6 of the power", 1.3e-14 <= min(share) < 1.4e-14 and 1.1e-6 < max(share) <= 1.2e-6)

# ---- 4 close encounters
scan, held, both = load(C, "sphere_scan"), load(C, "sphere_withheld"), load(C, "sphere_same")
same = both["B=-60"]
law, two = {"GS": [o["difference"] for o in same["objects"]], "STAR": []}, [o["difference with two numbers"] for o in same["objects"]]
for k, r in {**scan, **{f"{k} new": r for k, r in held["cases"].items()}}.items():
    slow = [c for o, c in r["orbits"].items() if o.endswith("|0")]
    if r["delta"] is not None and r["B"] < 0 and r["r_B"] >= 2.05 and max(c["estimated difference"] for c in slow) <= .05:
        law[k.split()[2]] += [c["difference"] for c in slow]
        two += [c["difference with two numbers"] for c in slow]
says(f"The largest difference is {100*max(law['GS']):.1f} % for the gravastars to which the law applies and {100*max(law['STAR']):.1f} % for uniform stars, in axial waves only", {k.split()[1] for k in (*scan, *held["cases"]) if "STAR" in k} == {"axial"})
says("brings the difference down to at most 0.8 %", bound(.008, max(two)))
says("differ by about 1 % of the change", .004 < np.median(law["GS"]) < .015)
told = [(c["periastron"], c["verdict"]) for r in held["cases"].values() for c in r["orbits"].values()]
close, far = ([v for x, v in told if v != "no prediction" and (x < 10) == near] for near in (True, False))
ends = [f"{f(x for x, v in told if v != 'no prediction' and (x < 10) == near):g}" for near in (False, True) for f in (min, max)]
says(f"Of {len(close + far)} predictions {held['tally']['within']} hold, among them {close.count('within')} of the {len(close)} for close encounters", held["tally"]["outside"] == 2)
says(f"All {len(far)} predictions for distant encounters hold (closest approach {ends[0]} to {ends[1]}M), and {close.count('within')} of the {len(close)} for close ones ({ends[2]} to {ends[3]}M)", set(far) == {"within"})
says(f"Another {len(told) - len(close + far)} cases had been declared outside")
says(f"Close encounters {close.count('within')} of {len(close)}, distant ones {far.count('within')} of {len(far)}")
polar = [(float(k.split()[4]), r, [c for c in r["orbits"].values() if c["periastron"] < 10]) for src in (scan, held["cases"]) for k, r in src.items() if "polar GS" in k]
soft = [(v, r, c) for v, r, c in polar if v < 1]
soft += [(o["v^2"], {"B": -30}, [o]) for o in both["B=-30"]["objects"] if o["v^2"] < 1]
says("none of the nine gravastars tested with slower sound followed the law in a close encounter", len(soft) == 9 and all((r["B"] > 0 or x["estimated difference"] > .05) and x["difference"] > .12 for v, r, c in soft for x in c))
says("None of the nine tested with v^2<1 follows the law", all(v >= 1 for v, r, c in polar if r["B"] < 0 and r["r_B"] >= 2.05 and max(x["estimated difference"] for x in c) <= .05))
says("have v^2=" + ", ".join(f"{o['v^2']:.2f}" for o in same["objects"][:2]) + f" and {same['objects'][2]['v^2']:.2f}", len(same["objects"]) == 3)
fast = [v for v, r, c in polar if any("verdict" in x and x["verdict"] != "no prediction" for x in c)]
says(f"those of the predictions for close encounters {min(fast):g} to {max(fast):g}")
x = [c["difference"] for v, r, cs in polar if v == .9 for c in cs]
says(f"At M/R=0.30 and v^2=0.9 object and mirror differ by {100*min(x):.0f} to {100*max(x):.0f} %", len(x) == 4)
bad, good = ([(x["estimated difference"], x["difference"]) for x in scan[f"l=2 polar GS 0.4 {v}"]["orbits"].values() if x["periastron"] < 10] for v in ("1.2", "2"))
says("at M/R=0.40 the law fails for v^2=1.2 and holds for 2", min(e for e, _ in bad) > .05 and min(d for _, d in bad) > .2 and max(max(z) for z in good) < .05)
says(f"For {len({tuple(k.split()[1:]) for k, r in held['cases'].items()})} new objects")
far = [c["difference"] for r in {**scan, **held["cases"]}.values() if r["B"] > 0 for o, c in r["orbits"].items() if float(o.split("|")[0]) >= 20 and o.endswith("|0")]
near = [c["difference"] for r in {**scan, **held["cases"]}.values() if r["B"] > 0 for o, c in r["orbits"].items() if float(o.split("|")[0]) < 10]
says("fails for objects that yield (B>0) unless the body stays further out than about 20M", len(far) == 9 and max(far) < .07 and min(near) > .12)
miss = sorted((c["difference"], c["predicted difference"][1], o) for r in held["cases"].values() for o, c in r["orbits"].items() if c["verdict"] == "outside")
says(f"differ by {100*miss[0][0]:.1f} and {100*miss[1][0]:.1f} % instead of at most {100*miss[0][1]:.1f} and {100*miss[1][1]:.1f} %", all(m[2] == "5|0.5" for m in miss))
enc = load(C, "encounters")["encounters"]
for row, name in (("gravastar, M/R=0.30", "gravastar 0.30"), ("gravastar, M/R=0.4273, shell set vibrating", "gravastar 0.4273"), ("reflecting sphere at 2.5M", "sphere r=2.5"), ("surface at the horizon that returns half the amplitude", "surface +1/2")):
    says(row + " | " + " | ".join(sig(100*enc[f"{r}|0"]["objects"][name]["energy"]["R/Psi"], 2) for r in ("4.2", "5", "6", "8", "12")))
left = [o["energy"]["R left"] for r in enc.values() for o in r["objects"].values() if o["energy"]["R/Psi"] > .01]
says("30 to 100 % of it remain", .30 <= min(left) < .32 and .99 < max(left) <= 1)
v = collections.Counter(x for name in ("withheld_axial", "withheld_polar") for k, r in load(C, name).items() for z in r["numbers"].values()
                        for x in (z["verdict"][:1] if k.endswith("|0") else z["verdict"]))      # for m = 0 the imaginary parts vanish by symmetry
says(f"{sum(v.values())} moments of encounters | {v['agreement']} agree, {v['inconclusive']} undecided, {v['disagreement']} disagree")

# ---- 5 the inside of stars
nuclear = {"SLy", "APR4", "H4", "MS1", "ALF2", "ENG", "MPA1"}
damp = collections.defaultdict(float)
for r in load(D, "reference"):
    if r["matter"] in nuclear:
        damp[r["c"]] = max(damp[r["c"]], abs(r["damping"] - 1))
says("fix it to 0.5 % up to M/R=0.25 and to 1 % at 0.30", bound(.005, max(x for c, x in damp.items() if c <= .25)) and bound(.01, damp[.3]))
says("two of five damping rates fell outside", [r["ratio"][0] >= 1 >= r["ratio"][1] for r in load(D, "withheld_check")].count(False) == 2)
ok = [r["within"] for r in load(D, "withheld_check_2")]
says("Damping rates 10 of 10. Waves 1 of 5. Frequency from the static response alone 3 of 5.", (sum(r["damping"] + r["damping, l = 3"] for r in ok), sum(r["waves"] for r in ok), sum(r["frequency from B alone"] for r in ok), len(ok)) == (10, 1, 3, 5))
tw = load(D, "twins")
says("15 to 33 % smaller", .15 < min(1 - r["twin_R"]/r["R"] for r in tw) < .16 and .32 < max(1 - r["twin_R"]/r["R"] for r in tw) < .33)
err = [x for r in tw if r["matter"] in nuclear for x in r["error"]]
says("by 0.8 to 4.3 % of the change", .008 <= min(err) < .009 and .042 < max(err) <= .043)
top = load(D, "order")["lowest"][0]
says(f"its B exceeds {math.floor(100*top)/100:.2f}")
soft = [r["over_uniform"] for r in load(D, "radii")["same_response"] if r["radii"][1] > .998*r["radii"][0]]
says("at least 27 % above", 1.27 <= min(soft) < 1.28)
bench = load(D, "benchmark")
says(f"damping of {len(bench)} published stars agree to 5·10^-5 or better", max(abs(x) for r in bench for x in r["relative"]) <= 5e-5)

# ---- 6 equal static tides
stars = collections.defaultdict(list)
for r in load(E, "scale"):
    stars[r["pair"]].append(r)
for row, k in (("1: simple model matter", "polytrope"), ("2: nuclear crust and envelope", "crust"), ("3: the same; the matter carries two solar masses", "heavy")):
    a, b = stars[k]
    lines = [x for x, y in zip(b["hertz"], b["share"]) if y > .02]
    says(f"{row} | {sig(a['Lambda'][0], 5)} | {sig(a['Lambda'][1], 5 if k == 'crust' else 5 + (k == 'heavy'))} | {sig(a['Lambda'][2], 5 if k == 'crust' else 6)} | {a['hertz'][0]:.1f} | {lines[0]:.1f} and {lines[1]:.1f}")
says("to 3 parts in 10^8 or better", bound(3e-8, max(abs(y/x - 1) for a, b in stars.values() for x, y in zip(a["Lambda"], b["Lambda"]))))
fast = []
later, during = [], []
for r in load(E, "passage"):
    q = r["stars"]["rapid"]
    fast.append(abs(q["lines"][int(np.argmax(q["shares"]))][0]/r["stars"]["smooth"]["lines"][0][0] - 1))
    later += [x["slow"]["of_whole_until"]["3000"] for x in r["rows"]]
    during += [x["slow"]["of_whole_until"]["0"] for x in r["rows"]]
says("within 0.16 % of that of its partner", bound(.0016, max(fast)))
says("differ by less than 10^-3 of the wave", max(during) < 1e-3)
says(f"reaches up to {max(later):.2f} of the wave")
layer = {r["soft"]: r for r in load(E, "laws_layer") if r["frozen"] and isinstance(r["soft"], str)}
says("the smooth stars of pairs 2 and 3 ring with two lines if the matter in their steep layer keeps its composition", all(min(layer[k]["share"]) > .1 and len(layer[k]["share"]) == 2 and abs(layer[k]["c"] - stars[k][0]["c"]) < 1e-9 for k in ("crust", "heavy")))
pairs = load(E, "inspiral")["pairs"]
says("followed to a distance of 2.5 radii, replacing both by their partners changes the phase due to the tides by less than 1 %", len(pairs) == 3 and all(p["phase_up_to"][1] == 2.5 and abs(p["phase_off_slow"][1]/p["phase"][1]) < .01 for p in pairs))
core = [[max(abs(x - 1) for x in b) for b in next(c for c in r["cores"] if abs(c["r_over_R"] - .3) < 1e-9)["B_over_star"]] for r in load(E, "bounds_reach")]
says("by at most 0.8 to 1.4 %, depending on the star, and Λ_3 by at most 0.04 to 0.09 %", len(core) == 5 and .008 <= min(c[0] for c in core) and bound(.014, max(c[0] for c in core)) and .0004 <= min(c[1] for c in core) and bound(.0009, max(c[1] for c in core)))
told, seen = load(E, "foresee_prediction")["stars"], load(E, "foresee_check")
part = [abs(1 - a["part_seen"] - b["slow"][1][2]) for a, b in zip(told, seen) if a.get("hidden")]
says("within 0.0054 of the static response in nine", len(part) == 9 and bound(.0054, max(part)))
says("although there is a weak one (0.020)", [f"{b['slow'][1][2]:.3f}" for a, b in zip(told, seen) if not a.get("hidden")] == ["0.020"])
f = [r["off"]["frequency of the hidden line"] for r in seen if "frequency of the hidden line" in r["off"]]
says(f"wrong by {100*min(f):.0f} to {100*max(f):.0f} % in all nine", len(f) == 9)
says("Frequency at rapid conversion 10 of 10", sum(r["within"]["frequency of the single line at rapid conversion"] for r in seen) == 10)
says("frequency 0 of 9, damping 0 of 9", sum(bool(r["within"].get(k)) for r in seen for k in ("frequency of the hidden line", "damping of the hidden line")) == 0)
says(f"Λ_3\\ge{math.floor(1e4*.05*2**1.4 + .5)/1e4:.4f}Λ_2^7/5")             # uniform star of weak gravity: L2 = (R/M)^5/2, L3 = (R/M)^7/20
b = load(E, "bounds_gravastars")
says(f"Of {b['counts'][0]} gravastars {b['counts'][2]} pass this test. A third multipole leaves {b['proved']['fourth']}, and {b['proved']['fluid_and_all_seven']} of these")
says("A single frequency excludes all 201", min(r["over_uniform"] for r in b["rows"]) > b["fluids"][1])

# ---- 7 the speed of the conversion
t = [r for r in load(F, "tide_stars") if abs(r["mass"] - 1.4) < .01]
says("above 4 at 100 Hz", len(t) == 8 and 3 < max(r["Xi"]["100"] for r in t) <= 4)
k = [r for r in load(F, "kinetics_rates") if r["T"] < 1.01e10]
slow = [x for r in k for x in r["wt_strangeness"] + r["wt_blocked"]]
says("between 70 and 2·10^12 times", 70 <= min(slow) < 80 and 1.7e12 < max(slow) <= 2e12)
r = load(F, "front_rmode")
says("at most 3·10^-4", bound(3e-4, max(max(x["correct"], x["both_sides"]) for x in r["rows"])/r["radiated"]))
o = load(F, "foresee_outcome")
says("All six predictions hold", o["successes"] == len(o["stars"]) == 6)
says("the frequency to 0.005 % and the largest damping to 0.51 %", max(abs(r["errors"]["rapid_line"]) for r in o["stars"]) <= 5e-5 and bound(.0051, max(abs(r["errors"][f"{x}, damping"]) for r in o["stars"] for x in ("relaxation", "diffusion"))))

# ---- 8 the missing horizon
d = load(G, "inspiral_depth")
few = [r for r in d if 1 <= r["l = m = 2 lines passed"] <= 3]
says(f"for {len(d)} perfectly reflecting surfaces")
fits = [r["fitted heating"] for r in few]
says(f"For the {len(few)} surfaces with one to three lines the fit gives anything between -22 and +17 times the heating of a hole, never a value within 0.27 of 1, and leaves up to 27 rad",
     -22 <= min(fits) < -21 and 16 < max(fits) <= 17 and .27 <= min(abs(x - 1) for x in fits) and bound(27, max(r["left with fitted heating"] for r in few)))
key = "(1 - |K|^2) F_H, at the end"
e = load(G, "inspiral_reflectivity")
small = sorted(abs(r["at the end"]) for r in e if r["|K|"] == .001)
says(f"the phase shift against a hole is {small[0]:.3f} and {small[1]:.3f} rad, not 0.00015", all(f"{abs(r[key]):.5f}" == "0.00015" for r in e if r["|K|"] == .001))
says("off by more than 100 rad", min(abs(r["at the end"] - r[key]) for r in e if r["|K|"] == .9999) > 100)
says("this leaves 0 to 2 lines", {v for r in load(G, "inspiral_limit") for k, v in r.items() if " lines, " in k} == {0, 1, 2})
r = [r for r in load(G, "inspiral_rotating") if r["a"] == .7]
says("to lose at least 0.14 % of the amplitude", bound(.0014, min(x["returned amplitude: least 1 - |K| that is stable"] for x in r)))
down = lambda x, n: math.floor(x*10**n)/10**n                                                                       # noqa: E731
at = [min(r, key=lambda y: abs(y["r"] - x)) for x in (3.4, 5.6, 10)]
loss = [100*x["largest 1 - |K| that can hold the orbit"] for x in at]
says(f"at most {down(loss[0], 1):.1f} % if the line lies at r=3.4M, {down(loss[1], 2):.2f} % at 5.6M and {down(loss[2], 2):.2f} % at 10M", [round(x["r"], 1) for x in at] == [3.4, 5.6, 10])
crossed = load(G, "heating_passage")
threshold = lambda w: np.interp(w, crossed["half-width"], crossed["|mu| above which the orbit is caught"])                       # noqa: E731


def held_below(x, lost):
    """Largest mass ratio that a line holds if the surface loses this share of the amplitude, eps = 1e-10: the threshold grows with the width of the line."""
    h, m, total = abs(x["F_H/F_inf, l = m = 2 over all"]), threshold(0), -math.log(1 - lost) - math.log(1 - x["T^2"])/2
    for _ in range(300):
        m = threshold(total*m/(2*math.pi*h))
    return x["largest q that is held, eps 1e-10"]*(threshold(0)/m)**2


q, more = ([held_below(x, lost) for x in at] for lost in (at[0]["returned amplitude: least 1 - |K| that is stable"], .0024))
says("the smallest stable loss the mass ratio has to be below about 3·10^-7, 1.5·10^-5 and 2.4·10^-5 at these places, and lower if more is lost",
     3e-7 < q[0] < 3.2e-7 and f"{q[1]:.1e} {q[2]:.1e}" == "1.5e-05 2.4e-05" and all(y < x for x, y in zip(q, more)))
trapped = {r["q"]: r["energy in the trapped waves over M"] for r in load(G, "inspiral_caught") if r["a"] == .7 and r["eps"] == 1e-10 and r["|K|"] == .997 and r["caught"]}
says("At r=6M and 0.3 % loss they hold more energy than such a surface can bear (@sec-heat) if the mass ratio exceeds about 3·10^-6",
     abs(trapped[1e-5]/trapped[1e-6]/100 - 1) < .1 and 2.7e-6 < 1e-6*math.sqrt(1e-10/trapped[1e-6]) < 3.1e-6)
says(f"This loss of {100*(1 - math.sqrt(.9)):.1f} %", all((x["largest 1 - |K| that can hold the orbit"] or 0) < .051 for x in load(G, "inspiral_rotating") if x["a"] < .9 or x["r"] > 2.4))
lib = load(G, "inspiral_library")
s = {r["object"]: r for r in lib["surfaces"]}
line = lambda k: s[k]["lines below 0.6, axial"][0]                                                                 # noqa: E731
gs, wh = [f"gravastar, M/R = {c}" for c in ("0.4", "0.44", "0.47", "0.49")], [f"wormhole, r0 = {r}" for r in ("2.005", "2.02", "2.05")]
tides = lambda names, n: ", ".join(f"-{abs(s[k]['static k']):.{n}f}" for k in names)                                # noqa: E731
says(f"gravastars, M/R=0.40, 0.44, 0.47, 0.49 | {tides(gs, 2)} | none below 0.6; {'; '.join(f'{line(k):.2f}' for k in gs[1:])}", not s[gs[0]]["lines below 0.6, axial"])
says(f"wormhole, r_0=2.0005M | {tides(['wormhole, r0 = 2.0005'], 3)} | {line('wormhole, r0 = 2.0005'):.3f}")
says(f"wormholes, r_0=2.005, 2.02, 2.05M | {tides(wh, 3)} | {'; '.join(f'{line(k):.2f}' for k in wh)}")
jump = [v for k, v in s["wormhole, r0 = 2.0005"].items() if k.startswith("l = m = 2")]
passed = load(G, "heating_passage")
part = [float(np.interp(math.log(x["mu, q 1e-5"]), np.log(passed["mu"]), passed["share"]["0.0"])) for x in jump]                   # what the orbit's reaction leaves of the step
says("which leaves 0.8 of the step", len(part) == 2 and all(abs(x - .8) < .01 for x in part))
says("one jump of about 0.15 % in frequency, at r=6.3 to 6.5M, if polar waves return like axial ones", all(.00135 < s*x["step over frequency"] < .0016 for s, x in zip(part, jump)) and [round(x["r"], 1) for x in jump] == [6.5, 6.3])
ahead = sorted(s*x["time gained, q 1e-5"] for s, x in zip(part, jump))
says("gets about 1500 to 2000M ahead of its schedule; for a million suns this is 2.0 to 2.8 hours", [round(x, -2) for x in ahead] == [1500, 2000] and [f"{x*4.9255/3600:.1f}" for x in ahead] == ["2.0", "2.8"])
stable = [r[k][0] for r in lib["surfaces"] for k in r if k.startswith("v^2 of the shell") and r["object"] in ("gravastar, M/R = 0.47", "gravastar, M/R = 0.49")]
says(f"At M/R=0.47 and 0.49 this edge lies at v^2={stable[0]:.2f} and {stable[1]:.2f}")
shell = [r[k][1]/r[k][0] - 1 for r in lib["surfaces"] for k in r if k.startswith("v^2 of the shell")]
says("exceeds the edge of stability by less than 12 to 19 %", len(shell) == 4 and .115 < min(shell) < .125 and .18 < max(shell) <= .19)
edge = lib["eps below which a line of l = m = 2 is in the band"]
says(f"falls below {ten(edge['wall'])} for a wall, {ten(edge['gravastar'])} for a gravastar and {ten(edge['wormhole'])} for a wormhole")
q = lib["quantum horizons"]
says("quantum horizons of the library, 10^6 to 10^12 Planck masses", {r["E M"] for r in q} == {1e6, 1e8, 1e10, 1e12, 1e44})
says("quantum horizon of a million suns, 10^44 Planck masses", abs(math.log10(1e6*1.98841e30/2.176434e-8) - 44) < .1)
small, natural = [r["fitted heating"] for r in q if r["E M"] < 1e20], [r["fitted heating"] for r in q if r["E M"] > 1e20]
says("fitted heating -2.9 to 4.5", -2.9 <= min(small) < -2.8 and 4.4 < max(small) <= 4.5)
says("fitted heating 1.01 to 1.08", 1.01 <= min(natural) < 1.02 and 1.07 < max(natural) <= 1.08)
pub = lib["gravastars, published modes"]
says("They agree to 6·10^-5 in ωM", len(pub) == 8 and bound(6e-5, max(abs(r["here"] - r["published"]) for r in pub)))
o = load(G, "foresee_outcome")
react = [r for r in o if r["mu"]]
orbits = {(r["object"], r["mu"]): r["held"] for r in react}
says("in six of the twelve orbits the reaction was given the opposite sign", len({(r["object"], r["mu"]) for r in o}) == 12 and sum(mu < 0 for _, mu in orbits) == 6)
says("In all nine orbits that react the body was caught (three) or passed (six) as predicted", len(orbits) == 9 and sum(orbits.values()) == 3 and len(react) == 18 and all(r["held"] == r["predicted"][0] for r in react))
says(f"which makes {len(o)} runs in all. Of these {sum(r['within the tolerance'] for r in o)} stay inside every tolerance; two miss")
says(f"12 orbits around 3 objects | Caught or passed: 9 of 9 orbits that react. Inside every tolerance: {sum(r['within the tolerance'] for r in o)} of {len(o)} runs.")
says("had broken down numerically in 6 runs", sum(not r["within the tolerance"] for r in load(G, "foresee_outcome_first")) == 6)
least = {r["k static"]: r["returned amplitude at least"] for r in load(G, "tides_budget")["least echo of an object with a given static tide"] if r["band"] == [.02, .14]}
says("For k_0=-0.05 the surface returns at least 17 % of the amplitude at some frequency between ωM=0.02 and 0.14, for k_0=-0.01 only 0.03 %", .17 <= least[-.05] < .18 and 3e-4 <= least[-.01] < 4e-4)
says("within 11M of the least possible delay", bound(11, max(8*math.log(r["w_c/(E M)"]*math.exp(.5)) for r in load(G, "tides_thermal"))))
z = {(r["object"], r["l"]): r["delay/2"] for r in load(G, "tides_depth")["rows"] if r["eps"] == 1e-10}
apart = {k: 1 - z[k, 3]/z[k, 2] for k in ("mirror", "gravastar", "wormhole")}
says(f"are equal for a wall. They differ by {100*apart['gravastar']:.1f} % for a gravastar and by {100*apart['wormhole']:.1f} % for a wormhole", abs(apart["mirror"]) < 1e-9)

# ---- 10 checks and published numbers
x = [v[0] for v in load(A, "a_checks")["frequency"].values()]
says("between 6·10^-9 and 8·10^-6", 6e-9 <= min(x) < 7e-9 and bound(8e-6, max(x)))
ch = load(C, "checks")
says("to 1.3·10^-11 at infinity", bound(1.3e-11, max(abs(r["relative difference"]) for r in ch["bound"].values() if isinstance(r, dict) and "relative difference" in r)))
hyp = [-r["table of 2024 / this - 1"] for r in ch["hyperbola"].values()]
says(f"{100*min(hyp):.1f} to {100*max(hyp):.1f} % below those found here")
par = ch["parabola"]
new = {k: abs(r["table of 2025 / this - 1"]) for k, r in par.items()}
says(f"agreement within 0.2 %, except {100*new['p=40']:.2f} and {100*new['p=50']:.2f} % at the semi-latus recta 40 and 50M", bound(.002, max(v for k, v in new.items() if k not in ("p=40", "p=50"))))
old = [r["table of 2004 / this - 1"] for r in par.values()]
says(f"{100*min(old):.1f} to {100*max(old):.1f} % above those found here")
st = ch["star"]
says("ratios agree to 0.06 %, the energies differ by a factor 1.57", bound(.0006, max(abs(st[f"R = {r} / hole"]/st[f"published ratio {r}"] - 1) for r in ("5M", "4M"))) and round(st["published hole / this"], 2) == 1.57)
i = load(E, "inspiral")["published"]
more = {m: [r["published"]["phase"]/r["phase"][0] for r in i if r["mass"] == m] for m in (1.8, 2.)}
says("are 12 to 170 times (1.8 solar masses) and 120 to 2000 times (2.0) those found here", 12 <= min(more[1.8]) < 13 and bound(170, max(more[1.8])) and 120 <= min(more[2.]) < 130 and bound(2000, max(more[2.])))

print(f"{count} statements checked, {len(wrong)} wrong", *wrong, sep="\n  ")
sys.exit(bool(wrong))
