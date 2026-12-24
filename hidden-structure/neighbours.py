"""Weak modes next to a strong one in published data: Gao and Steinhoff, arXiv 2611.14243, table I, two stars with stratification and an elastic crust, one with a phase transition.

A mode at f that borrows its strength from the f mode at f0 has a strength proportional to 1/(f0 - f)^2.  The table gives the strengths at the poles of a tidal response, the damping times for the outgoing modes.
If the outgoing f mode lies at f0 + s, the damping time expected from the strength is off by the factor ((f0 - f)/(f0 + s - f))^2.  One number s for each star has to explain all its weak modes.
interior-response/LITERATURE.md left the two modes closest to the f mode (-13 and +35 per cent) without an explanation.

    python neighbours.py"""

import store                                                                 # noqa: F401  before numpy
import numpy as np
from scipy.optimize import minimize_scalar

from fluid import HERE                                                       # noqa: F401  (puts interior-response on the path)
from stars import load as earlier
from store import save

if __name__ == "__main__":
    out = []
    for mass in (1.2, 1.5):
        rows = [r for r in earlier("closed")["published"] if r["mass"] == mass]
        strong = min(rows, key=lambda r: r["published"][1])
        weak = [r for r in rows if r is not strong]
        f0, base = strong["frequency"], strong["closed"]/strong["published"][1]
        f, seen = np.array([r["frequency"] for r in weak]), np.array([r["closed"]/r["published"][1] for r in weak])                 # damping time from strength and tail factor over the true one
        want = lambda s: base*((f0 - f)/(f0 + s - f))**2                     # noqa: E731, B023
        s = minimize_scalar(lambda s: np.sum(np.log(seen/want(s))**2), bounds=(-20, 20), method="bounded", options=dict(xatol=1e-6)).x         # noqa: B023
        out.append(dict(mass=mass, strong=f0, shift=float(s), hertz=f.tolist(), seen=seen.tolist(), expected=want(s).tolist(), without=float(np.sqrt(np.mean(np.log(seen/base)**2))), left=float(np.sqrt(np.mean(np.log(seen/want(s))**2)))))
        print(f"{mass} solar masses: f mode listed at {f0} Hz, outgoing mode {s:+.1f} Hz ({100*s/f0:+.2f} per cent); mean deviation of the {len(f)} weak modes {100*out[-1]['without']:.1f} per cent, with the shift {100*out[-1]['left']:.1f}")
        for x, a, b in zip(f, seen, want(s)):
            print(f"    {x:7.1f} Hz: {a:.3f}, expected {b:.3f}")
    save("neighbours", out)
