"""One resonance of a star is seen, with its frequency w1 and its damping g1, and the star has the B_2, B_3, B_4 of a known smooth star.  Is there a second resonance, and where?

The part of B_2 that the line carries is p = 90 g1/(w1^6 T(w1) B_2)/s, where s is the same number for the one line of the smooth star.  If p < 1 the rest 1 - p belongs to other lines, and if this is one line,
    w2^2 = (E - p w1^2)/(1 - p),    g2 = (1 - p) s B_2 w2^6 T(w2)/90,
with the mean E of w^2, which the smooth star has as well.

    python second.py"""

import store                                                                 # noqa: F401  before numpy
import numpy as np

from bodies import PAIRS, SECOND, matched
from fluid import Fluid, centre, modes
from store import save
from interior.waves import tail                                              # interior-response

if __name__ == "__main__":
    out = []
    for name in PAIRS:
        smooth, layered = matched(name)
        top = 2.2*smooth.c
        z, share, B = modes(Fluid(smooth, 2, 24), min(top, .3))
        whole, E = centre(z, share)
        z, share, B = modes(Fluid(layered, 2, 20), min(top, .3))
        two = np.sort(np.argsort(-share)[:2])
        for seen, hidden in (two, two[::-1]):
            w, g = z[seen].real, -z[seen].imag
            p = 90*g/(w**6*tail(w)*B)/whole
            w2 = np.sqrt((E**2 - p*w**2)/(1 - p))
            g2 = (1 - p)*whole*B*w2**6*tail(w2)/90
            row = dict(pair=name, seen=[w, g], part=p, foreseen=[float(w2), float(g2)], true=[z[hidden].real, -z[hidden].imag])
            out.append(row)
            f = 1.4 if name == "polytrope" else layered.mass
            print(f"{name}: line at {w:.6f} carries {p:.4f}; the other one foreseen at {w2:.6f} with damping {g2:.3e}, true {z[hidden].real:.6f}, {-z[hidden].imag:.3e}"
                  f" ({100*(w2/z[hidden].real - 1):+.2f} and {100*(g2/-z[hidden].imag - 1):+.1f} per cent);  at {f:.1f} solar masses {w*SECOND/f/2/np.pi:.0f} Hz seen, {w2*SECOND/f/2/np.pi:.0f} Hz foreseen")
    save("second", out)
