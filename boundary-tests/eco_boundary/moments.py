"""Time integrals of the residual R = object minus black hole, and nonnegative mixtures of delays.

A mode A exp(-i z t) that is still present at the end T of a record spoils the running integral I(T) = int_0^T R dt by
-A exp(-i z T)/(i z).  Averaging I over endpoints T - d_j with weights a_j multiplies this by

    F(z) = sum_j a_j exp(i z d_j),

the same factor that a source made of copies delayed by d_j gives to the mode.  Weights a_j >= 0 with sum 1 keep the
integral itself unchanged and cannot amplify noise.  They are chosen here from frequencies only.
"""
import math

import numpy as np
from scipy.optimize import linprog, nnls

from .frequency import residual_transform
from .static import D, r_of_x


def data_integrals(source, x_o, points=6001):
    """N, J_g/J_Pi for the given data and observer (trapezoid rule; the integrands vanish smoothly at both ends)."""
    x = np.linspace(source.a, source.b, points)
    d = D(r_of_x(x))
    dx = x[1] - x[0]
    j_pi, j_g = float(np.sum(d*source.pi(x))*dx), float(np.sum(d*source.g(x))*dx)
    return float(D(r_of_x(x_o)))*j_pi/5, j_g/j_pi


# ------------------------------------------------------------------------------------------------- mixtures of delays
def factor(z, delays, weights):
    return np.exp(1j*np.multiply.outer(np.asarray(z), delays)) @ weights


def _constraints(delays, z, double):
    rows, scale = [np.ones(len(delays))], max(1., delays[-1])
    for q in z:
        e = np.exp(1j*q*delays)
        rows += [e.real, e.imag]
        if double:
            rows += [(delays*e).real/scale, (delays*e).imag/scale]
    return np.array(rows)


def minimum_span(z, step=.1, double=False, limit=400.):
    """Shortest grid span on which nonnegative weights can cancel all frequencies z (also dF/dz if ``double``)."""
    def feasible(n):
        a = _constraints(step*np.arange(n + 1), z, double)
        b = np.zeros(len(a))
        b[0] = 1
        return linprog(np.zeros(n + 1), A_eq=a, b_eq=b, bounds=(0, None), method="highs").status == 0
    low, high = 0, int(round(10/step))
    while not feasible(high):
        low, high = high, 2*high
        if high*step > limit:
            raise ValueError(f"no mixture shorter than {limit}")
    while high - low > 1:
        mid = (low + high)//2
        low, high = (low, mid) if feasible(mid) else (mid, high)
    return high*step


def smooth_mixture(z, span, step=.5, double=False):
    """Nonnegative weights on [0, span] with F(z) = 0 for all z, sum 1, and the smallest sum of squares."""
    delays = step*np.arange(int(round(span/step)) + 1)
    c = _constraints(delays, z, double)
    b = np.zeros(len(c))
    b[0] = 1
    big = 1e5
    a, _ = nnls(np.vstack((big*c, np.eye(len(delays)))), np.concatenate((big*b, np.zeros(len(delays)))), maxiter=50*len(delays))
    use = a > 0
    for _ in range(50):                                                     # exact solution on the active set
        cu = c[:, use]
        a = np.zeros(len(delays))
        a[use] = np.linalg.lstsq(cu, b, rcond=None)[0]
        if np.all(a[use] >= 0):
            break
        use &= a > 0
    if np.max(np.abs(c @ a - b)) > 1e-11 or np.any(a < 0):
        raise ArithmeticError("the span is too short for these frequencies")
    return delays, a


def kaiser_factor(z, a, b, beta):
    """Factor of the pilot's taper: one before a, zero after b, minus its slope a Kaiser window of parameter beta."""
    mid, half = (a + b)/2, (b - a)/2
    q = np.sqrt(np.asarray((z*half)**2 - beta**2, complex))
    return np.exp(-1j*z*mid)*np.sin(q)/q*beta/np.sinh(beta)


# ------------------------------------------------------------------------------------------------- estimates and errors
def kaiser_weights(h, start, end, beta):
    """The smooth mixture of endpoints between start and end (delays from ``end`` in steps h, Kaiser weights)."""
    n = int(round((end - start)/h))
    delays = h*np.arange(n + 1)
    a = np.i0(beta*np.sqrt(np.clip(1 - (2*delays/(n*h) - 1)**2, 0, None)))
    return delays, a/a.sum()


def averaged_integrals(t, y, end, delays, weights, offset=0.):
    """Mean over the endpoints end - d_j of int R dt and int (t + offset) R dt; trapezoid rule, exactly rounded sums.

    The endpoints must be samples of the record.
    """
    h = t[1] - t[0]
    last = np.rint((end - delays)/h).astype(int)
    if np.max(np.abs(last*h - (end - delays))) > 1e-6*h or last.min() < 1 or last.max() >= len(t):
        raise ValueError("the endpoints must be samples inside the record")
    at = np.bincount(last, weights, minlength=len(t))
    keep = np.cumsum(at[::-1])[::-1] - .5*at                                # share of the endpoints beyond t_n
    keep[0] *= .5
    f = keep*y
    return h*math.fsum(f), h*math.fsum(f*(t + offset))


def mode_bias(z, amplitude, end, delays, weights, offset=0.):
    """Signed error of both averaged integrals caused by the mode 2 Re[A exp(-i z t)]."""
    t = end - delays
    e = amplitude*np.exp(-1j*z*t)/(1j*z)
    return (float(-2*np.real(np.sum(weights*e))),
            float(-2*np.real(np.sum(weights*e*(t + offset + 1/(1j*z))))))


def tail_spectrum(obj, source, x_o, top=.12, points=60):
    """Late-time tail as a sum of decays: R(t) -> sum_j c_j exp(-sigma_j t), from the jump across the branch cut.

    The cut lies on the negative imaginary axis; near its end the jump goes as sigma^6, which gives t^-7.
    """
    node, weight = np.polynomial.legendre.leggauss(points)
    sigma = .5*top*(node + 1)
    jump = np.imag(residual_transform(obj, source, x_o, -1j*sigma + 1e-300))
    return sigma, .5*top*weight*jump/np.pi


def tail_bias(spectrum, end, delays, weights, offset=0.):
    """Signed error of both averaged integrals caused by the part of the tail beyond the endpoints."""
    sigma, c = spectrum
    t = end - delays
    decay = np.exp(-np.outer(t, sigma))
    zero = decay @ (c/sigma)
    first = zero*(t + offset) + decay @ (c/sigma**2)
    return float(-(weights @ zero)), float(-(weights @ first))
