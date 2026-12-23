"""Time evolution on a characteristic grid (dt = dx = h), independent of the library's RK4 solver.

Integrating Psi_tt - Psi_xx + V Psi = 0 over a diamond with corners N, S, E, W gives

    N + S = q (E + W),      q = 1/(1 + h^2 V/2 + h Lambda/2),

exact for V = 0 and for the static solution x^3 at a regular centre; Lambda is the wormhole's delta coefficient, on
its node.  The error is a series in h^2.  Only points that can still influence the observer are updated, so no outer
boundary exists.  Summing the recurrence over all steps shows that the trapezoid time integral of the discrete record
is the static solution of the same difference operator (function static_limit): the integral has no time-step error.
"""
import numpy as np

from .static import D, potential, r_of_x, x_of_r


def interior_length(compactness):
    a = 1/compactness
    k = np.sqrt(2/a**3)
    return float(np.arctanh(a*k)/k)


def nested_step(obj, h, coarsest=.2):
    """Step near h that puts the gravastar's centre and shell on nodes; h = coarsest/2^n gives exact halvings."""
    if obj[0] != "GS":
        return h
    length = interior_length(obj[1])
    return length/(max(8, round(length/coarsest))*round(coarsest/h))


def grid(obj, h, anchor, x_left, x_right):
    """Nodes x, factors q, and the kind of left edge.  ``anchor`` is a node position used when the object has none."""
    kind = obj[0]
    if kind == "GS":
        length, shell = interior_length(obj[1]), x_of_r(1/obj[1])
        n0 = round(length/h)
        if abs(n0*h - length) > 1e-9:
            raise ValueError("the step does not fit the gravastar interior")
        x = shell + h*np.arange(-n0, int(np.ceil((x_right - shell)/h)) + 1)
        k = np.sqrt(2*obj[1]**3)
        v = np.empty_like(x)
        v[n0+1:] = potential(x[n0+1:])
        y = k*h*np.arange(1, n0 + 1)
        v[1:n0+1] = 6*k*k/np.sinh(y)**2
        v[n0] = .5*(v[n0] + potential(shell))
        v[0] = 0.
        return x, 1/(1 + .5*h*h*v), "zero"
    if kind == "STAR":
        from .star import R_JOIN, interior
        centre, w = interior(obj[1])
        x = centre + h*np.arange(int(np.ceil((x_right - centre)/h)) + 1)
        y, v = x - centre, potential(np.maximum(x, 0.))
        inside = x < x_of_r(R_JOIN)
        v[inside] = w(y[inside])
        v[1:] += np.where(inside[1:], 6/y[1:]**2, 0.)
        v[0] = 0.
        return x, 1/(1 + .5*h*h*v), "zero"
    if kind == "WALL":
        x_w = obj[1]
        x = x_w + h*np.arange(int(np.ceil((x_right - x_w)/h)) + 1)
        return x, 1/(1 + .5*h*h*potential(x)), "zero" if obj[2] is None else obj[2]
    origin = x_of_r(obj[1]) if kind == "WH" else anchor
    x = origin + h*np.arange(int(np.floor((x_left - origin)/h)), int(np.ceil((x_right - origin)/h)) + 1)
    v = potential(origin + np.abs(x - origin)) if kind == "WH" else potential(x)
    extra = np.zeros_like(x)
    if kind == "WH":
        extra[np.argmin(np.abs(x - origin))] = -2*(obj[1] - 2)/obj[1]**2
    return x, 1/(1 + .5*h*h*v + .5*h*extra), "open" if kind == "WH" else 1.


def lagrange(x, x_o, h, points=8):
    i = int(np.floor((x_o - x[0])/h + 1e-9))
    if abs(x[i] - x_o) < 1e-9*h:
        return i, np.ones(1)
    j = np.arange(i - points//2 + 1, i + points//2 + 1)
    u = (x_o - x[j])/h
    w = np.array([np.prod([u[m]/(u[m] - u[k]) for m in range(points) if m != k]) for k in range(points)])
    return int(j[0]), w


def evolve(obj, source, x_o, h, t_end, copies=((0., 1.),), anchor=None, horizon=-90.):
    """Record at x_o.  ``copies`` lists (delay, weight) of replicas of the initial data; delays are rounded to steps."""
    n_end = int(round(t_end/h))
    reach = max(d for d, _ in copies)
    x_right = min(.5*(source.b + x_o + t_end), x_o + t_end) + 12*h
    x_left = max(.5*(source.a + x_o - t_end) - 12*h, -np.inf) if obj[0] == "WH" else horizon
    x, q, left = grid(obj, h, x_o if anchor is None else anchor, x_left, x_right)
    s = slice(np.searchsorted(x, source.a) - 1, np.searchsorted(x, source.b) + 2)
    g, pi = source.g(x[s]), source.pi(x[s])
    inside = slice(s.start + 1, s.stop - 1)
    before = .5*q[inside]*(g[2:] + g[:-2]) - h*pi[1:-1]                    # the pulse one step before its start
    launch = {}
    for d, a in copies:
        launch.setdefault(int(round(d/h)), []).append(a)
    first, w = lagrange(x, x_o, h)
    old, cur, new = np.zeros_like(x), np.zeros_like(x), np.zeros_like(x)
    out = np.empty(n_end + 1)
    i_a, i_b, i_o = s.start, s.stop, first + len(w)
    for n in range(n_end + 1):
        for a in launch.get(n, ()):
            cur[s] += a*g
            old[inside] += a*before
        out[n] = cur[first:first + len(w)] @ w
        lo = max(1, i_a - n - 2, first - (n_end - n) - 2)
        hi = min(len(x) - 1, i_b + n + 2, i_o + (n_end - n) + 2)
        np.add(cur[lo+1:hi+1], cur[lo-1:hi-1], out=new[lo:hi])
        new[lo:hi] *= q[lo:hi]
        new[lo:hi] -= old[lo:hi]
        if lo == 1:
            if left == "zero":
                new[0] = 0.
            elif left != "open":                                          # Psi_x = Psi_t/zeta; zeta = 1 absorbs
                c = q[0]/left
                new[0] = (2*q[0]*cur[1] - (1 - c)*old[0])/(1 + c)
        old, cur, new = cur, new, old
    return h*np.arange(n_end + 1), out


def evolve_residual(obj, source, x_o, h, t_end, x_m=None, horizon=-90.):
    """Object minus black hole at x_o, evolved directly.

    The black-hole field is evolved everywhere, the object's field only up to a node x_m between object and source,
    and beyond x_m the difference R itself.  R starts at zero and obeys the same recurrence, so its rounding error is
    relative to R, not to the far larger signals.  Returns t, R(t), Psi_BH(t).
    """
    x_right = .5*(source.b + x_o + t_end) + 12*h
    x_left = .5*(source.a + x_o - t_end) - 12*h
    xa, qa, left = grid(obj, h, x_o, x_left, x_right)
    x_m = max(1., xa[0] + 4*h, inner_edge(obj) + 4*h) if x_m is None else x_m
    m = int(np.searchsorted(xa, x_m))
    if source.a <= xa[m + 2]:
        raise ValueError("no common exterior between object and source")
    xb, qb, _ = grid(("BH",), h, xa[m], horizon, x_right)
    mb = int(round((xa[m] - xb[0])/h))
    n_r = min(len(xa) - m, len(xb) - mb)
    if not np.allclose(xa[m:m + n_r], xb[mb:mb + n_r], atol=1e-9) or not np.allclose(qa[m:m + n_r], qb[mb:mb + n_r], atol=1e-13, rtol=0):
        raise ArithmeticError("the two exteriors differ")
    q_r, q_i = qb[mb:mb + n_r], qa[:m + 1]                                  # R on m, m+1, ...; object on ..., m
    s = slice(int(np.searchsorted(xb, source.a)) - 1, int(np.searchsorted(xb, source.b)) + 2)
    g, pi = source.g(xb[s]), source.pi(xb[s])
    n_end = int(round(t_end/h))
    b_old, b, b_new = (np.zeros_like(xb) for _ in range(3))
    r_old, r, r_new = (np.zeros(n_r) for _ in range(3))
    y_old, y, y_new = (np.zeros(m + 1) for _ in range(3))
    b[s] = g
    b_old[s.start + 1:s.stop - 1] = .5*qb[s.start + 1:s.stop - 1]*(g[2:] + g[:-2]) - h*pi[1:-1]
    first, w = lagrange(xb, x_o, h)
    fr = first - mb
    out, hole = np.empty(n_end + 1), np.empty(n_end + 1)
    for n in range(n_end + 1):
        out[n], hole[n] = r[fr:fr + len(w)] @ w, b[first:first + len(w)] @ w
        ahead = n_end - n + 2
        # black hole
        lo, hi = max(1, s.start - n - 2), min(len(xb) - 1, s.stop + n + 2, first + len(w) + ahead)
        np.add(b[lo+1:hi+1], b[lo-1:hi-1], out=b_new[lo:hi])
        b_new[lo:hi] *= qb[lo:hi]
        b_new[lo:hi] -= b_old[lo:hi]
        if lo == 1:
            b_new[0] = b[1]
        # object, up to and including node m; its right neighbour is Psi_BH + R at m + 1
        lo = 1 if left != "open" else max(1, s.start - mb + m - n - 2, first - mb + m - ahead)
        y_new[lo:m] = q_i[lo:m]*(y[lo+1:m+1] + y[lo-1:m-1]) - y_old[lo:m]
        y_new[m] = q_i[m]*(b[mb+1] + r[1] + y[m-1]) - y_old[m]
        if left == "zero":
            y_new[0] = 0.
        elif left != "open":
            c = q_i[0]/left
            y_new[0] = (2*q_i[0]*y[1] - (1 - c)*y_old[0])/(1 + c)
        # residual outside node m
        hi = min(n_r - 1, n + 3, fr + len(w) + ahead)
        np.add(r[2:hi+1], r[:hi-1], out=r_new[1:hi])
        r_new[1:hi] *= q_r[1:hi]
        r_new[1:hi] -= r_old[1:hi]
        r_new[0] = y_new[m] - b_new[mb]
        b_old, b, b_new = b, b_new, b_old
        y_old, y, y_new = y, y_new, y_old
        r_old, r, r_new = r, r_new, r_old
    return h*np.arange(n_end + 1), out, hole


def inner_edge(obj):
    """Tortoise coordinate where the common Schwarzschild exterior begins."""
    if obj[0] == "WALL":
        return obj[1]
    if obj[0] == "STAR":
        return float(x_of_r(30.))
    return {"BH": -90.}.get(obj[0]) if obj[0] == "BH" else float(x_of_r(1/obj[1] if obj[0] == "GS" else obj[1]))


def static_limit(obj, source, x_o, h, horizon=-90., x_right=900., x_left=-900.):
    """Trapezoid integral of the infinitely long discrete residual record, without a time evolution.

    It is the static solution of the difference operator 2 I_j - q_j (I_{j+1} + I_{j-1}) = h^2 Pi_j, written with the
    discrete analogues of U + B D and D, so that no large numbers are subtracted.
    """
    def ratio(q, left, x):                                                 # I_{m+1}/I_m of the inner solution
        a, b = ((0., 1.) if left == "zero" else (1., 1/q[0]) if left != "open" else
                (1., float(D(r_of_x(2*x_of_r(obj[1]) - x[1]))/D(r_of_x(2*x_of_r(obj[1]) - x[0])))))
        for f in q[1:].tolist():
            a, b = b, 2*b/f - a
            if abs(b) > 1e200:
                a, b = a/1e200, b/1e200
        return b/a
    x, q, left = grid(obj, h, x_o, x_left, x_right)
    m = int(np.searchsorted(x, max(1., x[0] + 4*h, inner_edge(obj) + 4*h)))
    xb, qb, _ = grid(("BH",), h, x[m], horizon, x_right)
    mb = int(round((x[m] - xb[0])/h))
    r_obj, r_hole = ratio(q[:m + 1], left, x), ratio(qb[:mb + 1], 1., xb)
    e = np.empty(len(x) - m)                                               # decaying solution on nodes m, m+1, ...
    e[-1], e[-2] = float(D(r_of_x(x[-1]))), float(D(r_of_x(x[-2])))
    f = (2/q[m:]).tolist()
    lst = e.tolist()
    for j in range(len(lst) - 3, -1, -1):
        lst[j] = f[j + 1]*lst[j + 1] - lst[j + 2]
    e = np.array(lst)
    r_out = e[1]/e[0]
    kappa = (r_hole - r_obj)/((r_obj - r_out)*(r_hole - r_out))/e[0]**2
    xx, qq = x[m:], q[m:]
    use = (xx >= source.a) & (xx <= source.b)
    first, w = lagrange(xx, x_o, h)
    return float(kappa*(e[first:first + len(w)] @ w)*np.sum(e[use]*h*h*source.pi(xx[use])/qq[use]))
