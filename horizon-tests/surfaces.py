"""K(w) of objects whose surface lies so close to the horizon that the potential vanishes there, for real or complex w (upper half plane: growing waves), reference x = 0.

    mirror(x)           psi = 0 at x                              partial(x, k)     constant factor k on reflection at x
    gravastar(eps)      de Sitter space inside a = 2 (1 + eps), axial waves, exact for small eps        wormhole(eps, l)  two outsides joined at 2 (1 + eps), axial waves
    thermal(size)       reflection exp(-w/2T) of Oshita, Wang and Afshordi, size = E_Planck M/gamma
"""
import store                                                                 # noqa: F401
import numpy as np
from circular import Pair, place
from scipy.special import loggamma


def mirror(x):
    return lambda w: -np.exp(-2j*w*x)


def partial(x, k):
    return lambda w: k*np.exp(-2j*w*x)


def centre(eps):
    """x of the centre of a gravastar, continued from outside through the shell."""
    a = 2*(1 + eps)
    size = np.sqrt(a**3/2)                                                   # f = 1 - r^2/size^2
    return place(eps) - size/2*np.log((1 + np.sqrt(2/a))/(eps/(1 + eps)/(1 + np.sqrt(2/a))))


def gravastar(eps, l=2):
    size, x = np.sqrt(4*(1 + eps)**3), centre(eps)

    def k(w):
        q = 1j*np.asarray(w)*size
        out = -np.exp(-2j*np.asarray(w)*x)
        for j in range(1, l + 1):
            out = out*(j - q)/(j + q)
        return out
    return k


def wormhole(eps, l=2):
    x = place(eps)

    def k(w):
        rho = np.array([Pair(l, float(q)).barrier()[0] for q in np.atleast_1d(w)])
        return (rho*np.exp(-4j*np.atleast_1d(w)*x)).reshape(np.shape(w))
    return k


def thermal(size, kappa=.25):
    """The law of response-library/eco_library/quantum_horizon.py, w > 0."""
    def k(w):
        q = np.asarray(w, float)/kappa
        a = q*np.log(q*kappa/(4*kappa*size*np.exp(-.5))) + np.imag(loggamma(-2j*q) - loggamma(-1j*q) - loggamma(1 - 1j*q))
        return np.exp(-np.pi*q - 2j*a)
    return k


# ------------------------------------------------------------------------------------------------------------ static tides (axial), closed forms that hold arbitrarily close to the horizon
def tide(l, eps):
    """Static solutions at r = 2 (1 + eps): U (a polynomial, regular at the horizon, ~ r^(l+1)), dU/dx, D (~ r^-l, logarithmic at the horizon), dD/dx, with U' D - U D' = 2 l + 1."""
    u = {l + 1: 1.}
    for j in range(l, 2, -1):
        u[j] = 2*(j - 2)*(j + 2)*u[j+1]/(j*(j - 1) - l*(l + 1))
    r, f = 2*(1 + eps), eps/(1 + eps)
    big, slope = sum(c*r**j for j, c in u.items()), f*sum(j*c*r**(j - 1) for j, c in u.items())
    g = lambda t: t**(2*l)/sum(c*t**(l + 1 - j) for j, c in u.items())**2    # noqa: E731    D = (2l+1) U int_0^(1/r) g dt/(1 - 2t)
    x, w = np.polynomial.legendre.leggauss(60)
    t = (x + 1)/(2*r)
    smooth = np.sum(w*(g(t) - g(.5))/(1 - 2*t))/(2*r)
    small = (2*l + 1)*big*(smooth - g(.5)*np.log(f)/2)
    return big, slope, small, (slope*small - (2*l + 1))/big


def legendre(l, z):
    """P_l(z) and W_(l-1)(z) of  Q_l = P_l ln((z + 1)/(z - 1))/2 - W_(l-1)."""
    p, q = [1., z], [0., 1.]
    for n in range(1, l):
        p.append(((2*n + 1)*z*p[n] - n*p[n-1])/(n + 1))
        q.append(((2*n + 1)*z*q[n] - n*q[n-1])/(n + 1))
    return p[l], q[l]


def static_response(kind, l=2):
    """B of the static solution U + B D around ("hard", eps), ("GS", eps) or ("WH", eps); axial waves."""
    name, eps = kind
    u, du, d, dd = tide(l, eps)
    if name == "hard":
        return -u/d
    if name == "WH":
        k = -eps/(1 + eps)**2 - dd/d
    else:                                                                   # regular static solution of de Sitter space: Q_l(coth(y/size)), r = size tanh(y/size)
        size = np.sqrt(4*(1 + eps)**3)
        y = np.log((1 + np.sqrt(1/(1 + eps)))**2*(1 + eps)/eps)/2
        z = 1/np.tanh(y)
        p, q = legendre(l, z)
        h = 1e-6
        value = p*y - q
        up, uq = legendre(l, z + h)
        lp, lq = legendre(l, z - h)
        dz = -(z*z - 1)
        k = (p + dz*((up - lp)*y - (uq - lq))/(2*h))/value/size
    return (du - k*u)/(k*d - dd)
