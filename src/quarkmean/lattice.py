"""SU(2) lattice gauge theory in plain NumPy: slow, short and independent of dashboard/engine.js.

Written after ``manuscript/anc/su2.py``. The book uses it to show each step; the tests use it to
check the fast engine against a second implementation.
"""

import numpy as np
from scipy.special import ive

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)


def qmul(p, q):
    """Product of unit quaternions; axis 0 holds the four components."""
    a, b, c, d = p
    w, x, y, z = q
    return np.stack(
        [
            a * w - b * x - c * y - d * z,
            a * x + b * w + c * z - d * y,
            a * y - b * z + c * w + d * x,
            a * z + b * y - c * x + d * w,
        ]
    )


def dag(p):
    return p * np.array([1, -1, -1, -1]).reshape((4,) + (1,) * (p.ndim - 1))


def shift(f, mu, k=1):
    """The field at x + k * mu. Axes: component, then the four directions."""
    return np.roll(f, -k, axis=1 + mu)


class Lattice:
    def __init__(self, size=4, beta=2.3, seed=0):
        if size % 2:
            raise ValueError("size must be even: neighbouring sites need opposite parity")
        self.size, self.beta, self.rng = size, beta, np.random.default_rng(seed)
        self.links = np.zeros((4, 4) + (size,) * 4)  # direction, component, position
        self.links[:, 0] = 1
        self.parity = np.indices((size,) * 4).sum(0) % 2

    def staple(self, mu):
        total = 0
        u = self.links
        for nu in range(4):
            if nu == mu:
                continue
            ahead = qmul(qmul(shift(u[nu], mu), dag(shift(u[mu], nu))), dag(u[nu]))
            back = shift(u[nu], nu, -1)
            behind = qmul(qmul(dag(shift(back, mu)), dag(shift(u[mu], nu, -1))), back)
            total = total + ahead + behind
        return total

    def sweep(self):
        """Give every link a fresh value, drawn exactly from its distribution given the rest."""
        for mu in range(4):
            for parity in (0, 1):
                here = self.parity == parity
                v = self.staple(mu)[:, here]
                k = np.sqrt((v**2).sum(0))
                x0 = self._x0(self.beta * k)
                n = self.rng.normal(size=(3, k.size))
                n *= np.sqrt(1 - x0**2) / np.sqrt((n**2).sum(0))
                self.links[mu][:, here] = qmul(np.vstack([x0, n]), dag(v / k))

    def _x0(self, b):
        out, todo = np.empty_like(b), np.arange(b.size)
        while todo.size:  # density exp(b x) sqrt(1 - x^2), by rejection
            r = self.rng.random(todo.size)
            x = 1 + np.log(r + (1 - r) * np.exp(-2 * b[todo])) / b[todo]
            ok = self.rng.random(todo.size) ** 2 <= 1 - x**2
            out[todo[ok]] = x[ok]
            todo = todo[~ok]
        return out

    def plaquettes(self):
        """1/2 Tr of every plaquette; axis 0 runs over the six planes."""
        u, out = self.links, []
        for mu in range(4):
            for nu in range(mu + 1, 4):
                out.append(
                    np.sum(qmul(u[mu], shift(u[nu], mu)) * qmul(u[nu], shift(u[mu], nu)), axis=0)
                )
        return np.array(out)


def activity(beta):
    """u = I2(beta) / I1(beta): the price of one tile of flux in the polymer expansion."""
    return ive(2, beta) / ive(1, beta)


def exact_2d(beta, area, tiles=40):
    """Twist ratio z for SU(2) on a two-dimensional torus with ``area`` plaquettes. Exact.

    Only surfaces covering the whole torus survive; a surface of spin j costs (I_{2j+1}/I_1)^area,
    and the twist flips the sign of those with half-integer spin.
    """
    n = np.arange(1, tiles + 1)
    cost = (ive(n, beta) / ive(1, beta)) ** area
    return float(np.sum((-1.0) ** (n - 1) * cost) / np.sum(cost))


def wilson_dirac(lat, mass=0.5, breaker=0.0):
    """The quark matrix M(U). ``breaker`` adds i * breaker to the mass, which spoils det M real."""
    one, zero = np.eye(2), np.zeros((2, 2))
    gamma = [np.block([[zero, one], [one, zero]])]
    gamma += [np.block([[zero, -1j * s], [1j * s, zero]]) for s in SIGMA]
    sites = np.arange(lat.size**4).reshape((lat.size,) * 4)
    m = (mass + 4 + 1j * breaker) * np.eye(8 * sites.size, dtype=complex)
    for mu in range(4):
        u = lat.links[mu].reshape(4, -1)
        colour = np.einsum("s,ij->sij", u[0], one) + 1j * np.einsum("as,aij->sij", u[1:], SIGMA)
        for x, y in enumerate(np.roll(sites, -1, mu).ravel()):
            a, b = slice(8 * x, 8 * x + 8), slice(8 * y, 8 * y + 8)
            m[a, b] -= 0.5 * np.kron(np.eye(4) - gamma[mu], colour[x])
            m[b, a] -= 0.5 * np.kron(np.eye(4) + gamma[mu], colour[x].conj().T)
    return m


def ghost_weight(matrix):
    """(det M)^2 / |det M|^2: two quarks and one ghost. Equals 1 exactly when det M is real."""
    sign, _ = np.linalg.slogdet(matrix)
    return complex(sign**2)
