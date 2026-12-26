"""Linear model of a floating wind turbine that is consistent with the sea state.

The hull drag of the example is a quadratic damping matrix Q (AddBQuad in HydroDyn),

    f_d = -O^T Q (|u| u),    u = O v,

with v the six velocities of the platform and O the rotation from the global to the platform axes. Forces on the
platform enter the linear model as generalized forces at the platform reference point through the matrices P (states)
and Py (outputs), dx/dt = A x + P f and y = C x + Py f.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

RHO, G = 1025.0, 9.80665
W_LOW, W_HIGH = 0.03, 1.5          # band of the first-order waves (rad/s)
W_DIFFERENCE = 0.737863            # highest difference frequency of the second-order forces (rad/s)
W_SLOW = 0.5                       # upper limit of the slow part of the drag residual (rad/s)


# ---------------------------------------------------------------- waves and wave forces
def jonswap_gamma(hs: float, tp: float) -> float:
    """Peak-shape parameter of IEC 61400-3."""
    r = tp / np.sqrt(hs)
    return 5.0 if r <= 3.6 else (1.0 if r >= 5.0 else float(np.exp(5.75 - 1.15 * r)))


def jonswap(w: np.ndarray, hs: float, tp: float) -> np.ndarray:
    """One-sided JONSWAP spectrum (m^2 s/rad), zero outside the band of the waves."""
    gamma, wp = jonswap_gamma(hs, tp), 2 * np.pi / tp
    s = np.where(w <= wp, 0.07, 0.09)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        spectrum = (5 / 16 * hs**2 * wp**4 / w**5 * np.exp(-1.25 * (wp / w) ** 4) * (1 - 0.287 * np.log(gamma))
                    * gamma ** np.exp(-0.5 * ((w - wp) / (s * wp)) ** 2))
    return np.where((w >= W_LOW) & (w <= W_HIGH), np.nan_to_num(spectrum), 0.0)


def excitation(path: Path, w: np.ndarray) -> np.ndarray:
    """First-order wave-excitation force per unit wave amplitude (n_w, 6), heading 0, from a WAMIT .3 file."""
    d = np.loadtxt(path)
    d = d[(np.abs(d[:, 1]) < 1e-6) & (d[:, 0] > 0)]
    X = np.zeros((len(w), 6), complex)
    for k in range(6):
        e = d[d[:, 2] == k + 1]
        wk = 2 * np.pi / e[:, 0]
        o = np.argsort(wk)
        X[:, k] = RHO * G * (np.interp(w, wk[o], e[o, 5], right=0) + 1j * np.interp(w, wk[o], e[o, 6], right=0))
    return X


class DifferenceFrequencyForce:
    """Second-order difference-frequency force from a full quadratic transfer function (WAMIT .12d), heading 0."""

    def __init__(self, path: Path) -> None:
        rows = []
        for line in path.read_text(errors="ignore").splitlines():
            t = line.split()
            if len(t) == 9:
                try:
                    rows.append([float(v) for v in t])
                except ValueError:
                    pass
        d = np.array(rows)
        d = d[(d[:, 2] == 0) & (d[:, 3] == 0)]
        self.w = w = np.unique(np.round(2 * np.pi / d[:, 0], 6))
        Q = np.zeros((len(w), len(w), 6), complex)
        filled = np.zeros(Q.shape, bool)
        for r in d:
            i, j = np.argmin(np.abs(w - 2 * np.pi / r[0])), np.argmin(np.abs(w - 2 * np.pi / r[1]))
            Q[i, j, int(r[4]) - 1] = r[7] + 1j * r[8]
            filled[i, j, int(r[4]) - 1] = True
        for k in range(6):                          # Q(w2, w1) = conj Q(w1, w2)
            missing = ~filled[:, :, k] & filled[:, :, k].T
            Q[:, :, k][missing] = np.conj(Q[:, :, k].T[missing])
        self.Q = Q * RHO * G
        self._interp = RegularGridInterpolator((w, w), self.Q, bounds_error=False, fill_value=0.0)

    def mean(self, sea) -> np.ndarray:
        """Mean drift force in the sea with the wave spectrum sea(w)."""
        w = np.linspace(0.05, 3.0, 3000)
        diagonal = np.real(np.array([self.Q[i, i] for i in range(len(self.w))]))
        D = np.column_stack([np.interp(w, self.w, diagonal[:, k], left=0.0, right=0.0) for k in range(6)])
        return 2 * np.trapezoid(sea(w)[:, None] * D, w, axis=0)

    def spectrum(self, sea, mu: np.ndarray) -> np.ndarray:
        """Cross-spectral density (n_mu, 6, 6) of the force at the difference frequencies mu."""
        w = np.linspace(self.w[0], self.w[-1], 1500)
        S = sea(w)
        out = np.zeros((len(mu), 6, 6), complex)
        for m, u in enumerate(mu):
            ok = w + u <= self.w[-1]
            q = self._interp(np.column_stack([w[ok] + u, w[ok]]))
            weight = 8.0 * S[ok] * np.interp(w[ok] + u, w, S) * (w[1] - w[0])
            out[m] = np.einsum("n,nk,nl->kl", weight, q, q.conj())
        return out

    def series(self, elevation: np.ndarray, dt: float) -> np.ndarray:
        """Fourier transform (as numpy.fft.rfft) of the varying part of the force for a wave record."""
        n = len(elevation)
        w = 2 * np.pi * np.fft.rfftfreq(n, dt)
        amplitude = 2 * np.fft.rfft(elevation) / n
        idx = np.nonzero((w >= self.w[0]) & (w <= self.w[-1]))[0]
        F = np.zeros((len(w), 6), complex)
        for mu in range(1, int(W_DIFFERENCE / w[1]) + 1):
            i = idx[idx + mu <= idx[-1]]
            q = self._interp(np.column_stack([w[i + mu], w[i]]))
            F[mu] = 2.0 * (amplitude[i + mu] * np.conj(amplitude[i])) @ q
        return F * n / 2


# ---------------------------------------------------------------- linear model
class LinearModel:
    """State-space model of OpenFAST with the platform forces as inputs."""

    def __init__(self, lin: dict, P: np.ndarray, Py: np.ndarray) -> None:
        self.A, self.C, self.x0 = lin["A"], lin["C"], lin["x0"]
        self.position, self.velocity, self.outputs = lin["position"], lin["velocity"], lin["outputs"]
        self.P, self.Py = P, Py
        self.eigenvalues, self.V = np.linalg.eig(self.A)
        self._VP = np.linalg.solve(self.V, P)

    def states(self, w: np.ndarray, F: np.ndarray) -> np.ndarray:
        """State response (n_w, n_x) to the force F (n_w, 6)."""
        w = np.where(w == 0, 1e-9, w)
        return ((F @ self._VP.T) / (1j * w[:, None] - self.eigenvalues[None, :])) @ self.V.T

    def history(self, X: np.ndarray, n: int, dt: float) -> np.ndarray:
        """State histories (n, n_x) for the transform X of the periodic response, started from rest."""
        periodic = np.fft.irfft(X, n, axis=0)
        c = np.linalg.solve(self.V, periodic[0])
        t = np.arange(n) * dt
        return periodic - np.real((np.exp(np.outer(t, self.eigenvalues)) * c[None, :]) @ self.V.T)

    def velocity_covariance(self, sea, first_order: np.ndarray, w: np.ndarray, difference=None,
                            mu: np.ndarray | None = None) -> np.ndarray:
        """Covariance of the platform velocities in the sea with the wave spectrum sea(w).

        first_order is the wave-excitation force per unit amplitude at w, and difference the spectrum of the
        difference-frequency force at mu.
        """
        H = self.states(w, first_order)[:, self.velocity]
        covariance = np.einsum("w,wi,wj->ij", sea(w) * (w[1] - w[0]), H, H.conj()).real
        if difference is not None:
            R = 1.0 / (1j * mu[:, None] - self.eigenvalues[None, :])
            T = np.einsum("xk,wk,kj->wxj", self.V[self.velocity], R, self._VP)
            covariance += np.einsum("wik,wkl,wjl->ij", T, difference, T.conj()).real * (mu[1] - mu[0])
        return 0.5 * (covariance + covariance.T)

    def platform_modes(self) -> dict[str, tuple[float, float]]:
        """Natural frequency (Hz) and damping ratio of the surge, heave and pitch modes."""
        scale = np.array([1.0, 1.0, 1.0, 50.0, 50.0, 50.0])       # rotations as displacements at a radius of 50 m
        up = np.nonzero(self.eigenvalues.imag > 1e-6)[0]
        shape = np.abs(self.V[self.position][:, up]) * scale[:, None]
        out = {}
        for name, k in (("surge", 0), ("heave", 2), ("pitch", 4)):
            # share of the degree of freedom in the platform motion, for modes that move mainly the platform
            share = shape[k] / np.linalg.norm(shape, axis=0) * (np.abs(self.eigenvalues[up]) < 2 * np.pi * 0.1)
            platform = np.linalg.norm(self.V[self.position + self.velocity][:, up], axis=0) > 0.1
            value = self.eigenvalues[up[np.argmax(share * platform)]]
            out[name] = (abs(value) / (2 * np.pi), -value.real / abs(value))
        return out


def force_matrices(reference: dict, probe: dict, delta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """P and Py from two linearizations that differ by the linear damping diag(delta) of the platform."""
    v = reference["velocity"]
    return -(probe["A"] - reference["A"])[:, v] / delta, -(probe["C"] - reference["C"])[:, v] / delta


# ---------------------------------------------------------------- slow part of the drag residual
def rotation(pitch: float) -> np.ndarray:
    """6 x 6 rotation from the global to the platform axes at the mean pitch angle."""
    c, s = np.cos(pitch), np.sin(pitch)
    R = np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])
    return np.kron(np.eye(2), R)


def drag_residual(v: np.ndarray, Q: np.ndarray, covariance: np.ndarray, pitch: float) -> np.ndarray:
    """Quadratic drag minus its stochastic linearization for the velocity histories v (n, 6)."""
    axes = rotation(pitch)
    gain = np.sqrt(8 / np.pi) * np.sqrt(np.maximum(np.diag(axes @ covariance @ axes.T), 0.0))
    u = v @ axes.T
    return -((np.abs(u) * u - gain * u) @ Q.T) @ axes


def slow_drag_force(model: LinearModel, X: np.ndarray, w: np.ndarray, n: int, dt: float, Q: np.ndarray,
                    covariance: np.ndarray, tolerance: float = 0.01, passes: int = 10) -> np.ndarray:
    """Transform of the slow part of the drag residual, repeated until it agrees with the response it causes."""
    pitch = model.x0[model.position[4]]
    F = np.zeros((len(w), 6), complex)
    for _ in range(passes):
        v = model.history(X + model.states(w, F), n, dt)[:, model.velocity]
        new = np.fft.rfft(drag_residual(v, Q, covariance, pitch), axis=0)
        new[w >= W_SLOW] = 0.0
        new[0] = 0.0
        change = np.linalg.norm(new - F) / np.linalg.norm(new)
        F = new
        if change < tolerance:
            break
    return F
