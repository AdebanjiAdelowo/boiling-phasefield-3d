"""Opt-in non-periodic MAC projection for the planar open-outlet case (M20 Stage 2, Amendment C).

Nothing imports this module by default. The periodic FFT path (`pressure.py`, `flow.py`,
`operators.py`, `solver.py`) is untouched.

Grid (domain 0 <= x <= Lx, periodic in y):

* cell-centred potential ``psi`` and sources, shape ``(Ny, Nx)``;
* x-face field ``wx``, shape ``(Ny, Nx + 1)``; face ``f`` sits at ``x = f dx``, so face 0 is the
  wall and face ``Nx`` the outlet;
* y-face field ``wy``, shape ``(Ny, Nx)``; ``wy[j]`` sits between rows ``j - 1`` and ``j`` (periodic).

Boundary conditions: wall ``x = 0`` has zero normal flux (Neumann for ``psi``); outlet
``x = Lx`` has ``psi = 0`` on the face (ghost ``psi_Nx = -psi_{Nx-1}``), so net expansion leaves
through the outlet; ``y`` is periodic.

``D G`` is the compact 5-point Laplacian with those conditions. Its exact eigenbasis is DCT-IV in
``x`` (eigenvalues ``(2 cos((k + 1/2) pi / Nx) - 2) / dx^2``) times Fourier in ``y``. The operator
is nonsingular, so there is no zero-mean compatibility condition and no mode is dropped.

`project` returns ``w = w* - G psi`` with ``D G psi = D w* - S``, hence ``D w = S`` to round-off.
With the Amendment C source ``S = -(rho^{n+1} - rho^n) / dt`` the field is the momentum
``w = rho u``; the face velocity is ``w / rho_f`` (`face_density_x`).
"""
import numpy as np
from scipy import fft


def eigenvalues(nx, ny, dx, dy):
    """Eigenvalues of D G, shape (Ny, Nx): DCT-IV modes in x plus Fourier modes in y."""
    lam_x = (2.0 * np.cos((np.arange(nx) + 0.5) * np.pi / nx) - 2.0) / dx ** 2
    lam_y = (2.0 * np.cos(2.0 * np.pi * np.fft.fftfreq(ny) * ny / ny) - 2.0) / dy ** 2
    return lam_y[:, None] + lam_x[None, :]


def condition_number(nx, ny, dx, dy):
    """kappa = |lambda|_max / |lambda|_min of D G, from the exact eigenvalues."""
    a = np.abs(eigenvalues(nx, ny, dx, dy))
    return float(a.max() / a.min())


def divergence(wx, wy, dx, dy):
    """Cell divergence of a MAC face field."""
    return (wx[:, 1:] - wx[:, :-1]) / dx + (np.roll(wy, -1, axis=0) - wy) / dy


def gradient(psi, dx, dy):
    """MAC face gradient of a cell field with the wall/outlet/periodic conditions."""
    ny, nx = psi.shape
    gx = np.zeros((ny, nx + 1))
    gx[:, 1:nx] = (psi[:, 1:] - psi[:, :-1]) / dx
    gx[:, nx] = -2.0 * psi[:, -1] / dx          # ghost psi_Nx = -psi_{Nx-1}
    gy = (psi - np.roll(psi, 1, axis=0)) / dy
    return gx, gy


def apply_laplacian(psi, dx, dy):
    """D G psi, assembled from the face operators."""
    return divergence(*gradient(psi, dx, dy), dx, dy)


def solve(rhs, dx, dy):
    """Solve D G psi = rhs exactly in the DCT-IV x Fourier eigenbasis."""
    ny, nx = rhs.shape
    lam = eigenvalues(nx, ny, dx, dy)
    a = fft.dct(rhs, type=4, norm="ortho", axis=1)
    a = np.fft.ifft(np.fft.fft(a, axis=0) / lam, axis=0).real
    return fft.dct(a, type=4, norm="ortho", axis=1)


def project(wx_star, wy_star, source, dx, dy):
    """w = w* - G psi with D G psi = D w* - source. Returns (wx, wy, psi)."""
    psi = solve(divergence(wx_star, wy_star, dx, dy) - source, dx, dy)
    gx, gy = gradient(psi, dx, dy)
    wx = wx_star - gx
    wx[:, 0] = 0.0                               # wall: exactly zero normal flux (gx is 0 there)
    return wx, wy_star - gy, psi


def face_density_x(rho):
    """Density on x-faces: wall uses the first cell, interior faces the mean, outlet the last cell."""
    ny, nx = rho.shape
    rf = np.empty((ny, nx + 1))
    rf[:, 0] = rho[:, 0]
    rf[:, 1:nx] = 0.5 * (rho[:, :-1] + rho[:, 1:])
    rf[:, nx] = rho[:, -1]
    return rf
