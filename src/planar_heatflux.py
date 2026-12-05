"""Opt-in planar cut-cell route for run_2d(mode='heat_flux') (M19, EXPERIMENTAL).

Selected only by run_2d(..., planar_cutcell=PlanarCutCellOptions(...)). Defaults are unchanged.

Scope: a transversely uniform planar vapour front on a non-periodic x-domain, with a hot Dirichlet
wall at x = 0 (vapour side) and saturated liquid out to x = Lx; matched densities, zero velocity,
no surface tension. Each row is advanced with the verified planar two-sided cut-cell operator
(TwoSidedStefan1D, M10-M16; the saturated liquid side reduces it exactly to the one-sided M4
operator), the conservative Allen-Cahn update `phase_rhs_1d` with zero end fluxes, and the
normalised logistic source driven by the computed interface flux jump. The thermal geometry of
each row follows its phase-mass front s = dx * sum(phi). The legacy grid-point closure, the
legacy latent source S_t and the periodic wrap are not used. Nothing is clipped or rescaled.

Input contract: phi0 and T0 must be CELL AVERAGES on the cells [i dx, (i+1) dx], with T0 equal to
T_sat beyond the vapour front; the initial front is s0 = dx * sum(phi0). Use `stefan_initial_state`
to build the exact cell-averaged similarity state. Pitfall: node-sampled fields at x = i dx (for
example 0.5 (1 - tanh((x - delta)/(2 eps))) and the similarity temperature evaluated at the nodes)
read as cell averages put the front about half a cell ahead, roughly a 3 % front error at t = 28 s
for Nx = 200 in the Roccon (2025) Sec. 3.2 benchmark.

Temperatures are full-cell averages (T_sat in liquid cells), as in the M4 representation.
"""
from dataclasses import dataclass

import numpy as np

from .cutcell_stefan import similarity_cell_averages, source_kernel
from .stefan1d import PHASE_NORMALS, StefanReference, phase_rhs_1d
from .two_sided_stefan import TwoSidedStefan1D


@dataclass
class PlanarCutCellOptions:
    gamma: float | None = None          # Allen-Cahn mobility [m/s]; None uses SimParams.gamma
    record_times: tuple = ()            # elapsed times [s] at which to record diagnostics
    phase_normal: str = "legacy"        # face normal in phase_rhs_1d (M21, opt-in): legacy, scaled, bounded


def stefan_initial_state(p, t0):
    """Exact cell-averaged initial state (phi0, T0) of the planar one-phase Stefan problem at age t0.

    Uses StefanReference(p): T0 = T_sat + exact full-cell averages of the similarity superheat, and
    phi0 = cell averages of the logistic 1 / (1 + exp((x - c) / eps)), with c chosen by bisection so
    that dx * sum(phi0) equals delta(t0). Both are repeated over the p.Ny identical rows.
    """
    ref = StefanReference(p)
    nx, dx = p.Nx, p.dx
    d0 = float(ref.delta(t0))
    faces = dx * np.arange(nx + 1)

    def averages(c):
        return np.diff(-p.eps * np.logaddexp(0, (c - faces) / p.eps)) / dx

    lo, hi = d0 - 5 * dx, d0 + 5 * dx
    for _ in range(200):
        c = (lo + hi) / 2
        lo, hi = (c, hi) if dx * averages(c).sum() < d0 else (lo, c)
    phi = averages((lo + hi) / 2)
    T = p.T_sat + similarity_cell_averages(ref, dx, nx, t0)
    return np.repeat(phi[None, :], p.Ny, axis=0), np.repeat(T[None, :], p.Ny, axis=0)


def _validate(p, phi0, ux0, uy0, T0, superheated_phase):
    if p.mode != "heat_flux" or superheated_phase != "vapour":
        raise ValueError("planar_cutcell requires vapour-driven heat_flux mode")
    if p.rho_l != p.rho_v:
        raise ValueError("planar_cutcell supports matched densities only")
    if p.sigma != 0:
        raise ValueError("planar_cutcell requires zero surface tension")
    for u in (ux0, uy0):
        if u is not None and np.any(np.asarray(u) != 0):
            raise ValueError("planar_cutcell requires zero initial velocity")
    if T0 is None:
        raise ValueError("planar_cutcell requires an initial temperature field")
    phi0 = np.asarray(phi0, float)
    T0 = np.asarray(T0, float)
    if phi0.ndim != 2 or phi0.shape != T0.shape:
        raise ValueError("phi0 and T0 must be (Ny, Nx) arrays of equal shape")
    if np.any(phi0 != phi0[:1]) or np.any(T0 != T0[:1]):
        raise ValueError("planar_cutcell requires transversely uniform rows")
    return phi0, T0


def run_planar_cutcell(p, phi0, ux0, uy0, T0, superheated_phase, options, callback=None):
    phi0, T0 = _validate(p, phi0, ux0, uy0, T0, superheated_phase)
    ny, nx = phi0.shape
    dx, dt = p.dx, p.dt
    latent = p.rho_v * p.h_lv
    cap = (p.rho_v * p.Cp_v, p.rho_l * p.Cp_l)
    op = TwoSidedStefan1D(nx, dx, (p.k_v, p.k_l), cap, latent)
    gamma = p.gamma if options.gamma is None else options.gamma
    if options.phase_normal not in PHASE_NORMALS:
        raise ValueError(f"Unknown phase_normal {options.phase_normal!r}; expected one of {PHASE_NORMALS}")
    walls = (p.T_wall - p.T_sat, 0.0)

    phi = phi0.copy()
    s = dx * phi.sum(axis=1)
    E = np.zeros((ny, 2, nx))
    E[:, 0, :] = cap[0] * dx * (T0 - p.T_sat)
    faces = dx * np.arange(nx + 1)
    beyond = faces[:-1][None, :] >= s[:, None]
    if np.any(E[:, 0, :][beyond] != 0):
        raise ValueError("Superheat found in cells entirely beyond the vapour front")
    E0, s0, m0 = E.copy(), s.copy(), phi.sum(axis=1).copy()

    n_steps = int(round(p.t_end / dt))
    record = {int(round(t / dt)): float(t) for t in options.record_times}
    wall_heat = np.zeros(ny)
    impulse = np.zeros(ny)
    injected = np.zeros(ny)
    tmin, tmax = float((T0 - p.T_sat).min()), float((T0 - p.T_sat).max())
    reversals = []
    regroup = []
    j_prev = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
    trace_q = np.empty(n_steps)
    trace_s = np.empty(n_steps + 1)
    trace_s[0] = s[0]
    records = []
    max_energy = max_mass = max_impulse = 0.0
    for step in range(n_steps):
        for r in range(ny):
            pre = op.advance(E[r], s[r], s[r], dt, walls)
            sdot = (pre.interface_flux[0] - pre.interface_flux[1]) / latent
            w = source_kernel(phi[r], "logistic")
            mdot_vol = p.rho_v * sdot * w / (dx * w.sum())
            phi[r] = phi[r] + dt * phase_rhs_1d(phi[r], mdot_vol, gamma, p, options.phase_normal)
            s_new = dx * phi[r].sum()
            st = op.advance(E[r], s[r], s_new, dt, walls)
            if s_new < s[r]:
                reversals.append(dict(step=step, row=r, time=(step + 1) * dt, decrease=float(s[r] - s_new)))
            E[r] = st.sensible
            wall_heat[r] += dt * (st.boundary_flux[0] - st.boundary_flux[1])
            impulse[r] += st.motion_mismatch
            injected[r] += dt * sdot
            if r == 0:
                trace_q[step] = st.interface_flux[0]
            s[r] = s_new
        trace_s[step + 1] = s[0]
        j_now = (int(np.floor(s[0] / dx - 0.5)), int(np.floor((nx * dx - s[0]) / dx - 0.5)))
        if j_now != j_prev:
            u = s[0] / dx
            regroup.append(dict(step=step, time=(step + 1) * dt, front=float(s[0]),
                                face_distance=float(abs(u - round(u))), groups_before=list(j_prev),
                                groups_after=list(j_now)))
            j_prev = j_now
        sup = E[:, 0, :] / (cap[0] * dx)
        tmin, tmax = min(tmin, float(sup.min())), max(tmax, float(sup.max()))
        energy = (E.sum(axis=(1, 2)) + latent * s) - (E0.sum(axis=(1, 2)) + latent * s0) - wall_heat
        max_energy = max(max_energy, float(np.max(np.abs(energy))))
        max_mass = max(max_mass, float(np.max(np.abs(dx * (phi.sum(axis=1) - m0) - injected))))
        max_impulse = max(max_impulse, float(np.max(np.abs(impulse))))
        if step + 1 in record:
            crossings = [int(np.count_nonzero(np.diff(row >= 0.5))) for row in phi]
            i = int(np.flatnonzero(np.diff(phi[0] >= 0.5))[0]) if crossings[0] == 1 else None
            centres = (np.arange(nx) + 0.5) * dx
            half = None if i is None else float(centres[i] + dx * (phi[0, i] - 0.5) / (phi[0, i] - phi[0, i + 1]))
            records.append(dict(time=(step + 1) * dt, requested=record[step + 1], front=float(s[0]), half_height=half, crossings=crossings,
                                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                                wall_heat=float(wall_heat[0]), latent=float(latent * (s[0] - s0[0])),
                                sensible=float(E[0].sum() - E0[0].sum()), tmin=tmin, tmax=tmax))
        if callback is not None and (step % p.save_every == 0):
            T = p.T_sat + E[:, 0, :] / (cap[0] * dx)
            callback(step, (step + 1) * dt, dict(phi=phi, ux=np.zeros_like(phi), uy=np.zeros_like(phi), T=T,
                                                 pres=np.zeros_like(phi)))
    T = p.T_sat + E[:, 0, :] / (cap[0] * dx)
    diag = dict(steps=n_steps, gamma=gamma, records=records, regroupings=regroup, reversals=reversals,
                temperature_min_superheat=tmin, temperature_max_superheat=tmax,
                max_energy_residual=max_energy, max_mass_closure=max_mass, max_impulse=max_impulse,
                energy_scale=float(np.max(np.abs(E0.sum(axis=(1, 2)) + latent * s0)) + np.max(np.abs(wall_heat))),
                rows_identical=bool(np.all(phi == phi[:1]) and np.all(E == E[:1])),
                trace_interface_flux=trace_q, trace_front=trace_s, initial_front=float(s0[0]))
    zero = np.zeros_like(phi)
    return dict(phi=phi, ux=zero, uy=zero.copy(), T=T, pres=zero.copy(), t=n_steps * dt, planar_cutcell=diag)
