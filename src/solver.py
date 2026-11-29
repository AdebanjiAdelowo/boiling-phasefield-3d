"""Main time-integration loop — couples all physics modules.

Time-stepping follows Roccon (2025) Section 2.5:
  1. Advance Allen-Cahn  φ (explicit Euler)
  2. Advance energy      T (explicit Euler)
  3. Advance Navier-Stokes  u via projection-correction
"""
from functools import partial

import numpy as np
from .params import SimParams
from .phase_field import ac_rhs_2d, ac_rhs_3d, mdot_volumetric
from .flow import ns_step_2d, ns_step_3d
from .energy import energy_rhs_2d, energy_rhs_3d, mdot_from_heatflux_2d, mdot_from_probes_2d
from .mirrored_stefan import MirroredStefan


def run_2d(p: SimParams, phi0, ux0=None, uy0=None, T0=None,
           callback=None, superheated_phase='vapour', *,
           heat_flux_closure='legacy', mirrored_stefan=None, planar_cutcell=None):
    """
    2-D boiling simulation.

    Parameters
    ----------
    p                 : SimParams
    phi0              : (Ny, Nx)  initial phase-field
    ux0, uy0          : (Ny, Nx)  initial velocity  [default: zero]
    T0                : (Ny, Nx)  initial temperature  [default: T_sat everywhere]
    callback          : callable(step, t, state) called every p.save_every steps
                        state = dict(phi, ux, uy, T, pres)
    superheated_phase : 'vapour' or 'liquid' — which phase is superheated
                        (controls which phase is held at T_sat)
    heat_flux_closure : 'legacy' or 'probe'; selects the rate in heat_flux mode
    mirrored_stefan   : optional MirroredStefanOptions for the motionless,
                        transversely uniform wall-bounded benchmark.
                        This option handles wall and interfacial fluxes.
                        The periodic path retains its legacy energy equation
                        with either rate closure.
    planar_cutcell    : optional PlanarCutCellOptions (src.planar_heatflux, M19,
                        experimental). Selects a separate opt-in route for a
                        transversely uniform planar vapour front with a hot wall
                        at x = 0 and saturated liquid to x = Lx, using the planar
                        two-sided cut-cell operator. Matched densities only.
                        None (default) leaves this function unchanged.

    Returns
    -------
    dict with final fields {'phi', 'ux', 'uy', 'T', 'pres', 't'}
    """
    if planar_cutcell is not None:
        if mirrored_stefan is not None or heat_flux_closure != "legacy":
            raise ValueError("planar_cutcell cannot be combined with mirrored_stefan or a closure choice")
        from .planar_heatflux import run_planar_cutcell
        return run_planar_cutcell(p, phi0, ux0, uy0, T0, superheated_phase, planar_cutcell, callback)
    rates = {"legacy": mdot_from_heatflux_2d, "probe": mdot_from_probes_2d}
    if heat_flux_closure not in rates:
        raise ValueError("Unknown 2-D heat-flux closure")
    if mirrored_stefan is not None and (p.mode != "heat_flux" or superheated_phase != "vapour"):
        raise ValueError("Mirrored Stefan requires vapour-driven heat_flux mode")

    phi  = phi0.copy()
    ux   = np.zeros_like(phi) if ux0 is None else ux0.copy()
    uy   = np.zeros_like(phi) if uy0 is None else uy0.copy()
    T    = np.full_like(phi, p.T_sat, dtype=float) if T0 is None else T0.copy()
    pres = np.zeros_like(phi)

    wall = None
    if mirrored_stefan is not None:
        phi = phi.astype(float, copy=False)
        T = T.astype(float, copy=False)
        wall = MirroredStefan(p, phi, T, ux, uy, mirrored_stefan)
    rate_for = rates[heat_flux_closure]
    if wall is not None and heat_flux_closure == "probe":
        # Sample upstream of the two cells sharing the latent heat flux.
        rate_for = partial(rate_for, probe_cells=2.0)
    n_steps = int(round(p.t_end / p.dt))
    t = 0.0
    first_bound_violation = None

    print(f"2-D boiling simulation  |  grid {p.Nx}×{p.Ny}  |  "
          f"dt={p.dt:.2e} s  |  {n_steps} steps  |  mode='{p.mode}'")

    for step in range(n_steps):

        # ── 1. Vaporisation rate ──────────────────────────────────────────────
        if p.mode == 'prescribed':
            mdot_vol = mdot_volumetric(phi, p.mdot_surf, p.eps)
        elif wall is not None and wall.cutcell:
            mdot_vol = wall.interface_rate(phi, T)
        else:
            mdot_vol = rate_for(T, phi, p)

        if wall is not None:
            phi_new, T_new = wall.step(phi, T, mdot_vol)
            if phi_new is not phi:
                phi, T = phi_new, T_new
                t = (step + 1) * p.dt
            if wall.options.track_cell_crossings and first_bound_violation is None:
                tol = 1e-8
                checks = ((wall.min_temperature < p.T_sat - tol, T, np.argmin, "temperature_min"),
                          (wall.max_temperature > p.T_wall + tol, T, np.argmax, "temperature_max"),
                          (wall.min_phase < -tol, phi, np.argmin, "phase_min"),
                          (wall.max_phase > 1 + tol, phi, np.argmax, "phase_max"))
                for exceeded, field, extremum, metric in checks:
                    if exceeded:
                        cell = int(extremum(field[0]))
                        first_bound_violation = dict(elapsed=t, metric=metric, cell=cell,
                                                     value=float(field[0, cell]),
                                                     x=(cell + 0.5 - wall.split) * p.dx)
                        break
            index = step + 1 if wall.options.track_cell_crossings else step
            sample = (index % p.save_every == 0 or step in (0, n_steps - 1)
                      or wall.status != "complete" or wall.cell_crossings)
            limit = wall.options.energy_residual_limit
            if sample and (callback is not None or limit is not None):
                budgets = wall.diagnostics(phi, T, mdot_vol)
                if limit is not None and np.max(np.abs(budgets["physical_energy_residual"])) > limit:
                    wall.status = budgets["status"] = "stopped: physical energy residual limit"
                if wall.options.track_cell_crossings:
                    budgets["cell_crossings"] = wall.cell_crossings
                    budgets["first_bound_violation"] = first_bound_violation
                if callback is not None:
                    callback(step, t, dict(phi=phi, ux=ux, uy=uy, T=T, pres=pres, budgets=budgets))
            if wall.status != "complete":
                break
            continue

        # ── 2. Allen-Cahn (Eq. 14) ────────────────────────────────────────────
        A    = ac_rhs_2d(phi, ux, uy, mdot_vol, p)
        phi_new = np.clip(phi + p.dt * A, 0.0, 1.0)

        # ── 3. Energy equation (Eq. 15) ───────────────────────────────────────
        if p.mode == 'heat_flux':
            # ac_rhs for energy source excludes the phase-change source term
            A_no_src = ac_rhs_2d(phi, ux, uy, np.zeros_like(mdot_vol), p)
            B = energy_rhs_2d(T, phi, ux, uy, A_no_src, p)
            T_new = T + p.dt * B
            # Enforce T_sat in the non-superheated phase
            if superheated_phase == 'vapour':
                T_new = np.where(phi_new < 0.5, p.T_sat, T_new)
            else:
                T_new = np.where(phi_new > 0.5, p.T_sat, T_new)
        else:
            T_new = T

        # ── 4. Navier-Stokes (Eqs. 16-20) ────────────────────────────────────
        ux_new, uy_new, pres = ns_step_2d(phi_new, phi, ux, uy, mdot_vol, p)

        # Clamp velocity to prevent blow-up in explicit scheme
        u_max = np.sqrt(np.max(ux_new**2 + uy_new**2) + 1e-30)
        u_lim = p.Lx / p.dt          # ~ 1 grid cell per step
        if u_max > u_lim:
            ux_new *= u_lim / u_max
            uy_new *= u_lim / u_max

        phi, ux, uy, T = phi_new, ux_new, uy_new, T_new
        t += p.dt

        if callback is not None and (step % p.save_every == 0):
            callback(step, t, dict(phi=phi, ux=ux, uy=uy, T=T, pres=pres))

    print(f"Done.  t_final = {t:.6f} s")
    result = dict(phi=phi, ux=ux, uy=uy, T=T, pres=pres, t=t)
    if wall is not None:
        final_rate = rate_for(T, phi, p) if wall.status == "complete" else mdot_vol
        result["budgets"] = wall.diagnostics(phi, T, final_rate)
    return result


def run_3d(p: SimParams, phi0, ux0=None, uy0=None, uz0=None, T0=None,
           callback=None, superheated_phase='vapour'):
    """
    3-D boiling simulation.  Mirrors run_2d with an extra z-velocity component.

    Parameters
    ----------
    phi0            : (Nz, Ny, Nx)
    ux0, uy0, uz0   : (Nz, Ny, Nx)  [default: zero]
    T0              : (Nz, Ny, Nx)  [default: T_sat]
    """
    phi  = phi0.copy()
    ux   = np.zeros_like(phi) if ux0 is None else ux0.copy()
    uy   = np.zeros_like(phi) if uy0 is None else uy0.copy()
    uz   = np.zeros_like(phi) if uz0 is None else uz0.copy()
    T    = np.full_like(phi, p.T_sat, dtype=float) if T0 is None else T0.copy()
    pres = np.zeros_like(phi)

    n_steps = int(round(p.t_end / p.dt))
    t = 0.0

    print(f"3-D boiling simulation  |  grid {p.Nx}×{p.Ny}×{p.Nz}  |  "
          f"dt={p.dt:.2e} s  |  {n_steps} steps")

    for step in range(n_steps):

        if p.mode == 'prescribed':
            mdot_vol = mdot_volumetric(phi, p.mdot_surf, p.eps)
        elif wall is not None and wall.cutcell:
            mdot_vol = wall.interface_rate(phi, T)
        else:
            raise NotImplementedError("heat_flux mode for 3-D: implement probe method")

        A       = ac_rhs_3d(phi, ux, uy, uz, mdot_vol, p)
        phi_new = np.clip(phi + p.dt * A, 0.0, 1.0)

        if p.mode == 'heat_flux':
            A_ns = ac_rhs_3d(phi, ux, uy, uz, np.zeros_like(mdot_vol), p)
            B    = energy_rhs_3d(T, phi, ux, uy, uz, A_ns, p)
            T_new = T + p.dt * B
            if superheated_phase == 'vapour':
                T_new = np.where(phi_new < 0.5, p.T_sat, T_new)
            else:
                T_new = np.where(phi_new > 0.5, p.T_sat, T_new)
        else:
            T_new = T

        ux_new, uy_new, uz_new, pres = ns_step_3d(
            phi_new, phi, ux, uy, uz, mdot_vol, p)

        phi, ux, uy, uz, T = phi_new, ux_new, uy_new, uz_new, T_new
        t += p.dt

        if callback is not None and (step % p.save_every == 0):
            callback(step, t, dict(phi=phi, ux=ux, uy=uy, uz=uz, T=T, pres=pres))

    print(f"Done.  t_final = {t:.6f} s")
    return dict(phi=phi, ux=ux, uy=uy, uz=uz, T=T, pres=pres, t=t)
