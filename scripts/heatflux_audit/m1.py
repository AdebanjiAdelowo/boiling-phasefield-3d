"""CPU-only isolated M1 checks. Run from the repository root as a module.

python -m scripts.heatflux_audit.m1
"""
import numpy as np
from scipy.special import expit

from ._common import save, stefan_params
from src.energy import energy_rhs_2d, mdot_from_heatflux_2d, mdot_from_probes_2d
from src.phase_field import ac_rhs_2d
from src.stefan1d import StefanReference


def mirrored_stefan(nx, width=1.5, time=30.0):
    """Reflect a matched-density Stefan half-domain across a heated face."""
    p = stefan_params(2 * nx, lx=0.4, ny=2, eps=width * 0.2 / nx)
    ref = StefanReference(p)
    x = (np.arange(p.Nx) - nx + 0.5) * p.dx
    front = ref.delta(time)
    temperature = ref.temperature(np.abs(x), time)
    phase = expit((front - np.abs(x)) / p.eps)
    exact = 2 * p.rho_v * ref.speed(time)
    fields = [np.broadcast_to(field, (p.Ny, p.Nx)) for field in (temperature, phase)]

    # Finite-volume sensible heat budget of the frozen sharp vapour region.
    # Use exact face flux at the moving boundary and a half-cell Dirichlet
    # wall gradient. The moving-boundary sensible term is zero at T_sat.
    vapour = temperature[nx:][x[nx:] < front]
    wall_flux = p.k_v * (p.T_wall - vapour[0]) / (0.5 * p.dx)
    interface_flux = ref.interface_flux(time)
    flux = np.r_[wall_flux, -p.k_v * np.diff(vapour) / p.dx, interface_flux]
    thermal_capacity = p.rho_v * p.Cp_v * p.dx
    thermal_rhs = (flux[:-1] - flux[1:]) / thermal_capacity
    advanced = vapour + p.dt * thermal_rhs
    sensible_change = 2 * thermal_capacity * np.sum(advanced - vapour)
    budget_residual = sensible_change + 2 * p.dt * (interface_flux - wall_flux)
    exact_budget = (ref.stored_energy(time + p.dt) - ref.stored_energy(time)
                    + ref.latent_energy(time, time + p.dt)
                    - ref.cumulative_wall_heat(time, time + p.dt))

    probe = mdot_from_probes_2d(*fields, p)[0]
    legacy = mdot_from_heatflux_2d(*fields, p)[0]
    # Both interface normals point toward the wall. The transition signs
    # identify the orientations independently of the probe implementation.
    crossings = np.flatnonzero((phase >= 0.5) != (np.roll(phase, -1) >= 0.5))
    directions = np.sign(np.roll(phase, -1)[crossings] - phase[crossings])
    return dict(
        nx_half=nx, dx=p.dx, dy=p.dy, eps=p.eps, time=time,
        dt=p.dt, gamma=None, front=float(front),
        temperature_symmetry=np.max(np.abs(temperature - temperature[::-1])),
        phase_symmetry=np.max(np.abs(phase - phase[::-1])),
        source_symmetry=np.max(np.abs(probe - probe[::-1])),
        crossings=crossings.tolist(), normal_signs=directions.tolist(),
        wall_face_temperature=p.T_wall, wall_fluxes_x=[-wall_flux, wall_flux],
        interface_fluxes_x=[-interface_flux, interface_flux],
        frozen_step_temperature_range=[p.T_sat, max(advanced)],
        wrap_temperature_jump=abs(temperature[0] - temperature[-1]),
        wrap_phase_jump=abs(phase[0] - phase[-1]),
        wall_flux=wall_flux, exact_wall_flux=ref.wall_flux(time),
        interface_flux=interface_flux, exact_rate=exact,
        legacy_ratio=np.sum(legacy) * p.dx / exact,
        probe_ratio=np.sum(probe) * p.dx / exact,
        probe_rate_residual=np.sum(probe) * p.dx - exact,
        frozen_step_energy_residual=budget_residual, exact_energy_residual=exact_budget,
    )


def manufactured(nx, width, geometry, offset=0.37):
    """Piecewise smooth temperatures with exact two-sided normal flux jump."""
    p = stefan_params(nx, lx=0.2, ny=nx, eps=width * 0.2 / nx,
                      k_v=0.005, k_l=0.003)
    axis = (np.arange(nx) + 0.5) * p.dx - 0.1
    x, y = np.meshgrid(axis, axis)
    if geometry == "circle":
        radius = 0.044
        distance = radius - np.hypot(x - offset * p.dx, y)
        area = 2 * np.pi * radius
        region = np.ones_like(x, dtype=bool)
    else:
        angle = np.deg2rad(geometry)
        distance = (x - offset * p.dx) * np.cos(angle) + y * np.sin(angle)
        # A strip of whole rows gives a fixed exact line length. Its interface
        # stays far from all periodic seams, including the probe stencils.
        rows = np.abs(axis) < 0.025
        region = np.broadcast_to(rows[:, None], x.shape) & (np.abs(distance) < 0.035)
        area = np.count_nonzero(rows) * p.dy / np.cos(angle)

    gv, gl = 600.0, 200.0
    phi = expit(distance / p.eps)
    temperature = p.T_sat + np.where(distance >= 0, gv, gl) * distance
    reference = (p.k_v * gv - p.k_l * gl) * area / p.h_lv
    legacy = np.sum(mdot_from_heatflux_2d(temperature, phi, p)[region]) * p.dx * p.dy
    probe = np.sum(mdot_from_probes_2d(temperature, phi, p)[region]) * p.dx * p.dy
    return dict(
        geometry=geometry, n=nx, dx=p.dx, dy=p.dy, eps=p.eps, eps_over_dx=width,
        offset_cells=offset, exact=reference, legacy_ratio=legacy / reference,
        probe_ratio=probe / reference, probe_rate_residual=probe - reference,
        dt=None, gamma=None,
    )


def latent_source_audit(nx=128):
    """Check the constant-property periodic Eq. (11) identity in one step."""
    p = stefan_params(nx, ny=2, gamma=0.0)
    theta = 2 * np.pi * np.arange(nx) / nx
    phase = np.broadcast_to(0.5 + 0.2 * np.cos(theta), (p.Ny, nx))
    vapour_rate = np.broadcast_to(0.01 * (1 + np.sin(theta)), phase.shape)
    zeros = np.zeros_like(phase)
    temperature = zeros + p.T_sat
    full = ac_rhs_2d(phase, zeros, zeros, vapour_rate, p)
    source_free = ac_rhs_2d(phase, zeros, zeros, zeros, p)

    def residual(phase_input):
        thermal_rhs = energy_rhs_2d(temperature, phase, zeros, zeros, phase_input, p)
        return p.dt * np.sum(p.rho_v * (p.Cp_v * thermal_rhs + p.h_lv * full)) * p.dx * p.dy

    return dict(nx=nx, ny=p.Ny, dx=p.dx, dy=p.dy, dt=p.dt, eps=p.eps, gamma=p.gamma,
                rate_mean=float(np.mean(vapour_rate)),
                rho=p.rho_v, Cp=p.Cp_v, h_lv=p.h_lv, u=0, T=p.T_sat,
                boundary_conditions="periodic in both axes",
                error_definition="one-step sensible plus latent energy change, J per metre depth",
                legacy_energy_residual=residual(source_free),
                eq11_energy_residual=residual(full),
                exact_energy_residual=0.0,
                exact_legacy_deficit=p.dt * p.h_lv * 0.01 * p.Lx * p.Ly)


def main():
    rows = []
    for nx in (200, 400, 800):
        for width in (1.0, 1.5, 2.0, 3.0):
            results = [manufactured(nx, width, geometry) for geometry in (0, 30, 45, "circle")]
            for result in results:
                if result["geometry"] != "circle":
                    result["angular_bias"] = result["probe_ratio"] - results[0]["probe_ratio"]
            rows.extend(results)
    save("milestone_1.json", dict(
        description="Eq. (12) heat-flux jump localized by Eq. (2); frozen exact fields.",
        units="SI; planar and circle integrals per unit depth; E1 per wall area",
        error_definition="ratio = integrated numerical rate / exact rate; residual = numerical - exact",
        boundary_conditions="Periodic sampling. Planar integrations use an interior strip. "
                            "E1 has an internal Dirichlet wall at zero and a saturated liquid seam.",
        manufactured_properties=dict(k_v=0.005, k_l=0.003, h_lv=1e4, T_sat=0,
                                     grad_v=600, grad_l=200, circle_radius=0.044,
                                     domain=[0.2, 0.2]),
        stefan_properties=dict(half_length=0.2, rho_v=1, rho_l=1, Cp_v=200, Cp_l=200,
                               k_v=0.005, k_l=0.005, h_lv=1e4, T_sat=0, T_wall=10, u=0),
        stefan=[mirrored_stefan(nx) for nx in (200, 400, 800)],
        manufactured=rows,
        latent_source=latent_source_audit(),
    ))


if __name__ == "__main__":
    main()
