"""Matched-density, transversely uniform Stefan boundary option for run_2d."""
from dataclasses import dataclass

import numpy as np

from .stefan1d import phase_rhs_1d


@dataclass(frozen=True)
class MirroredStefanOptions:
    # In the comparison mode, keep the same wall and thermal control volumes,
    # replace the interfacial sink by the historical source-free AC sink.
    latent_treatment: str = "interface"
    track_cell_crossings: bool = False
    energy_residual_limit: float | None = None


class MirroredStefan:
    """Advance the motionless mirrored problem and expose per-wall-area budgets."""

    def __init__(self, p, phi, T, ux, uy, options):
        if (p.Nx < 8 or p.Nx % 2 or p.rho_v != p.rho_l
                or p.Cp_v != p.Cp_l or p.sigma != 0
                or np.any(ux) or np.any(uy)):
            raise ValueError(
                "Mirrored Stefan requires an even grid, matched density and heat capacity, "
                "and zero flow and surface tension"
            )
        if phi.shape != (p.Ny, p.Nx) or T.shape != phi.shape:
            raise ValueError("Expected phase and temperature on the 2-D grid")
        if not np.all(phi == phi[0]) or not np.all(T == T[0]):
            raise ValueError("Mirrored Stefan requires transversely uniform fields")
        if not np.isfinite(phi).all() or not np.isfinite(T).all():
            raise ValueError("Mirrored Stefan requires finite initial fields")
        if np.any(T[phi < 0.5] != p.T_sat):
            raise ValueError("Initial liquid must be at saturation")
        if p.dt <= 0 or p.gamma < 0 or p.eps / p.dx <= 0.5:
            raise ValueError("Mirrored Stefan requires dt > 0, gamma >= 0 and eps/dx > 0.5")
        if options.latent_treatment not in ("interface", "legacy"):
            raise ValueError("Unknown mirrored Stefan latent treatment")
        self.p = p
        self.options = options
        self.split = p.Nx // 2
        self.rho_cp = p.rho_v * p.Cp_v
        self.thermal_number = p.k_v * p.dt / (self.rho_cp * p.dx**2)
        self.phase_face_number = 2 * p.gamma * p.dt / p.dx * (p.eps / p.dx + 0.5)
        if self.thermal_number > 1 / 3 or self.phase_face_number > 1:
            raise ValueError("Mirrored Stefan explicit wall or phase diffusion limit exceeded")
        self.initial_mass = self.mass(phi)
        self.initial_sensible = self.sensible(T)
        self.mass_input = np.zeros(2)
        self.wall_heat = np.zeros(2)
        self.interface_heat = np.zeros(2)
        self.legacy_heat = np.zeros(2)
        self.saturation_remap_heat = np.zeros(2)
        self.min_temperature = float(T.min())
        self.max_temperature = float(T.max())
        self.min_phase = float(phi.min())
        self.max_phase = float(phi.max())
        hot = phi >= 0.5
        self.min_vapour_temperature = float(T[hot].min()) if np.any(hot) else p.T_sat
        self.max_source_step = 0.0
        self.status = "complete"
        self.cell_crossings = []

    def halves(self, field):
        return field[0, :self.split][::-1], field[0, self.split:]

    def mass(self, phi):
        return self.p.rho_v * self.p.dx * np.array([v.sum() for v in self.halves(phi)])

    def sensible(self, T):
        return self.rho_cp * self.p.dx * np.array(
            [np.sum(v - self.p.T_sat) for v in self.halves(T)]
        )

    def step(self, phi, T, mdot):
        p = self.p
        self.cell_crossings = []
        new_phase, new_temperature = np.empty_like(phi), np.empty_like(T)
        halves = zip(self.halves(phi), self.halves(T), self.halves(mdot),
                     self.halves(new_phase), self.halves(new_temperature))
        contributions = []
        for side, (a, temp, rate, a_next, temp_next) in enumerate(halves):
            vapour = a >= 0.5
            count = np.count_nonzero(vapour)
            if not 4 <= count < a.size - 3 or not np.all(vapour[:count]):
                self.status = "stopped: interface geometry lost"
                return phi, T
            phase_rhs = phase_rhs_1d(a, rate, p.gamma, p)
            a_next[:] = a + p.dt * phase_rhs
            total_rate = rate.sum() * p.dx
            q_wall = p.k_v * (p.T_wall - temp[0]) / (0.5 * p.dx)
            q_interface = p.h_lv * total_rate if self.options.latent_treatment == "interface" else 0.0
            front_fraction = (a[count - 1] - 0.5) / (a[count - 1] - a[count])
            flux = np.r_[q_wall, -p.k_v * np.diff(temp[:count]) / p.dx, q_interface]
            # Shift the sink by one cell into vapour and interpolate between
            # the two upstream cell centres as the front travels.
            flux[-2] += (1.0 - front_fraction) * q_interface
            temp_next[:] = temp
            temp_next[:count] += p.dt * (flux[:-1] - flux[1:]) / (self.rho_cp * p.dx)
            legacy_heat = 0.0
            if self.options.latent_treatment == "legacy":
                source = -(p.h_lv / p.Cp_v) * (phase_rhs - rate / p.rho_v)
                temp_next[:count] += p.dt * source[:count]
                legacy_heat = p.dt * self.rho_cp * p.dx * source[:count].sum()

            # Cells leaving the vapour carry a discrete sensible-energy
            # increment. Report this separately from the physical wall heat.
            cold = a_next < 0.5
            remap_heat = self.rho_cp * p.dx * np.sum(p.T_sat - temp_next[cold])
            temp_next[cold] = p.T_sat
            if self.options.track_cell_crossings:
                for cell in np.flatnonzero(vapour == cold):
                    self.cell_crossings.append(dict(
                        side=side, cell=int(cell), direction=-1 if cold[cell] else 1,
                        cell_distance=(cell + 0.5) * p.dx,
                        phase_before=float(a[cell]), phase_after=float(a_next[cell]),
                        temperature_before=float(temp[cell]), temperature_after=float(temp_next[cell]),
                    ))
            contributions.append((p.dt * total_rate, p.dt * q_wall,
                                  p.dt * q_interface, legacy_heat, remap_heat))

        new_phase[:] = new_phase[0]
        new_temperature[:] = new_temperature[0]
        mass_input, wall_heat, interface_heat, legacy_heat, remap_heat = np.asarray(contributions).T
        self.mass_input += mass_input
        self.wall_heat += wall_heat
        self.interface_heat += interface_heat
        self.legacy_heat += legacy_heat
        self.saturation_remap_heat += remap_heat
        self.max_source_step = max(self.max_source_step, float(np.max(np.abs(mdot))) * p.dt / p.rho_v)
        self.min_temperature = min(self.min_temperature, float(new_temperature.min()))
        self.max_temperature = max(self.max_temperature, float(new_temperature.max()))
        self.min_phase = min(self.min_phase, float(new_phase.min()))
        self.max_phase = max(self.max_phase, float(new_phase.max()))
        hot = new_phase >= 0.5
        if np.any(hot):
            self.min_vapour_temperature = min(self.min_vapour_temperature, float(new_temperature[hot].min()))
        if not np.isfinite(new_phase).all() or not np.isfinite(new_temperature).all():
            self.status = "stopped: nonfinite fields"
        elif np.count_nonzero((new_phase[0] >= 0.5) != (np.roll(new_phase[0], -1) >= 0.5)) != 2:
            self.status = "stopped: interface geometry lost"
        elif self.min_phase < -1e-4 or self.max_phase > 1 + 1e-4:
            self.status = "stopped: phase left its physical range"
        elif self.min_temperature < p.T_sat - 0.01 * (p.T_wall - p.T_sat):
            self.status = "stopped: temperature undershoot"
        elif self.max_temperature > p.T_wall + 0.01 * (p.T_wall - p.T_sat):
            self.status = "stopped: wall temperature exceeded"
        return new_phase, new_temperature

    def diagnostics(self, phi, T, mdot):
        dm = self.mass(phi) - self.initial_mass
        ds = self.sensible(T) - self.initial_sensible
        return {
            "status": self.status,
            "rate": self.p.dx * np.array([v.sum() for v in self.halves(mdot)]),
            "mass_change": dm,
            "mass_input": self.mass_input.copy(),
            "mass_residual": dm - self.mass_input,
            "sensible_change": ds,
            "wall_heat": self.wall_heat.copy(),
            "interface_heat": self.interface_heat.copy(),
            "legacy_heat": self.legacy_heat.copy(),
            "saturation_remap_heat": self.saturation_remap_heat.copy(),
            "energy_update_residual": ds - self.wall_heat + self.interface_heat
                                      - self.legacy_heat - self.saturation_remap_heat,
            "physical_energy_residual": ds + self.p.h_lv * dm - self.wall_heat,
            "gamma": self.p.gamma,
            "phase_diffusion_number": self.p.gamma * self.p.eps * self.p.dt / self.p.dx**2,
            "thermal_diffusion_number": self.thermal_number,
            "phase_face_number": self.phase_face_number,
            "max_source_step": self.max_source_step,
            "temperature_min_seen": self.min_temperature,
            "temperature_max_seen": self.max_temperature,
            "vapour_temperature_min_seen": self.min_vapour_temperature,
            "phase_min_seen": self.min_phase,
            "phase_max_seen": self.max_phase,
            "phase_clipping": 0.0,
            "velocity_rescaling": 0.0,
        }
