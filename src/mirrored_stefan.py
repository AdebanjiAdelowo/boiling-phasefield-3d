"""Matched-density, transversely uniform Stefan boundary option for run_2d."""
from dataclasses import dataclass

import numpy as np

from .cutcell_stefan import SOURCE_KERNELS, CutCellStefan1D, source_kernel
from .stefan1d import phase_rhs_1d


@dataclass(frozen=True)
class MirroredStefanOptions:
    # In the comparison mode, keep the same wall and thermal control volumes,
    # replace the interfacial sink by the historical source-free AC sink.
    latent_treatment: str = "interface"
    track_cell_crossings: bool = False
    energy_residual_limit: float | None = None
    # "legacy" keeps the M2 cell-centred thermal stencil. "cutcell" selects the
    # experimental M4 sharp-interface moving cut-cell operator, a benchmark
    # operator that is NOT a discretisation of the diffuse Eqs. (9)-(11).
    thermal_operator: str = "legacy"
    cut_alpha_min: float = 0.5
    # Localisation of the shared interface mass flux in the cut-cell phase
    # source. Default since M7: "logistic", the normalised phi (1 - phi)
    # weight, verified (M6) only for the matched-density planar one-phase
    # Stefan benchmark. "central" (|phi_{i+1} - phi_{i-1}|) reproduces M4-M6
    # central-kernel results bit for bit. Ignored on the legacy pathway.
    cut_source_kernel: str = "logistic"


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
        if options.thermal_operator not in ("legacy", "cutcell"):
            raise ValueError("Unknown mirrored Stefan thermal operator")
        self.cutcell = options.thermal_operator == "cutcell"
        if options.cut_source_kernel not in SOURCE_KERNELS:
            raise ValueError("Unknown cut-cell source kernel")
        if self.cutcell:
            if options.latent_treatment != "interface":
                raise ValueError("The cut-cell operator owns the latent flux")
            # Cells wholly beyond the conservative vapour volume are liquid.
            for a, temp in zip(field_halves(phi, p.Nx // 2), field_halves(T, p.Nx // 2)):
                beyond = p.dx * np.arange(a.size) >= p.dx * a.sum()
                if np.any(temp[beyond] != p.T_sat):
                    raise ValueError("Initial liquid must be at saturation")
        elif np.any(T[phi < 0.5] != p.T_sat):
            raise ValueError("Initial liquid must be at saturation")
        if p.dt <= 0 or p.gamma < 0 or p.eps / p.dx <= 0.5:
            raise ValueError("Mirrored Stefan requires dt > 0, gamma >= 0 and eps/dx > 0.5")
        if options.latent_treatment not in ("interface", "legacy"):
            raise ValueError("Unknown mirrored Stefan latent treatment")
        self.p = p
        self.options = options
        self.operator = CutCellStefan1D(
            p.dx, p.k_v, p.rho_v * p.Cp_v, p.rho_v * p.h_lv, p.T_wall - p.T_sat,
            alpha_min=options.cut_alpha_min) if self.cutcell else None
        self.split = p.Nx // 2
        self.rho_cp = p.rho_v * p.Cp_v
        self.thermal_number = p.k_v * p.dt / (self.rho_cp * p.dx**2)
        self.phase_face_number = 2 * p.gamma * p.dt / p.dx * (p.eps / p.dx + 0.5)
        if self.thermal_number > 1 / 3 or self.phase_face_number > 1:
            raise ValueError("Mirrored Stefan explicit wall or phase diffusion limit exceeded")
        if self.cutcell and p.dt > self.operator.local_step_limit():
            raise ValueError("Cut-cell interface control volume positivity limit exceeded")
        self._pending = None
        self.cut_events = dict(split=0, merge=0)
        self.min_icv_temperature = np.inf
        self.max_volume_mismatch = 0.0
        self.max_front_volume_gap = 0.0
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
        return field_halves(field, self.split)

    def interface_rate(self, phi, T):
        """Cut-cell mode: volumetric rate carrying the shared interface flux.

        Per half, q_G / h_lv is distributed over |grad phi| so that dx sum(M)
        equals the interface mass flux exactly.
        """
        p = self.p
        rate = np.zeros_like(phi, dtype=float)
        pending = []
        for a, temp, out in zip(self.halves(phi), self.halves(T), self.halves(rate)):
            delta = p.dx * a.sum()
            fluxes = self.operator.fluxes(temp - p.T_sat, delta)
            kernel = source_kernel(a, self.options.cut_source_kernel)
            out[:] = fluxes.q_interface / p.h_lv * kernel / (p.dx * kernel.sum())
            pending.append((delta, fluxes))
        rate[:] = rate[0]
        self._pending = (id(phi), id(T), pending)
        return rate

    def mass(self, phi):
        return self.p.rho_v * self.p.dx * np.array([v.sum() for v in self.halves(phi)])

    def sensible(self, T):
        return self.rho_cp * self.p.dx * np.array(
            [np.sum(v - self.p.T_sat) for v in self.halves(T)]
        )

    def step(self, phi, T, mdot):
        if self.cutcell:
            return self._step_cutcell(phi, T, mdot)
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

        return self._finish(phi, T, mdot, new_phase, new_temperature, contributions)

    def _step_cutcell(self, phi, T, mdot):
        """M4 path: conservative phase update and the shared cut-cell flux."""
        p = self.p
        self.cell_crossings = []
        if self._pending is None or self._pending[:2] != (id(phi), id(T)):
            self.interface_rate(phi, T)
        pending = self._pending[2]
        self._pending = None
        new_phase, new_temperature = np.empty_like(phi), np.empty_like(T)
        halves = zip(self.halves(phi), self.halves(T), self.halves(mdot),
                     self.halves(new_phase), self.halves(new_temperature), pending)
        contributions = []
        for side, (a, temp, rate, a_next, temp_next, (delta, fluxes)) in enumerate(halves):
            vapour = a >= 0.5
            count = np.count_nonzero(vapour)
            if not 4 <= count < a.size - 3 or not np.all(vapour[:count]):
                self.status = "stopped: interface geometry lost"
                return phi, T
            a_next[:] = a + p.dt * phase_rhs_1d(a, rate, p.gamma, p)
            total_rate = rate.sum() * p.dx
            # The thermal cut follows the conservative phase-field vapour volume.
            delta_new = p.dx * a_next.sum()
            expected = delta + p.dt * fluxes.q_interface / (p.rho_v * p.h_lv)
            self.max_volume_mismatch = max(self.max_volume_mismatch, abs(delta_new - expected))
            theta, _, _, events = self.operator.advance(
                temp - p.T_sat, delta, p.dt, delta_new=delta_new, fluxes=fluxes)
            temp_next[:] = theta + p.T_sat
            for key in events:
                self.cut_events[key] += events[key]
            self.min_icv_temperature = min(self.min_icv_temperature, fluxes.theta_icv)
            midpoint = np.flatnonzero(a_next < 0.5)[0]
            front = (midpoint - 1 + (a_next[midpoint - 1] - 0.5)
                     / (a_next[midpoint - 1] - a_next[midpoint]) + 0.5) * p.dx
            self.max_front_volume_gap = max(self.max_front_volume_gap, abs(front - delta_new))
            cold = a_next < 0.5
            if self.options.track_cell_crossings:
                for cell in np.flatnonzero(vapour == cold):
                    self.cell_crossings.append(dict(
                        side=side, cell=int(cell), direction=-1 if cold[cell] else 1,
                        cell_distance=(cell + 0.5) * p.dx,
                        phase_before=float(a[cell]), phase_after=float(a_next[cell]),
                        temperature_before=float(temp[cell]), temperature_after=float(temp_next[cell]),
                    ))
            q_interface = p.h_lv * total_rate
            contributions.append((p.dt * total_rate, p.dt * fluxes.q_wall,
                                  p.dt * q_interface, 0.0, 0.0))
        return self._finish(phi, T, mdot, new_phase, new_temperature, contributions)

    def _finish(self, phi, T, mdot, new_phase, new_temperature, contributions):
        p = self.p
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
            **({"cut_events": dict(self.cut_events),
                "icv_temperature_min_seen": self.min_icv_temperature,
                "max_volume_flux_mismatch": self.max_volume_mismatch,
                "max_front_volume_gap": self.max_front_volume_gap,
                "vapour_volume": self.p.dx * np.array([v.sum() for v in self.halves(phi)])}
               if self.cutcell else {}),
        }


def field_halves(field, split):
    """Left half reversed (wall first) and right half of the first row."""
    return field[0, :split][::-1], field[0, split:]
