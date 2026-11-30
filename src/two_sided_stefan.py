"""Opt-in isolated planar thermal operator with independently prescribed motion."""
from dataclasses import dataclass

import numpy as np

from .cutcell_stefan import CutCellStefan1D


@dataclass(frozen=True)
class ThermalStep:
    sensible: np.ndarray
    boundary_flux: tuple[float, float]
    interface_flux: tuple[float, float]
    stefan_velocity: float
    motion_mismatch: float
    local_residual: float


class TwoSidedStefan1D:
    """Advance two phase sensible inventories (J/m²) on the same physical grid.

    Phase 1 lies on the left and carries the positive latent inventory.
    All reported fluxes point along +x. Endpoint temperatures are relative
    to saturation. Both interface positions are supplied by the caller.
    """

    def __init__(self, cells, dx, conductivity, capacity, latent):
        self.cells = cells
        self.dx = dx
        self.length = cells * dx
        self.conductivity = tuple(conductivity)
        self.capacity = tuple(capacity)
        self.latent = latent
        params = (dx, latent, *self.conductivity, *self.capacity)
        if (cells < 4 or len(self.conductivity) != 2 or len(self.capacity) != 2
                or not all(np.isfinite(v) and v > 0 for v in params)):
            raise ValueError("Expected positive finite properties for two phases")
        self.step_limit = 0.09375 * dx**2 * min(
            c / k for c, k in zip(self.capacity, self.conductivity)
        )

    def advance(self, sensible, position, next_position, dt, boundary_temperature):
        """Perform one prescribed-geometry conduction step and expose its balance."""
        if sensible.shape != (2, self.cells):
            raise ValueError("Expected two sensible inventories on the physical grid")
        if not 0 < dt <= self.step_limit:
            raise ValueError("Time step exceeds the merged-cell positivity limit")
        result = np.empty_like(sensible, dtype=float)
        boundary_flux, interface_flux = [], []
        local_residual = 0.0

        for phase, orientation, old, new in (
            (0, 1, position, next_position),
            (1, -1, self.length - position, self.length - next_position),
        ):
            k, c = self.conductivity[phase], self.capacity[phase]
            operator = CutCellStefan1D(self.dx, k, c, self.latent, boundary_temperature[phase])
            next_group, _ = operator.control_volume(new)
            if not 0 < old < self.length or not 0 < new < self.length:
                raise ValueError("Interface must remain in the interior")
            energy = sensible[phase, ::orientation]
            updated, _, flux, _ = operator.advance(
                energy / (c * self.dx), old, dt, delta_new=new
            )
            updated = updated * (c * self.dx)
            result[phase, ::orientation] = updated
            boundary_flux.append(orientation * flux.q_wall)
            interface_flux.append(orientation * flux.q_interface)

            # The remapped union is one control volume; all others stay fixed.
            group = min(flux.j, next_group)
            fixed = updated[:group] - energy[:group] - dt * (
                flux.faces[:group] - flux.faces[1:group + 1]
            )
            merged = np.sum(updated[group:] - energy[group:]) - dt * (
                flux.faces[group] - flux.q_interface
            )
            local_residual = max(local_residual, np.max(np.abs(fixed), initial=0.0), abs(merged))

        jump = interface_flux[0] - interface_flux[1]
        return ThermalStep(
            result, tuple(boundary_flux), tuple(interface_flux), jump / self.latent,
            self.latent * (next_position - position) - dt * jump, float(local_residual)
        )
