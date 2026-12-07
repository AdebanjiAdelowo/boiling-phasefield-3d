"""Opt-in planar M11 coupling, isolated from the general solver."""
import json
import signal
from time import process_time

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from ._common import provenance
from .m5 import phase_rhs_batch
from .m11 import OFFSETS, OUT, refinement, run, save
from .neumann import LATENT
from src.cutcell_stefan import source_kernel


class PlanarCoupling:
    """Two phase-field rows: thermal rate and a prescribed-rate comparator."""

    def __init__(self, faces, position, initial_speed):
        self.dx = faces[1] - faces[0]
        self.x = (faces[1:] + faces[:-1]) / 2
        epsilon = 1.5 * self.dx
        self.eps = np.full(2, epsilon)
        self.gamma = np.full(2, initial_speed)
        centre = brentq(lambda c: self.dx * expit((c - self.x) / epsilon).sum() - position,
                       position - self.dx, position + self.dx, xtol=5e-16)
        self.phi = np.repeat(expit((centre - self.x) / epsilon)[None, :], 2, axis=0)
        self.initial_mass = self.dx * self.phi.sum(axis=1)
        self.injected = np.zeros(2)
        self.max_mass_error = 0.0
        self.range = [self.phi.min(), self.phi.max()]
        self.max_crossing_count_error = 0

    def advance(self, operator, energy, position, dt, boundary, exact_flux):
        # Read the flux jump at the current geometry. The predictor state is discarded.
        current = operator.advance(energy, position, position, dt, boundary)
        speed = np.array([current.stefan_velocity, (exact_flux[0] - exact_flux[1]) / LATENT])
        weights = source_kernel(self.phi, "logistic")
        source = speed[:, None] * weights / (self.dx * weights.sum(axis=1)[:, None])
        self.phi += dt * phase_rhs_batch(self.phi, source, self.gamma, self.eps, self.dx)
        self.injected += dt * speed
        mass = self.dx * self.phi.sum(axis=1)
        self.max_mass_error = max(self.max_mass_error, float(np.max(abs(mass - self.initial_mass - self.injected))))
        self.range = [min(self.range[0], self.phi.min()), max(self.range[1], self.phi.max())]
        crossings = np.count_nonzero(np.diff(self.phi >= 0.5, axis=1), axis=1)
        self.max_crossing_count_error = max(self.max_crossing_count_error, int(np.max(abs(crossings - 1))))
        return mass[0]

    def summary(self, numerical_position, exact_position, exact_displacement, dx):
        def half_height(row):
            ids = np.flatnonzero(np.diff(row >= 0.5))
            if len(ids) != 1:
                return None
            i = ids[0]
            return float(self.x[i] + dx * (0.5 - row[i]) / (row[i + 1] - row[i]))

        coupled_half, comparator_half = [half_height(row) for row in self.phi]
        comparator_mass = dx * self.phi[1].sum()
        e1 = None if coupled_half is None else coupled_half - exact_position
        e2 = numerical_position - exact_position
        return dict(e1_m=e1, e2_m=e2, coupled_half_height=coupled_half, coupled_mass_front=numerical_position,
                    comparator_half_height=comparator_half, comparator_mass_front=comparator_mass,
                    coupled_shape_offset_m=None if coupled_half is None else coupled_half - numerical_position,
                    comparator_shape_offset_m=None if comparator_half is None else comparator_half - comparator_mass,
                    max_phase_mass_error_m=self.max_mass_error, phase_range=self.range,
                    phase_checks=dict(phase_bounds=self.range[0] >= -1e-8 and self.range[1] <= 1 + 1e-8,
                                      single_crossing=self.max_crossing_count_error == 0,
                                      mass_balance=self.max_mass_error <= 1e-11,
                                      front_E1=e1 is not None and abs(e1) <= 0.5 * dx + 0.05 * exact_displacement,
                                      front_E2=abs(e2) <= 0.05 * exact_displacement))


def main():
    data = json.loads(OUT.read_text())
    if not data.get("stage_A_gate") or not data["stage_B_budget"]["eligible"]:
        raise SystemExit("Stage A or Stage B budget gate is closed")
    if "stage_B" in data:
        raise SystemExit("Stage B evidence already exists")
    data["stage_B"] = []
    data["stage_B_provenance"] = provenance()
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage B CPU ceiling reached")

    signal.signal(signal.SIGPROF, timeout)
    signal.setitimer(signal.ITIMER_PROF, data["stage_B_budget"]["stage_B_cpu_cap"] - 1)
    try:
        for grid in (32, 64):
            for offset in OFFSETS:
                row = run(grid, offset, coupling=PlanarCoupling)
                data["stage_B"].append(row)
                save(data)
            print("Stage B", grid, flush=True)
        data["refinement_B"], _ = refinement(data["stage_B"], (32, 64))
        data["stage_B_numerical_pass"] = all(
            all(row["checks"].values()) and all(row["phase_checks"].values()) for row in data["stage_B"]
        )
    except (TimeoutError, RuntimeError) as exc:
        data["stopped_B"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        data["stage_B_cpu"] = process_time() - start
        save(data)


if __name__ == "__main__":
    main()
