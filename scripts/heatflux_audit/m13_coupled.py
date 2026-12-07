"""Opt-in planar driver for free motion through the reversal benchmark."""
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import logit

from .m11_coupled import PlanarCoupling
from .m13 import OUT, campaign


class ReversalCoupling(PlanarCoupling):
    def __init__(self, faces, position, initial_speed):
        super().__init__(faces,position,initial_speed)
        eps = self.eps[0]

        def averages(centre):
            integral = -eps*np.logaddexp(0,(centre-faces)/eps)
            return np.diff(integral)/self.dx

        centre = brentq(lambda c:self.dx*averages(c).sum()-position,
                        position-self.dx,position+self.dx,xtol=5e-16)
        self.phi[:] = averages(centre)
        self.initial_mass = self.dx*self.phi.sum(axis=1)
        self.range = [self.phi.min(),self.phi.max()]
        self.initial_positions = self.positions()
        self.errors = self.initial_positions-position
        self.peak_errors = abs(self.errors)
        self.previous_mass = self.initial_positions[2]
        self.motion_directions = []

    def positions(self):
        phi = self.phi[0]
        i = np.searchsorted(-phi,-0.5)
        lower, upper = phi[i-1:i+1]
        left = self.x[i-1]
        half = left+self.dx*(lower-0.5)/(lower-upper)
        z_low,z_up = logit([lower,upper])
        local_logit = left+self.dx*z_low/(z_low-z_up)
        return np.array([half,local_logit,self.dx*phi.sum()])

    def observe(self, reference_position):
        positions = self.positions()
        self.errors = positions-reference_position
        self.peak_errors = np.maximum(self.peak_errors,abs(self.errors))
        motion = positions[2]-self.previous_mass
        self.previous_mass = positions[2]
        if abs(motion)>1e-14:
            direction = 1 if motion>0 else -1
            if not self.motion_directions or direction!=self.motion_directions[-1]:
                self.motion_directions.append(direction)

    def results(self, dx):
        diagnostic = dict(estimators=["half_height","local_logit","phase_mass"],
                          initial=self.initial_positions.tolist(),final=self.positions().tolist(),
                          max_absolute_errors=self.peak_errors.tolist(),terminal_errors=self.errors.tolist(),
                          max_mass_closure=self.max_mass_error,phase_range=list(self.range),
                          actual_mass_motion_signs=self.motion_directions)
        checks = dict(phase_bounds=bool(self.range[0]>=-1e-8 and self.range[1]<=1+1e-8),
                      phase_crossing=self.max_crossing_count_error==0,
                      phase_mass=self.max_mass_error<=1e-11,
                      mass_reversal=self.motion_directions==[1,-1],
                      E1=bool(self.peak_errors[0]<=0.5*dx+0.0025),
                      E2=bool(self.peak_errors[2]<=0.0025))
        return diagnostic,checks


if __name__=="__main__":
    data = json.loads(OUT.read_text())
    budget = data["stage_B_budget"]
    if not budget["eligible"]:
        raise SystemExit("Stage B projected cost exceeds remaining authorized CPU")
    campaign("B",budget["remaining_for_campaign"]-1,ReversalCoupling)
