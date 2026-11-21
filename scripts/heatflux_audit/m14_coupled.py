"""Opt-in free phase-mass motion for the independently verified M14 transient."""
import json

from .m13_coupled import ReversalCoupling
from .m14 import OUT, campaign


class RepeatedCoupling(ReversalCoupling):
    def results(self, dx):
        report, checks = super().results(dx)
        allowance = 0.05 * 0.0625
        checks.update(
            mass_reversal=self.motion_directions == [1,-1,1],
            E1=bool(self.peak_errors[0]<=0.5*dx+allowance),
            E2=bool(self.peak_errors[2]<=allowance),
        )
        return report, checks


if __name__=="__main__":
    budget = json.loads(OUT.read_text())["stage_B_budget"]
    if not budget["eligible"]:
        raise SystemExit("Stage B projection exceeds the remaining budget")
    campaign("B",budget["remaining"]-1,RepeatedCoupling)
