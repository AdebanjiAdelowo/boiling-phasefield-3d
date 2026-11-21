"""M12 opt-in advancing-variant and solidification campaigns."""
import argparse
import json
import math
import signal
from time import process_time

import numpy as np

from ._common import provenance
from .m11 import components, widths
from .m12 import OUT, AlignmentCoupling, save
from .m12_references import (ALPHA, C, K, LATENT, LENGTH, Advancing, Receding,
                             audit, boundary, flux_pair, integrated, inventories)
from src.two_sided_stefan import TwoSidedStefan1D

HORIZON = 0.1875
GRIDS = (32,64,128)


def steps(grid):
    return math.ceil(HORIZON * max(ALPHA) * grid**2 / 0.075)


def run(reference, grid, offset, pilot=None):
    dx = 1/grid
    n = round(LENGTH/dx)
    faces = np.arange(n+1)*dx
    start = 0.5+offset*dx
    ref = reference(start)
    initial = inventories(ref,faces,0)
    state = initial.copy()
    coupling = AlignmentCoupling(faces,start,abs(ref.speed(0)))
    op = TwoSidedStefan1D(n,dx,K,C,LATENT)
    dt = HORIZON/steps(grid)
    s = start
    direction = np.sign(ref.speed(0))
    interface = np.zeros(2)
    walls = np.zeros(2)
    peak = np.zeros(3)
    low = np.zeros(2)
    high = np.zeros(2)
    floor_speed = np.inf
    energy_error = local_error = phase_error = 0.
    crossings = [0,0]
    for i in range(steps(grid) if pilot is None else pilot):
        elapsed = i*dt
        exact_flux = flux_pair(ref,elapsed)
        bc = boundary(ref,elapsed)
        target = coupling.advance(op,state,s,dt,bc,exact_flux)
        update = op.advance(state,s,target,dt,bc)
        state = update.sensible
        interface += dt*np.array(update.interface_flux)
        walls += dt*np.array(update.boundary_flux)
        peak = np.maximum(peak,abs(components(update.interface_flux)/components(exact_flux)-1))
        floor_speed = min(floor_speed,direction*update.stefan_velocity)
        sensible = (state-initial).sum(axis=1)
        energy_error = max(energy_error,abs(sensible.sum()+LATENT*(target-start)-(walls[0]-walls[1])))
        phase_error = max(phase_error,*abs(sensible-[walls[0]-interface[0],interface[1]-walls[1]]))
        local_error = max(local_error,update.local_residual)
        delta_cells = math.floor(target/dx)-math.floor(s/dx)
        crossings[0] += max(delta_cells,0)
        crossings[1] += max(-delta_cells,0)
        s = target
        width = widths(faces,s)
        temperature = np.divide(state,C[:,None]*width,out=np.zeros_like(state),where=width>0)
        low = np.minimum(low,temperature.min(axis=1))
        high = np.maximum(high,temperature.max(axis=1))
        if not np.isfinite(temperature).all() or max(energy_error,phase_error,local_error)>1e-6:
            raise RuntimeError("Nonfinite state or gross energy imbalance")
    if pilot is not None:
        return
    exact = ref.front(HORIZON)
    displacement = exact-start
    row = coupling.summary(s,exact,abs(displacement),dx)
    # The inherited summary expects a positive displacement for its tolerances.
    reference_state = inventories(ref,faces,HORIZON)
    reference_interface = integrated(ref,HORIZON,True)
    reference_walls = integrated(ref,HORIZON,False)
    integrated_error = components(interface-reference_interface)/abs(components(reference_interface))
    sensible_error = (state-reference_state).sum(axis=1)/abs((reference_state-initial).sum(axis=1))
    latent_error = (s-start-displacement)/abs(displacement)
    hot = max(boundary(ref,t)[0] for t in (0,HORIZON))
    cold = min(boundary(ref,t)[1] for t in (0,HORIZON))
    checks = dict(sign=floor_speed>0, peak=bool(max(peak)<=0.15),
                  integrated=bool(max(abs(integrated_error))<=0.05),
                  sensible=bool(max(abs(sensible_error))<=0.10), latent=bool(abs(latent_error)<=0.05),
                  energy=max(energy_error,local_error,phase_error)<=1e-9,
                  bounds=bool(low[0]>=-1e-9 and low[1]>=cold-1e-9 and high[0]<=hot+1e-9 and high[1]<=1e-9),
                  crossing=crossings[0 if direction>0 else 1]>=1 and crossings[1 if direction>0 else 0]==0,
                  **row["phase_checks"])
    row.update(grid=grid,offset=offset,steps=steps(grid),dt=dt,checks=checks, crossings=crossings,
               physical_energy_residual=energy_error,phase_energy_residual=phase_error,local_residual=local_error,
               peak_relative_errors=peak.tolist(), integrated_relative_errors=integrated_error.tolist(),
               sensible_relative_errors=sensible_error.tolist(),latent_relative_error=latent_error,
               latent_energy=LATENT*(s-start), exact_latent_energy=LATENT*displacement,
               interface_heat=interface.tolist(),exact_interface_heat=reference_interface.tolist(),
               boundary_heat=walls.tolist(),exact_boundary_heat=reference_walls.tolist(),
               min_signed_speed=floor_speed, final_speed=update.stefan_velocity, exact_final_speed=ref.speed(HORIZON-dt),
               temperature_minimum=low.tolist(),temperature_maximum=high.tolist())
    return row


def group(rows):
    return {n:dict(peak_flux=max(max(r["peak_relative_errors"]) for r in rows if r["grid"]==n),
                   e2=max(abs(r["e2_m"]) for r in rows if r["grid"]==n),
                   e1_spread=float(np.ptp([r["e1_m"] for r in rows if r["grid"]==n])),
                   e2_spread=float(np.ptp([r["e2_m"] for r in rows if r["grid"]==n]))) for n in GRIDS}


def main(cap):
    data = json.loads(OUT.read_text())
    if not data.get("stage_A_pass"):
        raise SystemExit("Stage A gate closed")
    data["stage_B_provenance"] = provenance()
    start = process_time()
    def timeout(*_):
        raise TimeoutError("Stage B CPU cap reached")
    signal.signal(signal.SIGPROF,timeout)
    signal.setitimer(signal.ITIMER_PROF,cap)
    try:
        refs = (Advancing,Receding)
        data["reference_audits"] = {ref.__name__:audit(ref(0.5),HORIZON) for ref in refs}
        if not all(r["passed"] for r in data["reference_audits"].values()):
            raise RuntimeError("Analytical reference gate failed")
        tick = process_time()
        run(Receding,128,0,pilot=200)
        pilot_cpu = process_time()-tick
        estimate = 1.5*pilot_cpu/200*4*sum(map(steps,GRIDS))
        data["pilot_B"] = dict(cpu_seconds=pilot_cpu,projected_cpu=estimate,available_cpu=cap)
        if estimate+process_time()-start>cap:
            raise TimeoutError("Stage B projection exceeds remaining CPU")
        data["stage_B"] = {}
        data["stage_B_groups"] = {}
        gates = {}
        for ref in refs:
            rows = data["stage_B"][ref.__name__] = []
            for n in GRIDS:
                for offset in (0,0.5):
                    rows.append(run(ref,n,offset))
                    save(data)
                print(ref.__name__, n, flush=True)
            groups = group(rows)
            data["stage_B_groups"][ref.__name__] = groups
            gates[ref.__name__] = dict(case_checks=all(all(r["checks"].values()) for r in rows),
                                       refinement=all(groups[128][k]<groups[32][k] for k in ("peak_flux","e2")))
        data["stage_B_gates"] = gates
        data["stage_B_pass"] = all(all(g.values()) for g in gates.values())
    except (TimeoutError,RuntimeError) as exc:
        data["stopped_B"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF,0)
        data["stage_B_cpu"] = process_time()-start
        save(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-cap",type=float,required=True)
    main(parser.parse_args().cpu_cap)
