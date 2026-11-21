"""Prescribed-motion verification for the M13 physical reversal."""
import argparse
import json
import math
import os
import signal
from pathlib import Path
from time import process_time

import numpy as np

from ._common import RESULTS, provenance
from .m11 import components, widths
from .reversal_reference import ALPHA, C, K, LATENT, HORIZON, TURN, ReversalReference
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS)/"milestone_13.json"
GRIDS = (32,64,128)
OFFSETS = (0,0.5)


def save(data):
    temp = OUT.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=1,default=float,allow_nan=False)+"\n")
    os.replace(temp,OUT)


def step_count(grid):
    return math.ceil(HORIZON*max(ALPHA)*grid**2/0.075)


def run(grid,offset,limit=None,coupling_type=None):
    dx = 1/grid
    faces = np.arange(grid+1)*dx
    s0 = 0.5+offset*dx
    ref = ReversalReference(s0)
    initial = ref.inventories(faces,0.)
    state = initial.copy()
    op = TwoSidedStefan1D(grid,dx,K,C,LATENT)
    n = step_count(grid)
    dt = HORIZON/n
    count = n if limit is None else limit
    times = np.arange(count+1)*dt
    boundaries = ref.boundary(times)
    exact_fluxes = ref.interface_flux(times)
    exact_trajectory = ref.position(times)
    coupling = coupling_type(faces,s0,0.4) if coupling_type else None
    s = s0
    wall_heat = np.zeros(2)
    interface_heat = np.zeros(2)
    peak_flux_error = np.zeros(3)
    crossings = [0,0]
    max_local = max_phase = max_energy = max_latent = near_zero = impulse = 0.
    low,high = np.zeros(2),np.zeros(2)
    sign_ok = True
    signs,times_of_turn = [],[]
    snapshots = []
    previous_jump = None
    windows = {round(t/dt) for t in (0,0.125,0.225,0.25,0.275,0.375)}
    for i in range(count):
        target = exact_trajectory[i+1] if coupling is None else coupling.advance(
            op,state,s,dt,boundaries[:,i],exact_fluxes[:,i])
        step = op.advance(state,s,target,dt,boundaries[:,i])
        state = step.sensible
        q = components(step.interface_flux)
        exact_q = components(exact_fluxes[:,i])
        error = abs(q-exact_q)
        peak_flux_error = np.maximum(peak_flux_error,[error[0]/exact_q[0],error[1]/exact_q[1],error[2]])
        if abs(times[i]-TURN)<=0.025:
            near_zero = max(near_zero,error[2])
        else:
            sign_ok &= bool(q[2]*exact_q[2]>0)
        if previous_jump is not None and previous_jump*q[2]<=0 and previous_jump!=0:
            times_of_turn.append(float(times[i]-dt*q[2]/(q[2]-previous_jump)))
            signs.append("forward_to_backward" if previous_jump>0 else "backward_to_forward")
        previous_jump = q[2]
        if i in windows or i==count-1:
            snapshots.append(dict(time=times[i], numerical_flux=q.tolist(),reference_flux=exact_q.tolist(),
                                  numerical_speed=step.stefan_velocity, numerical_position=s,
                                  reference_position=exact_trajectory[i]))
        wall_heat += dt*np.array(step.boundary_flux)
        interface_heat += dt*q[:2]
        impulse += step.motion_mismatch
        sensible = (state-initial).sum(axis=1)
        latent = LATENT*(target-s0)
        global_residual = sensible.sum()+latent-(wall_heat[0]-wall_heat[1])
        max_energy = max(max_energy,abs(global_residual-(impulse if coupling is None else 0)))
        max_phase = max(max_phase,*abs(sensible-[wall_heat[0]-interface_heat[0],interface_heat[1]-wall_heat[1]]))
        max_local = max(max_local,step.local_residual)
        max_latent = max(max_latent,abs(latent-LATENT*(exact_trajectory[i+1]-s0)))
        delta = math.floor(target/dx)-math.floor(s/dx)
        crossings[0] += max(delta,0)
        crossings[1] += max(-delta,0)
        s = target
        width = widths(faces,s)
        temperature = np.divide(state,C[:,None]*width,out=np.zeros_like(state),where=width>0)
        low = np.minimum(low,temperature.min(axis=1))
        high = np.maximum(high,temperature.max(axis=1))
        if coupling is not None:
            coupling.observe(exact_trajectory[i+1])
        if not np.isfinite(temperature).all() or max(max_energy,max_phase,max_local)>1e-6:
            raise RuntimeError("Nonfinite state or gross energy defect")
    if limit is not None:
        return
    expected = ref.inventories(faces,HORIZON)
    scale = abs(expected).sum(axis=1)
    profile = abs(state-expected).sum(axis=1)/scale
    sensible_error = (state-expected).sum(axis=1)/scale
    exact_walls,exact_interface = ref.integrated_fluxes()
    heat_error = components(interface_heat-exact_interface)
    bounds = ref.audit()["temperature_magnitude_bounds"]
    turn_error = times_of_turn[0]-TURN if len(times_of_turn)==1 else None
    checks = dict(peak_flux=bool(np.all(peak_flux_error<=[0.1,0.1,0.2]) and near_zero<=0.1),
                  integrated=bool(max(abs(heat_error))<=0.02),
                  sign=sign_ok and signs==["forward_to_backward"],
                  reversal=turn_error is not None and abs(turn_error)<=0.02,
                  temperature=bool(low[0]>=-1e-9 and high[1]<=1e-9
                                   and high[0]<=bounds[0]+1e-9 and -low[1]<=bounds[1]+1e-9),
                  crossing=min(crossings)>=1, profile=bool(max(profile)<=0.03),
                  sensible=bool(max(abs(sensible_error))<=0.02),
                  latent=bool(max_latent<=(1e-11 if coupling is None else 0.01)),
                  energy=bool(max(max_energy,max_local,max_phase)<=1e-9))
    result = dict(grid=grid,offset=offset,steps=n,dt=dt,checks=checks,reversal_times=times_of_turn,
                  reversal_error_s=turn_error,sign_transitions=signs,crossings=crossings,
                  peak_flux_errors=peak_flux_error.tolist(),peak_net_error_near_turn=near_zero,
                  interface_heat=interface_heat.tolist(),exact_interface_heat=exact_interface.tolist(),
                  signed_heat_error=heat_error.tolist(),wall_heat=wall_heat.tolist(),exact_wall_heat=exact_walls.tolist(),
                  terminal_sensible=state.sum(axis=1).tolist(),exact_terminal_sensible=expected.sum(axis=1).tolist(),
                  sensible_error=sensible_error.tolist(), profile_error=profile.tolist(),max_latent_error=max_latent,
                  terminal_latent=LATENT*(s-s0),motion_impulse=impulse,max_energy_residual=max_energy,
                  max_phase_residual=max_phase,max_local_residual=max_local,minimum_temperature=low.tolist(),
                  maximum_temperature=high.tolist(),snapshots=snapshots)
    if coupling is not None:
        diagnostic, phase_checks = coupling.results(dx)
        result["phase_diagnostics"] = diagnostic
        checks.update(phase_checks)
    return result


def campaign(stage,cap,coupling_type=None):
    data = (dict(provenance=provenance()) if stage=="A" else json.loads(OUT.read_text()))
    if stage=="B" and not data.get("stage_A_gate"):
        raise SystemExit("Stage A gate closed")
    start = process_time()
    def timeout(*_):
        raise TimeoutError("Campaign CPU cap reached")
    signal.signal(signal.SIGPROF,timeout)
    signal.setitimer(signal.ITIMER_PROF,cap)
    try:
        rows = data[f"stage_{stage}"] = []
        if stage=="A":
            data["reference_audits"] = [ReversalReference(s).audit() for s in (0.5,0.515625)]
            if not all(x["passed"] for x in data["reference_audits"]):
                raise RuntimeError("Independent physical reference gate failed")
        data[f"stage_{stage}_provenance"] = provenance()
        tick = process_time()
        run(128,0.5,200,coupling_type)
        pilot = process_time()-tick
        projection = 1.5*pilot/200*2*sum(map(step_count,GRIDS))
        data[f"pilot_{stage}"] = dict(cpu_seconds=pilot,projection_cpu_seconds=projection,cap_cpu_seconds=cap)
        if projection+process_time()-start>cap:
            raise TimeoutError("Pilot projection exceeds remaining CPU")
        for grid in GRIDS:
            for offset in OFFSETS:
                rows.append(run(grid,offset,coupling_type=coupling_type))
                save(data)
            print(stage,grid,flush=True)
        data[f"stage_{stage}_pass"] = all(all(r["checks"].values()) for r in rows)
    except (RuntimeError,TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF,0)
        data[f"stage_{stage}_cpu"] = process_time()-start
        save(data)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-cap",type=float,required=True)
    campaign("A",parser.parse_args().cpu_cap)
