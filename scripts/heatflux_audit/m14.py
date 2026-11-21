"""M14 isolated repeated-reversal and cell/merged-volume topology diagnostics."""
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
from .repeated_reference import ALPHA, C, K, LATENT, HORIZON, TURNS, VELOCITY, RepeatedReference
from src.cutcell_stefan import CutCellStefan1D
from src.two_sided_stefan import TwoSidedStefan1D

OUT = Path(RESULTS)/"milestone_14.json"
GRIDS = (32,64)
OFFSETS = (0,1/64,0.5)
TURN_WINDOW = 0.025


def save(data):
    temp = OUT.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=1,default=float,allow_nan=False)+"\n")
    os.replace(temp,OUT)


def step_count(grid):
    return 4*math.ceil(HORIZON*max(ALPHA)*grid**2/(4*0.075))


def face_distance(x,dx):
    return abs(x/dx-round(x/dx))


class Topology:
    """Measure physical face traversal independently of discrete group switches."""
    def __init__(self, grid, start):
        self.grid = grid
        self.dx = 1/grid
        self.operators = [CutCellStefan1D(self.dx,k,c,LATENT,0) for k,c in zip(K,C)]
        self.raw = math.floor(start/self.dx)
        self.last_interior = None if face_distance(start,self.dx)==0 else self.raw
        self.groups = self.group_indices(start)
        self.strict_crossings = [0,0]
        self.raw_crossings = [0,0]
        self.merged_switches = [0,0]
        self.events = []
        self.pending_event = None

    def group_indices(self,s):
        return tuple(op.control_volume(distance)[0] for op,distance in zip(self.operators,(s,1-s)))

    def advance(self, time, old, new):
        raw = math.floor(new/self.dx)
        raw_delta = raw-self.raw
        self.raw_crossings[0] += max(raw_delta,0)
        self.raw_crossings[1] += max(-raw_delta,0)
        groups = self.group_indices(new)
        group_change = [b-a for a,b in zip(self.groups,groups)]
        for j,delta in enumerate(group_change):
            self.merged_switches[j] += abs(delta)
        strict_delta = 0
        if face_distance(new,self.dx)!=0:
            if self.last_interior is not None:
                strict_delta = raw-self.last_interior
                self.strict_crossings[0] += max(strict_delta,0)
                self.strict_crossings[1] += max(-strict_delta,0)
            self.last_interior = raw
        if raw_delta or any(group_change) or strict_delta:
            self.pending_event = dict(time=float(time),position_before=float(old),position_after=float(new),
                                      raw_cell_before=self.raw,raw_cell_after=raw,strict_face_delta=strict_delta,
                                      merged_before=self.groups,merged_after=groups,merged_changes=group_change)
            self.events.append(self.pending_event)
        self.raw,self.groups = raw,groups

    def attributes(self,error_jump):
        if self.pending_event is not None:
            self.pending_event["flux_error_jump"] = error_jump.tolist()
            self.pending_event = None

    def near_turn(self, turn):
        events = [e for e in self.events if abs(e["time"]-turn)<=TURN_WINDOW]
        return dict(raw_switches=sum(e["raw_cell_before"]!=e["raw_cell_after"] for e in events),
                    strict_crossings=sum(abs(e["strict_face_delta"]) for e in events),
                    merged_switches=[sum(abs(e["merged_changes"][j]) for e in events) for j in (0,1)],
                    max_flux_error_jump=max((max(abs(x) for x in e.get("flux_error_jump",[]))
                                             for e in events if "flux_error_jump" in e),default=0.0))


class ZeroEvents:
    """Resolve actual sign changes, retaining runs of zero as separate contacts."""
    def __init__(self):
        self.last = None
        self.zeros = []
        self.turns = []
        self.contacts = []

    def observe(self,time,jump,position):
        if jump==0:
            self.zeros.append((time,position))
            return
        if self.last is not None:
            old_time,old_jump,old_s = self.last
            if old_jump*jump<0:
                if self.zeros:
                    t,s = self.zeros[0]
                else:
                    fraction = old_jump/(old_jump-jump)
                    t = old_time+fraction*(time-old_time)
                    s = old_s+fraction*(position-old_s)
                self.turns.append(dict(time=float(t),position=float(s),
                                       sign_before=1 if old_jump>0 else -1,sign_after=1 if jump>0 else -1))
            elif self.zeros:
                self.contacts.extend(float(t) for t,_ in self.zeros)
        self.zeros.clear()
        self.last = time,jump,position


def run(grid,offset,limit=None,coupling_type=None):
    dx = 1/grid
    faces = np.arange(grid+1)*dx
    s0 = 0.5+offset*dx
    ref = RepeatedReference(s0)
    state = initial = ref.inventories(faces,0)
    op = TwoSidedStefan1D(grid,dx,K,C,LATENT)
    n = step_count(grid)
    dt = HORIZON/n
    count = n if limit is None else limit
    time = np.arange(count+1)/n
    boundary = ref.boundary(time)
    q_ref = ref.interface_flux(time)
    heat_ref = ref.exact_interface_heat(time)
    s_ref = ref.position(time)
    s = s0
    topology = Topology(grid,s0)
    zeros = ZeroEvents()
    coupling = coupling_type(faces,s0,float(VELOCITY(0))) if coupling_type else None
    wall_heat = np.zeros(2)
    heat = np.zeros(2)
    peak = np.zeros(3)
    integrated_peak = np.zeros(3)
    near_peak = np.zeros(2)
    low,high = np.zeros(2),np.zeros(2)
    sign_ok = True
    energy_residual = local_residual = phase_residual = impulse = latent_error = 0.
    previous_error = None
    snapshots = []
    snapshot_steps = {round(t*n) for t in (0,0.225,0.25,0.275,0.5,0.725,0.75,0.775,1)}
    for i in range(count):
        target = s_ref[i+1] if coupling is None else coupling.advance(op,state,s,dt,boundary[:,i],q_ref[:,i])
        update = op.advance(state,s,target,dt,boundary[:,i])
        state = update.sensible
        flux = components(update.interface_flux)
        exact = components(q_ref[:,i])
        error = flux-exact
        if previous_error is not None:
            topology.attributes(error-previous_error)
        previous_error = error
        peak = np.maximum(peak,[abs(error[0]/exact[0]),abs(error[1]/exact[1]),abs(error[2])])
        nearest = int(time[i]>=0.5)
        if abs(time[i]-TURNS[nearest])<=TURN_WINDOW:
            near_peak[nearest] = max(near_peak[nearest],abs(error[2]))
        else:
            sign_ok &= bool(flux[2]*exact[2]>0)
        zeros.observe(time[i],flux[2],s)
        topology.advance(time[i+1],s,target)
        if i in snapshot_steps or i==count-1:
            snapshots.append(dict(time=time[i],position=s,reference_position=s_ref[i],speed=update.stefan_velocity,
                                  flux=flux.tolist(),reference_flux=exact.tolist()))
        s = target
        if coupling is not None:
            coupling.observe(s_ref[i+1])
        heat += dt*flux[:2]
        wall_heat += dt*np.asarray(update.boundary_flux)
        integrated_peak = np.maximum(integrated_peak,abs(components(heat-heat_ref[:,i+1])))
        impulse += update.motion_mismatch
        sensible = (state-initial).sum(axis=1)
        latent = LATENT*(s-s0)
        latent_error = max(latent_error,abs(latent-LATENT*(s_ref[i+1]-s0)))
        energy_residual = max(energy_residual,abs(sensible.sum()+latent-wall_heat[0]+wall_heat[1]
                                                  -(impulse if coupling is None else 0)))
        phase_residual = max(phase_residual,*abs(sensible-[wall_heat[0]-heat[0],heat[1]-wall_heat[1]]))
        local_residual = max(local_residual,update.local_residual)
        width = widths(faces,s)
        temp = np.divide(state,C[:,None]*width,out=np.zeros_like(state),where=width>0)
        low = np.minimum(low,temp.min(axis=1))
        high = np.maximum(high,temp.max(axis=1))
        if not np.isfinite(temp).all() or max(energy_residual,phase_residual,local_residual)>1e-6:
            raise RuntimeError("Nonfinite state or gross imbalance")
    if limit is not None:
        return
    # The last movement may land on a face at the terminal sample.
    # Evaluate its flux without taking another thermal step in the trajectory.
    if topology.pending_event is not None:
        terminal = op.advance(state,s,s,dt,boundary[:,-1])
        terminal_error = components(terminal.interface_flux)-components(q_ref[:,-1])
        topology.attributes(terminal_error-previous_error)
    expected = ref.inventories(faces,HORIZON)
    denom = abs(expected).sum(axis=1)
    profile = abs(state-expected).sum(axis=1)/denom
    sensible_error = (state-expected).sum(axis=1)/denom
    bounds = ref.audit()["temperature_bounds"]
    turns_ok = [(e["sign_before"],e["sign_after"]) for e in zeros.turns]==[(1,-1),(-1,1)]
    errors = [event["time"]-ref_t for event,ref_t in zip(zeros.turns,TURNS)] if turns_ok else []
    for event in zeros.turns:
        event["normalized_face_distance"] = face_distance(event["position"],dx)
    topology_peak = max((max(map(abs,event["flux_error_jump"]))
                         for event in topology.events if "flux_error_jump" in event),default=0.0)
    checks = dict(flux=bool(np.all(peak<=[0.1,0.1,0.25]) and max(near_peak)<=0.15),
                  integrated=bool(max(integrated_peak)<=0.03),
                  signs=turns_ok and sign_ok, reversal=bool(turns_ok and max(map(abs,errors))<=0.025),
                  crossing=min(topology.strict_crossings)>=1, topology=topology_peak<=0.15,
                  energy=bool(max(energy_residual,phase_residual,local_residual)<=1e-9),
                  latent=bool(latent_error<=(1e-11 if coupling is None else 0.0125)),
                  profile=bool(max(profile)<=0.03), sensible=bool(max(abs(sensible_error))<=0.02),
                  bounded=bool(low[0]>=-1e-9 and high[1]<=1e-9
                               and high[0]<=bounds[0]+1e-9 and -low[1]<=bounds[1]+1e-9))
    row = dict(grid=grid,offset=offset,reference_face_distances=[face_distance(ref.position(t),dx) for t in TURNS],
               steps=n,dt=dt,checks=checks,turns=zeros.turns,reversal_error_s=errors,
               zero_contacts=zeros.contacts+[float(t) for t,_ in zeros.zeros],
               strict_crossings=topology.strict_crossings,raw_index_switches=topology.raw_crossings,
               merged_switches=topology.merged_switches,topology_events=topology.events,
               topology_near_turns=[topology.near_turn(t) for t in TURNS],peak_topology_flux_error_jump=topology_peak,
               peak_flux_errors=peak.tolist(),near_turn_net_error=near_peak.tolist(),
               peak_integrated_errors=integrated_peak.tolist(),terminal_heat_error=components(heat-heat_ref[:,-1]).tolist(),
               wall_heat=wall_heat.tolist(),interface_heat=heat.tolist(),
               sensible_error=sensible_error.tolist(),terminal_sensible=state.sum(axis=1).tolist(),
               reference_terminal_sensible=expected.sum(axis=1).tolist(),profile_error=profile.tolist(),
               max_latent_error=latent_error,terminal_latent=LATENT*(s-s0),motion_impulse=impulse,
               max_energy_residual=energy_residual,max_phase_residual=phase_residual,max_local_residual=local_residual,
               temperature_minimum=low.tolist(),temperature_maximum=high.tolist(),snapshots=snapshots)
    if coupling is not None:
        row["front_diagnostics"],phase_checks = coupling.results(dx)
        checks.update(phase_checks)
    return row


def campaign(stage,cap,coupling_type=None):
    data = dict(provenance=provenance()) if stage=="A" else json.loads(OUT.read_text())
    if stage=="B" and not data.get("stage_A_gate"):
        raise SystemExit("Stage A gate closed")
    start = process_time()

    def timeout(*_):
        raise TimeoutError("Stage CPU cap reached")

    signal.signal(signal.SIGPROF,timeout)
    signal.setitimer(signal.ITIMER_PROF,cap)
    try:
        rows = data[f"stage_{stage}"] = []
        if stage=="A":
            data["reference"] = [RepeatedReference(s).audit() for s in (0.5,0.515625)]
            if not all(x["passed"] for x in data["reference"]):
                raise RuntimeError("Independent reference gate failed")
        data[f"stage_{stage}_provenance"] = provenance()
        tick = process_time()
        run(64,0,limit=200,coupling_type=coupling_type)
        pilot = process_time()-tick
        projection = 1.5*pilot/200*len(OFFSETS)*sum(map(step_count,GRIDS))
        data[f"pilot_{stage}"] = dict(cpu_seconds=pilot,projection_cpu_seconds=projection,cap_cpu_seconds=cap)
        if projection+process_time()-start>cap:
            raise TimeoutError("Pilot projection exceeds remaining CPU")
        for grid in GRIDS:
            for offset in OFFSETS:
                rows.append(run(grid,offset,coupling_type=coupling_type))
                save(data)
            print(stage,grid,flush=True)
            if not all(all(r["checks"].values()) for r in rows):
                break
        data[f"stage_{stage}_pass"] = len(rows)==len(GRIDS)*len(OFFSETS) and all(
            all(r["checks"].values()) for r in rows)
    except (RuntimeError,TimeoutError) as exc:
        data[f"stopped_{stage}"] = str(exc)
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF,0)
        data[f"stage_{stage}_cpu"] = process_time()-start
        save(data)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-cap",type=float,required=True)
    campaign("A",parser.parse_args().cpu_cap)
