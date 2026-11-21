"""Unforced two-phase conduction with two independently verified turns."""
import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq

from .reversal_reference import ALPHA, C, K, LATENT, ReversalReference

HORIZON = 1.0
TURNS = (0.25, 0.75)
VELOCITY = Polynomial([0.5625,-1.5*2,3])
INTERFACE_FLUX = [3 + sign*LATENT/2*VELOCITY for sign in (1,-1)]
INTERFACE_HEAT = [q.integ() for q in INTERFACE_FLUX]


class RepeatedReference(ReversalReference):
    def __init__(self, start, degree=32):
        self.start = start
        self.series = []
        for j, q in enumerate(INTERFACE_FLUX):
            terms = [Polynomial([0.]), -q/K[j]]
            for n in range(degree-1):
                terms.append((terms[n].deriv()-VELOCITY*(n+1)*terms[n+1])
                             /(ALPHA[j]*(n+1)*(n+2)))
            self.series.append(terms)

    def position(self,time):
        return self.start+time*(0.5625+time*(-1.5+time))

    def exact_interface_heat(self,time):
        return np.array([p(time) for p in INTERFACE_HEAT])

    def audit(self):
        fine = RepeatedReference(self.start,44)
        time = np.linspace(0,HORIZON,201)
        position = self.position(time)
        q = self.interface_flux(time)

        def jump(t):
            left,right = self.interface_flux(t)
            return left-right

        roots = [brentq(jump,a,b,xtol=1e-14) for a,b in ((0,0.5),(0.5,1))]
        turns = [self.position(t) for t in roots]
        events = [np.sign(jump(t)) for t in (0,0.5,1)]
        derivative_signs = [np.sign(jump(t+1e-5)-jump(t-1e-5)) for t in roots]
        pde = series = sign = saturation = 0.
        bounds = []
        for j in (0,1):
            end = (0,1)[j]
            for fraction in np.linspace(0,1,21):
                x = position+fraction*(end-position)
                y = self.temperature(j,x,time)
                series = max(series,float(np.max(abs(y-fine.temperature(j,x,time)))),
                             float(np.max(abs(self.flux(j,x,time)-fine.flux(j,x,time)))))
                sign = max(sign,float(np.max((-1 if j==0 else 1)*y)))
                if 0<fraction<1:
                    dt = self.temperature(j,x,time+1e-24j).imag/1e-24
                    h = 1e-3
                    xx = (-self.temperature(j,x+2*h,time)+16*self.temperature(j,x+h,time)-30*y
                          +16*self.temperature(j,x-h,time)-self.temperature(j,x-2*h,time))/(12*h*h)
                    pde = max(pde,float(np.max(abs(dt-ALPHA[j]*xx))))
            saturation = max(saturation,float(np.max(abs(self.temperature(j,position,time)))))
            bounds.append(float(max(np.max(abs(self.temperature(j,end,time))),
                                    np.max(abs(self.temperature(j,np.linspace(self.start,end,201),0))))))
        faces = np.linspace(0,1,19)
        start_sensible = None
        phase = global_balance = quadrature = heat_primitive = 0.
        for t in (0,*TURNS,HORIZON):
            s = self.position(t)
            expected = self.inventories(faces,t)
            summed = []
            for j,coords in enumerate((np.minimum(faces,s),np.maximum(faces,s))):
                integral = np.array([C[j]*quad(lambda x:self.temperature(j,x,t),a,b)[0]
                                     for a,b in zip(coords[:-1],coords[1:])])
                summed.append(integral.sum())
                quadrature = max(quadrature,float(np.max(abs(integral-expected[j]))))
            if start_sensible is None:
                start_sensible = np.array(summed)
                continue
            d_sensible = summed-start_sensible
            wall = [quad(lambda age:self.flux(j,x,age),0,t,epsabs=1e-13)[0]
                    for j,x in enumerate((0,1))]
            interface = [quad(lambda age:self.interface_flux(age)[j],0,t,epsabs=1e-13)[0]
                         for j in (0,1)]
            heat_primitive = max(heat_primitive,*abs(interface-self.exact_interface_heat(t)))
            phase = max(phase,*abs(d_sensible-[wall[0]-interface[0],interface[1]-wall[1]]))
            global_balance = max(global_balance,abs(sum(d_sensible)+LATENT*(s-self.start)-wall[0]+wall[1]))
        jump_error = float(np.max(abs(q[0]-q[1]-LATENT*VELOCITY(time))))
        turn_error = max(abs(np.array(roots)-TURNS))
        location_error = max(abs(np.array(turns)-[self.start+0.0625,self.start]))
        flux_error = float(np.max(abs(q-np.array([p(time) for p in INTERFACE_FLUX]))))
        passed = (max(series,saturation,phase,global_balance,quadrature,heat_primitive,jump_error,
                      turn_error,location_error,flux_error)<=1e-11 and pde<=1e-6 and sign<=1e-11
                  and events==[1,-1,1] and derivative_signs==[-1,1] and q.min()>0)
        return dict(start=self.start,turns=roots,turn_positions=turns,turn_time_error=turn_error,
                    turn_position_error=location_error,jump_signs=events,jump_slope_signs=derivative_signs,
                    minimum_individual_flux=float(q.min()),individual_flux_error=flux_error,
                    pde_residual=pde,series_difference=series,saturation_residual=saturation,
                    jump_residual=jump_error,phase_sign_error=sign,phase_balance_residual=phase,
                    global_residual=global_balance,quadrature_error=quadrature,heat_primitive_error=heat_primitive,
                    temperature_bounds=bounds,passed=bool(passed))
