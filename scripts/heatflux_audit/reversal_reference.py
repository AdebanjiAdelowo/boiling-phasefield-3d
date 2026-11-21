"""Analytic unforced two-phase conduction reference with a turning front."""
import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq

K = np.array([1., 2.])
C = np.array([2., 3.])
ALPHA = K / C
LATENT, HORIZON, TURN = 4., 0.5, 0.25
VELOCITY = Polynomial([0.4, -1.6])


class ReversalReference:
    def __init__(self, start, degree=28):
        self.start = start
        self.series = []
        for j, sign in enumerate((1, -1)):
            terms = [Polynomial([0.]), -(2 + sign * LATENT / 2 * VELOCITY) / K[j]]
            for n in range(degree - 1):
                terms.append((terms[n].deriv() - VELOCITY * (n+1) * terms[n+1])
                             / (ALPHA[j] * (n+1) * (n+2)))
            self.series.append(terms)

    def position(self, time):
        return self.start + time * (0.4 - 0.8*time)

    def coefficients(self, phase, time):
        return np.asarray([p(time) for p in self.series[phase]])

    def temperature(self, phase, x, time):
        return np.polynomial.polynomial.polyval(x-self.position(time), self.coefficients(phase,time), tensor=False)

    def flux(self, phase, x, time):
        coef = self.coefficients(phase,time)
        scale = np.arange(1,len(coef)).reshape((-1,) + (1,)*(coef.ndim-1))
        return -K[phase]*np.polynomial.polynomial.polyval(x-self.position(time),coef[1:]*scale,tensor=False)

    def boundary(self, time):
        return np.array([self.temperature(0,0,time),self.temperature(1,1,time)])

    def interface_flux(self, time):
        return np.array([self.flux(j,self.position(time),time) for j in (0,1)])

    def inventories(self, faces, time):
        x = faces-self.position(time)
        return np.array([C[j]*np.diff(np.polynomial.polynomial.polyval(
            y,np.polynomial.polynomial.polyint(self.coefficients(j,time))))
            for j,y in enumerate((np.minimum(x,0),np.maximum(x,0)))])

    def integrated_fluxes(self):
        wall = [quad(lambda t:self.flux(j,x,t),0,HORIZON,epsabs=1e-13)[0] for j,x in enumerate((0,1))]
        interface = [quad(lambda t:self.interface_flux(t)[j],0,HORIZON,epsabs=1e-13)[0] for j in (0,1)]
        return np.array(wall), np.array(interface)

    def audit(self):
        fine = ReversalReference(self.start,36)
        time = np.linspace(0,HORIZON,101)
        position = self.position(time)
        q = self.interface_flux(time)
        root = brentq(lambda t: np.diff(-self.interface_flux(t))[0],0,HORIZON,xtol=1e-14)
        pde = series = sign_error = saturation = 0.
        bounds = []
        for j in (0,1):
            end = 0 if j == 0 else 1
            for fraction in np.linspace(0,1,21):
                x = position + fraction*(end-position)
                values = self.temperature(j,x,time)
                series = max(series,float(np.max(abs(values-fine.temperature(j,x,time)))),
                             float(np.max(abs(self.flux(j,x,time)-fine.flux(j,x,time)))))
                sign_error = max(sign_error,float(np.max((-1 if j==0 else 1)*values)))
                if 0<fraction<1:
                    dt = self.temperature(j,x,time+1e-24j).imag/1e-24
                    h = 0.001
                    xx = (-self.temperature(j,x+2*h,time)+16*self.temperature(j,x+h,time)-30*values
                          +16*self.temperature(j,x-h,time)-self.temperature(j,x-2*h,time))/(12*h*h)
                    pde = max(pde,float(np.max(abs(dt-ALPHA[j]*xx))))
            saturation = max(saturation,float(np.max(abs(self.temperature(j,position,time)))))
            initial = np.linspace(self.start,end,101)
            bounds.append(float(max(np.max(abs(self.temperature(j,initial,0))),
                                    np.max(abs(self.temperature(j,end,time))))))
        e = []
        inventory_error = 0.
        for t in (0,HORIZON):
            s = self.position(t)
            faces = np.linspace(0,1,19)
            e.append(np.array([C[j]*quad(lambda x:self.temperature(j,x,t),lo,hi)[0]
                               for j,(lo,hi) in enumerate(((0,s),(s,1)))]))
            for j,coords in enumerate((np.minimum(faces,s),np.maximum(faces,s))):
                expected = np.array([C[j]*quad(lambda x:self.temperature(j,x,t),lo,hi)[0]
                                     for lo,hi in zip(coords[:-1],coords[1:])])
                inventory_error = max(inventory_error,float(np.max(abs(expected-self.inventories(faces,t)[j]))))
        walls, interface = self.integrated_fluxes()
        balance = e[1]-e[0]-[walls[0]-interface[0],interface[1]-walls[1]]
        global_balance = sum(e[1]-e[0])+LATENT*(self.position(HORIZON)-self.start)-(walls[0]-walls[1])
        jump = float(np.max(abs(q[0]-q[1]-LATENT*VELOCITY(time))))
        trajectory = q[0,0]>q[1,0] and q[0,-1]<q[1,-1] and self.position(root)>max(self.start,self.position(HORIZON))
        return dict(start=self.start,turn_time=root,pde_residual=pde,series_difference=series,
                    saturation_residual=saturation,jump_residual=jump,phase_residual=balance.tolist(),
                    global_residual=global_balance,inventory_error=inventory_error,phase_sign_error=sign_error,
                    temperature_magnitude_bounds=bounds, initial_flux=q[:,0].tolist(),final_flux=q[:,-1].tolist(),
                    passed=bool(max(series,saturation,jump,max(abs(balance)),abs(global_balance),inventory_error,
                                    abs(root-TURN))<=1e-11 and pde<=1e-6 and sign_error<=1e-11 and trajectory))
