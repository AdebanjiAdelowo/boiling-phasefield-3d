"""Independent analytical references for the advancing and receding M12 cases."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erf, erfc, erfcx

K = np.array([1., 3.])
C = np.array([2., 3.])
ALPHA = K / C
LATENT, LENGTH = 4., 2.
WALL, FAR = 2., -0.35


class Advancing:
    def __init__(self, position):
        def dimensional_jump(lam):
            p = 2 * lam * np.sqrt(ALPHA[0])
            return self.flux(0, p, 1, lam) - self.flux(1, p, 1, lam) - LATENT * p / 2
        self.lam = brentq(dimensional_jump, 0.01, 2, xtol=5e-16)
        self.scale = 2 * self.lam * np.sqrt(ALPHA[0])
        self.age = (position / self.scale)**2

    def front(self, elapsed):
        return self.scale * np.sqrt(self.age + elapsed)

    def speed(self, elapsed):
        return self.scale / (2 * np.sqrt(self.age + elapsed))

    def denominator(self, phase, lam):
        return erf(lam) if phase == 0 else erfc(lam * np.sqrt(ALPHA[0]/ALPHA[1]))

    def flux(self, phase, x, time, lam=None):
        lam = self.lam if lam is None else lam
        return (K[phase] * (WALL, -FAR)[phase] * np.exp(-x*x/(4*ALPHA[phase]*time))
                / (np.sqrt(np.pi*ALPHA[phase]*time) * self.denominator(phase,lam)))

    def temperature(self, phase, x, elapsed):
        z = x / (2 * np.sqrt(ALPHA[phase]*(self.age+elapsed)))
        return (WALL,FAR)[phase] * (1 - (erf(z) if phase == 0 else erfc(z)) / self.denominator(phase,self.lam))

    def face_flux(self, phase, x, elapsed):
        return self.flux(phase,x,self.age+elapsed)

    def primitive(self, phase, x, elapsed):
        root = 2 * np.sqrt(ALPHA[phase]*(self.age+elapsed))
        z = x/root
        gaussian = np.exp(-z*z)/np.sqrt(np.pi)
        integral = z*erf(z)+gaussian if phase == 0 else z*erfc(z)-gaussian
        return (WALL,FAR)[phase] * (x-root*integral/self.denominator(phase,self.lam))

    def similarity_residual(self):
        ratio = np.sqrt(ALPHA[1]/ALPHA[0])
        return (C[0]*WALL/LATENT*np.exp(-self.lam**2)/(np.sqrt(np.pi)*erf(self.lam))
                + C[1]*FAR/LATENT*ratio/(np.sqrt(np.pi)*erfcx(self.lam/ratio))-self.lam)


class Receding:
    """Exact heat-equation traveling wave with larger cold-side flux."""
    q = (0.7, 1.9)

    def __init__(self, position):
        self.start = position
        self.velocity = (self.q[0]-self.q[1])/LATENT
        self.decay = self.velocity/ALPHA

    def front(self, elapsed):
        return self.start+self.velocity*elapsed

    def speed(self, elapsed):
        return self.velocity

    def temperature(self, phase, x, elapsed):
        b = self.decay[phase]
        return self.q[phase]/K[phase]*np.expm1(-b*(x-self.front(elapsed)))/b

    def face_flux(self, phase, x, elapsed):
        return self.q[phase]*np.exp(-self.decay[phase]*(x-self.front(elapsed)))

    def primitive(self, phase, x, elapsed):
        y = x-self.front(elapsed)
        b = self.decay[phase]
        return -self.q[phase]/K[phase] * (y + np.expm1(-b*y)/b)/b


def boundary(ref, elapsed):
    return ref.temperature(0,0,elapsed), ref.temperature(1,LENGTH,elapsed)


def flux_pair(ref, elapsed, interface=True):
    locations = (ref.front(elapsed),)*2 if interface else (0,LENGTH)
    return np.array([ref.face_flux(j,x,elapsed) for j,x in enumerate(locations)])


def inventories(ref, faces, elapsed):
    position = ref.front(elapsed)
    return np.array([C[j]*np.diff(ref.primitive(j,x,elapsed)) for j,x in
                     enumerate((np.minimum(faces,position),np.maximum(faces,position)))])


def integrated(ref, horizon, interface):
    return np.array([quad(lambda t: flux_pair(ref,t,interface)[j],0,horizon,epsabs=1e-13)[0] for j in (0,1)])


def audit(ref, horizon):
    faces = np.linspace(0,LENGTH,19)
    max_integral_error = 0.
    max_derivative_error = 0.
    for time in (0,horizon):
        s = ref.front(time)
        numerical = inventories(ref,faces,time)
        for j,coords in enumerate((np.minimum(faces,s),np.maximum(faces,s))):
            for i,(lo,hi) in enumerate(zip(coords[:-1],coords[1:])):
                exact = C[j]*quad(lambda x: ref.temperature(j,x,time),lo,hi)[0]
                max_integral_error = max(max_integral_error,abs(exact-numerical[j,i]))
            h = (-1 if j == 0 else 1)*1e-5
            t = [ref.temperature(j,s+i*h,time) for i in range(3)]
            estimate = -K[j]*(-3*t[0]+4*t[1]-t[2])/(2*h)
            max_derivative_error = max(max_derivative_error,abs(estimate-flux_pair(ref,time)[j]))
    q = flux_pair(ref,0)
    jump = q[0]-q[1]-LATENT*ref.speed(0)
    change = (inventories(ref,faces,horizon)-inventories(ref,faces,0)).sum(axis=1)
    wall, interface = integrated(ref,horizon,False), integrated(ref,horizon,True)
    balance = change - np.array([wall[0]-interface[0],interface[1]-wall[1]])
    similarity = ref.similarity_residual() if isinstance(ref,Advancing) else None
    return dict(jump_residual=float(jump), phase_residual=balance.tolist(),
                cell_integral_error=float(max_integral_error), derivative_error=float(max_derivative_error),
                interface_flux=q.tolist(), speed=ref.speed(0), similarity_residual=similarity,
                passed=bool(max(abs(jump),*abs(balance),max_integral_error,abs(similarity or 0))<1e-11
                            and max_derivative_error<1e-8
                            and (not isinstance(ref,Advancing) or 0.2<=q[1]/q[0]<=0.8)))
