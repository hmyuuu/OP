import numpy as np
from scipy.optimize import minimize, minimize_scalar
import gpnum
from gpnum import ps,J,gs
Om=2*np.sqrt(0.08); Gd=0.2; Gs=0.01
# PIN SIGN (corrected). V(x) = -|V0| cos(2 k x) must be attractive at a density MAXIMUM, as in rt.py.
# gs() returns a state with n_{2k} < 0, i.e. a density MINIMUM at x=0. to_max() moves it by half a
# stripe period (u_p,d_p -> (-1)^((p-1)/2) (u_p,d_p)), so that x=0 is a maximum and n_{2k} > 0.
flip=np.tile((-1.0)**((ps-1)//2),2)
def n2k(y): 
    u=y[:J]; d=y[J:]; n=np.correlate(u,u,'full')+np.correlate(d,d,'full'); return n[len(n)//2+1]
def to_max(y): return y if n2k(y)>0 else flip*y
def energy_pin(y,q,k,V0):
    u=y[:J]; d=y[J:]
    cu=np.correlate(u,u,'full'); cd=np.correlate(d,d,'full'); n=cu+cd; mid=len(n)//2
    return gpnum.energy(y,q,k,Om,Gd,Gs)+V0*n[mid+1]
kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
for V0 in [-0.003,-0.01,-0.02]:
    f=lambda y,q: energy_pin(y/np.linalg.norm(y),q,kk,V0)
    y0=to_max(gs(0,kk,Om,Gd,Gs)[0]); assert n2k(y0)>0
    E={}
    for q in [-2e-3,0,2e-3]:
        r=minimize(lambda y: f(y,q),y0,method='BFGS',options={'gtol':1e-13,'maxiter':50000}); E[q]=r.fun
    print('V0=%g static fL(V0)=%.5f'%(V0,(E[2e-3]+E[-2e-3]-2*E[0])/4e-6))
