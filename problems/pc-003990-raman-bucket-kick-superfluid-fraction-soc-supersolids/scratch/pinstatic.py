import numpy as np
from scipy.optimize import minimize, minimize_scalar
import gpnum
from gpnum import ps,J,gs
Om=2*np.sqrt(0.08); Gd=0.2; Gs=0.01
def energy_pin(y,q,k,V0):
    u=y[:J]; d=y[J:]
    cu=np.correlate(u,u,'full'); cd=np.correlate(d,d,'full'); n=cu+cd; mid=len(n)//2
    return gpnum.energy(y,q,k,Om,Gd,Gs)+V0*n[mid+1]
kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
for V0 in [-0.02]:
    f=lambda y,q: energy_pin(y/np.linalg.norm(y),q,kk,V0)
    y0,_=gs(0,kk,Om,Gd,Gs)
    E={}
    for q in [-2e-3,0,2e-3]:
        r=minimize(lambda y: f(y,q),y0,method='BFGS',options={'gtol':1e-13,'maxiter':50000}); E[q]=r.fun
    print('V0=%g static fL(V0)=%.5f'%(V0,(E[2e-3]+E[-2e-3]-2*E[0])/4e-6))
