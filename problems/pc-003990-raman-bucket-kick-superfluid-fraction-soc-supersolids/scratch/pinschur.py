import numpy as np
from scipy.optimize import minimize, minimize_scalar
import gpnum
from gpnum import ps,J,gs
Om=2*np.sqrt(0.08); Gd=0.2; Gs=0.01
kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
# PIN SIGN (corrected). V(x) = -|V0| cos(2 k x) must be attractive at a density MAXIMUM, as in rt.py.
# gs() returns a state with n_{2k} < 0, i.e. a density MINIMUM at x=0. to_max() moves it by half a
# stripe period (u_p,d_p -> (-1)^((p-1)/2) (u_p,d_p)), so that x=0 is a maximum and n_{2k} > 0.
flip=np.tile((-1.0)**((ps-1)//2),2)
def n2k(y): 
    u=y[:J]; d=y[J:]; n=np.correlate(u,u,'full')+np.correlate(d,d,'full'); return n[len(n)//2+1]
def to_max(y): return y if n2k(y)>0 else flip*y
def E(y,q,V0):
    u=y[:J]; d=y[J:]
    n=np.correlate(u,u,'full')+np.correlate(d,d,'full'); mid=len(n)//2
    return gpnum.energy(y,q,kk,Om,Gd,Gs)+V0*n[mid+1]
for V0 in [0.0,-0.003,-0.01,-0.02]:
    y0=to_max(gs(0,kk,Om,Gd,Gs)[0]); assert n2k(y0)>0
    r=minimize(lambda y: E(y/np.linalg.norm(y),0,V0),y0,method='BFGS',options={'gtol':1e-14,'maxiter':100000}); y=r.x/np.linalg.norm(r.x)
    assert n2k(y)>0   # still a maximum at the pin
    n=2*J; F=lambda z: E(z[:n],z[n],V0); z0=np.concatenate([y,[0.0]]); h=1e-4
    Hf=np.zeros((n+1,n+1))
    for i in range(n+1):
        for j in range(i,n+1):
            ei=np.zeros(n+1); ej=np.zeros(n+1); ei[i]=h; ej[j]=h
            Hf[i,j]=Hf[j,i]=(F(z0+ei+ej)-F(z0+ei-ej)-F(z0-ei+ej)+F(z0-ei-ej))/(4*h*h)
    g=np.array([(F(z0+np.eye(n+1)[i]*h)-F(z0-np.eye(n+1)[i]*h))/(2*h) for i in range(n)])
    mu=np.dot(g,y)/2; Hyy=Hf[:n,:n]-2*mu*np.eye(n); Hqy=Hf[:n,n]
    Qm,_=np.linalg.qr((2*y)[:,None],mode='complete'); B=Qm[:,1:]
    Hb=B.T@Hyy@B; gb=B.T@Hqy
    print('V0=%g fL(V0)=%.5f mineig=%.2e n_2k=%+.4f resid grad=%.1e'%(V0,Hf[n,n]-gb@np.linalg.solve(Hb,gb),np.linalg.eigvalsh(Hb).min(),n2k(y),np.linalg.norm(g-2*mu*y)))
