import numpy as np
from scipy.optimize import minimize, minimize_scalar
import gpnum
from gpnum import ps,J,gs
Om=2*np.sqrt(0.08); Gd=0.2; Gs=0.01
kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
def E(y,q,V0):
    u=y[:J]; d=y[J:]
    n=np.correlate(u,u,'full')+np.correlate(d,d,'full'); mid=len(n)//2
    return gpnum.energy(y,q,kk,Om,Gd,Gs)+V0*n[mid+1]
for V0 in [0.0,-0.003,-0.01,-0.02]:
    y0,_=gs(0,kk,Om,Gd,Gs)
    if y0[list(ps).index(1)]*y0[list(ps).index(-1)]+y0[J+list(ps).index(1)]*y0[J+list(ps).index(-1)]<0: y0[J:]*=1; y0[:J]*=1
    r=minimize(lambda y: E(y/np.linalg.norm(y),0,V0),y0,method='BFGS',options={'gtol':1e-14,'maxiter':100000}); y=r.x/np.linalg.norm(r.x)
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
    print('V0=%g fL(V0)=%.5f mineig=%.2e resid grad=%.1e'%(V0,Hf[n,n]-gb@np.linalg.solve(Hb,gb),np.linalg.eigvalsh(Hb).min(),np.linalg.norm(g-2*mu*y)))
