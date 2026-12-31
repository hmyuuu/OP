import numpy as np
from scipy.optimize import minimize, minimize_scalar
from gpnum import energy, gs, ps, J, theory
def hess_schur(Om,Gd,Gs):
    kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
    y,e0=gs(0,kk,Om,Gd,Gs)
    n=2*J
    F=lambda z: energy(z[:n],z[n],kk,Om,Gd,Gs)
    z0=np.concatenate([y,[0.0]]); h=1e-4
    Hf=np.zeros((n+1,n+1))
    for i in range(n+1):
        for j in range(i,n+1):
            ei=np.zeros(n+1); ej=np.zeros(n+1); ei[i]=h; ej[j]=h
            Hf[i,j]=Hf[j,i]=(F(z0+ei+ej)-F(z0+ei-ej)-F(z0-ei+ej)+F(z0-ei-ej))/(4*h*h)
    # Lagrange multiplier for normalisation: mu from gradient
    g=np.array([(F(z0+np.eye(n+1)[i]*h)-F(z0-np.eye(n+1)[i]*h))/(2*h) for i in range(n)])
    mu=np.dot(g,y)/2  # grad = 2 mu y
    Hyy=Hf[:n,:n]-2*mu*np.eye(n); Hqy=Hf[:n,n]; Hqq=Hf[n,n]
    def restricted(cons):
        Qm,_=np.linalg.qr(np.array(cons).T,mode='complete'); B=Qm[:,len(cons):]
        Hb=B.T@Hyy@B; gb=B.T@Hqy
        return Hqq-gb@np.linalg.solve(Hb,gb), np.linalg.eigvalsh(Hb).min()
    def drift():
        # bordered system: multiplier of the constraint <P_rot>=const is V; returns R=V/q and m*mu_c=dV/dpi
        C=np.array([gN,gpi]).T; A=np.block([[Hyy,-C],[-C.T,np.zeros((2,2))]])
        return (np.linalg.solve(A,np.append(-Hqy,[0,0]))[n+1], np.linalg.solve(A,np.append(np.zeros(n+1),-1.))[n+1])
    gN=2*y
    gpi=2*np.concatenate([ps*kk*y[:J],ps*kk*y[J:]])
    fL,m1=restricted([gN]); fpi,m2=restricted([gN,gpi])
    return fL,fpi,m1,kk,*drift()
if __name__=='__main__':
    for Om,Gd,Gs in [(0.1,0.6,0.004),(0.06,0.5,0.0004),(2*np.sqrt(0.08),0.2,0.01),(2*np.sqrt(0.04),0.2,0.01),(2*np.sqrt(0.3),0.6,0.16)]:
        fL,fpi,m,kk,R,muc=hess_schur(Om,Gd,Gs); tp,tL,tR,tm=theory(Om,Gd,Gs)
        print('w2=%.4f Gd=%.3f Gs=%.4f | num fL=%.5f fpi=%.5f R=%.6f m*muc=%.6f | Eq.5 fL=%.5f fpi=%.5f R=%.6f m*muc=%.6f | (fpi-fL)-R^2/(m muc)=%.1e k1=%.6f'%(Om**2/4,Gd,Gs,fL,fpi,R,muc,tL,tp,tR,tm,fpi-fL-R*R/muc,kk))
