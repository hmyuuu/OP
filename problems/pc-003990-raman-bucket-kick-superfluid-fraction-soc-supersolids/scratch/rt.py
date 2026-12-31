import numpy as np, sys
from gpnum import energy, gs, ps, J
from scipy.optimize import minimize_scalar
Om=2*np.sqrt(0.08); Gd=0.2; Gs=0.01
V0=float(sys.argv[1]) if len(sys.argv)>1 else 0.0
kk=minimize_scalar(lambda k: gs(0,k,Om,Gd,Gs)[1],bounds=(0.8,1.0),method='bounded',options={'xatol':1e-11}).x
Ns=32; L=Ns*np.pi/kk; Ng=2048
x=np.arange(Ng)*L/Ng; kg=2*np.pi*np.fft.fftfreq(Ng,L/Ng)
# initial state from Fourier amplitudes
y,_=gs(0,kk,Om,Gd,Gs)
u=sum(y[j]*np.exp(1j*ps[j]*kk*x) for j in range(J)); d=sum(y[J+j]*np.exp(1j*ps[j]*kk*x) for j in range(J))
n_init=abs(u)**2+abs(d)**2; xs=-np.angle(np.mean(n_init*np.exp(-2j*kk*x)))/(2*kk)
Vp=-abs(V0)*np.cos(2*kk*(x-xs))  # attractive pin centred on a density maximum
def nonlin(u,d,dt,imag=False):
    n=abs(u)**2+abs(d)**2; s=abs(u)**2-abs(d)**2
    Vu=Gd*n+Gs*s+Vp; Vd=Gd*n-Gs*s+Vp
    f=(lambda V: np.exp(-V*dt)) if imag else (lambda V: np.exp(-1j*V*dt))
    return u*f(Vu), d*f(Vd)
def kin(u,d,dt,imag=False):
    U=np.fft.fft(u); D=np.fft.fft(d)
    eu=0.5*(kg-1)**2; ed=0.5*(kg+1)**2
    # 2x2 per k: [[eu, Om/2],[Om/2, ed]]
    a=(eu+ed)/2; b=(eu-ed)/2; c=Om/2; r=np.sqrt(b*b+c*c)
    tau=-dt if imag else -1j*dt
    # exp(tau*(a + b sz + c sx)) = e^{tau a}(cosh(tau r) + sinh(tau r)/r (b sz + c sx))
    ch=np.cosh(tau*r); sh=np.sinh(tau*r)/r; ea=np.exp(tau*a)
    U2=ea*(ch*U+sh*(b*U+c*D)); D2=ea*(ch*D+sh*(c*U-b*D))
    return np.fft.ifft(U2), np.fft.ifft(D2)
def norm(u,d):
    nr=np.sqrt(np.mean(abs(u)**2+abs(d)**2)); return u/nr, d/nr
# imaginary-time polish (with pin if any)
for it in range(4000):
    u,d=kin(u,d,0.01/2,True); u,d=nonlin(u,d,0.01,True); u,d=kin(u,d,0.01/2,True); u,d=norm(u,d)
def Plab(u,d):
    U=np.fft.fft(u); D=np.fft.fft(d)
    return (np.sum((kg-1)*abs(U)**2)+np.sum((kg+1)*abs(D)**2))/(np.sum(abs(U)**2)+np.sum(abs(D)**2))
def stripepos(u,d):
    n=abs(u)**2+abs(d)**2; return np.angle(np.mean(n*np.exp(-2j*kk*x)))/(2*kk)
print('P0',Plab(u,d))
kap=2*np.pi/L
u=u*np.exp(1j*kap*x); d=d*np.exp(1j*kap*x)
dt=float(sys.argv[3]) if len(sys.argv)>3 else 0.005; T=float(sys.argv[2]) if len(sys.argv)>2 else 400
ts=[];Ps=[];Xs=[]
nsteps=int(T/dt)
for st in range(nsteps):
    u,d=kin(u,d,dt/2); u,d=nonlin(u,d,dt); u,d=kin(u,d,dt/2)
    if st%20==0: ts.append(st*dt); Ps.append(Plab(u,d)); Xs.append(stripepos(u,d))
ts=np.array(ts); Ps=np.array(Ps)/kap; Xs=np.unwrap(np.array(Xs)*2*kk)/(2*kk)
for a,b in [(20,T/2),(T/2,T),(20,T)]:
    m=(ts>=a)&(ts<=b); print('avg P/(N kappa) over [%g,%g]: %.5f'%(a,b,Ps[m].mean()))
m=ts>20; sl=np.polyfit(ts[m],Xs[m],1)[0]
print('stripe drift velocity / kappa = %.5f'%(sl/kap))
print('k1=',kk,'kappa=',kap)
