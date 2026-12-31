"""Real-time GP of the kick protocol. usage: rt.py V0 T dt Ns kappa(0 = one winding 2pi/L)
Initial state: Newton ground state INCLUDING the pin, pin attractive on the density maximum x=0.
The kick is carried as a twist: psi = e^{i kappa x} phi, phi periodic."""
import sys, numpy as np
from gpstatic import *
Om=2*np.sqrt(.08); Gd=.2; Gs=.01
V0,T,dt=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); Ns=int(sys.argv[4]); kap=float(sys.argv[5]); npc=int(sys.argv[6]) if len(sys.argv)>6 else 32
k=solve(Om,Gd,Gs)[2]; y,mu,_=solve(Om,Gd,Gs,V0,k,1)
L=Ns*np.pi/k; Ng=npc*Ns; x=np.arange(Ng)*L/Ng; kg=2*np.pi*np.fft.fftfreq(Ng,L/Ng)
# phi e^{-ikx} is periodic on one stripe period pi/k (odd harmonics only)
f=np.stack([sum(y[s*J+j]*np.exp(1j*(ps[j]-1)*k*x) for j in range(J)) for s in (0,1)])
if kap==0: kap=2*np.pi/L
Vp=-abs(V0)*np.cos(2*k*x); n0=(abs(f)**2).sum(0); assert n0[0]==n0.max()   # density maximum at the pin
p=kg+k+kap; eu=.5*(p-1)**2; ed=.5*(p+1)**2; A=(eu+ed)/2; B=(eu-ed)/2; r=np.sqrt(B*B+Om*Om/4)
def K(t):
    e=np.exp(-1j*A*t); c=np.cos(r*t); s=-1j*np.sin(r*t)/r
    return e*(c+s*B),e*s*Om/2,e*(c-s*B)
def kin(f,M):
    F=np.fft.fft(f,axis=1); return np.fft.ifft(np.stack([M[0]*F[0]+M[1]*F[1],M[1]*F[0]+M[2]*F[1]]),axis=1)
if dt*max(eu.max(),ed.max())>np.pi and Ns>1: print('WARNING: dt*Ekin_max > pi, split-step resonance possible')
half,full=K(dt/2),K(dt)
def obs(f):
    F=abs(np.fft.fft(f,axis=1))**2; n=(abs(f)**2).sum(0)
    return (((p-1)*F[0]).sum()+((p+1)*F[1]).sum())/F.sum()/kap, -np.angle((n*np.exp(-2j*k*x)).mean())/(2*k)
N=int(round(T/dt)); m=20; ts=[];Ps=[];Xs=[]
f=kin(f,half)
for st in range(1,N+1):
    a,b=abs(f[0])**2,abs(f[1])**2; n=Gd*(a+b)+Vp; s=Gs*(a-b)
    f=f*np.exp(-1j*dt*np.stack([n+s,n-s]))
    if st%m: f=kin(f,full)
    else:
        f=kin(f,half); o=obs(f); ts.append(st*dt); Ps.append(o[0]); Xs.append(o[1]); f=kin(f,half)
ts,Ps,Xs=map(np.array,(ts,Ps,Xs)); X=np.unwrap(2*k*Xs)/(2*k); g=ts>=20
print('V0=-%g Ns=%d kappa=%.5f dt=%g window [20,%g]: plateau=%.5f  drift V/kappa=%.6f  max|x_s|/kappa=%.3f  norm-1=%.1e'%(V0,Ns,kap,dt,T,Ps[g].mean(),np.polyfit(ts[g],X[g],1)[0]/kap,abs(X).max()/kap,(abs(f)**2).sum(0).mean()-1))
