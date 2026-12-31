import sympy as sp
q,s,k,Om,Gd,Gs=sp.symbols('q s k Omega G_d G_s',real=True)
al,z,be,w=sp.symbols('alpha z beta w',real=True)
A=sp.sqrt((1+s)/2); B=sp.sqrt((1-s)/2)
ka=2*k*(1-q); kz=2*k*(q+2*k-1); kb=2*k*(q+1); kw=2*k*(2*k-1-q)
n1=A*(al+z)+B*(be+w); s1=A*(al+z)-B*(be+w)
Q=ka*al**2+kz*z**2+kb*be**2+kw*w**2+Gd*n1**2+Gs*s1**2+Om*(A*be+B*al)
y=[al,z,be,w]
H=sp.Matrix(4,4,lambda i,j: sp.diff(Q,y[i],y[j]))
b=sp.Matrix([sp.diff(Q,v).subs({al:0,z:0,be:0,w:0}) for v in y])
Qmin=-(b.T*H.LUsolve(b))[0]/2
e0=((q+k-1)**2*(1+s)+(q-k+1)**2*(1-s))/4+Gs*s**2/2
e=e0+Qmin
# k* : expand
D=sp.simplify(sp.diff(Qmin,k).subs({q:0,s:0,k:1})/Om**2)
print('D =',sp.factor(D))
kappa=-Om**2*D
def d(expr,*vs): return sp.diff(expr,*vs).subs({q:0,s:0,k:1})
Qqq=sp.factor(sp.simplify(d(Qmin,q,q)/Om**2))
Qqs=sp.factor(sp.simplify(d(Qmin,q,s)/Om**2))
Qss=sp.factor(sp.simplify(d(Qmin,s,s)/Om**2))
print('Qqq=',Qqq); print('Qqs=',Qqs); print('Qss=',Qss)
# e0 cross term: d^2 e0/dq ds at k=1+kappa = kappa
Gam2=sp.factor(sp.simplify(Qqs-D))
print('Gamma2 (e_qs/Om^2)=',Gam2)
# compare MS chi_M: -Qss vs Gd(1+Gd+Gs)/(8(1+Gd)^2(1+Gs))
print('chi check', sp.simplify(-Qss - Gd*(1+Gd+Gs)/(8*(1+Gd)**2*(1+Gs))))
# contrast at q=s=0
sol=H.subs({q:0,s:0,k:1}).LUsolve(-b.subs({q:0,s:0,k:1}))
C=sp.simplify(2*n1.subs(dict(zip(y,sol))).subs({s:0}))
print('contrast=',sp.factor(C))
