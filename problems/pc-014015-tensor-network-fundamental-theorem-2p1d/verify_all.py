#!/usr/bin/env python3
"""Independent, offline finite checks for PC-14015. No floating point, no data files.
The general theorems, including the circuit obstruction, are proved in proof.md.
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
"""
from itertools import product, permutations
from collections import Counter, defaultdict

M = 420  # common denominator of all exponents used in this file
Z = (0, 1)
negative_count = 0


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def reject(name, test):
    global negative_count
    try:
        test()
    except AssertionError as exc:
        negative_count += 1
        print("  REJECTED", name, "-", str(exc))
    else:
        raise AssertionError("negative control passed: " + name)


def faces(v):
    for i in range(len(v)):
        yield (-1)**i, v[:i] + v[i+1:]


def delta(f, v):
    return sum(sign * f(w) for sign, w in faces(v)) % M


def prism(f, lo, hi):
    return sum((-1)**i * f(lo[:i+1] + hi[i:]) for i in range(len(lo))) % M


def tab(xs, n):
    return product(xs, repeat=n)


class Group:
    def __init__(self, elements, op):
        self.g = tuple(elements)
        self.e = self.g[0]
        self.mul = {(x,y): op(x,y) for x,y in tab(self.g, 2)}
        m = self.m
        check(set(self.mul.values()) == set(self.g), "group closure")
        for a,b,c in tab(self.g, 3):
            check(m(m(a,b),c) == m(a,m(b,c)), "associativity")
        self.inv = {}
        for a in self.g:
            check(m(a,self.e) == m(self.e,a) == a, "unit")
            self.inv[a], = [b for b in self.g if m(a,b) == m(b,a) == self.e]

    def m(self,a,b):
        return self.mul[a,b]

    def diff(self,a,b):
        return self.m(self.inv[a],b)

    def bar(self,v):
        return tuple(self.diff(a,b) for a,b in zip(v,v[1:]))

    def left(self,k,v):
        return tuple(self.m(k,a) for a in v)

    def ad(self,k,a):
        return self.m(self.m(k,a),self.inv[k])

    def cosets(self,h):
        return {frozenset(self.m(a,b) for b in h) for a in self.g}


S3 = Group(permutations(range(3)), lambda x,y: tuple(x[i] for i in y))
V4 = Group(range(4), lambda x,y: x ^ y)
Z4 = Group(range(4), lambda x,y: (x+y) % 4)
T = (1,0,2)
C = (1,2,0)


def cyclic(G,K):
    for a in K:
        powers = [G.e]
        for _ in range(1,len(K)):
            powers.append(G.m(powers[-1],a))
        if set(powers)==set(K) and G.m(powers[-1],a)==G.e:
            return powers
    raise AssertionError("example stabilizer not cyclic")


class Model:
    def __init__(self,G,H,mode):
        self.G, self.H, self.mode = G, frozenset(H), mode
        self.X = tuple(sorted(G.cosets(self.H), key=lambda x: tuple(sorted(x))))
        self.o = self.H
        self.act = {(g,x):frozenset(G.left(g,x)) for g in G.g for x in self.X}
        check(self.o in self.X and len(self.X)*len(H)==len(G.g), "coset sizes")
        self.pi = {v: self.pi_raw(v) for v in tab(G.g,5)}
        self.ga = {(v,x): self.gamma_raw(v,x) for v in tab(G.g,4) for x in self.X}
        for v in tab(G.g,6):
            check(delta(self.pi.__getitem__,v)==0, "4-cocycle")
        for v in tab(G.g,5):
            for x in self.X:
                check(delta(lambda w:self.ga[w,x],v)==self.pi[v], "module pentagon")
            for a in G.g:
                check(self.pi[G.left(a,v)]==self.pi[v], "pi equivariance")
        for (v,x),c in self.ga.items():
            for a in G.g:
                check(self.ga[G.left(a,v),self.act[a,x]]==c, "module equivariance")
        self.regular = {}

    def tau(self,v):
        return (M//5 if self.mode=="coboundary" and self.G.bar(v)==(T,T,T) else 0)

    def pi_raw(self,v):
        if self.mode=="postnikov":
            a,b,c,d = self.G.bar(v)
            return (M//2)*(a&1)*(b>>1)*(c>>1)*(d>>1)
        return delta(self.tau,v)

    def gamma_raw(self,v,x):
        if self.mode=="postnikov":
            a,b,c = self.G.bar(v)
            return (M//2)*(a&1)*((v[1]^min(x))>>1)*(b>>1)*(c>>1)
        # Include a groupoid basis change to make phases depend on the spin.
        def rho(w):
            a,b = self.G.bar(w)
            if a==self.G.e or b==self.G.e:
                return 0
            pos = self.X.index(self.act[self.G.inv[w[0]],x])
            return (M//7)*((1+pos)*(1+self.G.g.index(a))+self.G.g.index(b))
        return (self.tau(v)+delta(rho,v)) % M

    def sections(self):
        G = self.G
        choices = [[a for a in G.g if self.act[a,x]==self.o and
                    (x!=self.o or a==G.e)] for x in self.X]
        for tup in product(*choices):
            yield dict(zip(self.X,tup))

    def config(self,u,x):
        return tuple(self.act[self.G.inv[a],x] for a in u)

    def links(self,u):
        return tuple(self.G.diff(u[i],u[j]) for i in range(4) for j in range(i+1,4))

    def ket(self,s,F):
        # Contract the COPY, edge-write and face tensors directly.
        ans = defaultdict(dict)
        for q in tab(self.X,4):
            u = tuple(s[x] for x in q)
            d = self.links(u)
            ans[d][q] = delta(F.__getitem__,q)
        return dict(ans)

    def sheet(self,d):
        if d in self.regular:
            return self.regular[d]
        G = self.G
        u = (G.e,) + d[:3]
        check(self.links(u)==d, "physical flat links")
        # Actual matrix of the regular surface. At a base vertex choose both
        # spins and a free tag. Transport to all other vertices using d.
        # Use c(face;tag) = (Gamma_target-Gamma_source)(tag,face).
        block = {}
        for x,y in tab(self.X,2):
            phases = []
            for t in G.g:
                def weight(face):
                    return self.ga[(t,)+face,y]-self.ga[(t,)+face,x]
                phases.append(delta(weight,u))
            check(len(set(phases))==1, "free-tag cancellation")
            block[self.config(u,y),self.config(u,x)] = phases[0]
        # After dividing out the common magnitude, the block must be
        # an outer product with all entries roots of unity.
        labels = [self.config(u,x) for x in self.X]
        for a,b,c in tab(labels,3):
            check((block[a,b]+block[b,c]-block[a,c])%M==0,"projector product")
        self.regular[d] = (labels,block)
        return labels,block

    def invariant(self,ket):
        for d,amp in ket.items():
            labels,op=self.sheet(d)
            if set(labels)!=set(amp):
                return False
            for a,b in tab(labels,2):
                if (amp[b]+op[a,b]-amp[a])%M:
                    return False
        return True

    def support_ok(self,s):
        F = dict.fromkeys(tab(self.X,3),0)
        return all(set(self.sheet(d)[0])==set(amp) for d,amp in self.ket(s,F).items())

    def recover(self,s,ket):
        K = tuple(s.values())
        # Use amplitudes in the *physical* tetrahedron basis.
        return {u:(self.ga[u,self.o]-ket[self.links(u)][self.config(u,self.o)])%M
                for u in tab(K,4)}

    def valid(self,K,omega):
        G=self.G
        for u in tab(K,4):
            for a in K:
                check(omega[G.left(a,u)]==omega[u],"failed descent")
        for v in tab(K,5):
            check(delta(omega.__getitem__,v)==self.pi[v],"failed trivialization")

    def inverse(self,K,omega):
        return {self.config(v,self.o):(self.ga[(self.G.e,)+v,self.o]-
                omega[(self.G.e,)+v])%M for v in tab(K,3)}

    def base(self,u):
        # Explicit particular solution on the complementary cyclic subgroup.
        if self.mode=="postnikov":
            return (M//4 if self.G.bar(u)==(3,3,3) else 0)
        return self.tau(u)

    def solutions(self,K):
        G=self.G
        p=cyclic(G,K)
        n=len(p)
        for j in range(n):
            result={}
            for u in tab(K,4):
                a,b,c=(p.index(t) for t in G.bar(u))
                result[u]=(self.base(u)+(M//n)*j*a*((b+c)//n))%M
            self.valid(K,result)
            yield result

    def invariant_index(self,K,omega):
        # Pair with the cyclic bar 3-cycle sum_i [a|a^i|a].
        p=cyclic(self.G,K)
        n=len(p)
        check(n>1 and M%n==0, "cyclic test range")
        total=0
        terms=Counter()
        for i in range(n):
            u=(p[0],p[1],p[(i+1)%n],p[(i+2)%n])
            total+=omega[u]-self.base(u)
            for sign,w in faces(u):
                terms[self.G.bar(w)]+=sign
        check(all(v==0 for v in terms.values()),"bar pairing cycle")
        check(total*n%M==0,"cyclic pairing torsion")
        return (total%M)//(M//n)

    def transport(self,s,F,om,h,drop=False):
        # Physical frame permutation and triangle prism first, then independent
        # check of the recovered omega and the predicted pi correction.
        G=self.G
        K=tuple(s.values())
        s2={self.act[h,x]:G.ad(h,a) for x,a in s.items()}
        K2=tuple(s2.values())
        R=lambda v: tuple(G.m(t,G.inv[h]) for t in v)
        ad=lambda v: tuple(G.ad(h,t) for t in v)
        F2={}
        for v in tab(K,3):
            dress=prism(lambda w:self.ga[w,self.o],v,R(v))
            F2[self.config(ad(v),self.o)]=(F[self.config(v,self.o)]+dress)%M
        ket2=self.ket(s2,F2)
        check(self.invariant(ket2),"transported state lost symmetry")
        new=self.recover(s2,ket2)
        self.valid(K2,new)
        for v in tab(K,4):
            corr=0 if drop else prism(self.pi.__getitem__,v,R(v))
            check((new[ad(v)]-om[v]-corr)%M==0,"prism correction")
        return frozenset(K2),self.invariant_index(K2,new)


def gauge_tests(B,s,F,om):
    G=B.G
    K=tuple(s.values())
    ket=B.ket(s,F)
    L={(a,b):(23*i*i+5)%M for i,(a,b) in enumerate(tab(B.X,2))}
    Fg={v:(F[v]+delta(L.__getitem__,v))%M for v in F}
    check(Fg!=F and B.ket(s,Fg)==ket,"edge gauge")
    Fbad=F.copy()
    q=(B.X[0],)*3
    Fbad[q]=(Fbad[q]+1)%M
    bad=B.ket(s,Fbad)
    check(bad!=ket and not B.invariant(bad),"bad face mutation was not detected")
    lam={a:(i*i+31*i+4)%M for i,a in enumerate(tab(K,2))}
    cob=lambda v:lam[G.bar(v)]
    Fp={B.config(v,B.o):(F[B.config(v,B.o)]-cob(v))%M for v in tab(K,3)}
    kp=B.ket(s,Fp)
    check(B.invariant(kp),"link gate lost symmetry")
    op=B.recover(s,kp)
    check(all((op[u]-om[u]-delta(cob,u))%M==0 for u in om),"link gate coboundary")
    check(B.invariant_index(K,om)==B.invariant_index(K,op),"link gate pairing")
    return bad


def run_case(name,B,expected):
    G=B.G
    count=0
    good=[]
    broken=[]
    for s in B.sections():
        count+=1
        K=frozenset(s.values())
        closed=all(G.m(a,b) in K for a,b in tab(K,2))
        phys=B.support_ok(s)
        check(phys==closed,"support vs closure")
        if not phys:
            broken.append(s)
            continue
        good.append(s)
        check(K & B.H=={G.e} and {G.m(h,k) for h in B.H for k in K}==set(G.g),
              "factorization")
    graph={}
    samples=[]
    for s in good:
        K=frozenset(s.values())
        for j,omega in enumerate(B.solutions(K)):
            F=B.inverse(K,omega)
            ket=B.ket(s,F)
            check(B.invariant(ket),"direct sheet test")
            check(B.recover(s,ket)==omega,"amplitude round trip")
            check(B.invariant_index(K,omega)==j,"cyclic invariant")
            bad=gauge_tests(B,s,F,omega)
            samples.append((s,F,omega,bad))
            graph[K,j]={B.transport(s,F,omega,h) for h in B.H}
    for a,orbit in graph.items():
        check(a in orbit and all(graph[b]==orbit for b in orbit),"orbit consistency")
    orbits={frozenset(x) for x in graph.values()}
    stats=(count,len(good),len(graph),len(orbits))
    check(stats==expected,"wrong counts "+str(stats))
    print("PASS",name,"sections, complements, pointed labels, orbits =",stats)
    if name=="S3/C2":
        # Off-diagonal transitive kernel, with comparison the difference
        # of the rho cochains. Count all length-two paths by matrix product.
        X=B.X
        pairs={(x,y) for x,y in tab(X,2) if x!=y}
        check({(B.act[g,X[0]],B.act[g,X[1]]) for g in G.g}==pairs,"off-diagonal orbit")
        for x,z in tab(X,2):
            check(sum((x,y) in pairs and (y,z) in pairs for y in X)==2*(x==z)+(x!=z),
                  "off-diagonal square")
        reject("nonclosed transversal",lambda:check(B.support_ok(broken[0]),"missing spin"))
        reject("single face phase",lambda:check(B.invariant(samples[0][3]),"sheet eigenvector"))
        s,F,om,_=samples[0]
        corrupt=om.copy()
        u=next(iter(corrupt))
        corrupt[u]=(corrupt[u]+1)%M
        reject("altered recovered cochain",lambda:B.valid(tuple(s.values()),corrupt))
    if B.mode=="coboundary":
        s,F,om,_=next(a for a in samples if T in a[0].values())
        reject("omitted noncentral prism",lambda:B.transport(s,F,om,C,drop=True))
    if B.mode=="postnikov":
        check(all(len(x)==2 for x in orbits),"H shift on each postnikov pair")
        s,F,om,_=samples[0]
        reject("ignored Postnikov shift",lambda:B.transport(s,F,om,1,drop=True))
        K=next(frozenset(s.values()) for s in good if 3 in s.values())
        reject("zero trivialization on diagonal",lambda:B.valid(K,dict.fromkeys(tab(K,4),0)))
    return good


def fourth_roots(B,sections):
    # Exhaust all face tables of fourth roots via physical incidence matrices.
    tuples=list(tab(B.X,3))
    configs=list(tab(B.X,4))
    for s in sections:
        bylinks=defaultdict(list)
        matrix={}
        for q in configs:
            bylinks[B.links(tuple(s[t] for t in q))].append(q)
            matrix[q]=[(sg,tuples.index(w)) for sg,w in faces(q)]
        constraints=[]
        for d,labels in bylinks.items():
            loc,reg=B.sheet(d)
            check(set(loc)==set(labels) and len(loc)==2,"regular block size")
            a,b=loc
            constraints.append((configs.index(a),configs.index(b),reg[a,b]))
        admitted=Counter()
        for table in product(range(4),repeat=len(tuples)):
            amp=tuple(sum(sg*table[j] for sg,j in matrix[q])%4 for q in configs)
            if all(((amp[a]-amp[b])*(M//4)-x)%M==0 for a,b,x in constraints):
                admitted[amp]+=1
        # Reconstruct all edge gauges independently.
        edges=list(tab(B.X,2))
        gauge={tuple(sum(sg*l[edges.index(w)] for sg,w in faces(q))%4
                     for q in tuples) for l in tab(range(4),len(edges))}
        check(set(admitted.values())=={len(gauge)},"tetrahedron fibers vs gauge")
        check((sum(admitted.values()),len(admitted),len(gauge))==(2048,32,64),"grid counts")
        print("PASS fourth-root grid K",sorted(s.values()),"accepted",sum(admitted.values()),
              "of",4**len(tuples),"rays",len(admitted),"gauge size",len(gauge))


def obstruction(B):
    # C2-valued Postnikov cocycle. Check all normalized 2-cochains.
    beta=lambda a,b,c:a*b*c
    for a,b,c,d in tab(Z,4):
        check((beta(b,c,d)^beta(a^b,c,d)^beta(a,b^c,d)^
               beta(a,b,c^d)^beta(a,b,c))==0,"Postnikov cocycle")
    for bit in Z:
        f=lambda a,b:bit*a*b
        check((f(1,1)^f(0,1)^f(1,0)^f(1,1))!=beta(1,1,1),"Postnikov class")
    check(all(B.ga[v,B.o]==0 for v in tab(B.H,4)),"Postnikov restriction")
    print("PASS nonsplit Postnikov class and subgroup restriction")
    # Integral normalized bar cycle: signed shuffles [a] x [b|b|b],
    # pure four-letter words with one a. Degenerate terms vanish.
    total=0
    bd=Counter()
    for i in range(4):
        w=(2,)*i+(1,)+(2,)*(3-i)
        v=[0]
        for a in w:
            v.append(v[-1]^a)
        total+=(-1)**i*B.pi[tuple(v)]
        for sg,f in faces(tuple(v)):
            z=B.G.bar(f)
            if 0 not in z:
                bd[z]+=sg*(-1)**i
    check(not any(bd.values()) and total%M==M//2,"normalized integral obstruction")
    print("PASS V4 4-cycle pairing = 1/2, obstructing H=1")


def disk_checks(G):
    # Evaluate the 1-edge multiplication and the one-end associativity defect.
    p=cyclic(G,G.g)
    n=len(p)
    def alpha(*v):
        a,b,c=(p.index(x) for x in G.bar(v))
        return (M//n)*a*((b+c)//n)%M
    e=G.e
    phase=lambda g,u,v:-alpha(e,g,u,v)
    end=lambda g,h,u:alpha(e,g,G.m(g,h),u)
    for g,h,u,v in tab(p,4):
        gh=G.m(g,h)
        err=phase(g,u,v)+phase(h,G.diff(g,u),G.diff(g,v))-phase(gh,u,v)
        check((err-end(g,h,u)+end(g,h,v))%M==0,"interval multiplication")
    seen=set()
    for g,h,l,u in tab(p,4):
        gh=G.m(g,h)
        a=(end(g,h,u)+end(gh,l,u)-end(h,l,G.diff(g,u))-end(g,G.m(h,l),u))%M
        check(a==alpha(e,g,gh,G.m(gh,l)),"endpoint discrepancy")
        seen.add(a)
    check(len(seen)==n,"endpoint values")
    print("PASS interval and endpoint identities for C"+str(n))
    if n==3:
        reject("inverted endpoint sign",lambda:check(all((2*x)%M==0 for x in seen),
                                                     "non-real endpoint phase"))


def open_patch(B,s,om,F):
    """Check virtual restriction and edge transport without using the ket solver."""
    G=B.G
    K=frozenset(s.values())
    Y=G.cosets(K)
    sy={y:min(y) if y!=K else G.e for y in Y}
    retract={g:G.m(g,sy[frozenset(G.left(G.inv[g],K))]) for g in G.g}
    pair={(B.act[g,B.o],frozenset(G.left(g,K))):g for g in G.g}
    check(len(pair)==len(G.g)==len(B.X)*len(Y),"virtual pair orbit")
    # Extend the new comparison to the module at z=K.
    ext={}
    for v in tab(G.g,4):
        w=tuple(retract[t] for t in v)
        ext[v]=(om[w]+prism(B.pi.__getitem__,w,v))%M
        if v in om:
            check(ext[v]==om[v],"virtual restriction")
    for k in K:
        for v in ext:
            check(ext[G.left(k,v)]==ext[v],"stabilizer transport")
    for v in B.pi:
        check(delta(ext.__getitem__,v)==B.pi[v],"new module pentagon")
    def j(x,v):
        w=(pair[x,K],)+v
        return (ext[w]-B.ga[w,x])%M
    for x in B.X:
        for v in ext:
            check((delta(lambda t:j(x,t),v)-ext[v]+B.ga[v,x])%M==0,"kernel comparison")
    for v in tab(K,3):
        check((j(B.o,v)+F[B.config(v,B.o)])%M==0,"fixed row of virtual kernel")
    # Regular sheet before J. Orbit labels at the base pair are intermediate
    # coset m and arbitrary free tag r. Compare open triangle vs edge changes.
    for m,r in product(B.X,G.g):
        def b(v):
            return (B.ga[(r,)+v,m]-B.ga[(r,)+v,B.o]+j(m,v)-j(B.o,v))%M
        l={v:b((G.e,)+v) for v in tab(K,2)}
        for v in tab(K,3):
            check(b(v)==delta(l.__getitem__,v),"uncontracted boundary legs")
        for v in tab(K,4):
            check(delta(b,v)==0,"stacked regular sheet comparison")


def operator_checks(B,sections):
    # Exhaust every physical basis column of the tetrahedral sphere.
    G=B.G
    blocks=[(G.e,)+w for w in tab(G.g,3)]
    orientations=[(sg,tri) for sg,tri in faces((0,1,2,3))]
    count=0
    for u in blocks:
        labels,op=B.sheet(B.links(u))
        for i,r in product(range(4),G.g):
            v=tuple(G.m(a,G.inv[r]) if j==i else a for j,a in enumerate(u))
            labels2,op2=B.sheet(B.links(v))
            perm={}
            phase={}
            for x in B.X:
                q=B.config(u,x)
                perm[q]=B.config(v,x)
                phase[q]=sum(sg*prism(lambda z:B.ga[z,x],
                                      tuple(u[j] for j in tri),
                                      tuple(v[j] for j in tri))
                             for sg,tri in orientations)
            check(set(perm.values())==set(labels2),"star permutation")
            for a,b in tab(labels,2):
                check((op[a,b]+phase[a]-phase[b]-op2[perm[a],perm[b]])%M==0,
                      "single-site prism does not intertwine projector")
                count+=1
    for s in sections:
        K=set(s.values())
        for om in B.solutions(K):
            F=B.inverse(K,om)
            open_patch(B,s,om,F)
            ket=B.ket(s,F)
            survivors=set()
            for u in blocks:
                d=B.links(u)
                labels,op=B.sheet(d)
                if set(d)-K:
                    check(d not in ket,"unexpected support outside link penalty kernel")
                    continue
                for q in labels:
                    survivors.add(q)
                    check(tuple(G.diff(s[q[0]],s[t]) for t in q)==u,"link uniqueness")
                for i,k in product(range(4),K):
                    v=tuple(G.m(a,G.inv[k]) if j==i else a for j,a in enumerate(u))
                    dd=B.links(v)
                    _,op2=B.sheet(dd)
                    nxt={q:tuple(B.act[k,t] if j==i else t for j,t in enumerate(q))
                         for q in labels}
                    # Ratio of the actual incident tensor weights.
                    change={q:sum(sg*(F[tuple(nxt[q][j] for j in tri)]-
                                      F[tuple(q[j] for j in tri)])
                                   for sg,tri in orientations if i in tri) for q in labels}
                    for a,b in tab(labels,2):
                        check((op[a,b]+change[a]-change[b]-op2[nxt[a],nxt[b]])%M==0,
                              "parent star does not intertwine projector")
                        check((ket[d][a]+change[a]-ket[dd][nxt[a]])%M==0,
                              "state fails parent constraint")
            # Exact orbit of a reference string under all independent star moves.
            check(survivors=={tuple(B.act[g,B.o] for g in w) for w in tab(K,4)},
                  "parent orbit")
    print("PASS",B.mode,"star/projector entries",count,"parent orbits and open patch")


def torus_checks(B):
    # A non-free, nonidentity sheet on flat V4 links. It flips the matter
    # bit at every vertex. This checks local-frame cancellation on holonomy
    # sectors which the regular surface itself annihilates.
    flip=lambda x:B.act[2,x]
    def cmp(v,x):
        a,b=B.G.bar(v)
        return (M//2)*(a&1)*((v[1]^min(x))>>1)*(b>>1)
    for x in B.X:
        for v in tab(B.G.g,4):
            check((delta(lambda w:cmp(w,x),v)-B.ga[v,flip(x)]+B.ga[v,x])%M==0,
                  "flip kernel comparisons")
        for v in tab(B.G.g,3):
            for a in B.G.g:
                check(cmp(B.G.left(a,v),B.act[a,x])==cmp(v,x),"flip equivariance")
    n=3
    pts=tuple(tab(range(n),2))
    triangles=[]
    def oriented(tri):
        return (-1)**sum(a>b for i,a in enumerate(tri) for b in tri[i+1:]),tuple(sorted(tri))
    for a,b in pts:
        p=(a,b)
        r=((a+1)%n,b)
        t=(a,(b+1)%n)
        z=((a+1)%n,(b+1)%n)
        triangles.extend([oriented((p,r,z)),oriented((p,z,t))])
    boundary=Counter()
    for sg,tri in triangles:
        for t,e in faces(tri):
            boundary[e]+=sg*t
    check(not any(boundary.values()),"torus triangulation")
    tests=0
    for h,k in tab(Z,2):
        def link(a,b):
            return ((h if abs(a[0]-b[0])==n-1 else 0) ^
                    (k if abs(a[1]-b[1])==n-1 else 0))
        def weight(shift,x):
            ans=0
            dress=0
            for sg,(a,b,c) in triangles:
                u=(0,link(a,b),link(a,c))
                check((u[1]^u[2])==link(b,c),"torus flatness")
                v=tuple(t^shift[s] for s,t in zip((a,b,c),u))
                ans+=sg*cmp(v,x)
                dress+=sg*prism(lambda w:B.ga[w,x],u,v)
            return ans%M,dress%M
        for x in B.X:
            old,_=weight(dict.fromkeys(pts,0),x)
            for i,r in product(pts,B.G.g):
                shift={p:(r if p==i else 0) for p in pts}
                new,src=weight(shift,x)
                _,tgt=weight(shift,flip(x))
                check((new-old-tgt+src)%M==0,"twisted torus star")
                tests+=1
    print("PASS torus flip/vertex prism relations across H holonomies",tests)


def main():
    print("PC-14015 | exact integer phase checks modulo",M)
    A=Model(S3,[S3.e,T],"plain")
    operator_checks(A,run_case("S3/C2",A,(4,1,3,3)))
    D=Model(S3,[S3.e,C,S3.inv[C]],"coboundary")
    operator_checks(D,run_case("S3/C3",D,(3,3,6,2)))
    run_case("C4/C2",Model(Z4,[0,2],"plain"),(2,0,0,0))
    B=Model(V4,[0,1],"postnikov")
    sections=run_case("V4/C2 twisted",B,(2,2,4,2))
    operator_checks(B,sections)
    torus_checks(B)
    fourth_roots(B,sections)
    obstruction(B)
    for n in (2,3,4):
        disk_checks(Group(range(n),lambda a,b:(a+b)%n))
    check(negative_count==7,"negative-control count")
    print("PASS all finite checks and",negative_count,"failing negative controls")


if __name__=="__main__":
    main()

