#!/usr/bin/env python3
"""Verifies from the definition (no code shared with code/): R(5,13)>=241, R(6,18)>=772, R(9,17)>=1561, R(7,27)>=1879, R(7,25)>=1843,
and R(7,27)>=1842+22+m+1 by gluing (glue() below, run with the 7,25 case).
Graph D(q,e,S,T): vertices = nonzero vectors of F_q^2 modulo multiplication by nonzero e-th powers, n=e(q+1).
  independent u,v: edge iff log_g det(u,v) mod e in S;   v=c*u: edge iff log_g(c) mod e in T.
Per graph: (1) rebuild, check symmetry, compare with witnesses/*.hex; (2) check that each generator used is an automorphism and
that the group is transitive; (3) for each orbit tau of pairs, a clique using a tau-pair can be moved to contain (0,u_tau), so
search the common neighbourhood of 0 and u_tau, then delete all tau-pairs and go on. The searches are exhaustive (cliquecheck.c).
Usage: verify.py [--write] [k,l ...]   (k,l restricts to those cases). With no k,l every case runs, each in its own process side by side;
exit 0 only if all of them pass.   (WORKERS env: search processes per case, default 6 for one case, 2 (6 for 7,27) in the full run)"""
import sys, os, subprocess, tempfile, time
from operator import itemgetter
from concurrent.futures import ThreadPoolExecutor
H=os.path.dirname(os.path.abspath(__file__)); WR="--write" in sys.argv; NW=int(os.environ.get("WORKERS","6")); ONLY=[x for x in sys.argv[1:] if "," in x]
CASES=[(79,1,3,{0},set(),5,13,0),(2,8,3,{0},{1,2},6,18,0),(311,1,5,{0,2},{2,3},9,17,0),(5,4,3,{0},{1,2},7,27,2),(613,1,3,{0},set(),7,25,0)]  # last entry: Frobenius power, 0 = none
def field(p,k):
    q=p**k
    if k==1:
        mul=lambda a,b:a*b%p; sub=lambda a,b:(a-b)%p
    elif p==2 and k==8:
        def mul(a,b):               # F_256 = F_2[x]/(x^8+x^4+x^3+x^2+1)
            r=0
            while b:
                if b&1: r^=a
                a<<=1
                if a&256: a^=0x11d
                b>>=1
            return r
        sub=lambda a,b:a^b
    else:                           # F_p[x]/(f), f monic of degree k, elements = base-p digit vectors; f accepted only if a generator exists
        dg=lambda a:[a//p**i%p for i in range(k)]
        und=lambda v:sum(c*p**i for i,c in enumerate(v))
        sub=lambda a,b:und([(x-y)%p for x,y in zip(dg(a),dg(b))])
        for fc in range(1,q):
            f=dg(fc)                # x^k = -(f0+f1 x+...) i.e. f = x^k + sum f_i x^i
            def pm(a,b,f=f):
                A,B=dg(a),dg(b); r=[0]*(2*k-1)
                for i in range(k):
                    for j in range(k): r[i+j]+=A[i]*B[j]
                for d in range(2*k-2,k-1,-1):
                    c=r[d]%p; r[d]=0
                    for i in range(k): r[d-k+i]-=c*f[i]
                return und([x%p for x in r[:k]])
            xs=set();x=1
            for i in range(q-1):
                xs.add(x); x=pm(x,p)          # p encodes the polynomial x
            if x!=1 or len(xs)!=q-1 or 0 in xs: continue   # need x of order q-1: then every nonzero element is a unit
            T=[[pm(a,b) for b in range(q)] for a in range(q)]
            mul=lambda a,b,T=T:T[a][b]; ok=True
            if ok: break
    for g in range(2,q):
        lg={};x=1
        for i in range(q-1):
            if x in lg or x==0: break
            lg[x]=i; x=mul(x,g)
        if len(lg)==q-1 and x==1: return q,g,lg,mul,sub   # every nonzero element is a power of g: a field
    raise SystemExit("no generator")
def build(p,k,e,S,T,fr=0):
    q,g,lg,mul,sub=field(p,k)
    pw=[x for x in lg if lg[x]%e==0]; assert len(pw)*e==q-1
    M=[[0]*q for _ in range(q)]
    for a in range(1,q):
        for b in range(1,q): M[a][b]=mul(a,b)
    rep={};V=[]
    for a in range(q):
        for b in range(q):
            if (a or b) and (a,b) not in rep:
                for c in pw: rep[(M[a][c],M[b][c])]=len(V)
                V.append((a,b))
    n=len(V); assert n==e*(q+1) and len(rep)==q*q-1
    def edge(u,v):
        d=sub(M[u[0]][v[1]],M[u[1]][v[0]])
        if d: return lg[d]%e in S
        i=0 if u[0] else 1
        return (lg[v[i]]-lg[u[i]])%e in T
    adj=[bytearray(n) for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i!=j: adj[i][j]=edge(V[i],V[j])
    for i in range(n):
        for j in range(i): assert adj[i][j]==adj[j][i],"not symmetric"
    add=lambda a,b: sub(a,sub(0,b))
    basis=[p**i for i in range(k)]
    ge=next(x for x in lg if lg[x]==e)
    maps=[lambda a,b,x=x:(a,add(b,M[a][x])) for x in basis]+[lambda a,b:(M[a][ge],b),lambda a,b:(a,M[b][ge]),lambda a,b:(b,sub(0,a))]
    def fp(x):
        for _ in range(fr):
            y=1
            for _ in range(p): y=mul(y,x)
            x=y
        return x
    if fr: maps.append(lambda a,b:(fp(a),fp(b)))     # field automorphism x -> x^(p^fr), checked below like the rest
    perms=[[rep[m(a,b)] for a,b in V] for m in maps]
    for P in perms:
        assert sorted(P)==list(range(n))
        for i in range(n):
            assert tuple(adj[i])==itemgetter(*P)(adj[P[i]]),"not an automorphism"
    assert V[0]==(0,1)
    inv=lambda x: next(y for y in lg if (lg[x]+lg[y])%(q-1)==0)
    def mm(A,B): return [[add(M[A[i][0]][B[0][j]],M[A[i][1]][B[1][j]]) for j in range(2)] for i in range(2)]
    def act(A,f=False): return lambda a,b:(lambda a,b:(add(M[A[0][0]][a],M[A[0][1]][b]),add(M[A[1][0]][a],M[A[1][1]][b])))(*((fp(a),fp(b)) if f else (a,b)))
    def cand2(u):
        """candidate generators of the stabiliser of vertex 0=(0,1) and vertex u; each must pass the checks in the caller."""
        a,b=V[u]; C=[P for P in perms if P[0]==0]
        if a:
            A=[[0,a],[1,b]]; d=inv(sub(0,a)); Ai=[[M[d][b],M[d][sub(0,a)]],[M[d][sub(0,1)],0]]
            assert mm(A,Ai)==[[1,0],[0,1]]
            ms=[act(mm(mm(A,D),Ai)) for D in ([[ge,0],[0,1]],[[1,0],[0,ge]])]
            if fr:
                a2,b2=fp(a),fp(b); d=M[a][inv(a2)]; c=M[sub(b,b2)][inv(a2)]
                ms.append(act([[d,0],[c,1]],True))
            C+=[[rep[m(x,y)] for x,y in V] for m in ms]
        return C
    return n,V,adj,perms,cand2
def orbitals(n,perms):
    """label pairs so that equal labels => same orbit under the generated group (up to swapping the pair)."""
    tr=[None]*n; tr[0]=list(range(n)); st=[0]          # tr[x]: group element 0 -> x
    while st:
        x=st.pop()
        for P in perms:
            y=P[x]
            if tr[y] is None: tr[y]=[P[z] for z in tr[x]]; st.append(y)
    assert all(tr),"not transitive"
    fix=[P for P in perms if P[0]==0]; lab=[-1]*n; reps=[]
    for s in range(1,n):
        if lab[s]<0:
            lab[s]=len(reps); reps.append(s); st=[s]
            while st:
                x=st.pop()
                for P in fix:
                    if lab[P[x]]<0: lab[P[x]]=lab[s]; st.append(P[x])
    L=[]
    for x in range(n):
        inv=[0]*n
        for i,z in enumerate(tr[x]): inv[z]=i
        L.append([lab[inv[y]] for y in range(n)])
    # a pair belongs to labels L[x][y] and L[y][x]; merge them
    par=list(range(len(reps)))
    def f(a):
        while par[a]!=a: a=par[a]
        return a
    for x in range(n):
        for y in range(x): par[f(L[x][y])]=f(L[y][x])
    root=[f(a) for a in range(len(reps))]
    # merged labels are one orbit of unordered pairs: L[x][y]=a and L[y][x]=b for some pair links orbit a to reversed orbit b
    return [[root[a] if a>=0 else -1 for a in r] for r in L]
def invariant(L,P):
    """True iff the pair labelling L is preserved by the vertex permutation P (needed for the deletion argument)."""
    return all(itemgetter(*P)(L[P[x]])==tuple(L[x]) for x in range(len(P)))
def jobs(n,adj,L,col,K,tmp,tag,cand2=None):
    """level 1: labels t in order, clique through the pair (0,u_t) using only pairs with labels not yet deleted.
    level 2 (if cand2): G2 = group generated by checked permutations fixing 0 and u_t, preserving adj and L. With orbits O_1..O_r of G2 on N,
    a clique through 0,u_t whose first vertex in N lies in O_i can be moved to contain w_i, its other vertices staying in O_i,...,O_r."""
    ok=[[x!=y and adj[x][y]==col for y in range(n)] for x in range(n)]; out=[]
    for t in sorted({L[0][y] for y in range(1,n) if ok[0][y]}):
        u=next(y for y in range(1,n) if ok[0][y] and L[0][y]==t)
        N=[x for x in range(n) if ok[0][x] and ok[u][x]]
        groups=[(N,K-2)]
        if cand2:
            G2=CACHE.get(u)            # the checks below do not depend on colour, label or K, so each u is checked once
            if G2 is None: G2=[P for P in cand2(u) if P[0]==0 and P[u]==u and invariant(L,P) and all(tuple(adj[i])==itemgetter(*P)(adj[P[i]]) for i in range(n))]
            CACHE[u]=G2
            inN=set(N); orb={}; reps=[]
            for x in N:
                if x not in orb:
                    orb[x]=len(reps); reps.append(x); st=[x]
                    while st:
                        y=st.pop()
                        for P in G2:
                            z=P[y]; assert z in inN
                            if z not in orb: orb[z]=orb[x]; st.append(z)
            groups=[([y for y in N if orb[y]>=i and y!=w and ok[w][y]],K-3) for i,w in enumerate(reps)]
            print(f"  {tag} colour {col} label {t}: |N|={len(N)}, {len(G2)} level-2 generators, {len(reps)} orbits",flush=True)
        for gi,(N,KK) in enumerate(groups):
            N.sort(key=lambda x:-sum(ok[x][y] for y in N))      # order by degree, high degree first
            fn=os.path.join(tmp,f"{tag}_{col}_{t}_{gi}")
            with open(fn,"w") as h:
                h.write(f"{len(N)} {KK}\n"+"".join("".join("1" if ok[x][y] else "0" for y in N)+"\n" for x in N))
            parts=48 if len(N)>150 else 1
            out+=[(fn,i,parts) for i in range(parts)]
        for x in range(n):
            r,l=ok[x],L[x]
            for y in range(n):
                if l[y]==t: r[y]=False
    assert not any(any(r) for r in ok),"some pair type was not covered"
    return out
def glue(V,adj,exe,tmp):
    """G = the (7,25)-graph just verified, H a (7,3)-graph, M a common induced subgraph split into two parts, F = Xu-Shao-Radziszowski gluing
    (SIAM J. Discrete Math. 25 (2011), Theorem 3). alpha(F) <= 24+2 follows from the hypotheses checked here (proof in SUBMISSION_DRAFT.md);
    K7-freeness of F is checked directly by exhaustive search."""
    import json
    from itertools import combinations
    D=json.load(open(os.path.join(H,"witnesses","glue_7_27.json"))); ne={frozenset(x) for x in D["H_nonedges"]}; h=22; n=len(V)
    he=lambda x,y: x!=y and frozenset((x,y)) not in ne
    assert all(len(x)==2 and x<=set(range(h)) for x in ne)
    assert not any(all(not he(x,y) for x,y in combinations(t,2)) for t in combinations(range(h),3)),"H has an independent 3-set"
    assert not any(all(he(x,y) for x,y in combinations(t,2)) for t in combinations(range(h),7)),"H has a K7"
    q=613; cub={pow(x,3,q) for x in range(1,q)}; idx={}
    for i,(a,b) in enumerate(V):
        for c in cub: idx[a*c%q,b*c%q]=i
    hs=[t[0] for t in D["M"]]; gs=[idx[t[1],t[2]] for t in D["M"]]; m=len(hs)
    assert len(set(hs))==m and len(set(gs))==m and set(hs)<=set(range(h))
    assert all(bool(adj[gs[i]][gs[j]])==he(hs[i],hs[j]) for i,j in combinations(range(m),2)),"M is not a common induced subgraph"
    side=D["side"]; assert len(side)==m and set(side)=={0,1}
    k6=[t for t in combinations(range(m),6) if all(he(hs[i],hs[j]) for i,j in combinations(t,2))]
    assert all(2<=sum(side[i] for i in t)<=4 for t in k6),"a K6 of M has fewer than 2 vertices in some part"
    N=n+h+m; F=[bytearray(N) for _ in range(N)]
    def e(x,y): F[x][y]=F[y][x]=1
    for i in range(n): F[i][:n]=adj[i]
    for x,y in combinations(range(h),2):
        if he(x,y): e(n+x,n+y)
    for i in range(m):
        w=n+h+i; e(gs[i],n+hs[i])
        for y in range(n):
            if adj[gs[i]][y]: e(w,y)
        for y in range(h):
            if he(hs[i],y): e(w,n+y)
        for j in range(i):
            if side[i]==side[j] and he(hs[i],hs[j]): e(w,n+h+j)
    txt="".join("%0*x\n"%((N+3)//4,int("".join(map(str,r)),2)) for r in F); fw=os.path.join(H,"witnesses",f"r7_27_glued_n{N}.hex")
    if WR: open(fw,"w").write(txt)
    same=open(fw).read()==txt; res={}
    for K in (7,6):
        fn=os.path.join(tmp,f"F{K}")
        with open(fn,"w") as f: f.write(f"{N} {K}\n"+"".join("".join(map(str,r))+"\n" for r in F))
        with ThreadPoolExecutor(NW) as ex: res[K]=set(ex.map(lambda i:subprocess.run([exe,fn,str(i),"16"],stdout=subprocess.DEVNULL).returncode,range(16)))
    ok=same and res[7]=={0} and 10 in res[6]
    print(f"GLUED: |M|={m}, n={N}, no K7 (all {N} roots): {res[7]=={0}} control K6 found: {10 in res[6]} file ok: {same} => R(7,27)>={N+1}: {ok}",flush=True)
    return ok
CACHE={}
sel=[c for c in CASES if not ONLY or f"{c[5]},{c[6]}" in ONLY]
if not sel: raise SystemExit("no such case")
if len(sel)>1:                     # independent cases: one process each
    ps=[(c,subprocess.Popen([sys.executable,os.path.abspath(__file__),f"{c[5]},{c[6]}"]+(["--write"] if WR else []),
         env={**os.environ,"WORKERS":os.environ.get("WORKERS","5" if c[6] in (25,27) else "2")},stdout=subprocess.PIPE,text=True)) for c in sel]
    if not ONLY:                   # round 5: conditional R(5,31)>=1152, R(5,32)>=1166 (its own script; alpha(X(281,4,{0}))<=28 is taken from ramsey-lift2)
        ps+=[("5,"+L,subprocess.Popen([sys.executable,os.path.join(H,"verify_r5_31.py"),L],env={**os.environ,"WORKERS":"2"},stdout=subprocess.PIPE,text=True)) for L in ("31","32")]
    rcs=[]
    for c,q in ps: print(q.communicate()[0],end="",flush=True); rcs.append(q.returncode)
    print("ALL OK" if not any(rcs) else f"FAILED {rcs}"); sys.exit(0 if not any(rcs) else 1)
T0=time.time(); lap=lambda m: print(f"  [{time.time()-T0:.0f}s] {m}",flush=True)
good=True
with tempfile.TemporaryDirectory() as tmp:
    exe=os.path.join(tmp,"cc"); subprocess.check_call(["cc","-O3","-mcpu=native","-o",exe,os.path.join(H,"cliquecheck.c")])
    run=lambda j:subprocess.run([exe,j[0],str(j[1]),str(j[2])],stdout=subprocess.DEVNULL).returncode
    for p,k,e,S,T,a,b,fr in CASES:
        if (p,k,e,S,T,a,b,fr) not in sel: continue
        n,V,adj,perms,cand2=build(p,k,e,S,T,fr); lap("graph built"); L=orbitals(n,perms); tag=f"r{a}_{b}_n{n}"
        inv_ok=all(invariant(L,P) for P in perms)     # labels preserved by every generator, so by the group
        c2=cand2 if n>1600 else None; CACHE.clear(); lap("labels checked")
        fn=os.path.join(H,"witnesses",tag+".hex"); txt="".join("%0*x\n"%((n+3)//4,int("".join(map(str,r)),2)) for r in adj)
        if WR: open(fn,"w").write(txt)
        same=open(fn).read()==txt
        with ThreadPoolExecutor(NW) as ex:
            r1=list(ex.map(run,jobs(n,adj,L,1,a,tmp,tag,c2))); r0=list(ex.map(run,jobs(n,adj,L,0,b,tmp,tag,c2)))
        lap("searches done")
        # positive controls: K_{a-1} and an independent (b-1)-set exist, and the checker must find them (exit code 10)
        ctl=all(any(run(j)==10 for j in jobs(n,adj,L,c,m,tmp,tag+"c",c2)) for c,m in ((1,a-1),(0,b-1)))
        o=inv_ok and same and ctl and set(r1)=={0} and set(r0)=={0}; good&=o
        print(f"n={n} degree={sum(adj[0])} no K{a}: {set(r1)=={0}} no independent {b}-set: {set(r0)=={0}} file ok: {same} controls: {ctl} labels invariant: {inv_ok} => R({a},{b})>={n+1}: {o}",flush=True)
        if (a,b)==(7,25): good&=o and glue(V,adj,exe,tmp)
sys.exit(0 if good else 1)
