#!/usr/bin/env python3
"""Conditional bound R(5,31) >= 1152 (and R(5,32) >= 1166 with argument 32) by Xu-Shao-Radziszowski gluing (SIAM J. Discrete Math. 25 (2011), Theorem 3; proof of the
independence bound also in SUBMISSION_DRAFT.md). No code shared with code/.
 G = D(281,4,{0},{}): vertices = nonzero vectors of F_281^2 modulo 4th powers (1128), u~v iff det(u,v) is a nonzero 4th power.
     (= X(281,4,{0}) of Petebacher/ramsey-lift2.)  alpha(G) <= 28 is NOT checked here: it is taken from ramsey-lift2 (exact, several programs, unrefereed).
 H = C13(2,3,4,6), the complement of the (3,5)-graph C13(1,5): checked here to have no K5 and no independent 3-set.
 M = common induced subgraph (witnesses/glue_5_31.json), split W1/W2.
Checks: M induced in both; F built from the definition; F has no K5 (exhaustive over all roots, cliquecheck.c); control: F has a K4;
 the file witnesses/r5_31_glued_n1151.hex matches.  Then alpha(F) <= alpha(G)+alpha(H) <= 28+2, so F is a (5,31)-graph IF alpha(G)<=28.
 Also checks G itself has no K5 (part of the F search, since G is an induced subgraph of F)."""
import sys,os,json,subprocess,tempfile
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
H0=os.path.dirname(os.path.abspath(__file__)); WR="--write" in sys.argv
q=281; P4={pow(x,4,q) for x in range(1,q)}; assert len(P4)==70
# vertices: canonical representatives (first nonzero coordinate made to lie in a fixed coset-representative set)
reps={}; V=[]
for a in range(q):
    for b in range(q):
        if (a or b) and (a,b) not in reps:
            for c in P4: reps[(a*c%q,b*c%q)]=len(V)
            V.append((a,b))
n=len(V); assert n==1128 and len(reps)==q*q-1
gadj=lambda i,j: i!=j and (V[i][0]*V[j][1]-V[i][1]*V[j][0])%q in P4
L=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 31
D=json.load(open(os.path.join(H0,"witnesses",f"glue_5_{L}.json")))
if L==31:
    h=13; he=lambda x,y: x!=y and min((x-y)%h,(y-x)%h) in (2,3,4,6); aH=2
else:       # H = complement of the (4,5)-graph given in graph6
    s6=D["H_g6_complement_of"]; h=ord(s6[0])-63; assert h==24; bits=[(ord(c)-63)>>(5-i)&1 for c in s6[1:] for i in range(6)]
    E6=set(); k=0
    for j in range(1,h):
        for i in range(j):
            if bits[k]: E6.add(frozenset((i,j)))
            k+=1
    he=lambda x,y: x!=y and frozenset((x,y)) not in E6; aH=3
assert not any(all(not he(x,y) for x,y in combinations(t,2)) for t in combinations(range(h),aH+1)),"H has a too large independent set"
assert not any(all(he(x,y) for x,y in combinations(t,2)) for t in combinations(range(h),5)),"H has K5"
hs=[t[0] for t in D["M"]]; gs=[reps[(t[1]%q,t[2]%q)] for t in D["M"]]; m=len(hs); side=D["side"]
assert len(set(hs))==m and len(set(gs))==m and set(hs)<=set(range(h)) and len(side)==m and set(side)=={0,1}
assert all(gadj(gs[i],gs[j])==he(hs[i],hs[j]) for i,j in combinations(range(m),2)),"M not common induced"
k4=[t for t in combinations(range(m),4) if all(he(hs[i],hs[j]) for i,j in combinations(t,2))]
cond=all(sum(side[i] for i in t)==2 for t in k4)
N=n+h+m; F=[bytearray(N) for _ in range(N)]
def e(x,y): F[x][y]=F[y][x]=1
for i in range(n):
    for j in range(i):
        if gadj(i,j): e(i,j)
for x,y in combinations(range(h),2):
    if he(x,y): e(n+x,n+y)
for i in range(m):
    w=n+h+i; e(gs[i],n+hs[i])
    for y in range(n):
        if gadj(gs[i],y): e(w,y)
    for y in range(h):
        if he(hs[i],y): e(w,n+y)
    for j in range(i):
        if side[i]==side[j] and he(hs[i],hs[j]): e(w,n+h+j)
txt="".join("%0*x\n"%((N+3)//4,int("".join(map(str,r)),2)) for r in F); fw=os.path.join(H0,"witnesses",f"r5_{L}_glued_n{N}.hex")
if WR: open(fw,"w").write(txt)
same=open(fw).read()==txt
with tempfile.TemporaryDirectory() as tmp:
    exe=os.path.join(tmp,"cc"); subprocess.check_call(["cc","-O3","-o",exe,os.path.join(H0,"cliquecheck.c")])
    res={}
    for K in (5,4):
        fn=os.path.join(tmp,f"F{K}"); open(fn,"w").write(f"{N} {K}\n"+"".join("".join(map(str,r))+"\n" for r in F))
        with ThreadPoolExecutor(int(os.environ.get("WORKERS","6"))) as ex:
            res[K]=set(ex.map(lambda i:subprocess.run([exe,fn,str(i),"12"],stdout=subprocess.DEVNULL).returncode,range(12)))
ok=same and res[5]=={0} and 10 in res[4]
print(f"R(5,{L}) glue: |M|={m}, K4s of M={len(k4)}, split condition (each K4 of M 2+2): {cond}, n(F)={N}, no K5: {res[5]=={0}}, control K4: {10 in res[4]}, file ok: {same}"
      f" => (given alpha(X(281,4,{{0}}))<=28 from ramsey-lift2, alpha(H)<={aH} checked) R(5,{L})>={N+1}: {ok}",flush=True)
sys.exit(0 if ok else 1)
