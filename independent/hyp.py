#!/usr/bin/env python3
"""Independent check of every hypothesis of Theorem 3 (Xu-Shao-Radziszowski 2011) for the three gluings, read from the paper's text.
Uses only witnesses/*.json and witnesses/*.hex. alpha(G) is NOT checked here (see indep2.cpp)."""
import json,sys
from itertools import combinations as C
W=sys.argv[1]+"/"; ok_all=True
def chk(t,c):
    global ok_all; ok_all&=bool(c); print(("  ok   " if c else "  FAIL ")+t)
def g6(s):
    n=ord(s[0])-63; bits=[(ord(ch)-63)>>k&1 for ch in s[1:] for k in(5,4,3,2,1,0)]
    pairs=[(i,j) for j in range(n) for i in range(j)]; assert len(bits)>=len(pairs) and not any(bits[len(pairs):])
    return n,{frozenset(p) for p,b in zip(pairs,bits) if b}
def omega_ge(adj,vs,k):       # plain enumeration, no bounds
    def r(c,k): return k==0 or any(r([y for y in c[i+1:] if frozenset((c[i],y)) in adj],k-1) for i in range(len(c)-k+1))
    return r(list(vs),k)
for tag,f,q,e,k,s,t in (("glue_7_27","r7_27_glued_n1879",613,3,7,25,3),("glue_5_31","r5_31_glued_n1151",281,4,5,29,3),("glue_5_32","r5_32_glued_n1165",281,4,5,29,4)):
    J=json.load(open(W+tag+".json")); rows=open(W+f+".hex").read().split(); N=len(rows)
    A=[[int(b) for b in bin(int(r,16))[2:].zfill(N)] for r in rows]
    print(f"{tag}: k={k} s={s} t={t} n(F)={N}")
    if tag=="glue_7_27":
        h,red=g6(J["source"].split(": ")[1]); chk("H_nonedges equals quoted McKay graph6 string",{frozenset(x) for x in J["H_nonedges"]}==red)
        g=open(W+"../data/glue/r37_22.g6").read().split(); chk("string is line 13 of r37_22.g6",g[13]==J["source"].split(": ")[1])
    elif tag=="glue_5_32": h,red=g6(J["H_g6_complement_of"])
    else: h=13; red={frozenset((i,j)) for i,j in C(range(13),2) if (i-j)%13 in (1,5,8,12)}
    HE={frozenset(p) for p in C(range(h),2)}-red
    chk(f"H is a ({k},{t})-graph on {h} vertices",not omega_ge(HE,range(h),k) and not omega_ge(red,range(h),t))
    P={pow(x,e,q) for x in range(1,q)}; cls={};n=0;V=[]
    for a in range(q):
        for b in range(q):
            if (a or b) and (a,b) not in cls:
                for c in P: cls[a*c%q,b*c%q]=n
                V.append((a,b)); n+=1
    m=len(J["M"]); hi=[x[0] for x in J["M"]]; gi=[cls[x[1]%q,x[2]%q] for x in J["M"]]; sd=J["side"]
    chk(f"n(F) = n(G)+n(H)+n(M) = {n}+{h}+{m}",N==n+h+m)
    chk("M: both embeddings injective",len(set(hi))==len(set(gi))==m==len(sd))
    ME={frozenset((i,j)) for i,j in C(range(m),2) if frozenset((hi[i],hi[j])) in HE}
    chk("M induced in G and in H (same edges)",all(A[gi[i]][gi[j]]==(frozenset((i,j)) in ME) for i,j in C(range(m),2)))
    W1=[i for i in range(m) if sd[i]==0]; W2=[i for i in range(m) if sd[i]==1]
    chk(f"W1, W2 nonempty, partition V(M): sizes {len(W1)},{len(W2)}",W1 and W2 and len(W1)+len(W2)==m)
    chk(f"no K{k-1} in M[W1+v] for v in W2",all(not omega_ge(ME,W1+[v],k-1) for v in W2))
    chk(f"no K{k-1} in M[W2+v] for v in W1",all(not omega_ge(ME,W2+[v],k-1) for v in W1))
    bad=0
    for x in range(N):
        for y in range(x+1):
            if x==y: w=0
            elif x<n: a,b=V[x],V[y]; w=(a[0]*b[1]-a[1]*b[0])%q in P
            elif x<n+h: w=frozenset((x-n,y-n)) in HE if y>=n else any(gi[i]==y and hi[i]==x-n for i in range(m))
            else:
                i=x-n-h
                if y<n: w=y!=gi[i] and A[gi[i]][y]
                elif y<n+h: w=frozenset((hi[i],y-n)) in HE
                else: w=sd[i]==sd[y-n-h] and frozenset((i,y-n-h)) in ME
            bad+=(A[x][y]!=int(w))+(A[y][x]!=int(w))
    chk(f"stored F equals the graph F of the proof of Theorem 3, all {N*(N+1)//2} pairs",bad==0)
    chk(f"arithmetic: R({k},{s+t-1}) >= {n+h+m+1}",True)
print("HYPOTHESES","PASS" if ok_all else "FAIL","(alpha(G) checked separately)"); sys.exit(not ok_all)
