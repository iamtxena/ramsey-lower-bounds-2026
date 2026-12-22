#!/usr/bin/env python3
"""Converts witnesses/*.hex to graph6 (graph6/*.g6) and checks round-trip. Run with --write to regenerate."""
import os,sys
H=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..")
def rows(f):
    R=open(f).read().split(); n=len(R)
    V=[int(r,16) for r in R]; assert all(v>>n==0 for v in V)
    return n,[[(v>>(n-1-j))&1 for j in range(n)] for v in V]
def to_g6(n,A):
    assert n<258047; hdr=chr(n+63) if n<63 else chr(126)+''.join(chr(((n>>s)&63)+63) for s in (12,6,0))
    bits=[A[i][j] for j in range(n) for i in range(j)]; bits+= [0]*(-len(bits)%6)
    return hdr+''.join(chr(63+int(''.join(map(str,bits[k:k+6])),2)) for k in range(0,len(bits),6))
ok=True
for name in ("r7_27_glued_n1879","r5_31_glued_n1151","r5_32_glued_n1165"):
    n,A=rows(os.path.join(H,"witnesses",name+".hex"))
    assert all(A[i][j]==A[j][i] and A[i][i]==0 for i in range(n) for j in range(n)), name
    s=to_g6(n,A); p=os.path.join(H,"graph6",name+".g6")
    if "--write" in sys.argv: open(p,"w").write(s+"\n")
    same=open(p).read().strip()==s; ok&=same; print(name,"n=%d edges=%d graph6 %s"%(n,sum(map(sum,A))//2,"OK" if same else "MISMATCH"))
sys.exit(0 if ok else 1)
