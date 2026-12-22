/* Independent exhaustive clique test. Input file: n K, then n rows of 0/1. Args: file part parts.
   Exit 0: no K-clique whose highest vertex i has i%parts==part. Exit 10: found one (re-checked and printed). Exit 2: bad input.
   Bound: P is split greedily into need-1 independent classes (each class: repeatedly take the lowest remaining vertex and drop its
   neighbours). A clique has at most one vertex per class, so a need-clique must use a leftover vertex. Branch on every leftover v,
   then remove v from P: each need-clique is caught at the first leftover vertex it contains. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int n,K,W;static u64 (*A)[32];static int st[64];
static int adj(int i,int j){return A[i][j/64]>>(j%64)&1;}
static int rec(const u64*P,int need,int depth){
  if(need==0){for(int i=0;i<depth;i++)for(int j=0;j<i;j++)if(!adj(st[i],st[j]))exit(3);
    for(int i=0;i<depth;i++)printf("%d ",st[i]);printf("\n");return 1;}
  u64 L[32],Q[32],R[32];int cnt=0;for(int w=0;w<W;w++){L[w]=R[w]=P[w];cnt+=__builtin_popcountll(P[w]);}
  if(cnt<need)return 0;
  for(int c=0;c<need-1;c++){                       /* peel one independent class off L */
    u64 any=0;for(int w=0;w<W;w++)any|=Q[w]=L[w];
    if(!any)return 0;                              /* covered by fewer than need classes */
    for(int w=0;w<W;w++)while(Q[w]){int b=__builtin_ctzll(Q[w]);const u64*r=A[w*64+b];
      L[w]&=~(1ull<<b);Q[w]&=~(1ull<<b);for(int t=w;t<W;t++)Q[t]&=~r[t];}}
  for(int w=W-1;w>=0;w--)while(L[w]){int b=63-__builtin_clzll(L[w]),v=w*64+b;L[w]&=~(1ull<<b);
    for(int t=0;t<W;t++)Q[t]=R[t]&A[v][t];st[depth]=v;if(rec(Q,need-1,depth+1))return 1;R[w]&=~(1ull<<b);}
  return 0;}
int main(int c,char**v){if(c!=4)return 2;FILE*f=fopen(v[1],"r");if(!f||fscanf(f,"%d %d",&n,&K)!=2||n<0||n>2048||K<1||K>60)return 2;
  int part=atoi(v[2]),parts=atoi(v[3]);if(parts<1||part<0||part>=parts)return 2;
  W=(n+63)/64;A=calloc(n?n:1,sizeof *A);char*s=malloc(2100);
  for(int i=0;i<n;i++){if(fscanf(f,"%2099s",s)!=1||(int)strlen(s)!=n)return 2;for(int j=0;j<n;j++)if(s[j]=='1')A[i][j/64]|=1ull<<(j%64);}
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++)if(adj(i,j)!=adj(j,i)||(i==j&&adj(i,i)))return 2;
  for(int i=part;i<n;i+=parts){u64 P[32]={0};for(int j=0;j<i;j++)if(adj(i,j))P[j/64]|=1ull<<(j%64);st[0]=i;if(rec(P,K-1,1))return 10;}
  return 0;}
