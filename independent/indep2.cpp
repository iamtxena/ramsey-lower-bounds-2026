// Independent audit verifier, written from scratch. Works on the *stored hex witness*, not on a rebuilt graph.
// usage: indep WITNESS.hex nG q e K A mode
//   nG = size of the leading block G; G is claimed to be X(q,e,{0}); K = forbidden clique size; A = forbidden indep. size of G
//   mode: bit1 = check K-clique-freeness of the whole graph (every root, NO symmetry); bit2 = prove alpha(G)<A using pair orbits
//   A-1 and K-1 are also searched as positive controls.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef unsigned long long u64; typedef bitset<1920> B;
static double now(){return omp_get_wtime();}
template<int Z> struct S{ typedef bitset<Z> B; // clique search: is there a clique of size need inside P (graph a)?
  const vector<B>&a; atomic<bool>*stop; vector<int> cur; u64 nodes=0;
  bool rec(B P,int need){
    if(!need)return true; if((int)P.count()<need)return false; if(stop&&stop->load(memory_order_relaxed))return false; nodes++;
    if(need==1){cur.push_back(P._Find_first());return true;}
    // greedy colour classes; vertices in the first need-1 classes can never start a need-clique among themselves
    vector<B> cls; B U=P; vector<int> br;
    while(U.any()&&(int)cls.size()<need-1){B Q=U,C;for(int v=Q._Find_first();v<Z;v=Q._Find_next(v)){C.set(v);Q&=~a[v];}U&=~C;cls.push_back(C);}
    if(U.none())return false;
    for(int v=U._Find_first();v<Z;v=U._Find_next(v)){ // recolouring: put v in a class, moving one conflicting vertex elsewhere
      bool done=false;
      for(size_t i=0;i<cls.size()&&!done;i++){B c=cls[i]&a[v];int k=c.count();
        if(k==0){cls[i].set(v);done=true;}
        else if(k==1){int x=c._Find_first();for(size_t j=0;j<cls.size();j++)if(j!=i&&(cls[j]&a[x]).none()){cls[i].reset(x);cls[j].set(x);cls[i].set(v);done=true;break;}}}
      if(!done)br.push_back(v);
    }
    for(int k=(int)br.size()-1;k>=0;k--){int v=br[k];cur.push_back(v);if(rec(P&a[v],need-1))return true;cur.pop_back();P.reset(v);}
    return false;}
};
template<int Z> static bool parZ(const vector<B>&g,const vector<int>&lab,int need,vector<int>*wit,const char*tag,u64&nodes){
  typedef bitset<Z> C;int n=lab.size();vector<C> a(n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(g[lab[i]][lab[j]])a[i].set(j);
  struct T{C c;int x,y;};vector<T> t;C R;for(int i=0;i<n;i++)R.set(i);
  for(int x=0;x<n;x++){R.reset(x);C c=R&a[x];if((int)c.count()<need-1)continue;C D=c;
    for(int y=0;y<n;y++)if(D[y]){D.reset(y);C d=D&a[y];if((int)d.count()>=need-2)t.push_back({d,x,y});}}
  atomic<bool> f(false);atomic<size_t> dn(0);double t0=now(),last=t0;u64 tot=0;
  #pragma omp parallel for schedule(dynamic,1) reduction(+:tot)
  for(size_t i=0;i<t.size();i++){if(f)continue;S<Z> s{a,&f};if(s.rec(t[i].c,need-2)){
      #pragma omp critical
      if(!f){f=true;if(wit){wit->clear();for(int z:s.cur)wit->push_back(lab[z]);wit->push_back(lab[t[i].x]);wit->push_back(lab[t[i].y]);}}}
    tot+=s.nodes;size_t d=++dn;
    #pragma omp critical
    if(now()-last>30){last=now();printf("    .. %s %zu/%zu tasks %.0fs\n",tag,d,t.size(),last-t0);fflush(stdout);}}
  nodes+=tot;return f;}
static bool par(const vector<B>&a,B P,int need,vector<int>*wit,const char*tag,u64&nodes){
  vector<int> o;B Q=P;while(Q.any()){int b=-1,bd=1<<30;for(int v=Q._Find_first();v<1920;v=Q._Find_next(v)){int d=(a[v]&Q).count();if(d<bd)bd=d,b=v;}o.push_back(b);Q.reset(b);}
  int n=o.size();if(n<=448)return parZ<448>(a,o,need,wit,tag,nodes);if(n<=640)return parZ<640>(a,o,need,wit,tag,nodes);return parZ<1920>(a,o,need,wit,tag,nodes);}
static bool isclique(const vector<B>&a,const vector<int>&w){for(int x:w)for(int y:w)if(x!=y&&!a[x][y])return false;return set<int>(w.begin(),w.end()).size()==w.size();}
#define REQ(c,m) do{if(!(c)){printf("FAIL: %s\n",m);exit(1);}}while(0)
int main(int c,char**v){REQ(c==8,"usage");int nG=atoi(v[2]),q=atoi(v[3]),e=atoi(v[4]),K=atoi(v[5]),A=atoi(v[6]),mode=atoi(v[7]);
  ifstream f(v[1]);vector<string> L;string s;while(f>>s)L.push_back(s);int N=L.size();REQ(N<=1920,"size");
  vector<B> a(N);for(int i=0;i<N;i++){int w=(N+3)/4,pad=4*w-N;REQ((int)L[i].size()==w,"row length");
    for(int b=0;b<4*w;b++){int h=stoi(string(1,L[i][b/4]),0,16)>>(3-b%4)&1;if(b<pad)REQ(!h,"padding");else if(h)a[i].set(b-pad);}}
  for(int i=0;i<N;i++){REQ(!a[i][i],"loop");for(int j=0;j<i;j++)REQ(a[i][j]==a[j][i],"asymmetric");}
  size_t E=0;for(auto&r:a)E+=r.count();printf("%s: n=%d edges=%zu simple symmetric OK\n",v[1],N,E/2);
  bool ok=true;u64 nd=0;double t0=now();
  if(mode&1){vector<int> w;B P;for(int i=0;i<N;i++)P.set(i);bool r=par(a,P,K,&w,"clique",nd);
    printf("[whole graph, no symmetry] K%d present: %d  (%.1fs, %llu nodes)\n",K,r,now()-t0,nd);ok&=!r;
    w.clear();r=par(a,P,K-1,&w,"ctl",nd);printf("  control K%d found: %d verified: %d\n",K-1,r,r&&isclique(a,w)&&(int)w.size()==K-1);ok&=r&&isclique(a,w);}
  // algebraic labels: scan F_q^2 lexicographically, one vector per class mod e-th powers
  set<int> P;for(int x=1;x<q;x++){long long y=1;for(int i=0;i<e;i++)y=y*x%q;P.insert(y);}REQ((int)P.size()*e==q-1,"power subgroup");
  vector<int> id(q*q,-1);vector<array<int,2>> V;for(int x=0;x<q;x++)for(int y=0;y<q;y++)if((x||y)&&id[x*q+y]<0){for(int z:P)id[(x*z%q)*q+y*z%q]=V.size();V.push_back({x,y});}
  REQ((int)V.size()==nG,"class count");
  for(int i=0;i<nG;i++)for(int j=0;j<nG;j++)if(i!=j){int d=((V[i][0]*V[j][1]-V[i][1]*V[j][0])%q+q)%q;REQ(a[i][j]==(P.count(d)>0),"block != X(q,e,{0})");}
  printf("leading %d-block equals X(%d,%d,{0}) entry by entry: OK\n",nG,q,e);
  if(mode&2){ // generators of a subgroup of GL2: matrices, checked as automorphisms on the stored matrix
    int g=2;for(;;g++){int x=1,o=0;do{x=x*g%q;o++;}while(x!=1);if(o==q-1)break;}int ge=1;for(int i=0;i<e;i++)ge=ge*g%q;int gi=1;for(int i=0;i<q-2;i++)gi=gi*g%q;
    vector<array<int,4>> M={{1,1,0,1},{1,0,1,1},{0,1,q-1,0},{ge,0,0,1},{g,0,0,gi},{g,0,0,g}};vector<vector<int>> G;
    for(auto&m:M){vector<int> p(nG);vector<char> seen(nG);for(int i=0;i<nG;i++){int x=(m[0]*V[i][0]+m[1]*V[i][1])%q,y=(m[2]*V[i][0]+m[3]*V[i][1])%q;p[i]=id[x*q+y];REQ(p[i]>=0&&!seen[p[i]],"not a bijection");seen[p[i]]=1;}
      bool au=true;for(int i=0;i<nG&&au;i++)for(int j=0;j<nG;j++)if(a[i][j]!=a[p[i]][p[j]]){au=false;break;}
      printf("  matrix [%d %d;%d %d] automorphism: %d%s\n",m[0],m[1],m[2],m[3],au,au?"":" (not used)");if(au)G.push_back(p);}
    // orbits on unordered pairs by union-find over all pairs
    auto ix=[&](int i,int j){if(i<j)swap(i,j);return (size_t)i*(i-1)/2+j;};vector<int> u((size_t)nG*(nG-1)/2);iota(u.begin(),u.end(),0);
    function<int(int)> fd=[&](int x){while(u[x]!=x)x=u[x]=u[u[x]];return x;};
    for(auto&p:G)for(int i=0;i<nG;i++)for(int j=0;j<i;j++){int x=fd(ix(i,j)),y=fd(ix(p[i],p[j]));if(x!=y)u[x]=y;}
    map<int,vector<array<int,2>>> O;for(int i=0;i<nG;i++)for(int j=0;j<i;j++)if(!a[i][j])O[fd(ix(i,j))].push_back({i,j});
    vector<vector<array<int,2>>> o;size_t tot=0;for(auto&x:O){tot+=x.second.size();o.push_back(x.second);}sort(o.begin(),o.end(),[](auto&x,auto&y){return x.size()<y.size();});
    printf("  non-edges %zu fall into %zu orbits:",tot,o.size());for(auto&x:o)printf(" %zu",x.size());puts("");
    for(int T:{A-1,A}){vector<B> c(nG);for(int i=0;i<nG;i++)for(int j=0;j<nG;j++)if(i!=j&&!a[i][j])c[i].set(j);bool hit=false;t0=now();nd=0;
      for(size_t k=0;k<o.size()&&!hit;k++){int x=o[k][0][0],y=o[k][0][1];B Q=c[x]&c[y];vector<int> w;string tg="orbit "+to_string(k);
        int X=x,Y=y;array<int,2> xv=V[x],yv=V[y];vector<array<int,4>> M2;auto md=[&](long long z){return (int)((z%q+q)%q);};
        auto inv=[&](int z){long long r=1;for(int i=0;i<q-2;i++)r=r*z%q;return (int)r;};
        int D=md((long long)xv[0]*yv[1]-(long long)xv[1]*yv[0]);array<int,2> bv=yv;if(!D)bv=xv[0]?array<int,2>{0,1}:array<int,2>{1,0};
        int D2=md((long long)xv[0]*bv[1]-(long long)xv[1]*bv[0]),di=inv(D2);
        // linear map sending xv->p, bv->r : matrix [p r][xv bv]^-1
        auto lin=[&](array<int,2> p,array<int,2> r){array<int,4> m;for(int i=0;i<2;i++){m[2*i]=md(((long long)p[i]*bv[1]-(long long)r[i]*xv[1])%q*di);m[2*i+1]=md((-(long long)p[i]*bv[0]+(long long)r[i]*xv[0])%q*di);}M2.push_back(m);};
        auto sc=[&](array<int,2> p,int z){return array<int,2>{md((long long)p[0]*z),md((long long)p[1]*z)};};
        lin(sc(xv,ge),bv);lin(xv,sc(bv,ge));if(!D)lin(xv,{md(xv[0]+bv[0]),md(xv[1]+bv[1])});else lin(bv,sc(xv,q-1));
        vector<vector<int>> St;for(auto&m:M2){vector<int> p(nG);vector<char> sn(nG);bool good=true;for(int i=0;i<nG&&good;i++){int r=id[md((long long)m[0]*V[i][0]+(long long)m[1]*V[i][1])*q+md((long long)m[2]*V[i][0]+(long long)m[3]*V[i][1])];if(r<0||sn[r])good=false;else sn[r]=1,p[i]=r;}
          if(good)good=(p[X]==X&&p[Y]==Y)||(p[X]==Y&&p[Y]==X);
          for(int i=0;i<nG&&good;i++)for(int j=0;j<nG;j++)if(c[i][j]!=c[p[i]][p[j]]){good=false;break;}
          if(good)St.push_back(p);}
        int no=0;double t1=now();string szs;while(Q.any()&&!hit){int w0=-1;size_t best=0;B bo;B lft=Q; // take the largest remaining orbit
          while(lft.any()){int z=lft._Find_first();B ob;ob.set(z);vector<int> st{z};while(st.size()){int h=st.back();st.pop_back();for(auto&p:St)if(!ob[p[h]]){REQ(Q[p[h]],"orbit leaves Q");ob.set(p[h]);st.push_back(p[h]);}}lft&=~ob;if(ob.count()>best)best=ob.count(),bo=ob,w0=z;}
          hit=par(c,Q&c[w0],T-3,&w,(tg+"."+to_string(no)).c_str(),nd);if(hit)w.push_back(w0);szs+=" "+to_string(best);Q&=~bo;no++;}
        printf("    stabiliser gens %zu, level-2 orbits searched:%s (%.1fs)\n",St.size(),szs.c_str(),now()-t1);Q=c[x]&c[y];
        printf("    target %d, orbit %zu, rep (%d,%d), |common non-nbrs|=%zu: found=%d (%.1fs)\n",T,k,x,y,Q.count(),hit,now()-t0);fflush(stdout);
        if(hit){w.push_back(x);w.push_back(y);bool g=(int)w.size()==T;for(int p:w)for(int r:w)if(p!=r&&a[p][r])g=false;printf("    explicit independent %d-set re-checked: %d\n",T,g);if(T==A-1)ok&=g;}
        for(auto&z:o[k]){c[z[0]].reset(z[1]);c[z[1]].reset(z[0]);}}
      printf("  independent %d-set in G: %d (%llu nodes)\n",T,hit,nd);if(T==A-1)ok&=hit;else ok&=!hit;}
  }
  printf("RESULT %s\n",ok?"PASS":"FAIL");return !ok;}
