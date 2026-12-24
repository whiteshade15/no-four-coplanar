// Local search for sets with no four coplanar points in {0..n-1}^3, invariant under a rotation group G.
// usage: ./search n group seed seconds target   (group: 1, C2, C2z, C3, D3, D2; C3 is the cyclic shift of x,y,z)
#include <bits/stdc++.h>
using namespace std;
typedef array<int,3> P;
static int n,m,N; static vector<vector<P>> orb; static vector<int> cellOrb; // cell -> orbit, or -1-k (k-th cell outside regular orbits)
static int GS; static int NC; static vector<vector<int>> L; // Plucker coordinates, one table per class of pairs in an orbit
static vector<vector<int>> T; // planes of the triples inside an orbit
static vector<int> cnt; static vector<int> A; static vector<vector<int>> co; static vector<int> slotOrb; static int K;
static vector<short> inv; static int IM; static vector<int> Asing; static vector<P> sing;
static mt19937_64 rng;
static inline int cid(int x,int y,int z){return (x*n+y)*n+z;}
static inline int md(int a,int b){a%=b;return a<0?a+b:a;}

template<class F> static inline void plane(const P&p,const P&q,const P&r,F f){
  int ux=q[0]-p[0],uy=q[1]-p[1],uz=q[2]-p[2],vx=r[0]-p[0],vy=r[1]-p[1],vz=r[2]-p[2];
  int N3[3]={uy*vz-uz*vy,uz*vx-ux*vz,ux*vy-uy*vx};
  int g=__gcd(__gcd(abs(N3[0]),abs(N3[1])),abs(N3[2])); if(!g){fprintf(stderr,"collinear\n");exit(1);}
  for(int i=0;i<3;i++)N3[i]/=g;
  int d=N3[0]*p[0]+N3[1]*p[1]+N3[2]*p[2];
  int ic=0; for(int i=1;i<3;i++) if(abs(N3[i])>abs(N3[ic])) ic=i;
  int ia=(ic+1)%3, ib=(ic+2)%3; int a=N3[ia],b=N3[ib],c=N3[ic]; if(c<0){a=-a;b=-b;c=-c;d=-d;}
  int st[3]={n*n,n,1};
  int g1=__gcd(abs(b),c); int c1=c/g1; int bi= c1==1?0:inv[md(b/g1,c1)*IM+c1];
  int hi=c*m;
  if(g1==1){
    int y0= c1==1?0: (int)((long long)md(d,c1)*bi%c1); int step= c1==1?0:(int)((long long)md(a,c1)*bi%c1);
    int r=d; for(int x=0;x<n;x++,r-=a){ for(int y=y0;y<n;y+=c1){int t=r-b*y; if(t>=0&&t<=hi) f(x*st[ia]+y*st[ib]+t/c*st[ic]);} y0-=step; if(y0<0)y0+=c1; }
  } else { int r=d; for(int x=0;x<n;x++,r-=a){ if(r%g1)continue; int y0=c1==1?0:(int)((long long)md(r/g1,c1)*bi%c1);
      for(int y=y0;y<n;y+=c1){int t=r-b*y; if(t>=0&&t<=hi) f(x*st[ia]+y*st[ib]+t/c*st[ic]);} } }
}
static void upd(int s,int sg){ // add (sg=1) or remove (sg=-1) the orbit held in slot s
  const vector<P>&O=orb[slotOrb[s]]; int*cs=co[s].data(); int*C=cnt.data(); int*AA=A.data();
  auto hit=[&](int cell,int*c1,int*c2){int o=cellOrb[cell]; if(o>=0){C[o]+=sg;AA[o]+=sg;cs[o]+=sg; if(c1)c1[o]+=sg; if(c2)c2[o]+=sg;} else Asing[-1-o]+=sg;};
  vector<int> oth; for(int t=0;t<K;t++) if(t!=s&&slotOrb[t]>=0) oth.push_back(t);
  for(int i=0;i<GS;i++)for(int j=i+1;j<GS;j++)for(int k=j+1;k<GS;k++) plane(O[i],O[j],O[k],[&](int c){hit(c,0,0);});
  for(size_t u=0;u<oth.size();u++){ const vector<P>&Q=orb[slotOrb[oth[u]]]; int*c1=co[oth[u]].data();
    for(int i=0;i<GS;i++)for(int j=i+1;j<GS;j++){ plane(Q[0],O[i],O[j],[&](int c){hit(c,c1,0);}); plane(O[0],Q[i],Q[j],[&](int c){hit(c,c1,0);}); }
    for(size_t v=u+1;v<oth.size();v++){ const vector<P>&R=orb[slotOrb[oth[v]]]; int*c2=co[oth[v]].data();
      for(auto&q:Q)for(auto&r:R) plane(O[0],q,r,[&](int c){hit(c,c1,c2);}); } }
  if(GS==1) return;
  auto line=[&](const P&a,const P&b,int*c1){ int D0=b[0]-a[0],D1=b[1]-a[1],D2=b[2]-a[2],M0=a[1]*b[2]-a[2]*b[1],M1=a[2]*b[0]-a[0]*b[2],M2=a[0]*b[1]-a[1]*b[0];
    for(auto&l:L){ const int*__restrict w=l.data(); const int*w0=w,*w1=w+NC,*w2=w+2*NC,*w3=w+3*NC,*w4=w+4*NC,*w5=w+5*NC;
      int*__restrict CC=C; int*__restrict X=cs; int*__restrict Y=c1;
      if(c1){
        #pragma GCC ivdep
        for(int c=0;c<NC;c++){int z=(w0[c]*M0+w1[c]*M1+w2[c]*M2+w3[c]*D0+w4[c]*D1+w5[c]*D2)==0?sg:0; CC[c]+=z;X[c]+=z;Y[c]+=z;}
      } else {
        #pragma GCC ivdep
        for(int c=0;c<NC;c++){int z=(w0[c]*M0+w1[c]*M1+w2[c]*M2+w3[c]*D0+w4[c]*D1+w5[c]*D2)==0?sg:0; CC[c]+=z;X[c]+=z;}
      } } };
  for(int i=0;i<GS;i++)for(int j=i+1;j<GS;j++) line(O[i],O[j],0);
  for(int t:oth) for(auto&a:O)for(auto&b:orb[slotOrb[t]]) line(a,b,co[t].data());
  for(auto&t:T){ const int*w=t.data(); for(auto&p:O) for(int c=0;c<NC;c++){int z=(w[c]*p[0]+w[c+NC]*p[1]+w[c+2*NC]*p[2]==w[c+3*NC])?sg:0; C[c]+=z; cs[c]+=z;} }
}
static bool copl(const P&a,const P&b,const P&c,const P&d){int u[3],v[3],w[3];for(int i=0;i<3;i++){u[i]=b[i]-a[i];v[i]=c[i]-a[i];w[i]=d[i]-a[i];}
  return u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0])==0;}
static bool okset(const vector<P>&S){int k=S.size();for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++)for(int d=c+1;d<k;d++)if(copl(S[a],S[b],S[c],S[d]))return false;return true;}
int main(int ac,char**av){
  n=atoi(av[1]);string G=av[2];rng.seed(atoll(av[3])*7919+17);double TL=atof(av[4]);int target=atoi(av[5]);int TQ=ac>6?atoi(av[6]):1;double DEC=ac>7?atof(av[7]):0.999;m=n-1;N=n*n*n;
  vector<function<P(P)>> g; auto id=[](P p){return p;}; auto s1=[](P p){return P{p[1],p[2],p[0]};}; auto s2=[](P p){return P{p[2],p[0],p[1]};};
  auto t=[](P p){return P{m-p[1],m-p[0],m-p[2]};};
  g.push_back(id);
  if(G=="C3"||G=="D3"){g.push_back(s1);g.push_back(s2);}
  if(G=="C2")g.push_back(t);
  if(G=="C2z")g.push_back([](P p){return P{m-p[0],m-p[1],p[2]};});
  if(G=="D3"){g.push_back(t);g.push_back([=](P p){return t(s1(p));});g.push_back([=](P p){return t(s2(p));});}
  if(G=="D2"){g.push_back([](P p){return P{m-p[0],m-p[1],p[2]};});g.push_back([](P p){return P{m-p[0],p[1],m-p[2]};});g.push_back([](P p){return P{p[0],m-p[1],m-p[2]};});}
  GS=g.size(); IM=2*n*n+2; inv.assign((size_t)IM*IM,0);
  for(int c=2;c<IM;c++)for(int b=1;b<c;b++) if(__gcd(b,c)==1){ // modular inverses
      long a0=b,a1=c,x0=1,x1=0;while(a1){long q=a0/a1;long tt=a0-q*a1;a0=a1;a1=tt;tt=x0-q*x1;x0=x1;x1=tt;} inv[(size_t)b*IM+c]=((x0%c)+c)%c;}
  cellOrb.assign(N,INT_MIN);
  for(int c=0;c<N;c++) if(cellOrb[c]==INT_MIN){ P p={c/(n*n),c/n%n,c%n}; vector<P> O; for(auto&f:g)O.push_back(f(p)); set<P> s(O.begin(),O.end());
    bool good=(int)s.size()==GS; if(good&&GS>=4) good=okset(O); if(good&&GS>=3){ // no 3 collinear
      for(int i=0;i<GS&&good;i++)for(int j=i+1;j<GS&&good;j++)for(int k=j+1;k<GS&&good;k++){P&a=O[i],&b=O[j],&d=O[k];int u[3],v[3];for(int q=0;q<3;q++){u[q]=b[q]-a[q];v[q]=d[q]-a[q];} if(u[1]*v[2]==u[2]*v[1]&&u[2]*v[0]==u[0]*v[2]&&u[0]*v[1]==u[1]*v[0])good=false;}}
    if(good){for(auto&q:O)cellOrb[cid(q[0],q[1],q[2])]=orb.size();orb.push_back(O);} else for(auto&q:s){cellOrb[cid(q[0],q[1],q[2])]=-1-(int)sing.size();sing.push_back(q);} }
  NC=orb.size(); Asing.assign(sing.size(),0);
  // classes of pairs of an orbit under G
  { map<P,int>ix; const vector<P>&O=orb[NC/3+7]; for(int i=0;i<GS;i++)ix[O[i]]=i; set<pair<int,int>> seen; 
    for(int i=0;i<GS;i++)for(int j=i+1;j<GS;j++) if(!seen.count({i,j})){ for(auto&f:g){int a=ix[f(O[i])],b=ix[f(O[j])];seen.insert({min(a,b),max(a,b)});} 
      vector<int> l(6*NC); for(int c=0;c<NC;c++){const P&p=orb[c][i],&q=orb[c][j]; l[c]=q[0]-p[0];l[c+NC]=q[1]-p[1];l[c+2*NC]=q[2]-p[2];l[c+3*NC]=p[1]*q[2]-p[2]*q[1];l[c+4*NC]=p[2]*q[0]-p[0]*q[2];l[c+5*NC]=p[0]*q[1]-p[1]*q[0];} L.push_back(l);} }
  for(int i=0;i<GS;i++)for(int j=i+1;j<GS;j++)for(int k=j+1;k<GS;k++){vector<int> l(4*NC);for(int c=0;c<NC;c++){const P&p=orb[c][i],&q=orb[c][j],&r=orb[c][k];int u[3],v[3];for(int e=0;e<3;e++){u[e]=q[e]-p[e];v[e]=r[e]-p[e];}
      int a=u[1]*v[2]-u[2]*v[1],b=u[2]*v[0]-u[0]*v[2],d=u[0]*v[1]-u[1]*v[0];l[c]=a;l[c+NC]=b;l[c+2*NC]=d;l[c+3*NC]=a*p[0]+b*p[1]+d*p[2];}T.push_back(l);}
  K=3*n/GS+2; cnt.assign(NC,0);A.assign(NC,0);co.assign(K,vector<int>(NC,0));slotOrb.assign(K,-1);
  vector<long> tabu(NC,0); vector<char> inS(NC,0); int k=0,best=0; long it=0; auto t0=chrono::steady_clock::now(); auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  long hist[200]={0};
  auto add=[&](int c){int s=0;while(slotOrb[s]>=0)s++;slotOrb[s]=c;inS[c]=1;upd(s,1);k++;};
  auto rem=[&](int s){int c=slotOrb[s];upd(s,-1);slotOrb[s]=-1;inS[c]=0;k--;tabu[c]=it+5+rng()%10;};
  vector<float> W(NC,0); vector<int> fr; vector<pair<int,int>> sw; double lastrep=0; int gbest=0;
  while(el()<TL){ it++;
    if(TQ>1){float d=DEC,e=1-DEC;for(int c=0;c<NC;c++)W[c]=W[c]*d+e*cnt[c];}
    fr.clear(); for(int c=0;c<NC;c++) if(!cnt[c]&&!inS[c]&&tabu[c]<it) fr.push_back(c);
    if(fr.size()){ int b=fr[rng()%fr.size()];for(int q=1;q<TQ;q++){int z=fr[rng()%fr.size()];if(W[z]<W[b])b=z;} add(b); }
    else { sw.clear(); for(int s=0;s<K;s++) if(slotOrb[s]>=0){int*X=co[s].data(); for(int c=0;c<NC;c++) if(X[c]==cnt[c]&&!inS[c]&&tabu[c]<it&&cnt[c]) sw.push_back({c,s});}
      if(sw.size()&&rng()%1000>=2){auto e=sw[rng()%sw.size()]; for(int q=1;q<TQ;q++){auto z=sw[rng()%sw.size()]; if(W[z.first]-W[slotOrb[z.second]]<W[e.first]-W[slotOrb[e.second]])e=z;} rem(e.second); add(e.first);}
      else { // kick: insert a sampled orbit that conflicts with few others, and remove those
        int bc=-1,bn=99; for(int q=0;q<40;q++){int c=rng()%NC; if(inS[c]||tabu[c]>=it)continue; int w=0;for(int s=0;s<K;s++)if(slotOrb[s]>=0&&co[s][c])w++; if(w<bn){bn=w;bc=c;}}
        if(bc>=0){ while(cnt[bc]){int bs=-1;for(int s=0;s<K;s++)if(slotOrb[s]>=0&&co[s][bc]&&(bs<0||co[s][bc]>co[bs][bc]||(co[s][bc]==co[bs][bc]&&rng()%2)))bs=s;rem(bs);} add(bc);} } }
    hist[k]++;
    if(k>gbest)gbest=k;
    if(k*GS+3>=max(best,1)){ // extra points outside the symmetric set
      vector<P> F; for(size_t q=0;q<sing.size();q++) if(!Asing[q])F.push_back(sing[q]);
      if(GS>1)for(int c=0;c<NC;c++) if(!A[c]&&!inS[c]) for(auto&q:orb[c])F.push_back(q);
      vector<P> S; for(int s=0;s<K;s++) if(slotOrb[s]>=0)for(auto&q:orb[slotOrb[s]])S.push_back(q);
      vector<P> bS=S; for(int tr=0;tr<(F.empty()?0:20);tr++){ vector<P> R=S; shuffle(F.begin(),F.end(),rng); for(size_t fi=0;fi<F.size()&&fi<60;fi++){auto&f=F[fi]; bool ok=true; int z=R.size(); for(int a=0;a<z&&ok;a++){if(R[a]==f)ok=false;for(int b=a+1;b<z&&ok;b++)for(int c=b+1;c<z&&ok;c++)if(copl(R[a],R[b],R[c],f))ok=false;} if(ok)R.push_back(f);} if(R.size()>bS.size())bS=R; if(F.size()==1)break;}
      if((int)bS.size()>best){ best=bS.size(); bool ok=okset(bS); printf("BEST %d orb=%d t=%.0f it=%ld ok=%d :",best,k,el(),it,ok); for(auto&q:bS)printf(" %d,%d,%d",q[0],q[1],q[2]); puts(""); fflush(stdout); if(!ok)return 1; if(best>=target)return 0;} }
    if(el()-lastrep>60){lastrep=el(); printf("t=%.0f it=%ld best=%d k=%d hist",el(),it,best,k); for(int q=max(0,gbest-4);q<=gbest;q++)printf(" %d:%ld",q,hist[q]); puts("");fflush(stdout);}
  }
  printf("END best=%d it=%ld",best,it); for(int q=max(0,gbest-5);q<=gbest;q++)printf(" %d:%ld",q,hist[q]); puts("");
}
