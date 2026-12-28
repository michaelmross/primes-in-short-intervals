// Independent arithmetic check for the trilinear shortcut at theta=103/200.
// The production code is included to obtain its actual tables and splits.
#define main production_main
#include "sieve515.cpp"
#undef main
#include <set>
#include <random>
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
int corners(int a,int b){
  const int r=200;
  if(a>b+r || a+2*b>X)return 1;
  // Separate analytic bound u_8 for this one theta, rounded as in the run.
  if(a+r<(187*X)/3000 && X-a-2*b<2*theta-X)return 1;
  if(b>T)return 2;
  if(8*b<=5*T || b+r>=T)return 0;
  int v=min(10*T-4*(b+r),15*T-10*(b+r));
  for(int k=1;k<=(T+a+r-1)/(a+r);++k){
    int cap=-1000000000,f=cap,g=cap,i=cap,j=cap;
    for(int x:{a,a+r})for(int y:{b,b+r}){
      int z=X-x-y,D=2*T-y-min(z,T);
      cap=max(cap,10*k*D);
      f=max(f,10*T+10*k*(3*D-2*x));
      g=max(g,10*T+10*k*(D-x));
      i=max(i,10*T+k*(20*D-16*x));
      j=max(j,5*T+10*k*(2*D-x));
    }
    if(max(cap,min({f,g,max(i,j)}))<v)return 2;
  }
  return 0;
}
using Masks=array<int,3>;
set<Masks> partitions(int n){
  set<Masks> found,actual;
  int limit=(1<<n)-1;
  for(int i=1;i<limit;i++)for(int j=i+1;j<limit;j++){
    if(i&j)continue;
    int r=limit^(i|j);
    if(r>j)found.insert({i,j,r});
  }
  for(Split s:cut[n]){
    int u=limit&((1<<s.i)|(1<<s.j)),v=limit&((1<<s.k)|(1<<s.l));
    assert(!(u&v));
    Masks m={u,v,limit^(u|v)};sort(m.begin(),m.end());actual.insert(m);
  }
  assert(actual==found && found.size()==cut[n].size());
  return found;
}
// Random test of the actual LP basis, independent of the global recursion.
// Print accepted section 4 witnesses for direct rational evaluation by Python.
void sample(int m){
  mt19937 g(515000+m);
  variant=4;mode=2;
  for(int i=0;i<=m;i++){
    priceTable[i]=makePrice(i*1000);
    for(int j=W;j<=M;j++)
      powerTable[i][j]=(unsigned char)max(0,(T-1000*i+1000*j-1)/(1000*j));
  }
  int trials=180000,found=0,logged[6]={};
  for(int it=0;it<trials;it++){
    int n=3+it%3,d=g()%7,a[6]={},b[6]={};
    b[n]=m-d-W*n;
    for(int j=1;j<n;j++)b[j]=g()%(b[n]+1);
    sort(b+1,b+n);
    for(int j=0;j<n;j++)a[j]=W+b[j+1]-b[j];
    sort(a,a+n);
    if(1000*d+max(a[n-1]*1000-T,0)>=2*theta-X || byLi(n,a,d)) continue;
    LP p;p.n=n;
    for(int j=0;j<n;j++)p.a[j]=a[j]*1000;
    extraAccepted=false;
    if(!p.solve() || !extraAccepted)continue;
    found++;
    assert(p.joint());
    if(logged[n]>=90)continue;
    logged[n]++;
    printf("witness %d %d %d",m,n,d);
    for(int j=0;j<n;j++)printf(" %d",a[j]);
    for(int i=0;i<n;i++){
      double total=0;for(int j=0;j<n;j++)total+=p.B[i][j];
      printf(" %d",int(unit*max(total,0.)));
      for(int j=0;j<n;j++)printf(" %d",p.base[i][j]);
    }
    puts("");
  }
  printf("sample %d trials %d joint_successes %d stored %d %d %d\n",m,trials,found,logged[3],logged[4],logged[5]);
}
int main(int argc,char**argv){
  if(argc<2)return 2;
  step=1000;mode=variant=2;initCut();
  auto p4=partitions(4),p5=partitions(5);
  mt19937 rnd(1033);
  for(int arg=1;arg<argc;arg++){
    int m=atoi(argv[arg]);assert(268<=m && m<=936 && m%2==0 && m%100 && m%320);
    M=m;X=M*1000;theta=515*M;T=X-theta;W=(2*theta-X)/1000;
    assert(W>=8 && M<=34*W && T==485*M);
    for(auto& grid:tri)for(auto& row:grid)fill(begin(row),end(row),0);
    initLi();
    assert(gammaLo==(187*X)/3000);
    const int sz=5*M/2+40;
    vector<vector<int>> table(sz,vector<int>(sz,-1));
    int cnt[3]={},sq=0;
    for(int a=W;a*3<=M;++a)for(int b=a;2*b+a<=M;++b){
      for(int d=0;d<=6;d++){
        int best=1;
        for(int i=0;i<=5*d;++i)for(int j=0;j<=5*d-i;++j){
           int x=5*a+i,y=5*b+j;
           int& v=table.at(x).at(y);
           if(v<0){
             v=corners(200*x,200*y);sq++;
             assert(v==tiny(200*x,200*y));
           }
           if(v==0)best=0;else if(best)best=max(best,v);
        }
        assert(best==tri[d][a][b]);++cnt[best];
      }
    }
    // Sample the actual grouped lookup using a separate exhaustive partition list.
    for(int n:{4,5})for(int trial=0;trial<20000;++trial){
      int d=rnd()%7,t[6]={},a[5]={};t[n]=M-d-W*n;
      for(int i=1;i<n;i++)t[i]=rnd()%(t[n]+1);
      sort(t+1,t+n);
      for(int i=0;i<n;++i)a[i]=W+t[i+1]-t[i];
      sort(a,a+n);bool yes=false;
      for(auto P:(n==4?p4:p5)){
        int sums[3]={};
        for(int k=0;k<3;++k)for(int j=0;j<n;++j)if(P[k]&(1<<j))sums[k]+=a[j];
        sort(sums,sums+3);
        if(tri[d][sums[0]][sums[1]])yes=true;
      }
      assert(bool(byLi(n,a,d))==yes);
    }
    printf("M %d squares %d triangle entries %d (fail %d first %d second_or_both %d) group samples 40000 OK\n",
        M,sq,cnt[0]+cnt[1]+cnt[2],cnt[0],cnt[1],cnt[2]);
    sample(m);
  }
  puts("All trilinear region checks passed.");
  return 0;
}
