// Integer large-value witnesses and upper sums for short intervals.
#include <algorithm>
#include <cstdio>
#include <memory>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
#include <omp.h>
#include <cassert>
#ifdef NDEBUG
#error Assertions must remain enabled.
#endif
#include <fstream>
#include <string>
using namespace std;
using I=long long;
int X;
int T,theta,w,step;
constexpr int unit=10000000;
constexpr int N=8;

int makePrice(int L){
  if(L>=T)return unit;
  if(6*L>=5*T)return I(unit)*T/(3*T-2*L);
  if(8*L>=5*T)return I(unit)*3*L/(5*T-2*L);
  if(2*L>=T)return I(unit)*L/(2*T-L);
  return 0;
}
int priceTable[1000];
unsigned char powerTable[1000][1000];
inline int price(int x){return x>=T?unit:priceTable[x/1000];}
// Cache states are 0 for unknown, 1 for failure, and 3 for success.

thread_local I accepted=0, unequal=0, smallest=9000000000000000000LL;
struct LP{
 // Second check on accepted witnesses only. Work with whole bins, not T.
 void auditBasic() const {
   constexpr I S=1000000000LL,R=11349;
   I gain2=0,load[8]={};
   bool mixed=false;
   for(int i=0;i<n;++i){
     double sum=0;
     for(int j=0;j<n;++j)sum+=B[i][j];
     assert(sum>=-1e-7 && sum<1.1);
     I weight=I(10000000.0*max(0.0,sum));
     if(!weight)continue;
     I v=0,first=0;
     for(int j=0;j<n;++j){
       assert(a[j]%1000==0);
       I k=base[i][j]; assert(k>=0 && k<=32);
       if(k>0){if(first && k!=first)mixed=true;first=k;}
       v+=25*k*(a[j]/1000);load[j]+=weight*k;
     }
     // q = v/R, since tau*M = 11349/25. Floor after weighting.
     I num,den;
     if(2*v<R)continue;
     if(8*v<5*R){num=v;den=2*R-v;}
     else if(6*v<5*R){num=3*v;den=5*R-2*v;}
     else if(v<R){num=R;den=3*R-2*v;}
     else {num=1;den=1;}
     const I weighted=weight*num;
     gain2+=(weighted/den)*S+((weighted%den)*S)/den;
   }
   I margin=gain2-2*S*(*max_element(load,load+n));
   assert(margin>0);
   ++accepted;if(mixed)++unequal;smallest=min(smallest,margin);
 }

 int n,a[N],base[N][N]={},cost[N],cur[N]={},enter[N],gain;
 double B[N][N]={},p[N],best;
 void search(int j,int s,double money){
   if(money+best>=unit)return;
   int k=s>=T?0:powerTable[s/1000][a[j]/1000];
   if(j==0){
     for(int i=max(0,k-1);i<=k;i++){
       int u=price(s+a[0]*i);
       double inc=u-money-i*p[0];
       if(inc>best){
         best=inc;gain=u;enter[0]=i;
         for(int l=1;l<n;l++)enter[l]=cur[l];
       }
     }
     return;
   }
   for(int i=0;i<=k && money+i*p[j]+best<unit;i++){
     cur[j]=i;search(j-1,s+i*a[j],money+i*p[j]);
   }
 }
 bool check(){
   // Only this integer verification can accept an LP solution.
   I score=0,used[N]={};
   for(int i=0;i<n;i++){
     double v=0; for(int j=0;j<n;j++)v+=B[i][j];
     if(!(v>=-1e-7&&v<1.1))return false;
     int r=int(10000000*max(v,0.));
     int length=0;
     for(int j=0;j<n;j++){
       if(base[i][j]<0||base[i][j]>32)return false;
       length+=a[j]*base[i][j];
     }
     I top=0,bot=1;
     if(2*length>=T){top=length;bot=2*T-length;}
     if(8*length>=5*T){top=3*length;bot=5*T-2*length;}
     if(6*length>=5*T){top=T;bot=3*T-2*length;}
     if(length>=T){top=1;bot=1;}
     I pr=makePrice(length);
     assert(pr*bot<=top*unit && (pr+1)*bot>top*unit);
     score+=pr*r;
     for(int j=0;j<n;j++)used[j]+=I(r)*base[i][j];
   }
   return score> I(2*unit)*(*max_element(used,used+n));
 }

 bool solve(){
   int mass=0;
   for(int i=0;i<n;i++){
     mass+=min(T,a[i]);
     int k=(T+a[i]-1)/a[i];
     if(k>=2 && I(price(a[i]*(k-1)))*k>I(unit)*(k-1))--k;
     base[i][i]=k;cost[i]=price(k*a[i]);B[i][i]=1./k;
   }
   if(mass<=2*T)return false;
   for(int iter=0;iter<18;iter++){
     double score=0;
     for(int j=0;j<n;j++){
       p[j]=0;for(int i=0;i<n;i++)p[j]+=B[i][j]*cost[i];
       score+=p[j];
     }
     if(score>2*unit&&check())return true;
     best=.01;search(n-1,0,0.);
     if(best<=.01)return false;
     double t=1e10,s[N];int row=-1;
     for(int i=0;i<n;i++){
       s[i]=0;double v=0;
       for(int j=0;j<n;j++){s[i]+=B[i][j]*enter[j];v+=B[i][j];}
       if(s[i]>1e-8&&v<t*s[i]){t=v/s[i]; row=i;}
     }
     if(row<0)return false;
     cost[row]=gain;
     for(int j=0;j<n;j++){B[row][j]/=s[row];base[row][j]=enter[j];}
     for(int i=0;i<n;i++)if(i!=row)for(int j=0;j<n;j++)B[i][j]-=s[i]*B[row][j];
   }
   return false;
 }
};


#include <atomic>
// Rank nondecreasing n-tuples with a fixed sum by their consecutive gaps.
// Each cache entry corresponds to one exact rounded tuple.
constexpr int L=1100;
I parts[8][9][L];
int W,M;
struct Memo {
  I start[8][8]={};
  unique_ptr<atomic<unsigned char>[]> pool;
  void init(){
    for(int n=3;n<=7;n++){
      parts[n][n+1][0]=1;
      for(int i=n;i>=1;--i)for(int s=0;s<=M;s++)parts[n][i][s]=parts[n][i+1][s]+(s>=i?parts[n][i][s-i]:0);
    }
    // Exact cache for n <= 6. Re-evaluate n=7 from its merged children.
    // No ranks for distinct tuples are shared. An uncached lookup returns -1.
    I count=0;
    for(int n=3;n<=7;n++)for(int d=0;d<=6;d++){
      start[n][d]=count;
      if(n<=5 || (n==6 && d>=4))count+=parts[n][1][M-d-n*W];else start[n][d]=-1;
    }
    count=(count+3)/4;
    fprintf(stderr,"Cache %lld bytes\n",count);
    pool.reset(new atomic<unsigned char>[count]());
    for(I i=0;i<count;i++)pool[i].store(0,memory_order_relaxed);
  }
  I index(int n,const int *a,int d)const {
     if(n==7||d<0||d>6||start[n][d]<0)return -1;
     int left=M-d-n*W;I rank=start[n][d];
     for(int i=1;i<n;i++){
       int diff=a[n-i]-a[n-i-1];
       int rest=left-i*diff;
       assert(diff>=0 && rest>=0);
       rank+=parts[n][i][left]-parts[n][i][rest];
       left=rest;
     }
     assert(left==n*(a[0]-W));
     assert(rank>=start[n][d] && rank<start[n][d]+parts[n][1][M-d-n*W]);
     return rank;
  }
} cache;

// Li arXiv:2610.18923v2, Theorems 1 and 2. Work in units 1/X.
// A table entry covers ALL nonnegative increments summing to d grid steps.
int mode;
constexpr int split=5;
constexpr int h=1000/split;
int gammaLo;
unsigned char tri[7][L/3+2][L/2+2];
struct Tally { I l1=0,l2=0,g=0,fail=0; };
thread_local Tally tall;
// Each of x,y represents [coordinate,coordinate+h]. They bound the two smallest
// sorted true lengths. The third is X-x-y on the limiting simplex.
int tiny(int x,int y){
  int delta=X-2*T;
  if(x>y+h || x+2*y>X)return 1;
  if(x+h<gammaLo && X-x-2*y<delta)return 1;
  if(mode<2)return 0;
  if(y>T)return 2;
  if(8*y<=5*T || y+h>=T)return 0;
  const int R=T-y,H=x+h,D=max(H-delta,R);
  const int Z=min(10*T-4*(y+h),15*T-10*(y+h));
  for(int k=1;(k-1)*H<T && 10*k*D<Z;k++){
    int A=10*T+10*k*max(H-3*delta,3*R-2*x);
    int B=10*T+10*k*max(-delta,R-x);
    int C=10*T+k*max(4*H-20*delta,20*R-16*x);
    int E=5*T+10*k*max(H-2*delta,2*R-x);
    if(min({A,B,max(C,E)})<Z)return 2;
  }
  return 0;
}
void initLi(){
  int dlt=X-2*T;
  int g0=0;
  for(int k=5;k<=10;k++){
    const int U=((4*k-3)*theta-(2*k-2)*X)/(2*k-1);
    const int P=5*((8*k-1)*theta-4*k*X)/(4*k-5);
    const int Q=(4*k-1)*dlt/(2*k-1);
    g0=max(g0,min({U,P,Q}));
  }
  int k=max(2,(theta-g0)/(2*dlt)+1);
  gammaLo=810*M/13;
  printf("theta %d X %d W %d mode %d gammaLower %d kUpper %d\n",theta,X,W,mode,gammaLo,k);
  if(!mode)return;
  // Subdivide the closed simplex. Check also the squares touching its far edge.
  for(int a=W;a<=M/3;a++)for(int b=a;2*b+a<=M;b++){
    int val=1;
    for(int i=0;i<=6*split && val;i++){
      for(int j=0;j<=i && val;j++){
        int test=tiny(a*step+j*h,b*step+(i-j)*h);
        val=test?max(val,test):0;
      }
      if(i%split==0)tri[i/split][a][b]=val;
    }
  }
}
// Give the two smaller groups by cardinality. The third is the complement.
struct Split { int i,j,k,l; };
vector<Split> cut[6];
void initCut(){
 for(int n=4;n<=5;n++)
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)cut[n].push_back({i,5,j,5});
 for(int i=0;i<5;i++){
    int t[4],m=0;
    for(int j=0;j<5;++j)if(j!=i)t[m++]=j;
    for(int j=1;j<=3;++j)cut[5].push_back({i,5,t[0],t[j]});
 }
 assert(cut[4].size()==6 && cut[5].size()==25);
}
inline int byLi(int n,int *a,int d){
 if(!mode || unsigned(d)>6)return 0;
 assert(n>=3 && n<=5);
 if(n==3)return tri[d][a[0]][a[1]];
 const int v[6]={a[0],a[1],a[2],a[3],n==5?a[4]:0,0};
 const int total=M-d;
 assert(v[0]+v[1]+v[2]+v[3]+v[4]==total);
 for(auto p:cut[n]){
   int x=v[p.i]+v[p.j],y=v[p.k]+v[p.l],z=total-x-y;
   assert(min({x,y,z})>=W);
   if(x>y)swap(x,y);
   if(y>z)y=z;
   if(x>y)swap(x,y);
   assert(x<=M/3 && y<=M/2 && x<=y);
   int r=tri[d][x][y];if(r)return r;
 }
 return 0;
}

thread_local I counts[10]={};

bool small;
using Key=uint64_t;
constexpr int bits=25;
unique_ptr<atomic<Key>[]> memo;
int classify(int n,int *a,int d){
 if(d*step+max(0,a[n-1]*step-T)>=2*theta-X)return 1;
 I ix=-1;
 Key key=0,slot=0;
 if(small){
    assert(M==936 && n>=3 && n<=7 && d>=0 && d<=6);
    key=Key(n)*8+Key(d);
    int sum=a[n-1];
    for(int i=0;i<n-1;i++){
       assert(a[i]>=0 && a[i]<=a[i+1] && a[i]<512);
       key=(key<<9)|Key(a[i]); sum+=a[i];
    }
    assert(sum==M-d);
    slot=(key*UINT64_C(11400714819323198485))>>(64-bits);
    Key prior=memo[slot].load(memory_order_relaxed);
    if((prior>>2)==key)return int(prior&3);
 }else ix=cache.index(n,a,d);
 if(ix>=0){
   unsigned char c=(cache.pool[ix/4].load(memory_order_relaxed)>>(2*(ix%4)))&3;if(c)return int(c);
 }
 counts[n]++;
 int status=1;
 if(n<=5){
    int rule=byLi(n,a,d);
    if(rule){status=3; if(rule==1)++tall.l1;else ++tall.l2;}
    else{
       LP p;p.n=n;for(int i=0;i<n;i++)p.a[i]=a[i]*step;
       if(p.solve()){p.auditBasic();status=3;++tall.g;}else ++tall.fail;
    }
 }else{
    // Merge to five blocks. Large and small coordinates are tried first.
    for(int i=0;i<n-1&&status<3;i++)for(int j=n-1;j>i&&status<3;j--){
       int val=a[i]+a[j];
       if((val*step>=theta-d*step)||(i>0&&a[i]==a[i-1])||(j<n-1&&a[j]==a[j+1]))continue;
       int b[7],k=0;
       for(int u=0;u<n;u++)if(u!=i&&u!=j)b[k++]=a[u];
       while(k&&b[k-1]>val){b[k]=b[k-1];k--;}b[k]=val;
       status=max(status,classify(n-1,b,d));
    }
 }
 if(small)memo[slot].store((key<<2)|Key(status),memory_order_relaxed);
 if(ix>=0){
    auto& dst=cache.pool[ix/4];
    const int shift=2*(ix%4);
    unsigned char prev=dst.load(memory_order_relaxed);
    while(!((prev>>shift)&3)){
       if(dst.compare_exchange_weak(prev,(unsigned char)(prev|(status<<shift)),memory_order_relaxed))return status;
    }
    assert(((prev>>shift)&3)==status);
 }
 return status;
}

// Separate implementation of the signed tree. Only the G witness engine
// above is inherited from audit.cpp. Work in whole cell indices.
const I ONE=10000000000LL;
struct Cell{
  int low,top;
  Cell(int k=0):low(k),top(k+1){}
  Cell(int l,int h):low(l),top(h){}
  Cell operator-(Cell p)const{return {low-p.top,top-p.low};}
  int limit()const{return (top-1)/2;}
};
template<class... C> inline bool transfer(C... factors){
  constexpr int k=sizeof...(factors);
  static_assert(k>=3 && k<=7);
  int a[k]={Cell(factors).low...};
  int deficit=M;
  for(int i=0;i<k;i++){
    int x=max(W,a[i]); deficit-=x;
    int j=i;
    for(;j>0 && a[j-1]>x;--j)a[j]=a[j-1];
    a[j]=x;
  }
  return deficit<0 || classify(k,a,deficit)==3;
}
template<int k> inline bool fit(const int *v,int m,int n,int h){
  if(2*m>M || 1000*(2*n+h)>theta || 4000*h>3*theta-X || 1000*(4*n+6*h)>X+theta)return false;
  if constexpr(k==0)return true;
  else {
    const int p=v[k-1];
    return fit<k-1>(v,m+p,n,h)||fit<k-1>(v,m,n+p,h)||fit<k-1>(v,m,n,h+p);
  }
}
template<class... C> inline bool baseOK(C... factors){
  int v[]={Cell(factors).top...};
  return fit<sizeof...(factors)>(v,0,0,0);
}
inline I ceilRatio(I x,I y){assert(x>=0 && y>0);return x==0?0:1+(x-1)/y;}
inline I primeMass(int p,I x,int parent=-1){return ceilRatio(x*100, (100*p+47)*(p==parent?2:1));}
inline I density(Cell rem,int p){
  return max(ceilRatio(ONE*M,max(p,rem.low)),ceilRatio(568*ONE*M,1000*p));
}
inline I productMass(I x,I y){return ceilRatio(x,100000)*ceilRatio(y,100000);}
inline I changeVariable(int a,I x){return ceilRatio((a+1)*x,M);}
inline I finalPair(int i){
  const I t=i+1;return ceilRatio(ONE*M*(t-W)*(t-W),2*t*W*W);
}
// Two consecutive Buchstab steps on one active residual.
template<bool terminal, class... C>
I refine(Cell rem,int cutoff,I budget,C... fixed){
  I bill=0;
  for(int i=W;i<=min(cutoff,rem.limit());++i){
    Cell v=rem-i;
    if(transfer(fixed...,i,v))continue;
    I inner=0;
    for(int j=W;j<=min(i,v.limit());++j){
      Cell u=v-j;
      if(transfer(fixed...,i,j,u))continue;
      I loss=density(u,j);
      if constexpr(terminal){
        if(baseOK(fixed...,i,j,j))loss=min(loss,finalPair(j));
      }
      inner+=primeMass(j,loss,i);
    }
    bill+=primeMass(i,inner,cutoff);
    if(bill>=budget)return budget;
  }
  return bill;
}
// Reverse a at a negative node and retain the fixed rough factor q.
// Match the reference positions of the changes of variable and density products.
template<bool canContinue,class... C>
I replaceA(int a,Cell q,int qcut,C... primes){
  I total=0;
  for(int i=W;i<=a/2;++i){
    Cell z=Cell(a)-i;
    if(transfer(primes...,q,i,z))continue;
    I left=density(q,qcut),right=density(z,i);
    if constexpr(canContinue){
      if(baseOK(primes...,q,i,i))
        right=refine<false>(z,i,right,primes...,q,i);
      else if(baseOK(primes...,i,z,qcut))
        left=refine<false>(q,qcut,left,primes...,i,z);
    }
    if constexpr(canContinue)total+=changeVariable(a,primeMass(i,productMass(left,right)));
    else total+=primeMass(i,right);
  }
  return total;
}
I continueE(int a,int b,int c,int d,Cell e){
  if(transfer(a,b,c,d,e))return 0;
  I full=density(e,d);
  if(baseOK(a,b,c,d,d))return refine<true>(e,d,full,a,b,c,d);
  if(!baseOK(a,b,c,d)||!baseOK(b,c,d,e))return full;
  I subtotal=0;
  for(int i=W;i<=min(d,e.limit());++i){
    Cell q=e-i;
    if(transfer(a,b,c,d,i,q))continue;
    I sub=productMass(replaceA<false>(a,q,i,b,c,d,i),density(q,i));
    subtotal+=changeVariable(a,primeMass(i,sub,d));
    if(subtotal>=full)return full;
  }
  return subtotal;
}
I negativeABC(int a,int b,int c,Cell y){
  if(transfer(a,b,c,y))return 0;
  const bool direct=baseOK(a,b,c);
  const bool flip=2*(a+b)>=M;
  I forward=0;
  if(direct||!flip){
    for(int d=W;d<=min(c,y.limit());++d)
      forward+=primeMass(d,continueE(a,b,c,d,y-d),c);
  }
  if(direct && (!flip || !forward))return forward;
  I backward=replaceA<true>(a,y,c,b,c);
  if(!direct && !flip)return forward+backward;
  return direct?min(forward,backward):backward;
}
I positiveAB(int a,int b){
  Cell v=Cell(M,M)-a-b;
  if(transfer(a,b,v))return 0;
  I limit=density(v,b);
  if(2000*(b+1)>theta)return limit;
  I sum=0;
  for(int c=W;c<=min(b,v.limit());++c){
    sum+=primeMass(c,negativeABC(a,b,c,v-c),b);
    if(sum>=limit)return limit;
  }
  return sum;
}
I evaluate(int a){
  I r=0;
  for(int b=W;b<=min(a,(M-a-1)/2);++b){
     I q=positiveAB(a,b);
     r+=primeMass(a,primeMass(b,q,a));
  }
  return r;
}

int rowIndex(const char *s){
 int i=0;
 for(;*s;++s){
    if(*s<'0'||*s>'9')return -1;
    i=10*i+(*s-'0');
    if(i>467)return -1;
 }
 return i>=28?i:-1;
}
int main(int argc,char**argv){
 const string task=argc>1?argv[1]:"";
 int first=28,last=467;
 if(argc==4 && task=="--range"){
    first=rowIndex(argv[2]);last=rowIndex(argv[3]);
    if(first<0 || last<first){
       fprintf(stderr,"Expected 28 <= LO <= HI <= 467\n");return 2;
    }
 }else if(argc==2 && task=="--sample"){
    last=93;
 }else if(argc!=2 || task!="--full"){
    fprintf(stderr,"Select --sample, --full, or --range LO HI (inclusive)\n");return 2;
 }
 small=last<=93;
 M=936; mode=2; step=1000; X=1000*M; theta=515*M; T=X-theta; W=(theta-T)/1000;
 assert(W==28 && theta==482040 && T==453960);
 for(int i=0;i<=M;++i){
    priceTable[i]=makePrice(1000*i);
    for(int j=W;j<=M;j++)powerTable[i][j]=(unsigned char)max(0,(T-1000*i+1000*j-1)/(1000*j));
 }
 initLi();initCut(); assert(gammaLo==58320);
 if(small){
    memo.reset(new atomic<Key>[1u<<bits]());
    for(unsigned i=0;i<(1u<<bits);i++)memo[i].store(0,memory_order_relaxed);
 }else cache.init();
 const int stop=last+1;
 vector<I> rows(stop);
 I checked=0,mixedCount=0,minMargin=9000000000000000000LL;
 #pragma omp parallel
 {
 #pragma omp for schedule(dynamic,1)
 for(int i=first;i<stop;i++){
    rows[i]=evaluate(i);
    printf("basic %d %lld\n",i,rows[i]);fflush(stdout);
 }
 #pragma omp critical(reduce_stats)
 {
   checked+=accepted; mixedCount+=unequal;minMargin=min(minMargin,smallest);
 }
 }
 printf("checked %lld unequal %lld minMargin %lld\n",checked,mixedCount,minMargin);
 I total=0;
 for(int i=first;i<stop;i++)total+=rows[i];
 if(task=="--range")printf("range %d %d subtotal %lld\n",first,last,total);
 else if(task=="--sample")printf("sample %d subtotal %lld\n",stop-first,total);
 else printf("full %d numerator %lld margin %lld\n",stop-first,total,ONE-total);
 return 0;
}
