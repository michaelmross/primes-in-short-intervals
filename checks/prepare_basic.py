"""Produce basic936.cpp from the signed sieve in the original 0.515 kit."""
from hashlib import sha256
from pathlib import Path
import sys
src=(Path(sys.argv[1])/'sieve515.cpp').read_bytes()
if sha256(src).hexdigest()!='c9544d081ed1888c9c4f040aa6f85a1716cf69000346eaf490e2e261732f0f9f':
    raise SystemExit('Expected the unmodified original sieve515.cpp')
s=src.decode().replace('\r\n','\n')
s=s[:s.index("int variant;")]+"// Cache states are 0 for unknown, 1 for failure, and 3 for success.\n"+s[s.index("struct LP{"):]
s=s[:s.index(" // For a failed uniform witness")]+s[s.index(' bool solve(){'):]
s=s[:s.index("     if(best<=.01){")]+"     if(best<=.01)return false;\n"+s[s.index("     double t=1e10"):]
s=s.replace('       extraAccepted=false;\n','').replace('status=extraAccepted?2:3;', 'status=3;')
s=s.replace('>=threshold;','==3;').replace('I evaluate(int a,int cut){\n  threshold=cut;', 'I evaluate(int a){')
s=s[:s.index('int main(int argc')]
# The seventh-power cutoff admits the same H values at M=936.
s=s.replace('gammaLo=max(g0,((4*k-3)*theta-(2*k-2)*X)/(2*k-1));','gammaLo=810*M/13;')
s=s.replace('struct LP{',r"""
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
""")
s=s.replace('if(p.solve()){status=3;', 'if(p.solve()){p.auditBasic();status=3;')
# In sample mode use compact full keys instead of the production partition rank.
s=s.replace('int classify(int n,int *a,int d){',r"""
bool small;
using Key=uint64_t;
constexpr int bits=25;
unique_ptr<atomic<Key>[]> memo;
int classify(int n,int *a,int d){""")
s=s.replace(' I ix=cache.index(n,a,d);',r""" I ix=-1;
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
 }else ix=cache.index(n,a,d);""")
s=s.replace(' if(ix>=0){\n    auto& dst=cache.pool',""" if(small)memo[slot].store((key<<2)|Key(status),memory_order_relaxed);
 if(ix>=0){
    auto& dst=cache.pool""")
s+=r"""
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
"""
if any(x in s for x in ['variant','joint','threshold','extraAccepted','refined']) or 'memo[slot].store' not in s:
    raise RuntimeError('Incomplete transformation')
assert "p.auditBasic();" in s and "gammaLo=810*M/13;" in s
Path("basic936.cpp").write_bytes(s.encode())
