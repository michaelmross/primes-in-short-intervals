// Cross-check all three-prime deductions against the actual C++ tree.
// No global memo is required. All cache indices are deliberately disabled.
#define main production_main
#include "sieve515.cpp"
#undef main
#ifdef NDEBUG
#error Compile with assertions enabled.
#endif
int main(int argc,char**argv){
  step=1000;variant=4;mode=2;initCut();
  for(auto& a:cache.start)for(auto& i:a)i=-1;
  for(int arg=1;arg<argc;arg++){
    M=atoi(argv[arg]);assert(M>=268 && M<=936 && M%2==0 && M%100 && M%320);
    X=M*step;theta=515*M;T=X-theta;W=(2*theta-X)/step;
    assert(W>=8 && M<=34*W && T==485*M);
    for(auto& grid:tri)for(auto& row:grid)fill(begin(row),end(row),0);
    for(int i=0;i<=M;i++){
      priceTable[i]=makePrice(1000*i);
      for(int j=W;j<=M;j++)powerTable[i][j]=(unsigned char)max(0,(T-1000*i+1000*j-1)/(1000*j));
    }
    initLi();
    int first=theta/2000,seen=0;
    assert(4*first>M);
    I deducted=0;
    for(int a=first;a<M/2;a++){
      I sum=0;
      for(int b=first;b<=min(a,(M-a-1)/2);b++){
        threshold=3;
        I plain=positiveAB(a,b);
        threshold=2;
        I v=positiveAB(a,b);
        assert(plain==v && v>0 && v==density(Cell(M,M)-a-b,b));
        seen++;
        sum+=primeMass(b,v,a);
      }
      if(sum){
        I q=sum*100/(100*a+47);
        printf("deduct %d %d %lld\n",M,a,q);
        deducted+=q;
      }
    }
    printf("mesh %d pairs %d deduction %lld\n",M,seen,deducted);
  }
  return 0;
}
