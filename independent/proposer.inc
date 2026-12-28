
// This adapter is appended to the unmodified LP prefix by run.py.
// Treat every return value as a proposal, never as a transfer decision.
namespace independent {
void init_proposer() {
    ::T=453960; ::X=936000; ::theta=482040; ::step=1000;
    ::variant=0;
    for(int i=0;i<=936;i++) {
        priceTable[i]=makePrice(i*1000);
        for(int j=28;j<=936;j++) {
            int r=454-i;
            powerTable[i][j]=static_cast<unsigned char>(r<=0?0:(r+j-1)/j);
        }
    }
}
bool propose(int n, const int* a, int K[5][5], int weights[5]) {
    LP lp;
    lp.n=n;
    for(int i=0;i<n;++i) lp.a[i]=1000*a[i];
    if(!lp.solve())return false;
    for(int i=0;i<n;i++) {
        double v=0;
        for(int j=0;j<n;++j) {
            K[i][j]=lp.base[i][j];
            v+=lp.B[i][j];
        }
        if(!(v>=-1e-7 && v<1.1))std::abort();
        weights[i]=int(10000000*std::max(v,0.0));
    }
    return true;
}
}

