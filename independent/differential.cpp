// Compare two implementations, including branches that are rare in actual rows.
// Synthetic routing below is NOT a test of transfer or a prime-count bound.
#include <cstdint>
#include <algorithm>
#include <cstdio>
#include <cassert>
#include "rules.hpp"
#include "tree.hpp"

namespace independent {
bool propose(int,const int*,int [5][5],int [5]) { std::abort(); }
static unsigned routing;
bool covered(int n,const int* lower) {
    int z[7], sum=0;
    for(int j=0;j<n;j++){
        int x=std::max(28,lower[j]), pos=j;
        sum+=x;
        while(pos && z[pos-1]>x) { z[pos]=z[pos-1]; --pos; }
        z[pos]=x;
    }
    if(sum>936) return true;
    // Synthetic decisions are common to both implementations. Vary their
    // frequency by depth to exercise both continuations and rounding rules.
    std::uint32_t key=routing;
    for(int j=0;j<n;++j) key=(key^std::uint32_t(z[j]))*16777619u;
    key=(key^(key>>16))*0x7feb352du;
    key^=key>>15;
    const unsigned mask[]={0,0,0,63,7,7,3,1};
    return (key&mask[n])!=0;
}
}

#define main production_main
#include "production_for_test.cpp"
#undef main

int main(){
    namespace bs=independent::buchstab;
    namespace rules=independent::rules_detail;
    M=936; W=28; step=1000; X=936000; theta=482040; T=453960; mode=2;
    initLi();
    independent::init_rules();
    int count=0;
    for(int a=W;a<=M/3;a++) for(int b=a;a+2*b<=M;b++) for(int d=0;d<=6;++d) {
        assert(bool(tri[d][a][b])==(d<rules::passing[a][b]));
        ++count;
    }
    assert(count==426433);
    for(int j=0;j<=936;j++)
        assert(makePrice(1000*j)==rules::price[std::min(j,rules::saturation)]);
    for(int y=28;y<=467;++y){
        assert(bs::bounds.terminal[y+1]==finalPair(y));
        for(int x=-7;x<=936;++x)
            assert(bs::density({x,x+1},y)==density(Cell(x),y));
    }
    std::printf("All %d trilinear entries, 937 prices and density/terminal tables agree.\n",count);
    unsigned seed=1;
    auto draw=[&](unsigned top){seed=seed*1664525u+1013904223u;return (seed>>8)%top;};
    for(int i=0;i<100000;i++) {
        int u[7];
        for(int j=0;j<7;j++) u[j]=int(draw(j==0?468:180))+1;
        assert(bs::testD(u[0],u[1],u[2])==fit<3>(u,0,0,0));
        assert(bs::testD(u[0],u[1],u[2],u[3])==fit<4>(u,0,0,0));
        assert(bs::testD(u[0],u[1],u[2],u[3],u[4])==fit<5>(u,0,0,0));
        assert(bs::testD(u[0],u[1],u[2],u[3],u[4],u[5],u[6])==fit<7>(u,0,0,0));
    }
    std::puts("400000 fixed-cutoff assignments agree.");
    for(unsigned route : {1u,391u,4631u}) {
        independent::routing=route;
        independent::reversals=independent::late_reversals=0;
        for(int a=W;a<468;a++) {
            auto x=independent::row(a),y=evaluate(a,3);
            if(x!=y){
                std::fprintf(stderr,"Routing %u mismatch at %d: %lld vs %lld\n",route,a,x,y);
                return 1;
            }
        }
        assert(independent::reversals && independent::late_reversals);
        std::printf("Synthetic %u: 440 sums agree, %llu first and %llu later reversals.\n",
                    route,independent::reversals,independent::late_reversals);
    }
    std::puts("Synthetic routing does not certify any actual sieve rows.");
}

