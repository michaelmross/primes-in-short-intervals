// Diagnostic only. The builder omits six-factor caching and combines
// the two trees in one translation unit. Each runs its own transfer checks.
#define main production_main
#include "production_nodes.cpp"
#undef main
#include "proposer.inc"

int main(){
    namespace bs=independent::buchstab;
    M=936; W=28; mode=2; threshold=3;
    independent::init_proposer(); // basic G only
    initLi(); initCut(); cache.init();
    independent::init_rules();
    independent::cache_init(22);
    struct Sample { int a,b,c; long long charge; int first,late; };
    // Nonzero negative-triple charges before the outer integrations.
    // These nodes are evaluated directly, even if a parent could be capped.
    const Sample tests[]={
        {380,234,29,484004038LL,1,3},
        {351,199,146,34326224923LL,1,0},
        {307,183,66,132914912LL,1,0},
        {267,229,79,243266448LL,1,574},
        {289,128,120,15824192874LL,0,204}
    };
    for(const auto& t: tests){
        int a=t.a,b=t.b,c=t.c;
        auto v=bs::Span{M,M}.remove(a).remove(b);
        assert(a>=b && b>=c && c>=W && a+2*b<M && b<=240);
        assert(!bs::transfers(a,b,v.lo) && !transfer(a,b,Cell(M,M)-a-b));
        independent::reversals=independent::late_reversals=0;
        long long x=bs::negative_triple(a,b,c,v.remove(c));
        long long y=negativeABC(a,b,c,Cell(M,M)-a-b-c);
        std::printf("(%d,%d,%d) charges %lld and %lld, first %llu, late %llu\n",
            a,b,c,x,y,independent::reversals,independent::late_reversals);
        std::fflush(stdout);
        if(x!=y || x!=t.charge ||
           independent::reversals!=static_cast<unsigned>(t.first) ||
           independent::late_reversals!=static_cast<unsigned>(t.late)) return 1;
    }
    std::puts("Five genuine node tests agree. No complete rows are counted here.");
    // Terminal pairs b >= 241. Include the transfer decision and both
    // upward roundings. Compare before summing, even on the diagonal.
    // The aggregate check in verify.py also uses exact rational arithmetic.
    long long basic_tail=0;
    int pairs=0,rows=0;
    for(int a=W;a<M/2;a++) {
        const auto rem=bs::Span{M,M}.remove(a);
        const int last=rem.last(a);
        if(last>=241) ++rows;
        for(int b=241;b<=last;b++){
            assert(b<=a && a+2*b<M);
            auto x=bs::positive_pair(a,b,rem.remove(b));
            auto y=positiveAB(a,b);
            auto u=bs::integrate(bs::integrate(x,b,a),a);
            auto v=primeMass(a,primeMass(b,y,a));
            assert(x==y && u==v && u>0);
            ++pairs;
            basic_tail+=u;
        }
    }
    std::printf("Terminal pairs %d in %d rows. Pairwise subtotal %lld.\n",
                pairs,rows,basic_tail);
    assert(pairs==7668 && rows==213 && basic_tail==2452197357LL);
}
