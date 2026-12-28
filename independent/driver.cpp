// Independent evaluation of fixed-grid upper sums (M=936). No reference
// charges are read by this executable. Only the proposal TU uses src/.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <omp.h>
#include "rules.hpp"
#include "tree.hpp"
#include "dense.hpp"
#ifdef NDEBUG
#error Build with assertions enabled
#endif

namespace independent {
void init_proposer();
using word = std::uint64_t;
static std::unique_ptr<std::atomic<word>[]> slots;
static word mask = 0;
inline thread_local unsigned long long hits=0, misses=0;

// Every sorted coordinate is a positive ten-bit number. A shorter tuple
// has leading zeroes. For five and six entries we need 50 and 60 bits.
// Store the entire key with the result. Overwrites cause only recomputation.
static void cache_init(int bits) {
    if (!bits) return;
    word count = word(1)<<bits;
    slots.reset(new std::atomic<word>[count]);
    for(word i=0;i<count;++i) slots[i].store(0,std::memory_order_relaxed);
    mask=count-1;
}
static bool decide(const int* sorted,int n,int d);

static bool merge_some_pair(const int* a,int n,int d) {
    // Enumerate unordered pairs of VALUES, not positions. Any one true
    // child is sufficient. The upper cutoff is only a search restriction.
    for(int i=0;i<n-1;){
        int next=i+1;
        while(next<n && a[next]==a[i]) ++next;
        for(int j=n-1;j>i;){
            int x=a[i]+a[j];
            if(1000*(x+d)<515*936) {
                int child[6], pos=0;
                bool put=false;
                for(int k=0;k<n;++k) if(k!=i && k!=j){
                    if(!put && x<=a[k]) {child[pos++]=x; put=true;}
                    child[pos++]=a[k];
                }
                if(!put) child[pos++]=x;
                assert(pos==n-1);
                if(decide(child,n-1,d)) return true;
            }
            int last=a[j];
            do {--j;} while(j>i && a[j]==last);
        }
        i=next;
    }
    return false;
}

static bool decide(const int* a,int n,int d) {
    // Exact integral form of the first optional rejection in section 8.
    if (1000*d>=28080 || 1000*(d+a[n-1])>=482040) return false;
    if(n==7) return merge_some_pair(a,n,d);
    if(lex.entries && n<=5 && d<=6){
        unsigned index=lex.index(a,n,d), state=lex.get(index);
        if(state) {++hits; return state==2;}
        ++misses;
        bool success=accepted(n,a,d);
        lex.set(index,success);
        return success;
    }
    word key=0;
    std::atomic<word>* cell=nullptr;
    if(slots) {
        for(int k=0;k<n;k++) key=(key<<10)|word(a[k]);
        word h=key*0x9e3779b97f4a7c15ULL;
        h=(h^(h>>29))*0xbf58476d1ce4e5b9ULL;
        cell=&slots[(h^(h>>32))&mask];
        word entry=cell->load(std::memory_order_relaxed);
        if((entry>>1)==key) {
            ++hits;
            return bool(entry&1);
        }
    }
    ++misses;
    bool ok=n==6?merge_some_pair(a,n,d):accepted(n,a,d);
    if(cell) cell->store((key<<1)|word(ok),std::memory_order_relaxed);
    return ok;
}

bool covered(int n,const int* lower) {
    assert(n>=3 && n<=7);
    int sorted[7], d=936;
    for(int i=0;i<n;i++) {
        int x=std::max(28,lower[i]);
        d-=x;
        int pos=i;
        while(pos>0 && sorted[pos-1]>x){
            sorted[pos]=sorted[pos-1];
            --pos;
        }
        sorted[pos]=x;
    }
    return d<0 || decide(sorted,n,d);
}
} // namespace independent

int main(int argc,char**argv) {
    using namespace independent;
    if(argc<3) return 2;
    int bits=std::atoi(argv[1]);
    if(bits!=0 && (bits<10 || bits>29)) return 2;
    int tasks=argc-2;
    bool seen[468]={};
    for(int k=0;k<tasks;k++){
        int i=std::atoi(argv[2+k]);
        if(i<28 || i>467 || seen[i]) return 2;
        seen[i]=true;
    }
    init_proposer();
    init_rules();
    cache_init(bits);
    if(std::getenv("ROSS515_DENSE")) lex.start();
    const bool verbose=std::getenv("ROSS515_PROGRESS")!=nullptr;
    #pragma omp parallel for schedule(dynamic,1)
    for(int k=0;k<tasks;k++){
        int i=std::atoi(argv[2+k]);
        double start=omp_get_wtime();
        reversals=late_reversals=g_checked=tri_checked=hits=misses=0;
        long long answer=row(i,verbose);
        #pragma omp critical
        {
            std::printf("%d,%lld,%llu,%llu,%llu,%llu,%llu,%llu,%.3f\n",
               i,answer,reversals,late_reversals,g_checked,tri_checked,hits,misses,
               omp_get_wtime()-start);
            std::fflush(stdout);
        }
    }
    return 0;
}

