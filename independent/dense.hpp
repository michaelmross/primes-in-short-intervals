#pragma once
#include <atomic>
#include <cassert>
#include <memory>
#include <cstdint>

// Optional second cache. The simple mode in driver.cpp compares full keys.
// Here ranks enumerate the sorted length vectors themselves in lexicographic
// order, conditioning on the smallest remaining entry. Only n=3,4,5 use it.
namespace independent {
struct LexCache {
    using Byte = std::atomic<unsigned char>;
    std::unique_ptr<Byte[]> entries;
    std::uint32_t count[6][937]={}, first[6][7]={};
    void start() {
        count[0][0]=1;
        unsigned long long base=0;
        for(int k=1;k<=5;k++) {
            // Split nondecreasing sequences of k nonnegative integers
            // according to whether their first entry is zero or positive.
            for(int s=0;s<=936;s++)
                count[k][s]=count[k-1][s]+(s>=k?count[k][s-k]:0);
            if(k>=3) for(int d=0;d<=6;d++){
                first[k][d]=static_cast<std::uint32_t>(base);
                base+=count[k][936-d-28*k];
            }
        }
        assert(base==1025860269ULL);
        entries.reset(new Byte[(base+3)/4]());
        for(unsigned i=0;i<(base+3)/4;i++) entries[i].store(0,std::memory_order_relaxed);
    }
    unsigned index(const int* a,int n,int d) const {
        unsigned value=first[n][d];
        int remaining=936-d, lo=28;
        for(int k=n;k>1;k--,a++) {
            int b=*a;
            assert(b>=lo && k*b<=remaining);
            // Count suffixes beginning with lo..b-1 by subtraction.
            value+=count[k][remaining-k*lo]-count[k][remaining-k*b];
            remaining-=b;
            lo=b;
        }
        assert(remaining==*a && remaining>=lo);
        assert(value>=first[n][d] && value-first[n][d]<count[n][936-d-28*n]);
        return value;
    }
    unsigned get(unsigned ix) const {
        auto x=entries[ix/4].load(std::memory_order_relaxed);
        return (x >> (2*(ix%4))) & 3u;
    }
    void set(unsigned ix,bool result) {
        unsigned state=1u+unsigned(result), shift=2*(ix%4);
        auto before=entries[ix/4].fetch_or(static_cast<unsigned char>(state<<shift),
                                           std::memory_order_relaxed);
        unsigned prev=(before>>shift)&3u;
        if(prev && prev!=state) std::abort();
    }
};
inline LexCache lex;
} // namespace independent

