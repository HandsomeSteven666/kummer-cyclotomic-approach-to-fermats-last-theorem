// C++17. Read Rader's two centered integer convolutions and reconstruct every B_r.
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
using U=std::uint64_t;
using I=std::int64_t;
constexpr std::size_t batch=32768;

template<U p> inline U mul(U a,U b) { return a*b%p; }
template<U p> static U power(U a,U n) {
    U y=1;
    while (n) {
        if (n&1) y=mul<p>(y,a);
        a=mul<p>(a,a); n>>=1;
    }
    return y;
}

template<U p> struct BernoulliBatch {
    std::vector<U> weight,b,den,prefix;
    std::size_t used=0;
    U tested=0,zeros=0,checksum=0,omitted=0;
    bool dump=false;
    explicit BernoulliBatch(bool emit):weight(batch),b(batch),den(batch),prefix(batch+1),dump(emit){}

    void flush() {
        if (!used) return;
        prefix[0]=1;
        for (std::size_t i=0;i<used;i++) prefix[i+1]=mul<p>(prefix[i],den[i]);
        U inv=power<p>(prefix[used],p-2);
        for (std::size_t i=used;i-->0;) {
            const U one_inv=mul<p>(inv,prefix[i]);
            inv=mul<p>(inv,den[i]);
            const U r=weight[i];
            const U value=mul<p>(mul<p>(r,b[i]),one_inv);
            const U term=mul<p>(mul<p>(r+1,den[i]+1),value);
            checksum=(checksum+term)%p;
            if (!value) zeros++;
            if (dump || !value) std::cout<<"B "<<r<<' '<<value<<'\n';
        }
        if (inv!=1) throw std::runtime_error("batch inversion failed");
        tested+=used; used=0;
    }
    void add(U r,U two,U scaled) {
        if (r==p-1) {
            if (two!=1) throw std::runtime_error("excluded denominator is nonzero");
            omitted++; return;
        }
        if (two==1 || !two || r<2 || r>p-3 || (r&1))
            throw std::runtime_error("invalid even degree or denominator");
        weight[used]=r; den[used]=two-1; b[used]=scaled;
        if (++used==batch) flush();
    }
};

template<U p,U z> static void run(const fs::path &dir,bool dump) {
    constexpr U q=(p-1)/4,n=q-1,e=p-1;
    constexpr I bound=I(n*((p-1)/2));
    const U gq=power<p>(2,q), theta=power<p>(gq,q), s1=gq&1?1:p-1;
    auto centered=[](I x){ return U(x%I(p)+I(p))%p; };
    std::array<U,2> zero_freq{};
    // Direct input signs provide ell=0 independently of the two convolutions.
    for (int row=0;row<2;row++) {
        auto fpath=dir/(row?"a1.bin":"a0.bin");
        if (fs::file_size(fpath)!=n) throw std::runtime_error("bad sign-file size");
        std::ifstream f(fpath,std::ios::binary);
        std::vector<std::int8_t> a(batch);
        I total=row ? (gq&1?1:-1) : 1;
        for (U h=0;h<n;h+=batch) {
            auto count=std::min<U>(batch,n-h);
            if (!f.read(reinterpret_cast<char*>(a.data()),count)) throw std::runtime_error("short sign file");
            for (U i=0;i<count;i++) {
                if (a[i]!=1 && a[i]!=-1) throw std::runtime_error("bad input sign");
                total+=a[i];
            }
        }
        zero_freq[row]=centered(total);
    }
    fs::path fpath=dir/"con0.bin",gpath=dir/"con1.bin";
    if (fs::file_size(fpath)!=8*n || fs::file_size(gpath)!=8*n)
        throw std::runtime_error("bad convolution size");
    std::ifstream f(fpath,std::ios::binary),g(gpath,std::ios::binary);
    std::vector<I>a(batch),b(batch);
    BernoulliBatch<p> calc(dump);
    auto pair=[&](U ell,U pow4,U u,U v) {
        U r=1+(4*ell+q)%e;
        U two=mul<p>(mul<p>(2,gq),pow4);
        U twist=mul<p>(theta,v);
        calc.add(r,two,(u+twist)%p);
        // Replacing t=1 with t=3 adds 2q to the exponent and changes 2^r to its negative.
        calc.add(1+(r-1+2*q)%e,p-two,(u+p-twist)%p);
    };
    U ell=1,pow4=16;
    for (U h=0;h<n;h+=batch) {
        const U count=std::min<U>(batch,n-h);
        if (!f.read(reinterpret_cast<char*>(a.data()),8*count) ||
            !g.read(reinterpret_cast<char*>(b.data()),8*count)) throw std::runtime_error("short convolution");
        for (U i=0;i<count;i++) {
            if (a[i]<-bound||a[i]>bound||b[i]<-bound||b[i]>bound)
                throw std::runtime_error("coefficient outside signed lift bound");
            pair(ell,pow4,(1+centered(a[i]))%p,(s1+centered(b[i]))%p);
            ell=ell*z%q;
            if constexpr (z==3) pow4=mul<p>(mul<p>(pow4,pow4),pow4);
            else if constexpr (z==2) pow4=mul<p>(pow4,pow4);
            else pow4=power<p>(pow4,z);
        }
    }
    if (ell!=1 || pow4!=16) throw std::runtime_error("output powers did not close");
    pair(0,1,zero_freq[0],zero_freq[1]); calc.flush();
    U full=(calc.checksum+p-1)%p;
    if (calc.tested!=(p-3)/2 || calc.omitted!=1 || full!=p-4)
        throw std::runtime_error("HHO original checksum mismatch");
    std::cout<<"p "<<p<<" tested "<<calc.tested<<" zero_count "<<calc.zeros
             <<" positive_even_sum "<<calc.checksum<<" full_hho_sum "<<full<<" (mod p)\n";
}
int main(int argc,char **argv) {
    try {
        std::uint16_t endian=1;
        if (*reinterpret_cast<const unsigned char*>(&endian)!=1) throw std::runtime_error("little endian host required");
        if (argc<2 || argc>4) throw std::runtime_error("use DIR [small test prime [dump]]");
        bool dump=argc==4 && std::string(argv[3])=="dump";
        if (argc==4 && !dump) throw std::runtime_error("unknown option");
        switch (argc>=3 ? std::stoull(argv[2]) : 2147483693ULL) {
            case 53: run<53,2>(argv[1],dump); break;
            case 149: run<149,2>(argv[1],dump); break;
            case 173: run<173,3>(argv[1],dump); break;
            case 269: run<269,2>(argv[1],dump); break;
            case 389: run<389,5>(argv[1],dump); break;
            case 2147483693ULL: run<2147483693ULL,3>(argv[1],dump); break;
            default: throw std::runtime_error("unsupported prime");
        }
    } catch(const std::exception &ex) { std::cerr<<ex.what()<<'\n'; return 1; }
}
