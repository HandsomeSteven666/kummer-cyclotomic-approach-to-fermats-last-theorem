// C++17, little-endian host. Commands: inputs|scan DIR [small test prime].
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using u64 = std::uint64_t;
using i64 = std::int64_t;
constexpr std::size_t block_size = 1 << 18;
constexpr u64 target = 2147483693ULL;

static u64 power(u64 a, u64 n, u64 mod) {
    u64 result = 1;
    while (n) {
        if (n & 1) result = u64((__uint128_t)result * a % mod);
        a = u64((__uint128_t)a * a % mod);
        n >>= 1;
    }
    return result;
}

template<u64 P> static inline u64 mul(u64 a, u64 b) { return a*b % P; }
template<u64 P, u64 Z> static inline u64 advance(u64 a) {
    if constexpr (Z==3) return mul<P>(mul<P>(a,a),a);
    if constexpr (Z==2) return mul<P>(a,a);
    if constexpr (Z==5) { u64 b=mul<P>(a,a); return mul<P>(mul<P>(b,b),a); }
    return power(a,Z,P);
}
static std::int8_t sign(u64 a) { return (a & 1) ? 1 : -1; }
template<typename T> static void write_data(std::ofstream &f, const T *p, std::size_t n) {
    f.write(reinterpret_cast<const char *>(p), std::streamsize(n*sizeof(T)));
    if (!f) throw std::runtime_error("short output write");
}
template<typename T> static void read_data(std::ifstream &f, T *p, std::size_t n) {
    f.read(reinterpret_cast<char *>(p), std::streamsize(n*sizeof(T)));
    if (!f) throw std::runtime_error("short input read");
}
template<u64 P,u64 Z> static void inputs(const fs::path &dir) {
    constexpr u64 q=(P-1)/4, n=q-1;
    fs::create_directories(dir);
    std::ofstream a0(dir/"a0.bin",std::ios::binary), a1(dir/"a1.bin",std::ios::binary);
    std::ofstream v(dir/"v.bin",std::ios::binary);
    if (!a0 || !a1 || !v) throw std::runtime_error("cannot create input files");
    std::vector<std::int8_t> s0(block_size),s1(block_size);
    std::vector<std::int32_t> kernel(block_size);
    const u64 gq=power(2,q,P);
    u64 x=16;
    for (u64 start=0;start<n;) {
        // h=0 is written alone. Thereafter index -h modulo n decreases along each block.
        std::size_t count=start ? std::min<u64>(block_size,n-start) : 1;
        for (std::size_t i=0;i<count;i++) {
            const u64 x2=mul<P>(x,x), v0=mul<P>(x2,x2);
            kernel[i]=static_cast<std::int32_t>(v0>P/2 ? i64(v0)-i64(P) : i64(v0));
            s0[count-1-i]=sign(x);
            s1[count-1-i]=sign(mul<P>(gq,x));
            x=advance<P,Z>(x);
        }
        const u64 pos=start ? n+1-start-count : 0;
        a0.seekp(std::streamoff(pos)); a1.seekp(std::streamoff(pos));
        write_data(a0,s0.data(),count); write_data(a1,s1.data(),count);
        write_data(v,kernel.data(),count);
        start+=count;
    }
    if (x!=16) throw std::runtime_error("Rader source did not close");
    a0.close(); a1.close(); v.close();
    if (!a0 || !a1 || !v) throw std::runtime_error("closing input files failed");
    std::cout << "p " << P << " inputs " << n << " elements per file\n";
}

template<u64 P,u64 Z> static void scan(const fs::path &dir) {
    constexpr u64 q=(P-1)/4, n=q-1, e=P-1;
    constexpr i64 bound=i64(n*((P-1)/2));
    constexpr std::array<u64,4> ys={1,2,3,5};
    std::array<u64,ys.size()> weights{}, left{}, right{}, checksum{};
    for (std::size_t j=0;j<ys.size();j++) {
        weights[j]=power(ys[j],e-4,P);
        left[j]=power(ys[j],e-q,P);
        right[j]=power(ys[j],e-3*q,P);
    }
    const fs::path path0=dir/"con0.bin",path1=dir/"con1.bin";
    if (fs::file_size(path0)!=8*n || fs::file_size(path1)!=8*n)
        throw std::runtime_error("wrong convolution file size");
    std::ifstream f0(path0,std::ios::binary), f1(path1,std::ios::binary);
    std::vector<i64> c0(block_size),c1(block_size);
    const u64 gq=power(2,q,P), theta=power(gq,q,P);
    const u64 fermat=(power(2,e,P*P)-1)/P;
    const u64 s0=1, s1=sign(gq)==1 ? 1 : P-1;
    u64 zero_count=0, seen=0, wrap_count=0, sum0=0, sum1=0;
    auto handle=[&](u64 ell,u64 d0,u64 d1){
        const u64 twist=mul<P>(theta,d1);
        const u64 v1=(d0+twist)%P,v3=(d0+P-twist)%P;
        for (unsigned t : {1U,3U}) {
            const u64 r=(4*ell+t*q)%e+1, value=t==1?v1:v3;
            if (r==P-1) {
                if (value!=fermat) throw std::runtime_error("last frequency failed");
                wrap_count++;
                continue;
            }
            if (!value) { std::cout<<"irregular "<<r<<'\n'; zero_count++; }
            seen++;
            for (std::size_t j=0;j<ys.size();j++) {
                const u64 weight=mul<P>(weights[j],t==1?left[j]:right[j]);
                checksum[j]=(checksum[j]+mul<P>(value,weight))%P;
            }
        }
    };
    u64 ell=1;
    for (u64 start=0;start<n;) {
        const std::size_t count=std::min<u64>(block_size,n-start);
        read_data(f0,c0.data(),count); read_data(f1,c1.data(),count);
        for (std::size_t i=0;i<count;i++) {
            if (c0[i]<-bound || c0[i]>bound || c1[i]<-bound || c1[i]>bound)
                throw std::runtime_error("convolution outside integer lift bound");
            const u64 a=u64(c0[i]%i64(P)+i64(P))%P,b=u64(c1[i]%i64(P)+i64(P))%P;
            sum0=(sum0+a)%P; sum1=(sum1+b)%P;
            handle(ell,(s0+a)%P,(s1+b)%P);
            ell=(ell*Z)%q;
            for (auto &w:weights) w=advance<P,Z>(w);
        }
        start+=count;
    }
    if (ell!=1) throw std::runtime_error("Rader output order did not close");
    // sum V = -1 mod p. Thus sum_u s_{v,u} = s_{v,0} - sum_t C_t.
    weights.fill(1);
    handle(0,(s0+P-sum0)%P,(s1+P-sum1)%P);
    if (seen!=(P-3)/2 || wrap_count!=1) throw std::runtime_error("frequency count failed");
    for (std::size_t j=0;j<ys.size();j++) {
        const u64 first=sign(ys[j])==1 ? e/2 : P-e/2;
        const u64 expected=(first+P-mul<P>(fermat,ys[j]))%P;
        if (checksum[j]!=expected) throw std::runtime_error("Fourier checksum failed");
        std::cout<<"checksum "<<ys[j]<<' '<<checksum[j]<<'\n';
    }
    std::cout<<"p "<<P<<" checked "<<seen<<" wrap "<<fermat<<" irregular_count "<<zero_count<<"\n";
}

template<u64 P,u64 Z> static void dispatch(const std::string &cmd,const fs::path &dir) {
    if (cmd=="inputs") inputs<P,Z>(dir);
    else if (cmd=="scan") scan<P,Z>(dir);
    else throw std::runtime_error("command must be inputs or scan");
}
int main(int argc,char **argv) {
    try {
        const std::uint16_t one=1;
        if (*reinterpret_cast<const unsigned char*>(&one)!=1 || sizeof(std::streamoff)<8)
            throw std::runtime_error("little endian and 64-bit file offsets required");
        if (argc!=3 && argc!=4) throw std::runtime_error("use inputs|scan DIR [small test prime]");
        switch (argc==4 ? std::stoull(argv[3]) : target) {
            case target: dispatch<target,3>(argv[1],argv[2]); break;
            case 53: dispatch<53,2>(argv[1],argv[2]); break;
            case 149: dispatch<149,2>(argv[1],argv[2]); break;
            case 173: dispatch<173,3>(argv[1],argv[2]); break;
            case 269: dispatch<269,2>(argv[1],argv[2]); break;
            case 389: dispatch<389,5>(argv[1],argv[2]); break;
            default: throw std::runtime_error("unknown test prime");
        }
    } catch (const std::exception &e) {
        std::cerr<<"error: "<<e.what()<<'\n'; return 1;
    }
}
