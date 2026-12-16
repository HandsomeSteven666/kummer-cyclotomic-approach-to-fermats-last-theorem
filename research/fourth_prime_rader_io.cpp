// Three Voronoi sign rows for p=6q+1. Files are little endian.
#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U=std::uint64_t;
using S=std::int64_t;
namespace fs=std::filesystem;
constexpr unsigned block=1<<18;
constexpr U target=2147483743;
U power(U x,U n,U m){
    U ans=1;
    for(;n;n>>=1){if(n&1)ans=__uint128_t(ans)*x%m;x=__uint128_t(x)*x%m;}
    return ans;
}
template<U P> U multiply(U x,U y){return x*y%P;}
template<U P, U Z> U step(U x){
    U x2=multiply<P>(x,x);
    if constexpr(Z==2)return x2;
    if constexpr(Z==3)return multiply<P>(x2,x);
    if constexpr(Z==5)return multiply<P>(multiply<P>(x2,x2),x);
    return power(x,Z,P);
}
int sign(U x){return x%2 ? 1 : -1;}
template<class T> void write_block(std::ofstream &out,const T* values,std::size_t n){
    out.write(reinterpret_cast<const char*>(values),n*sizeof(T));
    if(!out) throw std::runtime_error("input generation write failed");
}
template<U P,U G,U Z> void inputs(const fs::path& dir){
    constexpr U q=(P-1)/6,n=q-1;
    const U base=power(G,6,P), gq=power(G,q,P);
    U x=base;
    fs::create_directories(dir);
    std::array<std::ofstream,3> signs;
    std::array<std::vector<std::int8_t>,3> packed;
    for(int v=0;v<3;v++){
        signs[v].open(dir/("a"+std::to_string(v)+".bin"),std::ios::binary);
        packed[v].resize(block);
    }
    std::ofstream kernel(dir/"v.bin",std::ios::binary);
    std::vector<std::int32_t> roots(block);
    for(U off=0;off<n;){
        const U count=off ? std::min<U>(block,n-off) : 1;
        for(U j=0;j<count;j++){
            U x2=multiply<P>(x,x), x3=multiply<P>(x,x2), y=multiply<P>(x3,x3);
            roots[j]=std::int32_t(y>P/2 ? S(y)-S(P) : S(y));
            U z=x;
            for(int v=0;v<3;v++){
                packed[v][count-1-j]=sign(z);
                z=multiply<P>(z,gq);
            }
            x=step<P,Z>(x);
        }
        for(int v=0;v<3;v++){
            signs[v].seekp(off ? n+1-off-count : 0);
            write_block(signs[v],packed[v].data(),count);
        }
        write_block(kernel,roots.data(),count);
        off+=count;
    }
    if(x!=base)throw std::runtime_error("Rader cycle did not close");
}
template<U P> struct BernoulliSum {
    static constexpr U cap=8192;
    std::array<U,cap> num{},den{},k{},two{};
    std::array<std::array<U,4>,cap> reciprocal_powers{};
    std::array<U,cap+1> prefix{};
    U size=0,total=0,zeros=0,count=0;
    std::array<U,4> totals{};
    void flush(){
        if(!size)return;
        prefix[0]=1;
        for(U i=0;i<size;i++) prefix[i+1]=multiply<P>(prefix[i],den[i]);
        U inv=power(prefix[size],P-2,P);
        for(U i=size;i-->0;){
            const U bern=multiply<P>(num[i],multiply<P>(prefix[i],inv));
            inv=multiply<P>(inv,den[i]);
            const U v=multiply<P>(bern,k[i]+1);
            total=(total+multiply<P>(v,two[i]))%P;
            for(unsigned j=0;j<4;j++)totals[j]=(totals[j]+multiply<P>(v,reciprocal_powers[i][j]))%P;
            zeros+=bern==0;
        }
        if(inv!=1)throw std::runtime_error("failed batch inversion");
        count+=size;size=0;
    }
    void push(U weight,U base_two,U f,const std::array<U,4>& reciprocal){
        if(base_two<=1)throw std::runtime_error("zero denominator in Bernoulli reconstruction");
        den[size]=base_two-1;k[size]=weight;two[size]=base_two;
        num[size]=multiply<P>(weight,f);reciprocal_powers[size]=reciprocal;
        if(++size==cap)flush();
    }
};
template<U P,U G,U Z,bool reconstruct> void scan(const fs::path& dir){
    constexpr U q=(P-1)/6, n=q-1, e=P-1;
    constexpr S bound=S(n*(P/2));
    const U gq=power(G,q,P), theta=power(gq,q,P), fermat=(power(2,e,P*P)-1)/P;
    const std::array<U,4> y={1,2,3,5};
    std::array<U,4> variable{},sums{},inv_y{};
    std::array<std::array<U,4>,3> factors{};
    std::array<std::array<U,3>,3> tw{};
    BernoulliSum<P> bern;
    std::array<U,3> twice_tw{};
    U power_six=64%P;
    std::array<U,3> first{}, dc{};
    std::array<std::ifstream,3> files;
    std::array<std::vector<S>,3> coefficients;
    for(unsigned v=0;v<3;v++){
        const int zero=sign(power(gq,v,P));
        first[v]=zero>0?1:P-1;
        auto file=dir/("con"+std::to_string(v)+".bin");
        if(fs::file_size(file)!=8*n)throw std::runtime_error("wrong Rader product length");
        files[v].open(file,std::ios::binary);
        coefficients[v].resize(block);
        std::ifstream raw(dir/("a"+std::to_string(v)+".bin"),std::ios::binary);
        std::vector<std::int8_t> signs(block);
        S sum=zero;
        for(U pos=0;pos<n;){
            U count=std::min<U>(n-pos,block);
            raw.read(reinterpret_cast<char*>(signs.data()),count);
            if(!raw)throw std::runtime_error("incomplete sign row");
            for(U j=0;j<count;j++)sum+=signs[j];
            pos+=count;
        }
        dc[v]=U((sum%S(P)+S(P))%S(P));
        std::cout<<"dc "<<v<<" "<<sum<<"\n";
    }
    for(unsigned j=0;j<4;j++){
        variable[j]=power(y[j],e-6,P);
        inv_y[j]=power(y[j],e-1,P);
        for(unsigned a=0;a<3;a++)factors[a][j]=power(y[j],e-q*(2*a+1),P);
    }
    for(unsigned a=0;a<3;a++){
        twice_tw[a]=2*power(2,(2*a+1)*q,P)%P;
        for(unsigned v=0;v<3;v++)tw[a][v]=power(theta,(2*a+1)*v,P);
    }
    U kept=0,skipped=0,zeros=0;
    auto visit=[&](U l,const std::array<U,3>& row){
        for(unsigned a=0;a<3;a++){
            U b=(row[0]+multiply<P>(tw[a][1],row[1])+multiply<P>(tw[a][2],row[2]))%P;
            U k=1+(6*l+q*(2*a+1))%e;
            if(k==P-1){
                if(b!=fermat)throw std::runtime_error("wrong Fermat quotient");
                skipped++;
                continue;
            }
            kept++;zeros+=(b==0);
            if(P<2000 || b<12 || k==2 || k==4 || k==6 || k==12 || k==84 ||
               k==P-3 || k==P-5 || k==q+1 || k==3*q+1 || k==5*q+1)
                std::cout<<"sample "<<k<<" "<<b<<"\n";
            std::array<U,4> reciprocal{};
            for(unsigned j=0;j<4;j++){
                const U w=multiply<P>(variable[j],factors[a][j]);
                sums[j]=(sums[j]+multiply<P>(b,w))%P;
                if constexpr(reconstruct)reciprocal[j]=multiply<P>(w,inv_y[j]);
            }
            if constexpr(reconstruct)bern.push(k,multiply<P>(power_six,twice_tw[a]),b,reciprocal);
        }
    };
    U l=1;
    for(U off=0;off<n;){
        const U count=std::min<U>(block,n-off);
        for(unsigned v=0;v<3;v++){
            files[v].read(reinterpret_cast<char*>(coefficients[v].data()),8*count);
            if(!files[v])throw std::runtime_error("incomplete coefficients");
        }
        for(U j=0;j<count;j++){
            std::array<U,3> row;
            for(unsigned v=0;v<3;v++){
                S c=coefficients[v][j];
                if(c>bound || c<-bound)throw std::runtime_error("outside lift bound");
                row[v]=(first[v]+P+c%S(P))%P;
            }
            visit(l,row);
            l=l*Z%q;
            for(auto &w:variable)w=step<P,Z>(w);
            if constexpr(reconstruct)power_six=step<P,Z>(power_six);
        }
        off+=count;
    }
    if(l!=1)throw std::runtime_error("output cycle did not close");
    variable.fill(1);
    power_six=1;
    visit(0,dc);
    if(kept!=(P-3)/2 || skipped!=1)throw std::runtime_error("incomplete spectrum");
    for(unsigned j=0;j<4;j++){
        U expected=((sign(y[j])==1?e/2:P-e/2)+P-multiply<P>(fermat,y[j]))%P;
        if(sums[j]!=expected)throw std::runtime_error("whole spectrum inversion failed");
        std::cout<<"checksum "<<y[j]<<" "<<sums[j]<<"\n";
    }
    std::cout<<"result "<<P<<" "<<kept<<" "<<fermat<<" "<<zeros<<"\n";
    if constexpr(reconstruct){
        bern.flush();
        if(bern.count!=kept || bern.zeros!=zeros || bern.total!=P-3)
            throw std::runtime_error("full Bernoulli checksum failed");
        std::cout<<"bern "<<bern.count<<" "<<bern.zeros<<" "<<bern.total<<" "<<(bern.total+P-1)%P<<"\n";
        for(unsigned j=0;j<4;j++){
            U harmonic=0;
            for(U a=1;a<y[j];a++)harmonic=(harmonic+power(a,P-3,P))%P;
            const U full=(bern.totals[j]+1+P-inv_y[j])%P;
            const U expected=(2*P-multiply<P>(2*y[j],harmonic)-2*inv_y[j]%P)%P;
            if(full!=expected)throw std::runtime_error("Bernoulli polynomial evaluation failed");
            std::cout<<"harmonic "<<y[j]<<" "<<full<<"\n";
        }
    }
}
template<U P,U G,U Z> void dispatch(const std::string& mode,const fs::path& path){
    if(mode=="inputs")inputs<P,G,Z>(path);
    else if(mode=="scan")scan<P,G,Z,false>(path);
    else if(mode=="bern")scan<P,G,Z,true>(path);
    else throw std::runtime_error("use inputs or scan");
}
int main(int argc,char** argv){
    if(argc!=4) return 2;
    const auto p=std::stoull(argv[3]); const std::string mode=argv[1]; const fs::path path=argv[2];
    if(p==target)dispatch<target,3,2>(mode,path);
    else if(p==67)dispatch<67,2,2>(mode,path);
    else if(p==79)dispatch<79,3,2>(mode,path);
    else if(p==103)dispatch<103,5,3>(mode,path);
    else if(p==367)dispatch<367,6,2>(mode,path);
    else if(p==607)dispatch<607,3,2>(mode,path);
    else return 2;
}
