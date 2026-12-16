// One-row Voronoi transform for safe primes p=2q+1, with q odd prime.
// Reuse the already checked modular arithmetic and batched reconstruction.
#define main fourth_prime_entry_point
#include "fourth_prime_rader_io.cpp"
#undef main

template<U P,U Z> U advance6(U x){
    if constexpr(Z==6){
        U t=multiply<P>(multiply<P>(x,x),x);
        return multiply<P>(t,t);
    }else return step<P,Z>(x);
}
template<U P> U square_rep(U x){
    return power(x,(P-1)/2,P)==1 ? x : P-x;
}

template<U P,U Z> void safe_inputs(const fs::path& dir){
    constexpr U q=(P-1)/2,n=q-1;
    const U root=square_rep<P>(2);
    U x=root;
    fs::create_directories(dir);
    std::ofstream signs(dir/"a.bin",std::ios::binary), kernel(dir/"v.bin",std::ios::binary);
    std::vector<std::int8_t> a(block);
    std::vector<std::int32_t> v(block);
    for(U off=0;off<n;){
        const U count=off ? std::min<U>(block,n-off) : 1;
        for(U i=0;i<count;i++){
            v[i]=std::int32_t(x>P/2 ? S(x)-S(P) : S(x));
            a[count-1-i]=sign(x);
            x=advance6<P,Z>(x);
        }
        signs.seekp(off ? n+1-off-count : 0);
        write_block(signs,a.data(),count);
        write_block(kernel,v.data(),count);
        off+=count;
    }
    if(x!=root)throw std::runtime_error("unclosed Rader orbit");
}

template<U P,U Z> void safe_scan(const fs::path& dir){
    constexpr U q=(P-1)/2,n=q-1;
    const U fermat=(power(2,P-1,P*P)-1)/P, root=square_rep<P>(2);
    U power_two=root, count=0, skipped=0,zeros=0;
    std::array<U,4> y{1,2,3,5},character{},variable{},sums{},inv_y{};
    for(unsigned i=0;i<4;i++){
        character[i]=power(y[i],q,P);
        inv_y[i]=power(y[i],P-2,P);
        variable[i]=multiply<P>(character[i],inv_y[i]);
    }
    BernoulliSum<P> bern;
    auto visit=[&](U a,U b){
        const U k=1+((a&1)?a:a+q);
        if(k==P-1){
            if(b!=fermat)throw std::runtime_error("wrong omitted value");
            skipped++;return;
        }
        count++;zeros+=b==0;
        if(P<2000 || b<10 || k==2 || k==4 || k==6 || k==12 || k==84 ||
           k==P-3 || k==P-5 || k==q+1)std::cout<<"sample "<<k<<" "<<b<<"\n";
        std::array<U,4> recip{};
        for(unsigned i=0;i<4;i++){
            const U w=multiply<P>(character[i],variable[i]);
            sums[i]=(sums[i]+multiply<P>(b,w))%P;
            recip[i]=multiply<P>(w,inv_y[i]);
        }
        bern.push(k,multiply<P>(root,power_two),b,recip);
    };
    S dc=1;
    std::vector<std::int8_t> signs(block);
    std::vector<S> coeff(block);
    std::ifstream af(dir/"a.bin",std::ios::binary), cf(dir/"con.bin",std::ios::binary);
    U a=1;
    for(U pos=0;pos<n;){
        U size=std::min<U>(block,n-pos);
        af.read(reinterpret_cast<char*>(signs.data()),size);
        cf.read(reinterpret_cast<char*>(coeff.data()),8*size);
        if(!af || !cf)throw std::runtime_error("incomplete inputs");
        for(U i=0;i<size;i++){
            dc+=signs[i];
            S c=coeff[i], bound=S(n*(P/2));
            if(c>bound || c<-bound)throw std::runtime_error("coefficient out of bounds");
            visit(a,(S(P)+1+c%S(P))%S(P));
            a=a*Z%q;
            for(unsigned j=1;j<4;j++)variable[j]=advance6<P,Z>(variable[j]);
            power_two=advance6<P,Z>(power_two);
        }
        pos+=size;
    }
    if(a!=1 || power_two!=root)throw std::runtime_error("incomplete output orbit");
    variable.fill(1);power_two=1;
    visit(0,(dc%S(P)+S(P))%S(P));
    std::cout<<"dc 0 "<<dc<<"\n";
    if(count!=(P-3)/2 || skipped!=1)throw std::runtime_error("incomplete weights");
    for(unsigned i=0;i<4;i++){
        U expected=((sign(y[i])==1?q:P-q)+P-multiply<P>(fermat,y[i]))%P;
        if(sums[i]!=expected)throw std::runtime_error("inverse checksum failed");
        std::cout<<"checksum "<<y[i]<<" "<<sums[i]<<"\n";
    }
    std::cout<<"result "<<P<<" "<<count<<" "<<fermat<<" "<<zeros<<"\n";
    bern.flush();
    if(bern.count!=count || bern.zeros!=zeros || bern.total!=P-3)
        throw std::runtime_error("full Bernoulli checksum failed");
    std::cout<<"bern "<<bern.count<<" "<<bern.zeros<<" "<<bern.total<<" "<<P-4<<"\n";
    for(unsigned i=0;i<4;i++){
        U harmonic=0;
        for(U j=1;j<y[i];j++)harmonic=(harmonic+power(j,P-3,P))%P;
        U full=(bern.totals[i]+1+P-inv_y[i])%P;
        U expected=(2*P-multiply<P>(2*y[i],harmonic)-2*inv_y[i]%P)%P;
        if(full!=expected)throw std::runtime_error("harmonic checksum failed");
        std::cout<<"harmonic "<<y[i]<<" "<<full<<"\n";
    }
}
template<U P,U Z> void cyclic_check(const fs::path& path){
    constexpr U q=(P-1)/2,n=q-1;
    const std::array<U,3> base{Z,Z*Z%q,power(Z,q-2,q)};
    std::array<U,3> powers{1,1,1},as{},vs{},cs{};
    std::ifstream fa(path/"a.bin",std::ios::binary),fv(path/"v.bin",std::ios::binary),
                  fc(path/"con.bin",std::ios::binary);
    std::vector<std::int8_t> a(block);
    std::vector<std::int32_t> v(block);
    std::vector<S> c(block);
    for(U off=0;off<n;){
        U count=std::min<U>(n-off,block);
        fa.read(reinterpret_cast<char*>(a.data()),count);
        fv.read(reinterpret_cast<char*>(v.data()),4*count);
        fc.read(reinterpret_cast<char*>(c.data()),8*count);
        if(!fa || !fv || !fc)throw std::runtime_error("short polynomial");
        for(U i=0;i<count;i++){
            U rv=(S(v[i])+S(q))%S(q);
            U rc=(c[i]%S(q)+S(q))%S(q);
            for(unsigned j=0;j<3;j++){
                const U w=powers[j];
                as[j]=(as[j]+(a[i]==1?w:q-w))%q;
                vs[j]=(vs[j]+multiply<q>(rv,w))%q;
                cs[j]=(cs[j]+multiply<q>(rc,w))%q;
                powers[j]=multiply<q>(w,base[j]);
            }
        }
        off+=count;
    }
    for(unsigned j=0;j<3;j++){
        if(powers[j]!=1 || multiply<q>(as[j],vs[j])!=cs[j])
            throw std::runtime_error("polynomial evaluation failed");
        std::cout<<base[j]<<" "<<as[j]<<" "<<vs[j]<<" "<<cs[j]<<"\n";
    }
}
template<U P,U Z> void export_spectrum(const fs::path& path){
    constexpr U q=(P-1)/2,n=q-1,width=4096;
    const U root=square_rep<P>(2);
    const auto file=path/"bernoulli-rader.u32";
    auto part=file;part+=".part";
    std::ifstream fc(path/"con.bin",std::ios::binary),fa(path/"a.bin",std::ios::binary);
    std::ofstream fo(part,std::ios::binary);
    std::array<S,width> c{};
    std::array<std::int8_t,width> signs{};
    std::array<U,width> den{},num{},k{};
    std::array<U,width+1> prefix{};
    std::array<std::uint32_t,width> out{};
    U a=1,x=root,kept=0,skips=0,zeros=0;S dc=1;
    for(U off=0;off<n;){
        U count=std::min<U>(n-off,width);
        fc.read(reinterpret_cast<char*>(c.data()),8*count);
        fa.read(reinterpret_cast<char*>(signs.data()),count);
        if(!fc || !fa)throw std::runtime_error("short spectrum source");
        prefix[0]=1;
        for(U i=0;i<count;i++){
            dc+=signs[i];
            k[i]=1+((a&1)?a:a+q);
            den[i]=(P+multiply<P>(root,x)-1)%P;
            if(k[i]==P-1){
                if(den[i] || off+i!=n/2)throw std::runtime_error("unexpected pole");
                den[i]=1;skips++;
            }
            num[i]=multiply<P>(k[i],(1+S(P)+c[i]%S(P))%S(P));
            prefix[i+1]=multiply<P>(prefix[i],den[i]);
            a=multiply<q>(a,Z);x=advance6<P,Z>(x);
        }
        U inv=power(prefix[count],P-2,P);
        for(U i=count;i-->0;){
            U b=multiply<P>(num[i],multiply<P>(prefix[i],inv));
            inv=multiply<P>(inv,den[i]);
            out[i]=k[i]==P-1?P:b;
            if(k[i]!=P-1){kept++;zeros+=b==0;}
        }
        if(inv!=1)throw std::runtime_error("bad reconstruction block");
        write_block(fo,out.data(),count);
        off+=count;
    }
    const U middle=multiply<P>(multiply<P>(q+1,(dc%S(P)+S(P))%S(P)),
                               power((root+P-1)%P,P-2,P));
    const std::uint32_t last=middle;
    write_block(fo,&last,1);
    fo.close();
    kept++;zeros+=middle==0;
    if(kept!=q-1 || skips!=1 || a!=1 || x!=root || fs::file_size(part)!=4*q)
        throw std::runtime_error("invalid full spectrum");
    if(fs::exists(file))fs::remove(file);
    fs::rename(part,file);
    std::cout<<kept<<" "<<zeros<<" "<<middle<<"\n";
}
template<U P,U Z> void safe_dispatch(const std::string& mode,const fs::path& path){
    if(mode=="inputs")safe_inputs<P,Z>(path);
    else if(mode=="bern")safe_scan<P,Z>(path);
    else if(mode=="cyclic")cyclic_check<P,Z>(path);
    else if(mode=="export")export_spectrum<P,Z>(path);
    else throw std::runtime_error("use inputs, bern, export or cyclic");
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    auto p=std::stoull(argv[3]);
    const std::string mode=argv[1];const fs::path path=argv[2];
    if(p==2147483783)safe_dispatch<2147483783,6>(mode,path);
    else if(p==47)safe_dispatch<47,5>(mode,path);
    else if(p==167)safe_dispatch<167,2>(mode,path);
    else if(p==563)safe_dispatch<563,3>(mode,path);
    else if(p==587)safe_dispatch<587,2>(mode,path);
    else return 2;
}
