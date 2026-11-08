// Exact bounded search for the reduced necessary system; not an FLT proof.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
U power(U a,U n,U m){U r=1;while(n){if(n&1)r=r*a%m;a=a*a%m;n>>=1;}return r;}
U eval(const std::vector<U>& c,U v,U p){U r=0;for(auto i=c.rbegin();i!=c.rend();++i)r=(r*v+*i)%p;return r;}
U entropy(U v,U p){U m=p*p;U a=power(v,p,m),b=power(m+1-v,p,m);return ((2*m+1-a-b)%m)/p;}

int main(int argc,char**argv){
    unsigned bound=argc>1?std::stoul(argv[1]):20000;
    if(bound<7||bound>50000)throw std::runtime_error("bound must be 7..50000 for checked uint64 range");
    const char* path=argc>2?argv[2]:"research/polylog_orbit_search.json";
    std::vector<bool> composite(bound+1,false);
    for(unsigned i=2;i*i<=bound;++i)if(!composite[i])for(unsigned j=i*i;j<=bound;j+=i)composite[j]=true;
    std::ofstream out(path);if(!out)throw std::runtime_error("cannot open output");
    out<<"{\n\"scope\":\"Exhaustive bounded prime/parameter search, not a theorem for all primes\",\n\"prime_bound_inclusive\":"<<bound<<",\n\"Li2_orbits\":[\n";
    bool first=true;U primes=0,parameters=0,orbit_count=0,survivors=0;
    for(U p=7;p<=bound;++p)if(!composite[p]){
        ++primes;parameters+=p-2;
        std::vector<U> inv(p),c2(p),c4(p);inv[1]=1;
        for(U j=2;j<p;++j)inv[j]=p-(p/j)*inv[p%j]%p;
        for(U j=1;j<p;++j){c2[j]=inv[j]*inv[j]%p;c4[j]=c2[j]*c2[j]%p;}
        std::vector<bool> seen(p,false);
        for(U v=2;v<p;++v)if(!seen[v]){
            std::set<U> orbit={v,p+1-v,inv[v],inv[p+1-v],p+1-inv[v],p+1-inv[p+1-v]};
            for(U w:orbit)seen[w]=true;
            if(entropy(v,p)!=0||eval(c2,v,p)!=0)continue;
            // Verify all orbit members directly before recording a reduced candidate.
            bool okay=true;for(U w:orbit)if(entropy(w,p)||eval(c2,w,p))okay=false;
            if(!okay)throw std::runtime_error("identity-based reduction failed");
            ++orbit_count;bool pass=true;
            for(U w:orbit)if(eval(c4,w,p)!=0)pass=false;
            if(pass)++survivors;
            if(!first)out<<",\n";first=false;
            out<<"{\"p\":"<<p<<",\"orbit\":[";bool f=true;
            for(U w:orbit){if(!f)out<<",";out<<w;f=false;}
            out<<"],\"Li4_values\":[";f=true;
            for(U w:orbit){if(!f)out<<",";out<<eval(c4,w,p);f=false;}
            out<<"],\"passes_Li2_Li4\":"<<(pass?"true":"false")<<"}";
        }
        if(primes%500==0)std::cerr<<"Checked "<<primes<<" primes; latest "<<p<<"\n";
    }
    out<<"\n],\n\"prime_count\":"<<primes<<",\n\"parameter_count\":"<<parameters
       <<",\n\"Li2_orbit_count\":"<<orbit_count<<",\n\"Li2_Li4_orbit_count\":"<<survivors<<"\n}\n";
    std::cout<<"primes="<<primes<<" parameters="<<parameters<<" Li2_orbits="<<orbit_count<<" Li2_Li4_orbits="<<survivors<<"\n";
}
