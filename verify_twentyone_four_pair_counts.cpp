// Exact odd completions of two prescribed straight intervals, by their cyclic source bonds.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using Count=std::int64_t;
using Mask=unsigned;
struct Strip { int start, length; };
struct Result { Count two=0, sparse=0, possible=0; };

int size_of(Mask m){return __builtin_popcount(m);}
Mask bit(int i){return Mask{1}<<i;}
int orientation(const std::vector<int>& p){
    Mask seen=0; int odd=0;
    for(int x:p){odd^=size_of(seen>>(x+1))&1;seen|=bit(x);}
    return odd?-1:1;
}

struct CountStrips {
    int n,w;
    Mask full,required=0;
    std::vector<int> fixed,other;
    std::array<Count,22> fact{};
    // Entries only use factorials through the number of unprescribed sites.
    CountStrips(int n_,int width,int d,int second,int e):n(n_),w(width),full(bit(n)-1),fixed(n,-1){
        Mask images=0;
        for(auto [s,shift]:{std::pair{0,d},std::pair{second,e}}){
            for(int j=0;j<w;++j){
                int i=(s+j)%n,x=(i+shift)%n;
                if(fixed[i]>=0||(images&bit(x)))throw std::invalid_argument("The two intervals overlap");
                fixed[i]=x;images|=bit(x);
                if(j+1<w)required|=bit(i);
            }
        }
        for(int i=0;i<n;++i)if(!(required&bit(i)))other.push_back(i);
        fact[0]=1;for(int k=1;k<=n-2*w;++k)fact[k]=k*fact[k-1];
    }
    std::vector<Strip> strips(Mask bonds) const {
        std::vector<Strip> out;
        for(int s=0;s<n;++s)if(!(bonds&bit((s+n-1)%n))){
            int k=1;while(bonds&bit((s+k-1)%n))++k;
            out.push_back({s,k});
        }
        return out;
    }
    Count arrangements(const std::vector<Strip>& parts,int first_hole) const {
        // Source strips are labeled, even when several have the same length.
        if(first_hole<0)return fact[parts.size()];
        std::uint64_t key=0;
        for(const auto& p:parts)key+=std::uint64_t{1}<<(4*(p.length-1));
        static std::map<std::pair<std::uint64_t,int>,Count> stored;
        auto index=std::make_pair(key,first_hole);
        if(auto it=stored.find(index);it!=stored.end())return it->second;
        std::array<std::array<Count,22>,22> ways{};ways[0][0]=1;
        int used=0;
        for(auto s:parts){
            for(int v=first_hole-s.length;v>=0;--v)
                for(int k=used;k>=0;--k)ways[v+s.length][k+1]+=ways[v][k];
            ++used;
        }
        Count total=0;
        for(int k=0;k<=used;++k)total+=ways[first_hole][k]*fact[k]*fact[used-k];
        stored.emplace(index,total);
        return total;
    }
    Count prescribed(Mask bonds) const {
        if(bonds==full){
            int d=fixed[0];std::vector<int> p(n);
            for(int i=0;i<n;++i){
                p[i]=(i+d)%n;if(fixed[i]>=0 && fixed[i]!=p[i])return 0;
            }
            return orientation(p)<0;
        }
        std::vector<int> p(n,-1);std::vector<Strip> free,holes;Mask used=0;int odd=0;
        for(auto part:strips(bonds)){
            int shift=-1;
            for(int j=0;j<part.length;++j){
                int i=(part.start+j)%n;
                if(fixed[i]<0)continue;
                int d=(fixed[i]-i+n)%n;
                if(shift>=0 && d!=shift)return 0;
                shift=d;
            }
            if(shift<0){free.push_back(part);odd+=part.length%2;continue;}
            for(int j=0;j<part.length;++j){
                int i=(part.start+j)%n,x=(i+shift)%n;
                if(used&bit(x))return 0;
                p[i]=x;used|=bit(x);
            }
        }
        for(int x=0;x<n;++x)if(!(used&bit(x)) && (used&bit((x+n-1)%n))){
            int k=1;while(!(used&bit((x+k)%n)))++k;
            holes.push_back({x,k});
        }
        if(free.empty())return orientation(p)<0;
        if(holes.empty() || holes.size()>2)throw std::logic_error("Unexpected unanchored target arcs");
        Count total=arrangements(free,holes.size()==2?holes[0].length:-1);
        if(!total)return 0;
        if(odd>int(holes.size()))return total/2;
        // A pair of odd strips within one hole cancels its signed order sum.
        Count delta=0;Mask subsets=holes.size()==1?1:bit(int(free.size()));
        for(Mask sub=0;sub<subsets;++sub){
            int lengths[2]{},counts[2]{},odds[2]{};
            for(int j=0;j<int(free.size());++j){
                int k=(sub>>j)&1;lengths[k]+=free[j].length;++counts[k];odds[k]+=free[j].length%2;
            }
            if(lengths[0]!=holes[0].length || odds[0]>1 || odds[1]>1)continue;
            int at[]={holes[0].start,holes.size()==2?holes[1].start:0};
            for(int j=0;j<int(free.size());++j){
                int k=(sub>>j)&1;auto part=free[j];
                for(int t=0;t<part.length;++t)p[(part.start+t)%n]=(at[k]+t)%n;
                at[k]=(at[k]+part.length)%n;
            }
            delta+=orientation(p)*fact[counts[0]]*fact[counts[1]];
        }
        if((total-delta)%2 || std::abs(delta)>total)throw std::logic_error("Inconsistent sign sum");
        return (total-delta)/2;
    }
    Mask complete(Mask sub) const {
        Mask m=required;
        while(sub){int j=__builtin_ctz(sub);sub&=sub-1;m|=bit(other[j]);}
        return m;
    }
    std::vector<Count> exact() const {
        Mask limit=bit(int(other.size()));std::vector<Count> v(limit);
        for(Mask m=0;m<limit;++m)v[m]=prescribed(complete(m));
        for(Mask b=1;b<limit;b*=2)
            for(Mask base=0;base<limit;base+=2*b)
                for(Mask j=base;j<base+b;++j)v[j]-=v[j+b];
        if(*std::min_element(v.begin(),v.end())<0 ||
           std::accumulate(v.begin(),v.end(),Count{})!=(n-2*w>=2?fact[n-2*w]/2:prescribed(required)))
            throw std::logic_error("Incorrect total of signed completions");
        return v;
    }
    void literal() const {
        auto v=exact();std::vector<int> src,dst,p=fixed;Mask taken=0;
        for(int x:fixed)if(x>=0)taken|=bit(x);
        for(int i=0;i<n;++i){if(fixed[i]<0)src.push_back(i);if(!(taken&bit(i)))dst.push_back(i);}
        do{
            for(int j=0;j<int(src.size());++j)p[src[j]]=dst[j];
            if(orientation(p)>0)continue;
            Mask m=0;
            for(int j=0;j<int(other.size());++j){
                int i=other[j];if(p[(i+1)%n]==(p[i]+1)%n)m|=bit(j);
            }
            --v[m];
        }while(std::next_permutation(dst.begin(),dst.end()));
        if(std::any_of(v.begin(),v.end(),[](Count x){return x!=0;}))throw std::logic_error("Labeled count mismatch");
    }
    Result sieve() const {
        auto v=exact();Result out;
        for(Mask m=0;m<v.size();++m)if(v[m]){
            Mask bonds=complete(m);out.two+=v[m];
            if(bonds==full)continue;
            int fours=0;bool sparse=true;
            for(auto part:strips(bonds)){
                fours+=part.length==4;
                if(part.length==3 || part.length>4)sparse=false;
            }
            if(sparse&&fours==2){
                out.sparse+=v[m];
                if(n-size_of(bonds)>=12)out.possible+=v[m];
            }
        }
        return out;
    }
};
}

int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--control"){
        int checked=0;
        for(int n:{9,11,13,15})for(int r=4;r<=n-4;++r)for(int y=4;y<=n-4;++y){
            int d=(r+2*y)%n,e=(d+y-r+n)%n;
            CountStrips(n,4,d,r,e).literal();++checked;
        }
        std::cout<<"Labeled placement controls "<<checked<<'\n';return 0;
    }
    if(argc!=1)return 2;
    int d,s,e;
    while(std::cin>>d>>s>>e){
        auto z=CountStrips(21,4,d,s,e).sieve();
        std::cout<<d<<' '<<s<<' '<<e<<' '<<z.two<<' '<<z.sparse<<' '<<z.possible<<std::endl;
    }
    return std::cin.eof()?0:2;
}
