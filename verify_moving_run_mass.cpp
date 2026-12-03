// Check the double-opening graph, its path components and the moving interval bound.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

namespace {
constexpr int capacity=80;
using Row=std::array<int,capacity>;
void require(bool ok) {if (!ok) throw std::runtime_error("moving interval check failed");}
struct Run {int first=0,width=0,step=0,degree=0,parent=0;};

void check(const Row& p,int n,std::mt19937* split,bool inspect) {
    Row inv{},source{},destination{};std::array<Run,capacity> runs{};
    int q=0,m=0,units=0,mass=0,nruns=0;
    for (int i=0;i<n;++i) {
        inv[p[i]]=i;q+=std::abs(p[i]-i);m+=p[i]!=i;
        for (int j=0;j<i;++j) q-=p[j]>p[i];
    }
    for (int i=0,end;i<n;i=end) {
        end=i+1;
        while (end<n && p[end]==p[end-1]+1 && (!split || (*split)()%4!=0)) ++end;
        int w=end-i,d=p[i]-i;
        if (d) {
            mass+=w>1?w:0;units+=w==1;
            runs[nruns]={d>0?i:p[i],w,std::abs(d),0,nruns};
            for (int j=i;j<end;++j) {source[j]=nruns;destination[p[j]]=nruns;}
            ++nruns;
        }
    }
    require(q>=mass);
    if (!inspect) return;
    auto root=[&](int v){while (runs[v].parent!=v) v=runs[v].parent;return v;};
    int valleys=0,crossings=0;
    for (int i=0;i<n;++i) {
        if (p[i]>i && inv[i]>i) {
            ++valleys;int a=source[i],b=destination[i];
            ++runs[a].degree;++runs[b].degree;runs[root(a)].parent=root(b);
        }
        for (int j=i+1;j<n;++j) {
            crossings+=int(j<p[i] && p[i]<p[j])+int(j<inv[i] && inv[i]<inv[j]);
        }
    }
    require(q==m-valleys+crossings && mass==m-units);
    Row twice_edges{},internal{},supplement{},singleton{};
    for (int v=0;v<nruns;++v) {
        auto a=runs[v];int r=root(v);
        twice_edges[r]+=a.degree;internal[r]+=a.degree*(a.degree-1)/2;
        if (a.degree==1) {
            singleton[r]+=a.width==1;
            supplement[r]+=a.width>=2 && a.step>=2;
        }
    }
    int unpaid=0,assigned=0;
    for (int r=0;r<nruns;++r) if (twice_edges[r]) {
        require(twice_edges[r]%2==0);
        int edges=twice_edges[r]/2;assigned+=internal[r];
        if (internal[r]<edges) {
            require(internal[r]==edges-1 && (singleton[r] || supplement[r]));
            if (supplement[r]) ++assigned;else ++unpaid;
        }
    }
    require(unpaid<=units && assigned<=crossings && valleys<=assigned+unpaid);
}
}
int main() {
    std::mt19937 rng(780031);
    std::uint64_t count=0,graphs=0;
    for (int n=2;n<=11;++n) {
        Row p{};std::iota(p.begin(),p.begin()+n,0);
        do {
            bool inspect=n<=9;
            check(p,n,nullptr,inspect);++count;graphs+=inspect;
        } while (std::next_permutation(p.begin(),p.begin()+n));
    }
    for (int i=0;i<20000;++i) {
        int k=2+int(rng()%12);Row w{},s{},t{},r{},p{};
        for (int j=0;j<k;++j) {w[j]=1+int(rng()%5);r[j]=j;}
        std::shuffle(r.begin(),r.begin()+k,rng);
        int n=0;
        for (int j=0;j<k;++j) {s[j]=n;n+=w[j];}
        int z=0;
        for (int j=0;j<k;++j) {t[r[j]]=z;z+=w[r[j]];}
        for (int j=0;j<k;++j) for (int h=0;h<w[j];++h) p[s[j]+h]=t[j]+h;
        check(p,n,&rng,true);
    }
    std::cout<<"Complete linear permutations "<<count<<" component checks "<<graphs
             <<" additional split layouts 20000\n";
}
