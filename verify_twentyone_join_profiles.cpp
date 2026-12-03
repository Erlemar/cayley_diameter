// Exact signed counts of increasing circular run profiles by inversion on subsets of joins.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Integer = __int128_t;
using Profile = std::vector<int>;
struct Counts {
    Integer total=0, signed_sum=0;
    Counts& operator+=(const Counts& other) {
        total+=other.total; signed_sum+=other.signed_sum; return *this;
    }
    Counts& operator-=(const Counts& other) {
        total-=other.total; signed_sum-=other.signed_sum; return *this;
    }
    bool operator==(const Counts& other) const { return total==other.total && signed_sum==other.signed_sum; }
};

std::string decimal(Integer value) {
    if (!value) return "0";
    if (value<0) return "-"+decimal(-value);
    std::string text;
    for (; value; value/=10) text.push_back(char('0'+value%10));
    std::reverse(text.begin(), text.end());
    return text;
}

Profile lengths(unsigned cuts,int n) {
    if (!cuts) return {n};
    int first=__builtin_ctz(cuts), previous=first;
    Profile widths;
    for (cuts&=cuts-1; cuts; cuts&=cuts-1) {
        int next=__builtin_ctz(cuts);
        widths.push_back(next-previous);
        previous=next;
    }
    widths.push_back(first+n-previous);
    std::sort(widths.rbegin(),widths.rend());
    return widths;
}

std::map<Profile,Counts> census(int n) {
    unsigned full=(1u<<n)-1;
    std::vector<Integer> factorial(n+1,1);
    for (int k=2;k<=n;++k) factorial[k]=k*factorial[k-1];
    std::vector<Counts> exact(full+1);
    for (unsigned joined=0;joined<=full;++joined) {
        unsigned cuts=full^joined;
        if (!cuts) { exact[joined]={n,n}; continue; }
        int k=__builtin_popcount(cuts), first=__builtin_ctz(cuts), last=first, odds=0;
        for (cuts&=cuts-1; cuts; cuts&=cuts-1) {
            int next=__builtin_ctz(cuts);
            odds+=(next-last)%2;
            last=next;
        }
        odds+=(first+n-last)%2;
        Integer total=n*factorial[k-1];
        exact[joined]={total,odds==1?total:0};
    }
    // Before inversion, an entry counts boards with at least these joins.
    for (unsigned step=1;step<=full;step<<=1)
        for (unsigned base=0;base<full;base+=2*step)
            for (unsigned j=0;j<step;++j) exact[base+j]-=exact[base+step+j];
    std::map<Profile,Counts> result;
    Counts all;
    for (unsigned joined=0;joined<=full;++joined) {
        auto c=exact[joined];
        if (c.total<0 || c.total<c.signed_sum || c.total<-c.signed_sum || (c.total+c.signed_sum)%2)
            throw std::runtime_error("Invalid signed count");
        if (c.total) result[lengths(full^joined,n)]+=c;
        all+=c;
    }
    if (!(all==Counts{factorial[n],0})) throw std::runtime_error("Census total");
    return result;
}

bool fits(Profile& bins,const Profile& pieces,std::size_t next=0) {
    if (next==pieces.size()) return true;
    for (int& width:bins) {
        if (width<pieces[next]) continue;
        width-=pieces[next];
        bool found=fits(bins,pieces,next+1);
        width+=pieces[next];
        if (found) return true;
    }
    return false;
}

void control(int n) {
    Profile p(n);
    std::iota(p.begin(),p.end(),0);
    std::map<Profile,Counts> literal;
    do {
        unsigned used=0,cuts=0;
        int parity=0;
        for (int i=0;i<n;++i) {
            if ((p[i]+1)%n!=p[(i+1)%n]) cuts|=1u<<i;
            parity^=__builtin_popcount(used>>(p[i]+1))%2;
            used|=1u<<p[i];
        }
        literal[lengths(cuts,n)]+={1,parity?-1:1};
    } while (std::next_permutation(p.begin(),p.end()));
    if (literal!=census(n)) throw std::runtime_error("Literal run-profile control failed");
}
}

int main(int argc,char** argv) {
    if (argc>2 || (argc==2 && std::string(argv[1])!="--profiles")) return 2;
    control(7);control(9);
    auto rows=census(21);
    std::cout<<"Literal controls 7! and 9!, signed 21-site profiles "<<rows.size()<<'\n';
    std::vector<Profile> families={{4},{5},{6},{7},{4,4},{5,3},{5,4},{6,3},{4,3,3},{5,3,3},{4,4,3},{3,3,3}};
    for (const Profile& pieces:families) {
        Counts sum;
        for (const auto& [profile,c]:rows) {
            Profile bins=profile;
            if (fits(bins,pieces)) sum+=c;
        }
        for (int w:pieces) std::cout<<w;
        std::cout<<" even "<<decimal((sum.total+sum.signed_sum)/2)
                 <<" odd "<<decimal((sum.total-sum.signed_sum)/2)<<'\n';
    }
    if (argc==2) for (const auto& [profile,c]:rows) {
        std::cout<<"Profile";
        for (int w:profile) std::cout<<' '<<w;
        std::cout<<" even "<<decimal((c.total+c.signed_sum)/2)
                 <<" odd "<<decimal((c.total-c.signed_sum)/2)<<'\n';
    }
}
