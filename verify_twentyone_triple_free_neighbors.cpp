// Complete a pinned list and count both signs, excluding all cyclic straight triples.
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>

using Counts = std::array<std::uint64_t,2>;

struct Completions {
    int n;
    std::vector<int> prefix, free;
    std::vector<Counts> memo;
    explicit Completions(int size, const std::vector<int>& pins) : n(size), prefix(pins) {
        unsigned used=0;
        for(int x : pins) {
            if(x<0 || x>=n || (used & (1u<<x))) throw std::invalid_argument("invalid fixed site");
            used|=1u<<x;
        }
        for(int x=0;x<n;++x) if(!(used & (1u<<x))) free.push_back(x);
        memo.resize((std::size_t{1}<<free.size())*(free.size()+1)*2,
                    Counts{std::numeric_limits<std::uint64_t>::max(),0});
    }
    Counts tail(unsigned mask,int last,bool bond) {
        auto& slot=memo[(std::size_t(mask)*(free.size()+1)+last)*2+bond];
        if(slot[0]!=std::numeric_limits<std::uint64_t>::max()) return slot;
        int x=last==int(free.size())?prefix.back():free[last];
        if(!mask) {
            bool wrap=(x+1)%n==prefix.front();
            bool first=(prefix[0]+1)%n==prefix[1];
            return slot={std::uint64_t(!(wrap && (bond || first))),0};
        }
        Counts total{};
        for(unsigned rem=mask;rem;rem&=rem-1) {
            unsigned choice=rem&-rem;
            int i=__builtin_ctz(choice);
            bool next_bond=(x+1)%n==free[i];
            if(bond && next_bond)continue;
            Counts sub=tail(mask^choice,i,next_bond);
            if(__builtin_popcount(mask & (choice-1))%2) std::swap(sub[0],sub[1]);
            total[0]+=sub[0];total[1]+=sub[1];
        }
        return slot=total;
    }
    Counts count() {
        for(std::size_t i=2;i<prefix.size();++i)
            if(prefix[i]==(prefix[i-1]+1)%n && prefix[i-1]==(prefix[i-2]+1)%n)return {};
        auto result=tail((1u<<free.size())-1,free.size(),prefix.back()==(prefix[prefix.size()-2]+1)%n);
        std::vector<int> board=prefix;board.insert(board.end(),free.begin(),free.end());
        bool odd=false;
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)odd^=board[i]>board[j];
        if(odd)std::swap(result[0],result[1]);
        return result;
    }
};

int main() {
    int n,h;
    while(std::cin>>n>>h){
        if(n<5 || n>21 || h<3 || h>n)return 2;
        std::vector<int> p(h);
        for(int& x:p)if(!(std::cin>>x))return 2;
        auto ans=Completions(n,p).count();
        for(int x:p)std::cout<<x<<' ';
        std::cout<<"| "<<ans[0]<<' '<<ans[1]<<'\n';
    }
    return std::cin.eof()?0:2;
}
