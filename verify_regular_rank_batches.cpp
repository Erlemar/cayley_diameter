// Read the finite charts produced by verify_regular_rank.py on standard input.
// The final fifty-site chart has its separate literal word in that verifier.
#include "stable_residue_bounds.hpp"
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>

namespace {
using List = std::vector<int>;
constexpr int infinity = 1000000;

struct SeenSites {
    List tree;
    explicit SeenSites(int n) : tree(n+1) {}
    int before(int site) const {
        int count = 0;
        for (;site;site-=site&-site) count+=tree[site];
        return count;
    }
    void add(int site) {
        for (++site;site<int(tree.size());site+=site&-site) ++tree[site];
    }
};

struct Batch {
    List ranks, gaps;
    int width, excess;
};

struct Prices {
    wrapped4_stable::ResidueBounds small{"stable_residue_bounds.txt"};
    std::map<std::pair<int,int>,Batch> batches;

    Prices() {
        std::ifstream input("regular_rank_batches.txt");
        std::string line;
        while (std::getline(input,line)) {
            auto first=line.find('|'), last=line.rfind('|');
            if (first==std::string::npos || first==last) throw std::logic_error("Invalid batch row");
            std::istringstream head(line.substr(0,first)), ranks(line.substr(first+1,last-first-1)),
                               letters(line.substr(last+1));
            int spacing,step,phase,count;
            if (!(head>>spacing>>step>>phase>>count) || count<=0 || count>18 || count%3)
                throw std::logic_error("Invalid batch dimensions");
            List order;
            int value, inversions=0;
            while (ranks>>value) {
                for (int old:order) inversions+=old>value;
                order.push_back(value);
            }
            Batch batch{{},{},int(order.size()),-inversions};
            int previous=-1, next_blank=count;
            for (int i=0;i<batch.width;++i) {
                if (order[i]>=count) {
                    if (order[i]!=next_blank++) throw std::logic_error("Unordered blanks");
                } else {
                    batch.ranks.push_back(order[i]);
                    batch.gaps.push_back(i-previous-1);
                    previous=i;
                }
            }
            if (batch.gaps.empty() || batch.gaps.front() || previous!=batch.width-1 ||
                    int(batch.ranks.size())!=count) throw std::logic_error("Incorrect terminal interval");
            int move;
            while (letters>>move) {
                int i=std::abs(move)-1;
                if (i<0 || i+4>batch.width) throw std::logic_error("Nonlinear letter");
                std::rotate(order.begin()+i,order.begin()+i+(move>0?1:3),order.begin()+i+4);
                batch.excess+=3;
            }
            for (int i=0;i<batch.width;++i)
                if (order[i]!=i) throw std::logic_error("Wrong signed word");
            if (!batches.emplace(std::make_pair(spacing,step),batch).second)
                throw std::logic_error("Duplicate periodic batch");
        }
        if (batches.size()!=22) throw std::logic_error("Missing periodic batches");
    }

    bool fits(const Batch& batch,const std::array<int,18>& positions,int k) const {
        int previous=0;
        for (int i=0;i<k;++i) {
            int x=positions[batch.ranks[i]];
            if (i) {
                int spare=x-previous-1-batch.gaps[i];
                if (spare<0 || spare%3) return false;
            }
            previous=x;
        }
        return true;
    }

    int gather(const List& places,int n,const Batch* batch) const {
        int total=places.size(), batch_size=batch?batch->ranks.size():0;
        List depth(total), best(total+1,infinity);
        SeenSites prior(n), placed(n);
        for (int j=0;j<total;++j) {
            depth[j]=places[j]-prior.before(places[j]);
            prior.add(places[j]);
        }
        best[0]=0;
        for (int j=0;j<total;++j) {
            std::array<int,18> positions{};
            int code=0;
            bool consecutive=true;
            for (int k=1;k<=std::max(7,batch_size) && j+k<=total;++k) {
                int source=places[j+k-1];
                positions[k-1]=source-placed.before(source);
                if (k>1 && positions[k-1]!=positions[k-2]+1) consecutive=false;
                int e=infinity;
                if (k<=7) {
                    code=3*code+depth[j+k-1]%3;
                    e=small.values[k][code];
                }
                if (k%3==0 && consecutive) e=0;
                if (k==batch_size && fits(*batch,positions,k)) e=std::min(e,batch->excess);
                best[j+k]=std::min(best[j+k],best[j]+e);
            }
            placed.add(places[j]);
        }
        return best.back();
    }
};

bool certify(const Prices& prices,int h,int m,int k,int b,bool extended) {
    int n=h*m, adjacent=b*(n-b)-k*(m-k), cap=(n*n/4+4)/3;
    int budget=3*(cap-((cap-adjacent)&1)+2)-1-adjacent;
    auto it=prices.batches.find({h,k});
    const Batch* batch=it==prices.batches.end()?nullptr:&it->second;
    for (int seam=0;seam<(extended?h:1);++seam) {
        List relative(n), inverse(n), fixed;
        for (int j=0;j<n;++j) {
            int v=(j+seam)%h?j:(j+h*k)%n;
            relative[j]=v;
            inverse[v]=j;
            if (v==j) fixed.push_back(j);
        }
        auto fits=[&](const std::string& selected) {
            List front, back;
            for (int i=0;i<n;++i) {
                if (selected[inverse[i]]) front.push_back(inverse[i]);
                if (!selected[i]) back.push_back(relative[i]);
            }
            if (int(front.size())!=b || int(back.size())!=n-b) throw std::logic_error("Wrong quota");
            int e=prices.gather(back,n,nullptr);
            return e<=budget && e+prices.gather(front,n,batch)<=budget;
        };
        for (int phase=0;phase<(extended && h==5?6:1);++phase) {
            for (int start=1;start<=(extended?h-3:1);++start) {
                std::string base(n,0);
                int total=0;
                for (int j=0;j<n;++j) {
                    int cell=(j+seam)%h,bin=(j+seam)/h;
                    bool triple=(h==6 || (bin+phase)%6<5) && start<=cell && cell<start+3;
                    base[j]=cell?!triple:relative[j]>j;
                    total+=base[j];
                }
                for (int side=0;side<(extended?4:2);++side) {
                    auto selected=base;
                    int diff=b-total;
                    for (int s=0;s<n && diff;++s) {
                        int j=side&1?n-1-s:s;
                        if (side>=2) j=(j+n/2)%n;
                        if (relative[j]!=j || bool(selected[j])==(diff>0)) continue;
                        selected[j]=diff>0;
                        diff+=diff>0?-1:1;
                    }
                    if (diff) throw std::logic_error("Infeasible selection");
                    if (fits(selected)) return true;
                }
            }
        }
        for (int stride:{1,2,3,4,6,8,12}) for (int start=0;start<(extended?stride:1);++start) {
            std::string selected(n,0);
            for (int j=0;j<n;++j) selected[j]=relative[j]>j;
            int left=b-(m-k);
            for (int v=0;v<stride && left;++v) {
                for (int i=(start+v)%stride;i<int(fixed.size()) && left;i+=stride) {
                    selected[fixed[i]]=1;
                    --left;
                }
            }
            if (fits(selected)) return true;
        }
    }
    return false;
}
}

int main() {
    Prices prices;
    int h,m,k,b,total=0,refined=0,separate=0;
    while (std::cin>>h>>m>>k>>b) {
        ++total;
        if (certify(prices,h,m,k,b,false)) continue;
        ++refined;
        if (certify(prices,h,m,k,b,true)) continue;
        if (h!=5 || m!=10 || k!=1 || b!=25) throw std::logic_error("Uncovered chart");
        ++separate;
    }
    if (!std::cin.eof() || total!=30354 || refined!=75 || separate!=1)
        throw std::logic_error("Incomplete chart enumeration");
    std::cout<<"Verified "<<total<<" regular-rank charts, including "<<refined
             <<" expanded searches and "<<separate<<" separately replayed word.\n";
}
