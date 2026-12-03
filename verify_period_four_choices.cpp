// Verify each finite period-four selection, or replay its literal sorting word.
// Usage: verify_period_four_choices EXPANDED_CERTIFICATES < finite_charts
#include "stable_order_rules.hpp"
#include <array>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>

namespace {
using List=std::vector<int>;
using Pattern=std::array<int,4>;
using Int=std::int64_t;

int modulo(int x,int n) { return (x%n+n)%n; }
void require(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
int local_excess(List order,std::istream& letters) {
    int excess=0;
    for (std::size_t j=0;j<order.size();++j)
        for (std::size_t i=0;i<j;++i) excess-=order[i]>order[j];
    int g;
    while (letters>>g) {
        int site=std::abs(g)-1;
        require(site>=0 && site+4<=int(order.size()),"Local letter outside its interval");
        auto first=order.begin()+site;
        std::rotate(first,first+(g>0?1:3),first+4);
        excess+=3;
    }
    require(letters.eof(),"Invalid letter");
    for (int i=0;i<int(order.size());++i) require(order[i]==i,"Incorrect local endpoint");
    return excess;
}

struct Removed {
    List tree;
    explicit Removed(int n):tree(n+1) {}
    int before(int i) const {
        int count=0;
        for (;i;i-=i&-i) count+=tree[i];
        return count;
    }
    void add(int i) {
        for (++i;i<int(tree.size());i+=i&-i) ++tree[i];
    }
};
struct Batch {
    List ranks, gaps;
    int excess;
};

class Placements {
    wrapped4_stable::ResidueBounds residues{"stable_residue_bounds.txt"};
    wrapped4_stable::OrderRules rules{residues,"stable_order_rules.txt"};
    std::map<Pattern,std::array<Batch,2>> plans;
    std::map<std::string,int> padded;

    void read_plans() {
        std::ifstream words("period_four_batches.txt"),selections("period_four_plans.txt");
        require(words.good() && selections.good(),"Missing periodic words");
        std::vector<List> shapes;
        List costs;
        std::string line;
        while (std::getline(words,line)) {
            auto split=line.find('|');
            require(split!=std::string::npos,"Invalid batch record");
            std::istringstream ranks(line.substr(0,split)),letters(line.substr(split+1));
            int v;
            List shape;
            while (ranks>>v) shape.push_back(v);
            costs.push_back(local_excess(shape,letters));
            shapes.push_back(std::move(shape));
        }
        Pattern d;
        std::string mask;
        while (selections>>d[0]>>d[1]>>d[2]>>d[3]>>mask) {
            auto& pair=plans[d];
            for (auto& batch:pair) {
                int phase,k,id;
                require(bool(selections>>phase>>k>>id),"Incomplete batch pair");
                const auto& order=shapes.at(id);
                int previous=-1,next_blank=k;
                batch.excess=costs.at(id);
                for (int j=0;j<int(order.size());++j) {
                    if (order[j]>=k) {
                        require(order[j]==next_blank++,"Unordered blanks");
                    } else {
                        batch.ranks.push_back(order[j]);
                        batch.gaps.push_back(j-previous-1);
                        previous=j;
                    }
                }
                require(k>0 && k%3==0 && int(batch.ranks.size())==k &&
                        batch.gaps[0]==0 && previous==int(order.size())-1,"Wrong batch edges");
            }
        }
        require(plans.size()==365 && shapes.size()==22,"Incomplete plans");
    }

    void read_padded(const char* filename) {
        std::ifstream input(filename);
        require(input.good(),"Missing padding bank");
        std::map<std::string,std::map<int,int>> proofs;
        std::string line;
        while (std::getline(input,line)) {
            std::istringstream row(line);
            std::string symbols,key;
            int start;
            require(bool(row>>symbols>>start) && start>=0 &&
                    start+int(symbols.size())<=12,"Invalid padding");
            List order(12);
            std::iota(order.begin(),order.end(),0);
            for (int i=0;i<int(symbols.size());++i) {
                char c=symbols[i];
                int v=c>='a'?10+c-'a':c-'0';
                require(v>=0 && v<int(symbols.size()),"Invalid padded rank");
                order[start+i]=start+v;
                key.push_back(char(v));
            }
            require(proofs[key].emplace(start,local_excess(order,row)).second,"Duplicate padding");
        }
        for (const auto& [shape,placements]:proofs) {
            require(placements.size()==13-shape.size(),"Incomplete padding");
            int cost=0;
            for (auto [start,e]:placements) cost=std::max(cost,e);
            auto [it,inserted]=padded.emplace(shape,cost);
            if (!inserted) it->second=std::min(it->second,cost);
        }
    }

    // Recover a position just before a batch from its single-insertion depth.
    static int position(const List& places,const List& depth,int start,int rank) {
        int index=start+rank,at=depth[index];
        for (int j=start;j<index;++j) at+=places[j]<places[index];
        return at;
    }

    static bool accepts(const Batch& batch,const List& places,const List& depth,int start) {
        int previous=-1;
        for (int i=0;i<int(batch.ranks.size());++i) {
            int at=position(places,depth,start,batch.ranks[i]);
            if (i) {
                int extra=at-previous-1-batch.gaps[i];
                if (extra<0 || extra%3) return false;
            }
            previous=at;
        }
        return true;
    }

    int padded_cost(const List& places,const List& depth,int start,int k) const {
        std::array<int,12> ranks{};
        std::iota(ranks.begin(),ranks.begin()+k,0);
        std::sort(ranks.begin(),ranks.begin()+k,[&](int a,int b) {
            return places[start+a]<places[start+b];
        });
        std::string shape;
        int previous=-1,blank=k;
        for (int i=0;i<k;++i) {
            int rank=ranks[i],at=position(places,depth,start,rank);
            int gap=!i && k%3==0?0:(at-previous-1)%3;
            if (int(shape.size())+gap+k-i>12) return 1000;
            for (int j=0;j<gap;++j) shape.push_back(char(blank++));
            shape.push_back(char(rank));
            previous=at;
        }
        auto it=padded.find(shape);
        return it==padded.end()?1000:it->second;
    }

public:
    Placements() {
        read_plans();
        read_padded("period_three_padding.txt");
        read_padded("zoned_padding.txt");
    }

    Int cost(const List& places,int n,const Pattern& d,int side,bool allow_padding) const {
        const int z=places.size();
        Int adjacent=0;
        List depth(z),best(z+1,10000000);
        Removed removed(n);
        for (int i=0;i<z;++i) {
            depth[i]=places[i]-removed.before(places[i]);
            adjacent+=depth[i];
            removed.add(places[i]);
        }
        const auto plan=plans.find(d);
        best[0]=0;
        for (int end=1;end<=z;++end) {
            int code=0,mask=0;
            if (end>=3) mask=2*(places[end-3]<places[end-2])+(places[end-2]<places[end-1]);
            for (int k=1;k<=std::min(end,rules.width);++k) {
                code+=(depth[end-k]%3)*rules.powers[k-1];
                best[end]=std::min(best[end],best[end-k]+rules.costs[k][code][mask]);
            }
            if (end>=3 && mask==3 && depth[end-3]%3==depth[end-2]%3 &&
                    depth[end-2]%3==depth[end-1]%3) best[end]=std::min(best[end],best[end-3]);
            if (plan!=plans.end()) {
                const auto& batch=plan->second[side];
                int start=end-int(batch.ranks.size());
                if (start>=0 && best[start]+batch.excess<best[end] &&
                        accepts(batch,places,depth,start)) best[end]=best[start]+batch.excess;
            }
            if (allow_padding) for (int k=1;k<=std::min(end,12);++k) {
                if (best[end-k]<best[end])
                    best[end]=std::min(best[end],best[end-k]+padded_cost(places,depth,end-k,k));
            }
        }
        return adjacent+best.back();
    }
};

void verify_literal(std::istream& row,int n,const Pattern& d,int b,Int cap) {
    int length;
    require(bool(row>>length) && length>=0 && length<=cap,"Literal word exceeds the cap");
    List p(n);
    for (int i=0;i<n;++i) p[i]=modulo(i+b+d[i%4],n);
    for (int j=0;j<length;++j) {
        int g;
        require(bool(row>>g) && g!=0 && std::abs(g)<=n,"Invalid wrapped letter");
        int at=std::abs(g)-1;
        std::array<int,4> old;
        for (int t=0;t<4;++t) old[t]=p[(at+t)%n];
        for (int t=0;t<4;++t) p[(at+t)%n]=old[(t+(g>0?1:3))%4];
    }
    for (int i=0;i<n;++i) require(p[i]==i,"Incorrect physical endpoint");
}

void verify_selection(const Placements& prices,std::istream& row,int n,const Pattern& d,int b,Int cap) {
    int seam,change,padding;
    std::string mask;
    require(bool(row>>seam>>change>>padding>>mask) && seam>=0 && seam<4 &&
            (padding==0 || padding==1) && int(mask.size())==n,"Invalid selection");
    const int width=modulo(b+change,n);
    int sign=(Int(width)*(n-width))%2;
    List sigma(n),inverse(n,-1),front,back;
    Removed seen(n);
    for (int i=0;i<n;++i) {
        int v=modulo(i+d[(i+seam)%4]-change,n);
        require(inverse[v]<0 && (mask[i]=='0' || mask[i]=='1'),"Invalid chart");
        sign^=(i-seen.before(v))%2;
        seen.add(v);
        sigma[i]=v;
        inverse[v]=i;
    }
    for (int i=0;i<n;++i) {
        if (mask[inverse[i]]=='1') front.push_back(inverse[i]);
        if (mask[i]=='0') back.push_back(sigma[i]);
    }
    require(int(front.size())==width,"Incorrect band quota");
    const Int total=prices.cost(front,n,d,0,padding)+prices.cost(back,n,d,1,padding);
    require(total<3*(cap-((cap-sign)&1)+2),"Selection exceeds the parity-adjusted cap");
}
}

int main(int argc,char** argv) {
    require(argc==2,"Give the path to the expanded finite certificate file");
    std::ifstream certificates(argv[1]);
    require(certificates.good(),"Cannot open finite certificates");
    Placements prices;
    int m,b,total=0,literals=0;
    Pattern d;
    std::string line;
    while (std::cin>>m>>d[0]>>d[1]>>d[2]>>d[3]>>b) {
        require(bool(std::getline(certificates,line)),"Missing finite certificate");
        std::istringstream row(line);
        for (int expected:{m,d[0],d[1],d[2],d[3],b}) {
            int value;
            require(bool(row>>value) && value==expected,"Wrong finite chart");
        }
        char kind;
        require(bool(row>>kind),"Missing certificate type");
        Int cap=(4LL*m*m+4)/3;
        if (kind=='W') { verify_literal(row,4*m,d,b,cap);++literals; }
        else {
            require(kind=='S',"Unknown certificate type");
            verify_selection(prices,row,4*m,d,b,cap);
        }
        row>>std::ws;
        require(row.eof(),"Extra certificate fields");
        ++total;
    }
    require(std::cin.eof() && !std::getline(certificates,line) && total==176797,"Incomplete finite check");
    std::cout<<"Verified "<<total-literals<<" selections and "<<literals<<" literal physical words.\n";
}
