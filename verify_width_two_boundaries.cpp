// C++17. Supply w4_packet_radius_6.bin built by certify_packet.cpp.
// Enumerate all sixteen-site windows in a degree-zero permutation of bandwidth two.
#include "two_cut_census.hpp"
#include <array>
#include <fstream>
#include <unordered_map>

namespace {
using Window = std::array<int,16>;
using Bin = std::array<int,12>;
struct Repair { int start, step, cost; bool target; };

Repair repair(const Window& displacement, int cut) {
    int left = -1, right = -1, from_left = 0, from_right = 0;
    for (int i=cut-2; i<cut; ++i) if (i+displacement[i]>=cut) {
        left=i;
        ++from_left;
    }
    for (int i=cut; i<cut+2; ++i) if (i+displacement[i]<cut) {
        right=i;
        ++from_right;
    }
    if (from_left!=from_right) throw std::logic_error("Nonzero cut flow");
    if (!from_left) return {cut,0,0,false};
    if (from_left==2) return {cut-2,2,2,false};
    if (right==cut) return {left,1,1,false};
    if (left==cut-1) return {right-3,3,1,false};
    if (left+displacement[left]!=cut || right+displacement[right]!=cut-1)
        throw std::logic_error("Unpaired target boundary");
    return {cut-1,3,1,true};
}

int cycle(int site, const Repair& move) {
    if (site<move.start || site>=move.start+4) return site;
    return move.start+(site-move.start+move.step)%4;
}

class LocalPrices {
    std::vector<unsigned char> distances;
    std::array<int,1<<12> mask_index{};
    std::unordered_map<std::uint64_t,int> known;
public:
    explicit LocalPrices(const char* path) : distances(479001600) {
        std::ifstream input(path,std::ios::binary);
        if (!input.read(reinterpret_cast<char*>(distances.data()),distances.size()) ||
            input.peek()!=EOF) throw std::runtime_error("Expected the full centered twelve-site table");
        int index=0;
        for (unsigned mask=0; mask<(1u<<12); ++mask)
            if (__builtin_popcount(mask)==6) mask_index[mask]=index++;
    }
    int operator()(const Bin& order) {
        std::uint64_t key=0;
        unsigned used=0;
        for (int v : order) {
            if (v<0 || v>=12 || (used>>v&1u)) throw std::logic_error("Bin membership failed");
            key=(key<<4)|unsigned(v);
            used|=1u<<v;
        }
        auto hit=known.find(key);
        if (hit!=known.end()) return hit->second;
        Bin inverse{};
        for (int i=0; i<12; ++i) {
            int v=order[i];
            inverse[v]=i;
        }
        int mask=0;
        Order low,high;
        for (int v=0; v<12; ++v) {
            if (inverse[v]<6) { mask|=1<<v; low.push_back(inverse[v]); }
            else high.push_back(inverse[v]);
        }
        const int index=(mask_index[mask]*720+rank_order(low))*720+rank_order(high);
        const int price=distances[index];
        if (price>13) throw std::logic_error("Invalid centered price");
        known.emplace(key,price);
        return price;
    }
    std::size_t size() const { return known.size(); }
};

struct Enumeration {
    struct FineRow {
        std::array<int,3> to{};
        std::array<signed char,3> reward{};
        int degree=0;
    };
    LocalPrices prices;
    Window displacement{};
    std::array<int,17> masks{};
    int ways[16][16]{}, before[16][16][5]{}, base[16]{};
    std::vector<FineRow> fine;
    int histories=0;
    explicit Enumeration(const char* path) : prices(path) {
        for (int m=0; m<16; ++m) if (__builtin_popcount(unsigned(m))==2) ways[0][m]=1;
        for (int h=1; h<=15; ++h) for (int m=0; m<16; ++m)
            for (int k=0; k<5; ++k) {
                before[h][m][k]=ways[h][m];
                int next=m|(1<<k);
                if (!(m&(1<<k)) && (next&1)) ways[h][m]+=ways[h-1][next>>1];
            }
        int total=0;
        for (int m=0; m<16; ++m) { base[m]=total; total+=ways[15][m]; }
        fine.resize(total);
    }

    int signature(int from) const {
        int result=base[masks[from]];
        for (int i=0; i<15; ++i)
            result+=before[15-i][masks[from+i]][displacement[from+i]+2];
        return result;
    }

    int window_score(const Window& d) {
        auto left=repair(d,2), right=repair(d,14);
        Bin order{};
        for (int i=2; i<14; ++i) {
            int source=i;
            if (!left.target) source=cycle(source,left);
            if (!right.target) source=cycle(source,right);
            int target=source+d.at(source);
            if (left.target) target=cycle(target,left);
            if (right.target) target=cycle(target,right);
            order[i-2]=target-2;
        }
        return std::min(12,prices(order))+left.cost-12;
    }
    void observe() {
        Window mirror{};
        for (int i=0; i<16; ++i) mirror[i]=-displacement[15-i];
        int cost=window_score(displacement)+window_score(mirror);
        FineRow& source=fine.at(signature(0));
        if (source.degree>=3) throw std::logic_error("Invalid fine graph");
        source.to[source.degree]=signature(1);
        source.reward[source.degree++]=cost;
        ++histories;
    }
    void extend(int at,int used) {
        masks[at]=used;
        if (at==16) { observe(); return; }
        for (int k=0; k<5; ++k) {
            int bit=1<<k, next=used|bit;
            if ((used&bit) || !(next&1)) continue;
            displacement[at]=k-2;
            extend(at+1,next>>1);
        }
    }
    void run() {
        for (unsigned used=0; used<16; ++used)
            if (__builtin_popcount(used)==2) extend(0,used);
        if (fine.size()!=1607876 || histories!=3752058 || prices.size()!=18856)
            throw std::logic_error("Incomplete window census");
        std::vector<int> values(fine.size()), next(values.size());
        for (int round=1; round<=44; ++round) {
            for (std::size_t i=0; i<fine.size(); ++i) {
                const FineRow& row=fine[i];
                if (!row.degree) throw std::logic_error("Missing outgoing edges");
                int value=0;
                for (int e=0; e<row.degree; ++e)
                    value=std::max(value,11*row.reward[e]-16+values.at(row.to[e]));
                next[i]=value;
            }
            if (next==values) {
                if (round!=44 || *std::max_element(values.begin(),values.end())!=60)
                    throw std::logic_error("Unexpected potential");
                break;
            }
            if (round==44) throw std::logic_error("Potential has not stabilized");
            values.swap(next);
        }
        // The same eleven-site periodic lift attains the mean certificate weight.
        const int period[]={2,-2,1,-2,0,1,-1,2,-1,2,-2};
        std::array<bool,11> target{};
        int total=0;
        for (int j=0; j<11; ++j) {
            int v=(j+period[j]+11)%11;
            if (target[v]) throw std::logic_error("Periodic example is not a permutation");
            target[v]=true;
            Window w{}, mirror{};
            for (int i=0; i<16; ++i) w[i]=period[(i+j)%11];
            for (int i=0; i<16; ++i) mirror[i]=-w[15-i];
            total+=window_score(w)+window_score(mirror);
        }
        if (total!=16) throw std::logic_error("Periodic mean mismatch");
        std::cout<<"Verified 3,752,058 windows on 1,607,876 vertices and 18,856 local orders.\n"
                 <<"The integer potential stabilizes at step 44 with maximum 60. "
                 <<"The periodic witness has weight 16 in 11 steps.\n";
    }
};
}
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    Enumeration check(argv[1]);
    check.run();
}
