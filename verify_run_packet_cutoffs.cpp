// Uniform sorting costs indexed by the number of increasing runs and singletons.
#include "stable_residue_bounds.hpp"
#include "wrapped4_block_routes.hpp"
#include "two_cut_census.hpp"
#include <functional>
#include <unordered_map>

namespace {
using Order=std::vector<int>;
#ifndef WRAPPED4_PACKET_MAX_RUNS
#define WRAPPED4_PACKET_MAX_RUNS 9
#endif
constexpr int max_runs=WRAPPED4_PACKET_MAX_RUNS;

int representative(int width) {
    return width<=1 ? width : 2+(width-2)%3;
}
int rectangle(int width,int passed) {
    return wrapped_packets::Graph<3>::charge(width,passed);
}
int population(int mask) { return __builtin_popcount(unsigned(mask)); }
struct Token { int width, passed, source; bool expandable=true; };
using Band=std::vector<Token>;

class Packets {
    wrapped4_stable::ResidueBounds bounds;
    std::unordered_map<std::uint64_t,unsigned char> bands,local;
    Census line{12};
    std::vector<unsigned char> distance;
    bool use_local;

    int local_cost(const Order& positions,const Order& residue,int code,int allowance) {
        const int size=int(positions.size());
        Order sorted(size);
        std::iota(sorted.begin(),sorted.end(),0);
        std::sort(sorted.begin(),sorted.end(),[&](int a,int b){return positions[a]<positions[b];});
        std::uint64_t key=1;
        for (int index:sorted) key=key*8+index;
        key=key*2187+code;
        if (auto it=local.find(key);it!=local.end()) return it->second;

        // Strip triples of blanks before each mark. The chronological depth
        // subtracts the later requested marks that precede it in source order.
        Order permutation;
        int prior=0,blanks=0;
        for (int i:sorted) {
            int later=0;
            for (int j=i+1;j<size;++j) later+=positions[j]<positions[i];
            int cumulative=(residue[i]-later+3*size)%3;
            int gap=(cumulative-prior+3)%3;
            for (int t=0;t<gap;++t) permutation.push_back(size+blanks++);
            permutation.push_back(i);
            prior=cumulative;
        }
        int area=0;
        for (std::size_t i=0;i<permutation.size();++i)
            for (std::size_t j=0;j<i;++j) area+=permutation[j]>permutation[i];
        int left=0,right=int(permutation.size());
        while (left<right && permutation[left]==left) ++left;
        while (right>left && permutation[right-1]==right-1) --right;
        int width=right-left, moves=255;
        if (width<=9) {
            std::array<int,9> word{};
            for (int i=0;i<width;++i) word[i]=permutation[left+i]-left;
            moves=wrapped_packets::local_table.padded(word,width);
        }
        if (!distance.empty() && width<=12) {
            Order padded(12);
            for (int offset=0;offset+width<=12;++offset) {
                std::iota(padded.begin(),padded.end(),0);
                for (int i=0;i<width;++i) padded[offset+i]=offset+permutation[left+i]-left;
                moves=std::min(moves,int(distance[line.encode(padded)]));
            }
        }
        int result=std::min(allowance,3*moves-area);
        if (result<0 || (result-2*area)%6!=0) throw std::runtime_error("invalid local batch charge");
        local.emplace(key,result);
        return result;
    }
public:
    explicit Packets(int local_size,const std::string& table) : bounds("stable_residue_bounds.txt"),use_local(local_size>0) {
        if (local_size==12) {
            std::ifstream input(table,std::ios::binary);
            distance.resize(line.total);
            if (!input.read(reinterpret_cast<char*>(distance.data()),distance.size()) || input.peek()!=EOF)
                throw std::runtime_error("expected the offset-zero twelve-site line table");
        }
    }
    int operator()(const Band& band) {
        std::uint64_t key=1;
        bool cached=band.size()<=8;
        if (cached) {
            int order=0,factorial=1;
            for (std::size_t i=0;i<band.size();++i) {
                auto t=band[i];
                int smaller=0;
                for (std::size_t j=i+1;j<band.size();++j) smaller+=band[j].source<t.source;
                order=order*int(band.size()-i)+(use_local?smaller:0);
                factorial*=int(i+1);
                key=key*46+5*t.width+t.passed+20*(t.expandable && t.width>1);
            }
            key=key*factorial+order;
            if (auto it=bands.find(key);it!=bands.end()) return it->second;
        }
        Order block,residues,positions;
        for (int i=0;i<int(band.size());++i)
            for (int t=0;t<band[i].width;++t) {
                block.push_back(i);
                residues.push_back(band[i].passed%3);
                positions.push_back(5*band[i].source+t);
            }
        Order best(block.size()+1,10000);
        best[0]=0;
        for (int end=1;end<=int(block.size());++end) {
            int code=0,last=block[end-1];
            for (int len=1;len<=std::min(end,7);++len) {
                int start=end-len,first=block[start];
                bool blocked=false;
                for (int j=first+1;j<last;++j) blocked|=band[j].width>1 && band[j].expandable;
                if (blocked) break;
                code+=residues[start]*bounds.powers[len-1];
                int price=bounds.values[len][code];
                if (first==last) price=std::min(price,rectangle(len,band[last].passed));
                else if (use_local && best[start]+price>0 && price>=6) {
                    Order pos(positions.begin()+start,positions.begin()+end);
                    Order res(residues.begin()+start,residues.begin()+end);
                    price=local_cost(pos,res,code,price);
                }
                best[end]=std::min(best[end],best[start]+price);
            }
        }
        if (cached) bands.emplace(key,best.back());
        return best.back();
    }
};

struct Request { int block, passed, source; };
using Route=std::array<std::vector<Request>,2>;
using Bands=std::array<Band,2>;
Route routes(const Order& source,const Order& target,int red) {
    const int full=(1<<source.size())-1;
    Route result;
    for (int side:{0,1}) {
        const Order& from=side?target:source;
        const Order& wanted=side?source:target;
        int selected=side?(full^red):red,active=full;
        for (int i:wanted) if (selected&(1<<i)) {
            int before=0,pos=0;
            for (int j:from) { if (j==i) break; before|=1<<j; ++pos; }
            result[side].push_back({i,before&active,pos});
            active^=1<<i;
        }
    }
    return result;
}
struct Widths {
    std::array<unsigned char,max_runs-1> w{};
    std::array<unsigned char,1<<(max_runs-1)> sum{};
};
Band band_tokens(const std::vector<Request>& row,const Widths& w,int initial=0) {
    Band band;
    for (auto e:row) {
        int passed=initial+w.sum[e.passed];
        if (passed || !band.empty()) band.push_back({w.w[e.block],representative(passed),e.source});
    }
    return band;
}
Bands tokens(const Route& route,const Widths& w) {
    Bands bands;
    for (int side:{0,1}) bands[side]=band_tokens(route[side],w);
    return bands;
}
int rectangle_sum(const Route& route,const Widths& w) {
    int cost=0;
    for (const auto& row:route) for (auto e:row) cost+=rectangle(w.w[e.block],w.sum[e.passed]);
    return cost;
}
int rectangle_bound(const Route& route,int units) {
    int total=0;
    for (const auto& row:route) for (auto e:row) if (e.passed) {
        bool first=units&(1<<e.block),second=(units&e.passed) && !(e.passed&(e.passed-1));
        total+=first && second?14:first || second?10:4;
    }
    return total;
}
int donor_cost(int p,int v,int c,int d) {
    return std::min(rectangle(c,v)+rectangle(d,p+c),rectangle(c,v+d)+rectangle(d,p));
}

class CensusOfRuns {
    int k,full;
    Packets& price;
    int donor[2][5][5]{};
    bool rectangles_only;
    int worst_rectangle[2][max_runs+1]{},worst_donor[2][5][5]{};
    std::vector<std::vector<Widths>> by_unit;
    std::array<Order,2> best;
    int orders=0,colourings=0;
    using Differences=std::vector<std::pair<int,int>>;

    int rectangle_envelope(const Route& route,int units) const {
        int sum=0;
        for (const auto& row:route) for (auto piece:row) if (piece.passed) {
            int depth=(piece.passed&~units)?0:population(piece.passed);
            sum+=worst_rectangle[(units>>piece.block)&1][depth];
        }
        return sum;
    }

    int with_donor(Band& band,int width,int passed) {
        if (!width) return price(band);
        band.push_back({width,representative(passed),k});
        int value=price(band);
        band.pop_back();
        return value;
    }
    int joined(Bands& bands,int p,int v,int c,int d) {
        int first=with_donor(bands[0],c,v)+with_donor(bands[1],d,p+c);
        if (!c || !d) return first;
        return std::min(first,with_donor(bands[0],c,v+d)+with_donor(bands[1],d,p));
    }
    int inside(const Route& route,const Widths& widths,Bands& ordinary,int p,int v,int c,int d) {
        // The first donor piece is gathered for free on its own side.
        // Every request on the other side crosses it.
        auto complement=band_tokens(route[1],widths,c);
        int front=price(ordinary[0])+with_donor(complement,d,p+c);
        auto selected=band_tokens(route[0],widths,d);
        int back=with_donor(selected,c,v+d)+price(ordinary[1]);
        return std::min(front,back);
    }
    int recut_price(const Order& from,const Order& to,const Order& width,int selected) {
        int result=0;
        for (int side:{0,1}) {
            const auto& source=side?to:from;
            const auto& target=side?from:to;
            int removed=0;
            Band band;
            for (int x:target) if (bool(selected&(1<<x))!=bool(side)) {
                int passed=0,pos=0;
                for (int y:source) {
                    if (x==y) break;
                    if (!(removed&(1<<y))) passed+=width[y];
                    ++pos;
                }
                if (passed || !band.empty()) band.push_back({width[x],representative(passed),pos});
                removed|=1<<x;
            }
            result+=price(band);
        }
        return result;
    }
    int common_cuts(const Order& target,const Widths& w,int colour,int c,int d,int threshold,int best_cost) {
        Order source(k),width(w.w.begin(),w.w.begin()+k);
        std::iota(source.begin(),source.end(),0);
        width.push_back(c); width.push_back(d);
        int growing=0;
        for (int i=0;i<int(width.size());++i) if (width[i]>1) growing|=1<<i;
        int selected=colour|(1<<k);
        for (int flip:{0,1}) {
            Order from=source,to=target;
            for (int x:{k+flip,k+1-flip}) if (width[x]) {
                from.push_back(x); to.push_back(x);
            }
            int left=0,right=0,source_length=0,target_length=0;
            for (int i=0,j=0;i<int(from.size())-1;) {
                int a=from[i++];
                source_length+=width[a]; left|=1<<a;
                while (target_length<source_length) {
                    int b=to[j++];
                    target_length+=width[b]; right|=1<<b;
                }
                if (target_length!=source_length || ((left^right)&growing)) continue;
                // On the two lists exactly the blocks in the symmetric
                // difference go through the seam on one side. Their signs flip.
                int new_colour=(selected&~(left^right))|(right&~left);
                Order src=from,dst=to;
                std::rotate(src.begin(),src.begin()+i,src.end());
                std::rotate(dst.begin(),dst.begin()+j,dst.end());
                best_cost=std::min(best_cost,recut_price(src,dst,width,new_colour));
                if (best_cost<=threshold) return best_cost;
                std::reverse(src.begin(),src.end()); std::reverse(dst.begin(),dst.end());
                best_cost=std::min(best_cost,recut_price(src,dst,width,~new_colour));
                if (best_cost<=threshold) return best_cost;
            }
        }
        return best_cost;
    }
    void compare(const Route& forward,const Route& backward,const Differences& changes,int colour,const Order& target) {
        for (int units=0;units<=full;++units) {
            int s=population(units);
            if (s<minimum_units || s>maximum_units) continue;
            if (rectangles_only) {
                int cost=std::min(rectangle_envelope(forward,units),rectangle_envelope(backward,units));
                int p=(colour&~units)?0:representative(population(colour));
                int v=((full^colour)&~units)?0:representative(population(full^colour));
                for (int d:{0,1}) best[d][s]=std::max(best[d][s],cost+worst_donor[d][p][v]);
                continue;
            }
            int upper=std::min(rectangle_bound(forward,units),rectangle_bound(backward,units));
            // At least three sites occur outside the donor. Its excess is at
            // most 18 if split and at most 14 when it is a singleton.
            if (upper+18<=best[0][s] && upper+14<=best[1][s]) continue;
            for (const auto& w:by_unit[units]) {
                bool valid=true,long_fixed=false;
                for (int i=0;i<k;++i) {
                    auto [plus,minus]=changes[i];
                    int displacement=w.sum[plus]-w.sum[minus];
                    if (!(plus&~units) && !(minus&~units) && !displacement && w.w[i]>1) long_fixed=true;
                    if (colour&(1<<i)) valid&=(plus&~units) || displacement>=0;
                    else valid&=(minus&~units) || displacement<=0;
                }
                if (!valid) continue;
                int p=representative(w.sum[colour]),v=representative(w.sum[full^colour]);
                int margin=donor[0][p][v]-best[0][s];
                if (!long_fixed) margin=std::max(margin,donor[1][p][v]-best[1][s]);
                if (upper+margin<=0) continue;
                int cost=std::min(rectangle_sum(forward,w),rectangle_sum(backward,w));
                if (cost+margin<=0) continue;
                auto front=tokens(forward,w),rear=tokens(backward,w);
                cost=std::min(cost,price(front[0])+price(front[1]));
                if (cost+margin<=0) continue;
                cost=std::min(cost,price(rear[0])+price(rear[1]));
                if (cost+margin<=0) continue;
                for (int c=0;c<=4;++c) for (int d=0;d<=4;++d) if (c+d) {
                    bool singleton=c+d==1 && !long_fixed;
                    int threshold=singleton?std::min(best[0][s],best[1][s]):best[0][s];
                    if (cost+donor_cost(p,v,c,d)<=threshold) continue;
                    if (allowed_floor) {
                        threshold=std::max(threshold,allowed_floor(target,w,colour,c,d));
                        if (cost+donor_cost(p,v,c,d)<=threshold) continue;
                    }
                    int value=joined(front,p,v,c,d);
                    if (value>threshold) value=std::min(value,joined(rear,v,p,d,c));
                    if (value>threshold) value=std::min(value,inside(forward,w,front,p,v,c,d));
                    if (value>threshold) value=std::min(value,inside(backward,w,rear,v,p,d,c));
                    if (value>threshold) value=common_cuts(target,w,colour,c,d,threshold,value);
                    if (value>threshold && improve)
                        value=std::min(value,improve(target,w,colour,c,d,threshold));
                    if (inspect) {
                        if (value>threshold) inspect(target,w,colour,c,d,value);
                        continue;
                    }
                    best[0][s]=std::max(best[0][s],value);
                    if (singleton) best[1][s]=std::max(best[1][s],value);
                }
            }
        }
    }
public:
    bool physical_orders=false;
    int minimum_units=0,maximum_units=max_runs-1;
    std::function<int(const Order&,const Widths&,int,int,int)> allowed_floor;
    std::function<int(const Order&,const Widths&,int,int,int,int)> improve;
    std::function<void(const Order&,const Widths&,int,int,int,int)> inspect;
    CensusOfRuns(int runs,Packets& packets,int initial_bound=0,bool rectangles=false):k(runs-1),full((1<<k)-1),price(packets),rectangles_only(rectangles),
            by_unit(full+1),best{Order(runs,initial_bound),Order(runs,initial_bound)} {
        if (initial_bound<0 && runs==9) {
            best[0]={28,32,34,38,40,40,34,30,24};
            best[1]=best[0];
        }
        for (int p=1;p<=4;++p) for (int v=1;v<=4;++v)
            for (int c=0;c<=4;++c) for (int d=0;d<=4;++d) if (c+d) {
                donor[0][p][v]=std::max(donor[0][p][v],donor_cost(p,v,c,d));
                if (c+d==1) donor[1][p][v]=std::max(donor[1][p][v],donor_cost(p,v,c,d));
            }
        if (rectangles_only) {
            for (int unit:{0,1}) for (int passed=0;passed<=k;++passed)
                for (int w=unit?1:2;w<=(unit?1:4);++w)
                    for (int d=passed?passed:2;d<=(passed?passed:4);++d)
                        worst_rectangle[unit][passed]=std::max(worst_rectangle[unit][passed],rectangle(w,d));
            for (int side:{0,1}) for (int p=0;p<=4;++p) for (int v=0;v<=4;++v)
                for (int a=p?p:2;a<=(p?p:4);++a) for (int b=v?v:2;b<=(v?v:4);++b)
                    worst_donor[side][p][v]=std::max(worst_donor[side][p][v],donor[side][a][b]);
            return;
        }
        for (int code=0;code<(1<<(2*k));++code) {
            Widths w;
            int units=0;
            for (int i=0;i<k;++i) {
                w.w[i]=1+((code>>(2*i))&3);
                if (w.w[i]==1) units|=1<<i;
            }
            for (int mask=1;mask<=full;++mask) w.sum[mask]=w.sum[mask&(mask-1)]+w.w[__builtin_ctz(unsigned(mask))];
            by_unit[units].push_back(w);
        }
    }
    void run(int shard=0,int shards=1) {
        Order source(k),target;
        std::iota(source.begin(),source.end(),0);
        int representatives=0;
        target=source;
        do {
            if (!target.front() || target.back()==k-1) continue;
            bool merged=false;
            for (int j=1;j<k;++j) merged|=target[j]==target[j-1]+1;
            if (merged) continue;
            ++orders;
            if (physical_orders) {
                Order inverse(k),reflected(k),other(k);
                for (int i=0;i<k;++i) inverse[target[i]]=i;
                for (int i=0;i<k;++i) {
                    reflected[i]=k-1-target[k-1-i];other[i]=k-1-inverse[k-1-i];
                }
                if (target>inverse || target>reflected || target>other) continue;
            }
            if (representatives++%shards!=shard) continue;
            Differences changes(k);
            int seen=0,positive=0,negative=0;
            for (int i:target) {
                int original=(1<<i)-1;
                changes[i]={seen&~original,original&~seen};
                if (seen!=original) {
                    if (!(seen&~original)) negative|=1<<i;
                    if (!(original&~seen)) positive|=1<<i;
                }
                seen|=1<<i;
            }
            Order rs(source.rbegin(),source.rend()),rt(target.rbegin(),target.rend());
            for (int colour=1;colour<full;colour+=2) {
                if ((negative&colour) || (positive&~colour) || (colour&(1<<target.front()))) continue;
                if (physical_orders) {
                    // For an inversion i<j, D_i-D_j is strictly positive.
                    bool impossible=false;
                    for (int i=0;i<k;++i) if (!(colour&(1<<i)) && (changes[i].first&colour)) impossible=true;
                    if (impossible) continue;
                }
                ++colourings;
                compare(routes(source,target,colour),routes(rs,rt,full^colour),changes,colour,target);
            }
        } while (std::next_permutation(target.begin(),target.end()));
        std::cout<<k+1<<" runs "<<orders<<" orders "<<colourings<<" colourings";
        if (physical_orders) std::cout<<" representatives "<<representatives;
        std::cout<<'\n';
        if (inspect) return;
        for (int j:{0,1}) {
            std::cout<<(j?"unit donor":"any donor");
            for (int value:best[j]) std::cout<<' '<<value;
            std::cout<<'\n';
        }
        std::cout.flush();
    }
};
}
#ifndef WRAPPED4_RUN_PACKET_LIBRARY
int main(int argc,char** argv) {
    if (argc==4 && (std::string(argv[1])=="--nine-runs" || std::string(argv[1])=="--nine-widths")) {
        int shard=std::stoi(argv[2]),shards=std::stoi(argv[3]);
        if (shard<0 || shard>=shards) return 2;
        bool widths=std::string(argv[1])=="--nine-widths";
        Packets packets(widths?9:0,"");
        CensusOfRuns(9,packets,widths?-1:40).run(shard,shards);
        return 0;
    }
    if (argc<2 || argc>4) return 2;
    int local=std::stoi(argv[1]);
    if (local!=0 && local!=9 && local!=12) return 2;
    if (local==12 && argc<3) return 2;
    Packets packets(local,local==12?argv[2]:"");
    if (std::string(argv[argc-1])=="--bands") {
        int length;
        while (std::cin>>length) {
            if (length<0 || length>max_runs) return 1;
            Band band;
            for (int i=0;i<length;++i) {
                Token t;
                if (!(std::cin>>t.width>>t.passed>>t.source) || t.width<1 || t.width>4 ||
                    t.passed<0 || t.passed>4 || t.source<0 || t.source>max_runs) return 1;
                band.push_back(t);
            }
            std::cout<<packets(band)<<'\n';
        }
        return std::cin.eof()?0:1;
    }
    for (int runs=4;runs<=8;++runs) CensusOfRuns(runs,packets).run();
}
#endif
