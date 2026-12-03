// Price independently growing fixed runs at a canonical rotation.
#define WRAPPED4_EIGHT_GAP_LIBRARY
#include "verify_eight_one_gap.cpp"

namespace {
struct MovingRun {int start,destination,width;};
struct Profile {
    Order permutation,cuts;
    int defect;
    bool canonical() const {
        int m=permutation.size();
        Order inv(m);
        for (int i=0;i<m;++i) inv[permutation[i]]=i;
        for (bool inverse:{false,true}) for (bool reflected:{false,true}) {
            Order p=inverse?inv:permutation,g=cuts;
            if (reflected) {
                std::reverse(p.begin(),p.end());
                for (int& x:p) x=m-1-x;
                for (int& x:g) if (x!=m) x=m-x;
                std::sort(g.begin(),g.end());
            }
            if (std::tie(p,g)<std::tie(permutation,cuts)) return false;
        }
        return true;
    }
    std::vector<MovingRun> moving(int expected_runs) const {
        int m=permutation.size();
        std::vector<MovingRun> runs;
        for (int i=0;i<m;) {
            int j=i+1;
            while (j<m && permutation[j]==permutation[j-1]+1 &&
                   !std::binary_search(cuts.begin(),cuts.end(),j) &&
                   !std::binary_search(cuts.begin(),cuts.end(),permutation[j])) ++j;
            runs.push_back({i,permutation[i],j-i}); i=j;
        }
        if (int(runs.size()+cuts.size())!=expected_runs) throw std::runtime_error("wrong number of physical runs");
        return runs;
    }
};
struct Counters {long long profiles=0,cutoff=0,sorted=0,open=0;};
class GapPrices {
    Packets packets{9,""};
    std::ostream& open;
public:
    Counters counts;
    explicit GapPrices(std::ostream& output):open(output) {}
    void check(const Profile& core,int expected_runs,bool wide,bool refined=false,
               const int* ten_ceilings=nullptr) {
        int m=core.permutation.size(),f=core.cuts.size();
        auto runs=core.moving(expected_runs);
        int positive=0,moving_units=0;
        for (auto r:runs) {
            if (r.destination>r.start) positive+=r.width;
            moving_units+=r.width==1;
        }
        for (int code=0;code<(1<<(3*(f-1)));++code) {
            Order gaps(f),chosen(f);
            int quota=0,units=moving_units;
            for (int i=0;i<f-1;++i) {
                int digit=(code>>(3*i))&7;
                gaps[i]=1+(digit&3);chosen[i]=digit>>2;
                quota+=chosen[i]*gaps[i];units+=gaps[i]==1;
            }
            for (int c=0;c<=4;++c) for (int d=0;d<=4;++d) if (c+d) {
                gaps.back()=c+d;
                bool donor_grows=c>1 || d>1;
                if (!donor_grows && *std::max_element(gaps.begin(),gaps.end())>gaps.back()) continue;
                bool red_grows=c>1,blue_grows=d>1;
                for (int i=0;i<f-1;++i) if (gaps[i]>1 && donor_grows) {
                    if (chosen[i]) red_grows=true; else blue_grows=true;
                }
                int n=m+std::accumulate(gaps.begin(),gaps.end(),0),b=positive+quota+c,e=2*b-n;
                int H=((e<0 && red_grows)||(e>0 && blue_grows))?0:e*e/4;
                int limit=core.defect+H+4;
                ++counts.profiles;
                static constexpr int nine_allowance[]={40,40,40,42,44,44,40,40,40};
                int allowance;
                if (expected_runs==10) {
                    // (676), counting the donor among the singletons if it has width one.
                    allowance=88+4*std::min(7,units+(c+d==1));
                    if (ten_ceilings) allowance=std::min(allowance,ten_ceilings[units]);
                } else if (refined) {
                    static constexpr int any[]={28,32,36,42,44,44,38,30,24};
                    static constexpr int single_donor[]={28,32,36,40,44,42,38,30,24};
                    allowance=(c+d==1?single_donor:any)[units];
                } else allowance=wide?nine_allowance[units]:(f==4?48:eight_gap::allowance[units]);
                if (limit>=allowance) {++counts.cutoff;continue;}
                Order site(m);
                int shift=0,at=0;
                for (int i=0;i<m;++i) {
                    if (at<f-1 && i==core.cuts[at]) shift+=gaps[at++];
                    site[i]=i+shift;
                }
                std::vector<eight_gap::Piece> fixed_and_moving;
                for (auto r:runs) fixed_and_moving.push_back({site[r.start],site[r.destination],r.width,
                                                               r.destination>r.start,false});
                shift=0;
                for (int i=0;i<f-1;++i) {
                    int start=core.cuts[i]+shift;
                    fixed_and_moving.push_back({start,start,gaps[i],bool(chosen[i]),gaps[i]>1 && donor_grows});
                    shift+=gaps[i];
                }
                int best=10000,start=n-c-d;
                for (int flip:{0,1}) {
                    auto pieces=fixed_and_moving;
                    int pos=start;
                    for (int side:{flip,1-flip}) {
                        int width=side?d:c;
                        if (width) {pieces.push_back({pos,pos,width,!side,width>1});pos+=width;}
                    }
                    Order seams{0,start,start+(flip?d:c)};
                    for (auto t:fixed_and_moving) if (t.source==t.target) seams.push_back(t.source);
                    seams.insert(seams.end(),site.begin(),site.end());
                    for (int seam:seams) {
                        best=std::min(best,eight_gap::cut_price(packets,pieces,n,b,seam%n,core.defect,limit));
                        if (best<=limit) break;
                    }
                    if (best<=limit) break;
                }
                if (best<=limit) {++counts.sorted;continue;}
                ++counts.open;
                open<<f<<' '<<core.defect<<' '<<m;
                for (int x:core.permutation) open<<' '<<x;
                for (int x:core.cuts) open<<' '<<x;
                open<<' '<<code<<' '<<c<<' '<<d<<' '<<best<<'\n';
            }
        }
    }
};
}
#ifndef WRAPPED4_MULTIPLE_GAPS_LIBRARY
int main(int argc,char** argv) {
    bool refined=argc>1 && std::string(argv[1])=="--nine-refined";
    bool wide=refined || (argc>1 && std::string(argv[1])=="--nine-wide");
    if (wide) {--argc;++argv;}
    if (argc!=4) return 2;
    std::ifstream in(argv[1]);std::ofstream out(argv[2]);int shard=std::stoi(argv[3]);
    if (!in || !out || shard< -1 || shard>=4) return 2;
    GapPrices search(out);
    int f,q,m;
    long long rows=0,canonical=0;
    while (in>>f>>q>>m) {
        bool valid=wide ? f>=1 && f<=4 && q>=6 && q<=39 && m<=43 :
                     f==4 ? q>=6 && q<=43 && m<=45 : (f==2 || f==3) && q>=8 && q<=35 && m<=38;
        if (!valid || m<1) return 1;
        Profile core{Order(m),Order(f),q};
        for (int& x:core.permutation) if (!(in>>x)) return 1;
        for (int& x:core.cuts) if (!(in>>x)) return 1;
        ++rows;
        if (!core.canonical()) continue;
        ++canonical;
        if (shard<0 || (canonical-1)%4==shard) search.check(core,wide || f==4?9:8,wide,refined);
    }
    if (!in.eof() || !out) return 1;
    const auto& c=search.counts;
    std::cout<<"raw "<<rows<<" canonical "<<canonical<<" shard "<<shard<<" profiles "<<c.profiles<<" cutoff "<<c.cutoff
             <<" packet proofs "<<c.sorted<<" residual "<<c.open<<'\n';
}
#endif
