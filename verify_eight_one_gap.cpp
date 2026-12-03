// Exhaust the moving run orders at a single fixed gap and price every quota.
#define WRAPPED4_RUN_PACKET_LIBRARY
#include "verify_run_packet_cutoffs.cpp"
#include <fstream>
#include <tuple>

namespace eight_gap {
struct Piece { int source,target,width; bool selected,expandable; };
using Core=std::array<int,7>;
constexpr std::array<int,8> allowance{26,28,34,40,38,38,26,20};

int cut_price(Packets& packets,const std::vector<Piece>& old,int n,int b,int seam,int q,int limit) {
    std::vector<Piece> pieces;
    for (auto run:old) {
        Order cuts{0,run.width};
        for (int at:{run.source,run.target}) if (at<seam && seam<at+run.width) cuts.push_back(seam-at);
        std::sort(cuts.begin(),cuts.end());
        cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
        for (std::size_t j=1;j<cuts.size();++j) {
            int src=(run.source+cuts[j-1]+n-seam)%n,dst=(run.target+cuts[j-1]+n-seam)%n;
            pieces.push_back({src,dst,cuts[j]-cuts[j-1],src==dst?run.selected:dst>src,run.expandable});
        }
    }
    Order source(pieces.size()),target;
    std::iota(source.begin(),source.end(),0); target=source;
    std::sort(source.begin(),source.end(),[&](int i,int j){return pieces[i].source<pieces[j].source;});
    std::sort(target.begin(),target.end(),[&](int i,int j){return pieces[i].target<pieces[j].target;});
    int quota=0;
    for (auto t:pieces) if (t.selected) quota+=t.width;
    if (quota!=b) throw std::runtime_error("changed quota at a common cut");
    int best=10000;
    for (bool reflected:{false,true}) {
        if (reflected) {std::reverse(source.begin(),source.end()); std::reverse(target.begin(),target.end());}
        int area=0,price=0;
        for (int side:{0,1}) {
            Band band;
            int removed=0;
            const Order& from=side?target:source;
            const Order& to=side?source:target;
            for (int i:to) if ((pieces[i].selected!=reflected)!=bool(side)) {
                int passed=0,pos=0;
                for (int j:from) {
                    if (j==i) break;
                    if (!(removed&(1<<j))) passed+=pieces[j].width;
                    ++pos;
                }
                const auto& t=pieces[i];
                area+=passed*t.width;
                if (passed || !band.empty()) band.push_back({representative(t.width),representative(passed),pos,
                                                             t.expandable || t.width>4});
                removed|=1<<i;
            }
            price+=packets(band);
        }
        if (area!=b*(n-b)-q) throw std::runtime_error("changed adjacent area at a common cut");
        best=std::min(best,price);
        if (best<=limit) break;
    }
    return best;
}

class SingleGap {
    int singles;
    Packets& packets;
    std::ostream& unresolved;
    Core target{},width{};
    long long literal=0,cores=0,classes=0,closed=0;
    int largest=0;
    bool canonical() const {
        Core inv{};
        for (int i=0;i<7;++i) inv[target[i]]=i;
        for (bool invert:{false,true}) for (bool reflect:{false,true}) {
            auto order=invert?inv:target, w=width;
            if (invert) for (int i=0;i<7;++i) w[i]=width[target[i]];
            if (reflect) {
                std::reverse(order.begin(),order.end());
                for (int& x:order) x=6-x;
                std::reverse(w.begin(),w.end());
            }
            if (std::tie(order,w)<std::tie(target,width)) return false;
        }
        return true;
    }
    void prices(const std::vector<Piece>& core,int m,int q,int positive) {
        for (int e=-12;e<=12;++e) {
            int limit=q+e*e/4+4;
            if (limit>=allowance[singles]) continue;
            int difference=2*positive-m-e;
            for (int residue=0;residue<3;++residue) {
                int c=residue;
                while (c+difference<0 || 2*c+difference==0 || m+2*c+difference<21) c+=3;
                for (;;c+=3) {
                    int d=c+difference,n=m+c+d,b=positive+c;
                    bool growing=std::min(c,d)>=2;
                    ++classes;
                    int price=10000;
                    for (int flip:{0,1}) {
                        auto pieces=core;
                        int pos=m;
                        for (int side:{flip,1-flip}) {
                            int w=side?d:c;
                            if (w) {pieces.push_back({pos,pos,w,!side,growing}); pos+=w;}
                        }
                        Order seams{0,m,m+(flip?d:c)};
                        for (int i=1;i<m;++i) seams.push_back(i);
                        for (int seam:seams) {
                            price=std::min(price,cut_price(packets,pieces,n,b,seam%n,q,limit));
                            if (price<=limit) break;
                        }
                        if (price<=limit) break;
                    }
                    if (price<=limit) ++closed;
                    else {
                        unresolved<<q<<' '<<m<<' '<<b<<' '<<c+d<<' '<<growing;
                        for (int i:target) unresolved<<' '<<i;
                        for (int w:width) unresolved<<' '<<w;
                        unresolved<<'\n';
                    }
                    if (growing) break;
                }
            }
        }
    }
    void inspect(int m) {
        if (m<=12) return;
        Core dst{};
        int end=0;
        for (int i:target) {dst[i]=end; end+=width[i];}
        std::vector<Piece> core;
        int source=0,q=0,positive=0;
        for (int i=0;i<7;++i) {
            int d=dst[i]-source;
            if (!d) return;
            q+=width[i]*std::abs(d);
            for (int j=0;j<i;++j) if (dst[j]>dst[i]) q-=width[i]*width[j];
            core.push_back({source,dst[i],width[i],d>0,false});
            source+=width[i];
            if (d>0) positive+=width[i];
        }
        if (q<8 || q>allowance[singles]-5) return;
        ++literal;
        if (!canonical()) return;
        ++cores; largest=std::max(largest,m);
        prices(core,m,q,positive);
    }
    void enumerate(int at,int m,int units) {
        int remaining=7-at,needed=singles-units;
        int maximum=allowance[singles]-5+3;
        if (needed<0 || needed>remaining || m+2*remaining-needed>maximum) return;
        if (at==7) {inspect(m); return;}
        for (int w=1;w<=maximum-m;++w) {
            width[at]=w;
            enumerate(at+1,m+w,units+(w==1));
        }
    }
public:
    SingleGap(int units,Packets& prices,std::ostream& file):singles(units),packets(prices),unresolved(file) {}
    void run() {
        std::iota(target.begin(),target.end(),0);
        do {
            if (!target.front() || target.back()==6) continue;
            bool joined=false;
            for (int i=1;i<7;++i) joined|=target[i]==target[i-1]+1;
            if (!joined) enumerate(0,0,0);
        } while (std::next_permutation(target.begin(),target.end()));
        std::cout<<"Moving singletons "<<singles<<" literal orders "<<literal<<" core orbits "<<cores
                 <<" maximum support "<<largest<<" quota families "<<classes<<" packet sorts "<<closed
                 <<" residual "<<classes-closed<<'\n';
    }
};
}
#ifndef WRAPPED4_EIGHT_GAP_LIBRARY
int main(int argc,char** argv) {
    if (argc!=3) return 2;
    int s=std::stoi(argv[1]); if (s<0 || s>7) return 2;
    std::ofstream file(argv[2]); if (!file) return 1;
    Packets packets(9,"");
    eight_gap::SingleGap(s,packets,file).run();
    return file?0:1;
}
#endif
