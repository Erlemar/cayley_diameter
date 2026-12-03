// Restore group orders within the remaining adjacent distance of a colored projection.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_set>
#include <vector>
#include "twentyone_signed_window_screen.hpp"

bool covered_sharp_board(const int*,int);

namespace {
constexpr int size21=21,all_sites=(1<<21)-1;
using Perm=std::array<int,21>;
using Small=std::array<unsigned char,10>;
using Digits=std::uint64_t;

int delta21(int x,int y) {int d=std::abs(x-y);return std::min(d,21-d);}
int mirror21(int x) {return (30-x)%21;}
int parity21(const Perm& p) {
    int sign=0,seen=0;
    for (int x:p) {sign^=__builtin_popcount(unsigned(seen>>(x+1)))&1;seen|=1<<x;}
    return sign;
}
int adjacent21(const Perm& p) {
    Perm d{},frequency{};
    int total=0;
    for (int i=0;i<21;++i) {d[i]=(p[i]-i+21)%21;total+=d[i];++frequency[d[i]];}
    if (total%21) throw std::logic_error("Nonintegral winding");
    int count=total/21,cut=20;
    while (cut>0 && frequency[cut]<count) count-=frequency[cut--];
    for (int i=0;i<21;++i) {
        if (d[i]>cut) d[i]-=21;
        else if (d[i]==cut && count) {d[i]-=21;--count;}
        d[i]+=i;
    }
    int cost=0;
    for (int i=0;i<21;++i) for (int j=i+1;j<21;++j) cost+=d[j]<d[i] || d[j]>d[i]+21;
    return cost;
}

struct InternalOrder { Small position{};int sign=0; };
using Levels=std::vector<std::vector<InternalOrder>>;
Levels generate(int length,int depth) {
    Levels lists(depth+1);
    std::vector<Digits> front,next;
    std::unordered_set<Digits> seen;
    for (int a=0;a<length;++a) {
        Digits p=0;
        for (int j=0;j<length;++j) p|=Digits((a-j+length)%length)<<(4*j);
        front.push_back(p);seen.insert(p);
    }
    for (int z=0;z<=depth;++z) {
        for (Digits p:front) {
            InternalOrder order;
            int prior=0;
            for (int j=0;j<length;++j) {
                int v=(p>>(4*j))&15;
                order.position[v]=j;
                order.sign^=__builtin_popcount(unsigned(prior>>(v+1)))&1;
                prior|=1<<v;
            }
            lists[z].push_back(order);
            if (z==depth) continue;
            for (int i=0;i<length;++i) {
                int j=(i+1)%length;
                Digits diff=((p>>(4*i))^(p>>(4*j)))&15;
                Digits q=p^(diff<<(4*i))^(diff<<(4*j));
                if (seen.insert(q).second) next.push_back(q);
            }
        }
        front.swap(next);
        next.clear();
    }
    return lists;
}

struct Assignment {Small sites{};unsigned char travel=0,mirror_travel=0,sign=0;};
struct FilteredOrder {Assignment order;int first,last;};
struct Stats {std::uint64_t splits=0,joined=0,marked=0,inside=0,charts=0,open=0;};
class Search {
    int cap,budget,minimum;
    bool endpoints;
    SignedWindowScreen screen;
    Levels red,blue;
    std::vector<Stats> counts;

    static Small ordered_sites(int mask) {
        Small sites{};
        int length=0;
        for (;mask;mask&=mask-1) sites[length++]=__builtin_ctz(unsigned(mask));
        return sites;
    }
    static Assignment place(const InternalOrder& order,const Small& sites,int length,int start) {
        Assignment q;
        q.sign=order.sign;
        for (int i=0;i<length;++i) {
            int x=sites[order.position[i]];
            q.sites[i]=x;
            q.travel+=delta21(start+i,x);
            q.mirror_travel+=delta21(mirror21(start+i),x);
        }
        return q;
    }
    static std::vector<std::vector<Assignment>> assign(const Levels& levels,int mask,int start,int depth) {
        std::vector<std::vector<Assignment>> result(depth+1);
        auto sites=ordered_sites(mask);
        int length=__builtin_popcount(unsigned(mask));
        for (int k=0;k<=depth;++k) for (const auto& order:levels[k]) {
            result[k].push_back(place(order,sites,length,start));
        }
        return result;
    }
public:
    Search(const char* graph,int sign_cap,int radius,int low,bool use_endpoints)
        :cap(sign_cap),budget(radius),minimum(low),endpoints(use_endpoints),screen(graph,cap),
         red(generate(10,budget-low)),blue(generate(9,budget-low)),counts(budget+1) {}

    void process(int layer,int mask,int a,int b) {
        if (layer<minimum || layer>budget || a<0 || a>=21 || b<0 || b>=21 || a==b ||
            mask<0 || mask>all_sites || (mask&((1<<a)|(1<<b))) || __builtin_popcount(unsigned(mask))!=10)
            throw std::runtime_error("Invalid projected state");
        auto& row=counts[layer];++row.splits;
        int other=all_sites^mask^(1<<a)^(1<<b),slack=budget-layer;
        Perm p{},inverse{},relative{};
        p[10]=a;p[20]=b;
        int i=0;
        for (int bits=mask;bits;bits&=bits-1) p[i++]=__builtin_ctz(unsigned(bits));
        i=11;
        for (int bits=other;bits;bits&=bits-1) p[i++]=__builtin_ctz(unsigned(bits));
        int need=parity21(p)^(cap&1);
        auto red_sites=ordered_sites(mask);
        int fixed=delta21(10,a)+delta21(20,b), fixed_ref=delta21(20,a)+delta21(10,b);
        const int lo=cap==37?124:135,hi=cap==37?183:179;
        std::vector<std::vector<FilteredOrder>> possible(slack+1);
        std::array<std::array<int,21>,21> base{},front{},back{};
        for (int site=0;site<21;++site) {
            base[site].fill(-1);
            front[site].fill(-1);
            back[site].fill(-1);
        }
        int left_depth=slack+1;
        for (int x=0;x<=slack;++x) for (const auto& order:red[x]) {
            int first=red_sites[order.position[0]],last=red_sites[order.position[9]];
            auto& allowed=base[first][last];
            if (allowed<0) allowed=screen.pass(0,mask,first,last,a,b);
            if (!allowed) continue;
            int allowed_first=other,allowed_last=other;
            if (endpoints) {
                int second=red_sites[order.position[1]],penultimate=red_sites[order.position[8]];
                int& f=front[first][second];
                if (f<0) {
                    f=0;
                    for (int bits=other;bits;bits&=bits-1) {
                        int z=__builtin_ctz(unsigned(bits));
                        if (screen.pass(1,mask^(1<<first)^(1<<a),second,a,z,first) &&
                            screen.pass(11,other|(1<<b),z,b,first,a)) f|=1<<z;
                    }
                }
                if (!f) continue;
                int& g=back[last][penultimate];
                if (g<0) {
                    g=0;
                    for (int bits=other;bits;bits&=bits-1) {
                        int z=__builtin_ctz(unsigned(bits));
                        if (screen.pass(20,mask^(1<<last)^(1<<b),b,penultimate,last,z) &&
                            screen.pass(10,other|(1<<a),a,z,b,last)) g|=1<<z;
                    }
                }
                allowed_first=f;allowed_last=g;
            }
            if (!allowed_first || !allowed_last) continue;
            possible[x].push_back({place(order,red_sites,10,0),allowed_first,allowed_last});
            left_depth=std::min(left_depth,x);
        }
        if (left_depth>slack) return;
        auto right=assign(blue,other,11,slack-left_depth);
        for (int x=left_depth;x<=slack;++x) for (const auto& candidate:possible[x]) {
            const auto& u=candidate.order;
            std::copy_n(u.sites.begin(),10,p.begin());
            for (int y=0;y<=slack-x;++y) for (const auto& v:right[y]) {
                if (!(candidate.first&(1<<v.sites[0])) || !(candidate.last&(1<<v.sites[8]))) continue;
                if ((u.sign^v.sign)!=need || u.mirror_travel+v.mirror_travel+fixed_ref>2*budget) continue;
                int travel=u.travel+v.travel+fixed;
                if (travel<lo || travel>hi) continue;
                ++row.joined;
                std::copy_n(v.sites.begin(),9,p.begin()+11);
                if (!screen.all(p)) continue;
                for (int j=0;j<21;++j) {inverse[p[j]]=j;relative[j]=mirror21(p[j]);}
                if (!screen.all(inverse)) continue;
                ++row.marked;
                if (adjacent21(relative)>budget) continue;
                ++row.inside;
                int area=adjacent21(p);
                if (area>=100 || area<=(cap==37 ? 77 : 80)) continue;
                ++row.charts;
                if (!covered_sharp_board(p.data(),cap)) {
                    ++row.open;
                    std::cout<<"Unpriced";
                    for (int x:p) std::cout<<' '<<x;
                    std::cout<<'\n';
                }
            }
        }
    }
    bool report() const {
        std::uint64_t misses=0;
        for (int i=minimum;i<=budget;++i) {
            const auto& s=counts[i];
            std::cout<<"Restore "<<i<<" splits "<<s.splits<<" joined "<<s.joined<<" marked "<<s.marked
                     <<" inside "<<s.inside<<" charts "<<s.charts<<" open "<<s.open<<std::endl;
            misses+=s.open;
        }
        return !misses;
    }
};
}

int main(int argc,char** argv) {
    if (argc!=6 && (argc!=7 || std::string(argv[6])!="--endpoints")) return 2;
    int cap=std::stoi(argv[2]),radius=std::stoi(argv[3]),low=std::stoi(argv[4]);
    if ((cap!=37 && cap!=38) || radius<low || low<0 || radius-low>16) return 2;
    Search search(argv[1],cap,radius,low,argc==7);
    std::ifstream in(argv[5]);
    int d,m,a,b;
    while (in>>d>>m>>a>>b) if (d<=radius) search.process(d,m,a,b);
    if (!in.eof()) return 2;
    return search.report()?0:1;
}
