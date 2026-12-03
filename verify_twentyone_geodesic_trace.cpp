// Count closed walks through all translated half intervals, retaining only
// omissions compatible with distinct ranks relative to the starting mask.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
using Wide=unsigned __int128;
int pop(int x) { return __builtin_popcount(unsigned(x)); }
int next(int &s) { int x=__builtin_ctz(unsigned(s)); s&=s-1; return x; }
struct Edges { int sites=0, negative=0; std::array<int,21> dest{}; };
struct Vertex { int mask,weight,priority,raw_index; std::array<Edges,2> edge{}; };
struct Paths { std::uint32_t all=0; std::int32_t signed_sum=0; };
struct Layer {
    std::vector<Paths> ways;
    std::vector<int> active;
    explicit Layer(std::size_t n):ways(n) {}
    void clear() {
        for (int i:active) ways[i]={};
        active.clear();
    }
    void start(int i) { clear(); ways[i]={1,1}; active.push_back(i); }
};
#include "twentyone_midpoint_inverse.hpp"
#include "twentyone_trace_four_marks.hpp"
struct Graph {
    int n,h,all;
    std::vector<Vertex> nodes;
    std::unique_ptr<MidpointInverse> middle;
    std::unique_ptr<TraceFourMarks> marks;
    Graph(int size,const char *path,int low=-1,int high=-1,const char *marked=nullptr,int length=0,bool joint=false)
        :n(size),h(size/2),all((1<<size)-1) {
        if (low>=0) middle=std::make_unique<MidpointInverse>(n,low,high);
        std::vector<int> id(all+1,-1), steps(all+1),priorities(all+1,-1),raw_indices(all+1,-1);
        std::vector<std::array<int,21>> ends;
        std::ifstream in(path);
        int m,mirror,links,index=0;
        while (in>>m>>mirror>>links) {
            if (m<0 || m>all || pop(m)!=h || (links&m)) throw std::runtime_error("invalid mask");
            steps[m]=links;
            raw_indices[m]=index;
            priorities[m]=std::min(index++,mirror);
            int pair;
            if (middle || marked) ends.emplace_back();
            for (int bits=m;bits;) {
                int a=next(bits);
                if (!(in>>pair)) throw std::runtime_error("missing endpoints");
                if (middle || marked) ends.back()[a]=pair;
            }
        }
        if (!in.eof()) throw std::runtime_error("invalid graph");
        std::vector<int> reflected(all+1);
        for (int mask=1;mask<=all;++mask) {
            int bit=__builtin_ctz(unsigned(mask));
            reflected[mask]=reflected[mask&(mask-1)]|(1<<((h-1-bit+n)%n));
        }
        for (int mask=0;mask<=all;++mask) if (steps[mask] && steps[reflected[mask]]) {
            id[mask]=int(nodes.size());
            int weight=mask==reflected[mask]?1:(mask<reflected[mask]?2:0);
            nodes.push_back({mask,weight,priorities[mask],raw_indices[mask],{}});
        }
        for (std::size_t i=0;i<nodes.size();++i) {
            m=nodes[i].mask;
            int cross=0;
            for (int bits=m;bits;) cross+=pop((all^m)&((1<<next(bits))-1));
            for (int bs=steps[m];bs;) {
                int z=next(bs),other=all^m^(1<<z),j=id[relative(other,h)];
                if (j<0) continue;
                // Reflecting the board reverses this directed edge. Its
                // omitted site in the reflected source coordinates is -2-z.
                int rz=(n-2-z+n)%n;
                if (!(steps[reflected[nodes[j].mask]]&(1<<rz))) continue;
                int wrapped=pop(other&((1<<h)-1));
                bool neg=(cross+pop(other>>(z+1))+wrapped*(h-wrapped))%2;
                auto put=[neg](Edges &e,int at,int to) {
                    e.sites|=1<<at;
                    if (neg) e.negative|=1<<at;
                    e.dest[at]=to;
                };
                put(nodes[i].edge[0],z,j);
                put(nodes[j].edge[1],(z+n-h)%n,int(i));
            }
        }
        if (marked) marks=std::make_unique<TraceFourMarks>(n,length,marked,nodes,id,reflected,ends);
        if (joint && (!middle || !marks)) throw std::runtime_error("inverse four-site table requires a marked midpoint");
        if (joint) middle->fill_marked(nodes,*marks);
        else if (middle) middle->fill(nodes,ends);
    }
    int relative(int mask,int offset) const {
        return (mask>>offset)|((mask&((1<<offset)-1))<<(n-offset));
    }
    int permitted(int root,int t,int dir) const {
        int shift=(t*h)%n;
        if (dir && shift) shift=n-shift;
        int mask=relative(nodes[root].mask,shift);
        return t%2?mask:all^mask;
    }
    template<bool minimum> void grow(const Layer &from,Layer &to,int allowed,int dir,int threshold) const {
        to.clear();
        for (int i:from.active) {
            const auto &e=nodes[i].edge[dir];
            Paths p=from.ways[i];
            for (int s=e.sites&allowed;s;) {
                int z=next(s),j=e.dest[z];
                if constexpr (minimum) if (nodes[j].priority<threshold) continue;
                auto &q=to.ways[j];
                if (!q.all) to.active.push_back(j);
                q.all+=p.all;
                q.signed_sum+=(e.negative&(1<<z))?-p.signed_sum:p.signed_sum;
            }
        }
    }
    template<bool minimum> void marked_start(int root,int dir,Layer &out) const {
        std::array<int,11> vertices{},omitted{},allowed{},origins{};
        vertices[0]=root;
        for (int t=0;t<marks->length;++t) {
            allowed[t]=permitted(root,t,dir);
            origins[t]=((dir?n-h:h)*t)%n;
        }
        out.clear();
        auto visit=[&](auto &&self,int t,int sign)->void {
            if (t==marks->length) {
                int i=vertices[t];
                auto &v=out.ways[i];
                if (!v.all) out.active.push_back(i);
                ++v.all; v.signed_sum+=sign;
                return;
            }
            const auto &edge=nodes[vertices[t]].edge[dir];
            for (int bits=edge.sites&allowed[t];bits;) {
                int z=next(bits),j=edge.dest[z];
                if constexpr (minimum) if (nodes[j].priority<nodes[root].priority) continue;
                vertices[t+1]=j;
                omitted[t]=(origins[t]+z)%n;
                if (t>=3) {
                    int a=omitted[t-3],b=omitted[t],c=omitted[t-2],last=omitted[t-1];
                    if (dir) {std::swap(a,b); std::swap(c,last);}
                    if (!marks->permits(vertices[t-1],origins[t-1],a,b,c,last)) continue;
                }
                self(self,t+1,(edge.negative&(1<<z))?-sign:sign);
            }
        };
        visit(visit,0,1);
    }
    template<bool minimum> std::array<std::uint64_t,2> rooted(int root,std::array<Layer,3> &pool) const {
        Layer *left=&pool[0], *right=&pool[1], *spare=&pool[2];
        if (marks) {marked_start<minimum>(root,0,*left); marked_start<minimum>(root,1,*right);}
        else {left->start(root); right->start(root);}
        for (int t=marks?marks->length:0;t<h;++t) {
            grow<minimum>(*left,*spare,permitted(root,t,0),0,nodes[root].priority); std::swap(left,spare);
            grow<minimum>(*right,*spare,permitted(root,t,1),1,nodes[root].priority); std::swap(right,spare);
        }
        std::int64_t total=0,difference=0;
        int allowed=permitted(root,h,1);
        for (int i:right->active) {
            const auto &e=nodes[i].edge[1];
            Paths p=right->ways[i];
            for (int s=e.sites&allowed;s;) {
                int z=next(s);
                int j=e.dest[z];
                auto q=left->ways[j];
                if (!q.all) continue;
                if (middle) {
                    // Right is at origin k and left is at origin -k. The
                    // connecting omission is expressed in right coordinates.
                    int k=n/4;
                    if (!middle->permits(nodes[root].mask,relative(nodes[j].mask,k),
                                         relative(nodes[i].mask,n-k),(z+k)%n,
                                         minimum?nodes[root].priority:-1)) continue;
                }
                total+=std::int64_t(p.all)*q.all;
                std::int64_t term=std::int64_t(p.signed_sum)*q.signed_sum;
                difference+=(e.negative&(1<<z))?-term:term;
            }
        }
        if (total<std::abs(difference) || (total-difference)%2) throw std::runtime_error("invalid signed count");
        return {std::uint64_t((total+difference)/2),std::uint64_t((total-difference)/2)};
    }
};
std::string decimal(Wide v) {
    std::string s;
    do { s+=char('0'+v%10); v/=10; } while (v);
    std::reverse(s.begin(),s.end()); return s;
}
}
#ifndef WRAPPED4_GEODESIC_TRACE_LIBRARY
int main(int argc,char **argv) {
    if (argc<6 || (argc-6)%3) return 2;
    int n=std::stoi(argv[1]),threads=std::stoi(argv[5]);
    if (n<3 || n>21 || n%2==0 || threads<=0) return 2;
    int low=-1,high=-1,length=0;
    const char *marked=nullptr;
    for (int i=6;i<argc;i+=3) {
        std::string option=argv[i];
        if (option=="--middle" && low<0) {low=std::stoi(argv[i+1]); high=std::stoi(argv[i+2]);}
        else if (option=="--marks" && !marked) {marked=argv[i+1]; length=std::stoi(argv[i+2]);}
        else return 2;
    }
    Graph g(n,argv[2],low,high,marked,length);
    bool anchored=std::string(argv[3])=="--roots";
    std::vector<int> requested;
    if (anchored) {
        std::ifstream input(argv[4]);
        int m;
        while (input>>m) requested.push_back(m);
        if (!input.eof() || requested.empty()) return 2;
    }
    int lo=anchored?0:std::stoi(argv[3]),hi=anchored?int(requested.size()):std::stoi(argv[4]);
    if (hi==-1) hi=int(g.nodes.size());
    if (lo<0 || lo>=hi || (!anchored && hi>int(g.nodes.size()))) return 2;
    std::atomic<int> cursor{lo};
    std::vector<std::array<Wide,2>> totals(threads);
    std::vector<std::array<std::uint64_t,2>> branch(requested.size());
    auto solve=[&](int worker) {
        auto k=g.nodes.size();
        std::array<Layer,3> pool{Layer(k),Layer(k),Layer(k)};
        for (;;) {
            int root=cursor++;
            if (root>=hi) return;
            if (anchored) {
                auto it=std::lower_bound(g.nodes.begin(),g.nodes.end(),requested[root],
                                         [](const Vertex &v,int mask){return v.mask<mask;});
                if (it!=g.nodes.end() && it->mask==requested[root])
                    branch[root]=g.rooted<true>(int(it-g.nodes.begin()),pool);
                continue;
            }
            int weight=g.nodes[root].weight;
            if (!weight) continue;
            auto value=g.rooted<false>(root,pool);
            for (int p:{0,1}) totals[worker][p]+=weight*value[p];
        }
    };
    std::vector<std::thread> team;
    for (int w=1;w<threads;++w) team.emplace_back(solve,w);
    solve(0);
    for (auto &t:team) t.join();
    if (anchored) {
        for (int i=0;i<hi;++i) std::cout<<requested[i]<<' '<<branch[i][0]<<' '<<branch[i][1]<<'\n';
        return 0;
    }
    Wide even=0,odd=0;
    for (auto t:totals) {even+=t[0];odd+=t[1];}
    std::cout<<"Roots "<<lo<<' '<<hi<<" of "<<g.nodes.size()<<" even "<<decimal(even)<<" odd "<<decimal(odd)<<'\n';
}
#endif
