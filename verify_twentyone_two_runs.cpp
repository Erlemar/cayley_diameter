// Test two disjoint increasing rank intervals with arbitrary exterior labels.
#define WRAPPED4_AGREEING_LIBRARY
#include "verify_twentyone_agreeing_run.cpp"
#include "twentyone_neighbor_masks.hpp"
#include <filesystem>
#include <unordered_set>

namespace {
#include "verify_twentyone_pair_restrictions.hpp"
#include "twentyone_five_boundary_windows.hpp"
#include "twentyone_run_mask_domains.hpp"
enum class BoundaryChecks { None, Marks, Inverse, Both, Root };
// One site turn from an odd straight run covered by (671), (684), (798)
// or AGY-11. Entries are relative to the first of the consecutive ranks.
struct EvenRunNeighbors {
    struct Node {
        std::array<int,n> next{};
        bool sorted=false;
    };
    std::vector<Node> tree{1};
    explicit EvenRunNeighbors(bool all_fives=false) {
        const int bound[]={0,0,0,5,6,all_fives?10:8,9,10};
        const int expected[]={0,0,0,103,159,all_fives?315:257,343,441};
        for (int h=3;h<=(all_fives?5:7);++h) {
            int patterns=0;
            for (int e=-bound[h];e<=bound[h];++e) for (int s=0;s<n;++s) for (int dir:{-1,1}) {
                int node=0;
                for (int i=0;i<h;++i) {
                    int x=norm(e+i),local=norm(x-s);
                    int site=local<4?norm(s+(local+dir+4)%4):x;
                    int child=tree[node].next[site];
                    if (!child) {
                        child=int(tree.size());
                        tree[node].next[site]=child;
                        tree.emplace_back();
                    }
                    node=child;
                }
                if (!tree[node].sorted) {tree[node].sorted=true;++patterns;}
            }
            if (patterns!=expected[h]) throw std::logic_error("Unexpected one-turn run population");
        }
    }
    bool contains(const Placement& p,int changed) const {
        for (int off=0;off<7;++off) {
            int start=norm(changed-off),node=0;
            for (int i=0;i<7;++i) {
                int x=p[norm(start+i)];
                if (x<0) break;
                node=tree[node].next[norm(x-start)];
                if (!node) break;
                if (i>=off && tree[node].sorted) return true;
            }
        }
        return false;
    }
};

// Keep the prescribed triple fixed while a single physical turn creates an
// odd straight four at magnitude eight or nine. Equation (1041) prices the result.
struct ProtectedTripleFour {
    using Starts = std::array<std::unordered_set<int>, n>;
    std::array<Starts, 2> patterns;

    explicit ProtectedTripleFour(int displacement) {
        for (int inverse : {0, 1}) {
            int start = inverse ? displacement : 0;
            int site = inverse ? 0 : displacement;
            int ranks = left(7, start), sites = left(7, site);
            for (int r = 0; r < n; ++r) for (int d : {-9, -8, 8, 9}) {
                if ((left(15,r) & ranks) || (left(15,norm(r+d)) & sites)) continue;
                for (int turn = 0; turn < n; ++turn) {
                    if (left(15,turn) & sites) continue;
                    for (int dir : {-1, 1}) {
                        Placement p;
                        p.fill(-1);
                        for (int j = 0; j < 3; ++j) p[norm(start+j)] = norm(site+j);
                        int key = 0;
                        for (int j = 0; j < 4; ++j) {
                            int x = norm(r+d+j), offset = norm(x-turn);
                            if (offset < 4) x = norm(turn + (offset+dir+4)%4);
                            p[norm(r+j)] = x;
                            key = (key << 5) + x;
                        }
                        bool second = false;
                        for (int a = 0; a < n; ++a) if (a != start && p[a] >= 0 &&
                            p[norm(a+1)] == norm(p[a]+1) && p[norm(a+2)] == norm(p[a]+2))
                            second = true;
                        if (!second) patterns[inverse][r].insert(key);
                    }
                }
            }
            if (displacement == 10) {
                size_t total = 0;
                for (const auto& choices : patterns[inverse]) total += choices.size();
                if (total != 267) throw std::logic_error("Wrong protected four count");
            }
        }
    }
    bool contains(const Placement& p, int changed, bool inverse) const {
        for (int i = 0; i < 4; ++i) {
            int r = norm(changed-i);
            if (patterns[inverse][r].empty()) continue;
            int key = 0;
            for (int j = 0; j < 4; ++j) {
                int x = p[norm(r+j)];
                if (x < 0) {key = -1; break;}
                key = (key << 5) + x;
            }
            if (key >= 0 && patterns[inverse][r].count(key)) return true;
        }
        return false;
    }
};
struct TwoRuns : AgreeingRun {
    using AgreeingRun::AgreeingRun;
    struct Cut {
        int origin=0;
        bool inverse=false;
        std::uint64_t size=UINT64_MAX;
        std::vector<int> masks;
    };
    std::array<int,n> arcs{};
    std::vector<int> order;
    std::uint64_t nodes=0;
    int origin=0;
    PairRestrictions restrictions;
    bool strengthened=false;
    BoundaryChecks boundary=BoundaryChecks::None;
    InversePrefixes inverse_prefix;
    ForwardMasks forward;
    RootProjection projected;
    std::unique_ptr<RunMaskDomains> domains;
    bool emit_unpriced = false;
    bool report_domain_terminals = false;
    bool unfixed_window = false;
    bool early_anchors = false;
    bool even_triple_pair = false;
    bool unique_triple = false;
    std::unique_ptr<ProtectedTripleFour> protected_four;
    std::unique_ptr<EvenRunNeighbors> run_neighbors;
    std::unique_ptr<RankTurnMasks> lower_windows;
    RankTurnMasks::Tests rank_tests;
    Placement rank_images{};
    int pins=0;
    bool inverted_cell = false;
    std::uint64_t unpriced = 0;

    bool known(int rank) const {
        const int odd_need[11]={3,3,3,3,3,3,4,5,6,7,7};
        const int even_need[11]={3,3,3,3,3,3,4,4,5,6,6};
        int d=distance(rank,pos[rank]);
        if (protected_four && (protected_four->contains(pos, rank, inverted_cell) ||
                               protected_four->contains(labels, pos[rank], !inverted_cell))) return true;
        if (run_neighbors && (run_neighbors->contains(pos,rank) ||
                              run_neighbors->contains(labels,pos[rank]))) return true;
        int need=(cap==37?odd_need:even_need)[d],length=1;
        if (even_triple_pair) need=d<=(lower_windows?8:7)?3:4;
        for (int sign:{-1,1}) for (int j=1;j<need;++j) {
            if (pos[norm(rank+sign*j)]!=norm(pos[rank]+sign*j)) break;
            if (++length==need) return true;
        }
        return false;
    }
    Cut choose(int assigned,int used) {
        static const std::array<int,12> factorial{1,1,2,6,24,120,720,5040,40320,362880,3628800,39916800};
        Cut best;
        for (int inverse:{0,1}) {
            const Placement &p=inverse?labels:pos;
            int fixed=inverse?used:assigned, free=full^(inverse?assigned:used);
            for (int o=0;o<n;++o) {
                int forced=0;
                for (int ranks=arcs[o]&fixed;ranks;) forced|=bit(p[next(ranks)]);
                int need=10-pc(forced);
                Cut test{o,bool(inverse),0,{}};
                for (int sub=free;;sub=(sub-1)&free) {
                    if (pc(sub)==need) {
                        int m=right(forced|sub,o);
                        if (index[m]>=0 && graph[index[m]].next && possible(m,o,p))
                            test.masks.push_back(forced|sub);
                    }
                    if (!sub) break;
                }
                test.size=test.masks.size()*std::uint64_t(factorial[need])*factorial[pc(free)-need];
                if (!test.size) return test;
                if (test.size<best.size) best=std::move(test);
            }
        }
        return best;
    }
    void schedule(int assigned) {
        order.clear();
        while (assigned!=full) {
            int best=-1,score=-1;
            for (int remaining=full^assigned;remaining;) {
                int rank=next(remaining),v=0;
                for (int o=0;o<n;++o) if (arcs[o]&bit(rank)) v+=1<<pc(arcs[o]&assigned);
                int relative=norm(rank-origin);
                if (relative==0 || relative==9 || relative==10 || relative==20) v+=4096;
                if (v>score) {score=v; best=rank;}
            }
            order.push_back(best);
            assigned|=bit(best);
        }
    }
    bool nine_completes(int root,int used,int depth) {
        for (auto [o,r]:restrictions.nine[depth]) {
            int fixed=0;
            for (int ranks=arcs[o]^bit(r);ranks;) fixed|=bit(pos[next(ranks)]);
            int domain=(arcs[origin]&bit(r))?root:full^root;
            bool found=false;
            for (int sites=domain&~used;sites && !found;) {
                int x=next(sites);pos[r]=x;
                found=possible(right(fixed|bit(x),o),o,pos);
            }
            pos[r]=-1;
            if (!found) return false;
        }
        return true;
    }
    bool slides(int root) const {
        for (int direction:{-1,1}){
            int mask=root;
            for(int i=1;i<=10;++i){
                int o=norm(origin+i*direction);
                int leave=pos[norm(o+(direction==1?-1:10))],enter=pos[norm(o+(direction==1?9:0))];
                if(leave<0 || enter<0)break;
                if(!(mask&bit(leave)) || (mask&bit(enter)))return false;
                mask^=bit(leave)|bit(enter);
                if(!possible(right(mask,o),o,pos))return false;
            }
        }
        return true;
    }
    void search(int root,int assigned,int used,int joins,int d,int links,int paid) {
        ++nodes;
        if (joins>=10 || (strengthened && (restrictions.sorted[links] ||
            !restrictions.travel(full^used,root,paid,cap) || !nine_completes(root,used,d))) ||
            !possible(right(root,origin),origin,pos) ||
            (boundary>=BoundaryChecks::Inverse && !slides(root)) || !passes(pos,assigned) || !passes(labels,used)) return;
        if (assigned==full) {
            int sign=0,seen=0,travel=0;
            for (int r=0;r<n;++r) {
                int x=pos[r];
                sign^=pc(seen>>(x+1))&1; seen|=bit(x);
                travel+=distance(r,x);
            }
            if (sign!=cap%2 || travel<(sign?124:135) || travel>(sign?183:179)) return;
            ++terminals;
            if(lower_windows) {
                const auto& board=inverted_cell?labels:pos;
                std::cout<<"TERM";for(int x:board)std::cout<<' '<<x;std::cout<<'\n';
                if(!covered_sharp_board(labels.data(),cap) && !covered_sharp_board(pos.data(),cap)) {
                    ++unpriced;
                    std::cout<<"OPEN";for(int x:board)std::cout<<' '<<x;std::cout<<'\n';
                }
                return;
            }
            if (!covered_sharp_board(labels.data(),cap)) {
                for (int x:labels) std::cerr<<x<<' ';
                throw std::runtime_error("Unpriced paired-run terminal");
            }
            return;
        }
        int r=order[d],domain=(arcs[origin]&bit(r))?root:full^root;
        if(lower_windows)domain&=~lower_windows->forbidden(rank_tests[pins+d+1],root,pins+d+1,rank_images);
        for (int sites=domain&~used;sites;) {
            int x=next(sites);
            if(lower_windows)rank_images[pins+d]=x;
            pos[r]=x; labels[x]=r;
            bool before=pos[norm(r-1)]==norm(x-1),after=pos[norm(r+1)]==norm(x+1);
            int add=before+after,extended=links;
            if (strengthened) extended|=(before?bit(norm(r-1)):0)|(after?bit(r):0);
            if ((boundary<BoundaryChecks::Inverse || inverse_prefix.step(d,x)) &&
                (boundary<BoundaryChecks::Root || projected.step(d,x)) &&
                (boundary<BoundaryChecks::Both || forward.step(d,x)) &&
                !known(r) && !common_interval(r,1) && !common_interval(r,-1))
                search(root,assigned|bit(r),used|bit(x),joins+add,d+1,extended,paid+(strengthened?distance(r,x):0));
            labels[x]=pos[r]=-1;
        }
    }
    void search_domains(int root,int assigned,int used,int depth,int links,int paid){
        ++nodes;
        if(restrictions.sorted[links] || (root>=0 && !possible(right(root,origin),origin,pos)) ||
           !passes(pos,assigned) || !passes(labels,used))return;
        if(assigned==full){
            int sign=0,seen=0;
            for(int x:pos){sign^=pc(seen>>(x+1))&1;seen|=bit(x);}
            if(sign!=cap%2 || paid<(sign?124:135) || paid>(sign?183:179))return;
            ++terminals;
            if (even_triple_pair || report_domain_terminals) {
                std::cout << "TERM";
                for (int x : (inverted_cell ? labels : pos)) std::cout << ' ' << x;
                std::cout << '\n';
            }
            if(!covered_sharp_board(labels.data(),cap)){
                if (!emit_unpriced) {
                    for(int x:labels)std::cerr<<x<<' ';
                    throw std::runtime_error("Unpriced run terminal");
                }
                ++unpriced;
                std::cout << "OPEN";
                for (int x : (inverted_cell ? labels : pos)) std::cout << ' ' << x;
                std::cout << std::endl;
            }
            return;
        }
        int r=domains->choose(depth,full^assigned,full^used,paid,cap,order);
        if(r<0)return;
        for(int bits=domains->allowed[r];bits;){
            int x=next(bits);
            pos[r]=x;labels[x]=r;
            int extended=links;
            if(pos[norm(r-1)]==norm(x-1))extended|=bit(norm(r-1));
            if(pos[norm(r+1)]==norm(x+1))extended|=bit(r);
            if(!restrictions.sorted[extended] && !known(r) && !common_interval(r,1) &&
               !common_interval(r,-1) && domains->step(*this,depth,r,x))
                search_domains(root,assigned|bit(r),used|bit(x),depth+1,extended,paid+distance(r,x));
            pos[r]=labels[x]=-1;
        }
    }
    void certify(int width,int other,int displacement,int second,int offset,int third=-1,int third_offset=0,int third_width=0) {
        if (second<width || second>n-other || displacement<0 || displacement>=n || offset<0 || offset>=n)
            throw std::runtime_error("Invalid placement");
        inverted_cell=false;
        if (unique_triple) protected_four=std::make_unique<ProtectedTripleFour>(displacement);
        int used=initialize(width,displacement),assigned=bit(width)-1;
        for (int i=0;i<other;++i) {
            int r=second+i,x=norm(r+offset);
            if (used&bit(x)) throw std::runtime_error("Overlapping site intervals");
            pos[r]=x; labels[x]=r;
            assigned|=bit(r); used|=bit(x);
        }
        if (third>=0) {
            if (third<width || third_width<1 || third>n-third_width || third_offset<0 || third_offset>=n)
                throw std::runtime_error("Invalid third interval");
            for (int i=0;i<third_width;++i) {
                int r=third+i,x=norm(r+third_offset);
                if ((assigned&bit(r)) || (used&bit(x))) throw std::runtime_error("Overlapping third interval");
                pos[r]=x;labels[x]=r;assigned|=bit(r);used|=bit(x);
            }
        }
        for (int o=0;o<n;++o) arcs[o]=left(1023,o);
        nodes=terminals=unpriced=0;
        bool anchored=false;
        if(early_anchors){
            int links=0;
            for(int b=assigned;b;){
                int r=next(b);
                if(pos[norm(r+1)]==norm(pos[r]+1))links|=bit(r);
                anchored=anchored||known(r)||common_interval(r,1);
            }
            anchored=anchored||restrictions.sorted[links]||!passes(pos,assigned)||!passes(labels,used);
        }
        Cut best;
        if(anchored)best.size=0;
        else best=choose(assigned,used);
        inverted_cell=best.inverse;
        if (best.size) {
            if (best.inverse) {std::swap(labels,pos); std::swap(assigned,used);}
            origin=best.origin;
            schedule(assigned);
            if(lower_windows) {
                std::vector<int> ranks;
                for(int b=assigned;b;) {
                    int r=next(b);rank_images[ranks.size()]=pos[r];ranks.push_back(r);
                }
                pins=int(ranks.size());ranks.insert(ranks.end(),order.begin(),order.end());
                rank_tests=lower_windows->prepare(arcs[origin],ranks);
            }
            if(domains)domains->build(*this,assigned,used);
            else if(boundary>=BoundaryChecks::Inverse){
                inverse_prefix.build(*this,assigned,order,origin);
                if(boundary>=BoundaryChecks::Both)forward.build(*this,assigned,used,order);
                if(boundary==BoundaryChecks::Root)projected.build(forward,assigned,used,order,origin);
            }
            int joins=0,links=0;
            for (int bits=assigned;bits;) {
                int r=next(bits);
                if (pos[norm(r+1)]==norm(pos[r]+1)) {++joins;links|=bit(r);}
            }
            if (strengthened) restrictions.prepare(used,assigned,pos,order,arcs,origin);
            bool closed=joins>=10;
            for (int bits=assigned;bits && !closed;) {
                int r=next(bits);
                closed=known(r)||common_interval(r,1);
            }
            int done=0;
            if (!closed && unfixed_window) {
                if(domains->start_unfixed())search_domains(-1,assigned,used,0,links,restrictions.total_known);
            } else if (!closed) for (int m:best.masks){
                if(lower_windows) {
                    bool skip=lower_windows->forbidden(rank_tests[0],m,0,rank_images)!=0;
                    for(int i=1;i<=pins && !skip;++i)
                        skip=lower_windows->forbidden(rank_tests[i],m,i,rank_images)&bit(rank_images[i-1]);
                    if(skip)continue;
                }
                if(domains){
                    if(domains->start(origin,m))search_domains(m,assigned,used,0,links,restrictions.total_known);
                    if(++done%128==0)std::cerr<<"Checked "<<done<<" of "<<best.masks.size()
                                               <<" masks, "<<nodes<<" prefixes"<<std::endl;
                }else if((boundary<BoundaryChecks::Inverse || inverse_prefix.start(m)) &&
                   (boundary<BoundaryChecks::Root || projected.start(m)))
                    search(m,assigned,used,joins,0,links,restrictions.total_known);
            }
        }
        std::cout<<(third<0?"Pair ":"Three ")<<cap<<' '<<displacement<<' '<<second<<' '<<offset;
        if (third>=0) std::cout<<' '<<third<<' '<<third_offset;
        std::cout<<" raw "
                 <<best.size<<" masks "<<best.masks.size()<<" visits "<<nodes<<" terminals "<<terminals;
        if (emit_unpriced) std::cout << " open " << unpriced;
        std::cout << std::endl;
    }
};
}
int main(int argc,char **argv) {
    std::string option=argc>1?argv[argc-1]:"";
    BoundaryChecks level=BoundaryChecks::None;
    if(option=="--five-boundary")level=BoundaryChecks::Marks;
    if(option=="--five-boundary-inverse")level=BoundaryChecks::Inverse;
    if(option=="--five-boundary-prefixes")level=BoundaryChecks::Both;
    if(option=="--five-boundary-root")level=BoundaryChecks::Root;
    bool unfixed_window=option=="--four-four-global";
    bool four_three_three=option=="--four-three-three-domains";
    bool four_three=option=="--four-three-domains";
    bool lower_windows=option=="--two-triples-neighbor-projection";
    bool two_triples=option=="--two-triples-domains" || lower_windows;
    bool four_pair=option=="--four-four-domains" || unfixed_window;
    bool pair_marks=option=="--pair-marks" || option=="--pair-domains" || four_pair;
    bool four=option=="--four-boundary-domains";
    bool unique_triple=option=="--unique-triple-domains";
    bool triple=option=="--three-boundary-domains" || unique_triple;
    bool even_boundary=four || triple || two_triples;
    bool use_domains=even_boundary || option=="--five-boundary-domains" || option=="--six-boundary-domains" || option=="--pair-domains" || four_pair || four_three_three || four_three;
    bool five=level!=BoundaryChecks::None || option=="--five-boundary-domains";
    bool six=option=="--six-boundary-root" || option=="--six-boundary-domains";
    if(six)level=BoundaryChecks::Root;
    if(pair_marks)level=BoundaryChecks::Marks;
    bool strengthened=even_boundary || pair_marks || five || six || four_three_three || four_three || option=="--strengthened";
    if(strengthened)--argc;
    bool equal=argc==5 && std::string(argv[3])=="--three-equal";
    bool three=equal || argc==6;
    if (argc!=3 && argc!=5 && argc!=6) return 2;
    int cap=std::stoi(argv[1]);
    int other=argc>=5?std::stoi(argv[4]):5;
    int width=equal?other:argc>=5?std::stoi(argv[3]):5;
    int third_width=argc==6?std::stoi(argv[5]):width;
    if (cap!=37 && cap!=38) return 2;
    if (four_three_three && (cap!=37 || width!=4 || other!=3 || !three || third_width!=3))return 2;
    if (four_three && (cap!=37 || width!=4 || other!=3 || three))return 2;
    if(pair_marks && (cap!=37 || width!=(four_pair?4:5) || other!=(four_pair?4:3) || three))return 2;
    if(even_boundary){
        if (two_triples) {
            if (cap!=38 || width!=3 || other!=3 || three) return 2;
        } else if(cap!=38 || width!=(four?4:3) || other!=1 || !three || third_width!=1)return 2;
    } else if(five || six){
        if(cap!=(five?38:37) || width!=(five?5:6) || other!=1 || (three && third_width!=1))return 2;
    } else if (other<2 || width<other || width>7 || (three?(third_width<2 || third_width>other ||
              width+other+third_width<8):width+other<(four_three?7:8))) return 2;
    TwoRuns search(cap,argv[2]);
    search.report_domain_terminals=unique_triple || std::getenv("WRAPPED4_REPORT_DOMAIN_TERMINALS")!=nullptr;
    search.unfixed_window=unfixed_window;
    search.early_anchors=four_three_three || four_three || two_triples || unique_triple;
    search.even_triple_pair=two_triples;
    search.unique_triple=unique_triple;
    search.strengthened=strengthened;
    search.boundary=lower_windows?BoundaryChecks::Root:level;
    search.emit_unpriced=even_boundary || four_pair || four_three_three || four_three;
    if (triple || two_triples)
        search.run_neighbors=std::make_unique<EvenRunNeighbors>(lower_windows || unique_triple);
    if(use_domains && !lower_windows)search.domains=std::make_unique<RunMaskDomains>();
    if(lower_windows) {
        auto lower=std::filesystem::path(argv[2]).parent_path()/"priority-projected37";
        search.lower_windows=std::make_unique<RankTurnMasks>(n,RankTurnMasks::read_active_masks(n,lower.c_str()));
    }
    if(even_boundary || five || six || pair_marks || four_three_three || four_three){
        search.partial_marks=std::make_unique<PartialMarks>();
        search.partial_marks->load((std::string(argv[2])+".bin").c_str());
    }
    if (strengthened) search.restrictions.prepare_runs(cap,five,pair_marks,even_boundary,four_pair,four_three_three,four_three);
    if (triple || two_triples) {
        for (int links=0;links<=full;++links) {
            // Nine preserved bonds give at most twelve runs (813). Three adjacent
            // bonds give a four-run at some displacement (CL-21-10 and (888)).
            // Each neighboring pair of retained bonds gives one distinct triple start.
            // The even upper bound 38 for two such starts is (1045).
            if (pc(links)>=9 || (links & left(links,1) & left(links,2)) ||
                (unique_triple && pc(links & left(links,1)) >= 2))
                search.restrictions.sorted[links]=1;
        }
    }
    int displacement,r,offset;
    while (std::cin>>displacement) {
        if (!(std::cin>>r>>offset)) return 2;
        if (three) {
            int s,b;
            if (!(std::cin>>s>>b)) return 2;
            search.certify(width,other,displacement,r,offset,s,b,third_width);
        } else search.certify(width,other,displacement,r,offset);
    }
    return std::cin.eof()?0:2;
}
