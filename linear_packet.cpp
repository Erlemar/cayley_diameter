// Exhaust the ordered six-token projection at the finite sizes in the linear induction.
// Build at -O3 with C++17 and run without arguments.
#include "two_cut_census.hpp"
#include <array>
#include <fstream>

namespace {
constexpr int default_marks=6;
struct ProjectionTurn {State base; const int* permutation;};

void check_size(int n,const SmallOrders& orders,const std::string& output_directory,bool words=false,
                int* near_right=nullptr,bool extreme_words=false,bool both_ends=false,
                bool rank_locations=false) {
    const int marked=int(orders.orders.front().size());
    const int count=orders.size, degree=2*(n-3), full=(1<<n)-1;
    Order masks, index(1<<n,-1);
    for(int mask=0;mask<=full;++mask) if(__builtin_popcount(unsigned(mask))==marked) {
        index[mask]=int(masks.size());
        masks.push_back(mask);
    }
    std::vector<ProjectionTurn> turns;
    for(int mask:masks) for(int i=0;i<=n-4;++i) for(bool right:{false,true}) {
        int bits=(mask>>i)&15;
        int moved=right ? ((bits<<1)&15)+(bits>>3) : (bits>>1)+((bits&1)<<3);
        int updated=(mask&~(15<<i))+(moved<<i);
        int local=__builtin_popcount(unsigned(bits));
        int before=__builtin_popcount(unsigned(mask&((1<<i)-1)));
        const int* table=nullptr;
        if(local>1 && (bits&(right ? 8 : 1)))
            table=orders.rotations[SmallOrders::rotation_id(before,local,right)].data();
        turns.push_back({State(index[updated])*count,table});
    }
    State total=State(masks.size())*count;
    int target=output_directory.empty() && !words ? n-marked : (n-marked)/2;
    State start=State(index[((1<<marked)-1)<<target])*count;
    std::vector<unsigned char> distance(total,255);
    distance[start]=0;
    std::vector<State> front{start},next;
    bool scan=false;
    State reached=1,size=1;
    int depth=0;
    auto for_neighbors=[&](State v,auto visit) {
        int mask=v/count, rank=v%count;
        for(int j=mask*degree;j<(mask+1)*degree;++j) {
            auto t=turns[j];
            if(visit(t.base+(t.permutation ? t.permutation[rank] : rank))) return true;
        }
        return false;
    };
    while(reached<total) {
        if(std::uint64_t(size)*7>total-reached) scan=true;
        if(scan) {
            std::vector<State>().swap(front);
            std::vector<State>().swap(next);
            size=0;
            for(State v=0;v<total;++v)
                if(distance[v]==255 && for_neighbors(v,[&](State t){return distance[t]==depth;})) {
                    distance[v]=depth+1;
                    ++size;
                }
        } else {
            next.clear();
            for(State v:front) for_neighbors(v,[&](State t) {
                if(distance[t]==255) {distance[t]=depth+1;next.push_back(t);}
                return false;
            });
            front.swap(next);
            size=State(front.size());
        }
        if(!size) throw std::logic_error("Incomplete ordered projection");
        reached+=size;
        ++depth;
    }
    if(rank_locations) {
        if(marked!=6 || depth!=2*n-7) throw std::logic_error("Unexpected six-label radius");
        std::array<int,6> maximum;
        maximum.fill(-n);
        std::vector<int> order_inversions(count);
        for(int rank=0;rank<count;++rank) for(int i=0;i<6;++i) for(int j=i+1;j<6;++j)
            order_inversions[rank] += orders.orders[rank][i]>orders.orders[rank][j];
        int farthest=0;
        for(std::size_t m=0;m<masks.size();++m) {
            std::array<int,6> sites{};
            int next=0;
            for(int i=0;i<n;++i) if(masks[m]&(1<<i)) sites[next++]=i;
            int site_sum=std::accumulate(sites.begin(),sites.end(),0);
            for(int rank=0;rank<count;++rank) {
                int deficit=depth-distance[m*count+rank];
                farthest += deficit==0;
                int lost_inversions=site_sum-order_inversions[rank];
                if(n>=9 && (deficit==0)!=(lost_inversions<=2))
                    throw std::logic_error("Maximum placement violates the inversion criterion");
                for(int j=0;j<6;++j) {
                    int name=orders.orders[rank][j];
                    maximum[name]=std::max(maximum[name],sites[j]-3*deficit);
                }
            }
        }
        if(maximum!=std::array<int,6>{7,6,5,4,3,2})
            throw std::logic_error("Named rank location bound failed");
        if(farthest!=(n==8?30:28)) throw std::logic_error("Wrong number of maximum placements");
        std::cout<<n<<" sites, maximum position minus three times the placement deficit:";
        for(int bound:maximum) std::cout<<' '<<bound;
        std::cout<<", maximum placements "<<farthest<<std::endl;
        return;
    }
    if(both_ends) {
        Order reflected_rank(count);
        for(int r=0;r<count;++r) {
            Order p=orders.orders[r];
            std::reverse(p.begin(),p.end());
            for(int& v:p) v=marked-1-v;
            reflected_rank[r]=rank_order(p);
        }
        int arbitrary=0,increasing=0;
        for(std::size_t m=0;m<masks.size();++m) {
            int reverse_mask=0;
            for(int i=0;i<n;++i) if(masks[m]&(1<<i)) reverse_mask|=1<<(n-1-i);
            State base=State(index[reverse_mask])*count;
            for(int r=0;r<count;++r) {
                int price=distance[m*count+r]+distance[base+reflected_rank[r]];
                arbitrary=std::max(arbitrary,price);
                if(r==0) increasing=std::max(increasing,price);
            }
        }
        std::cout<<"ends "<<marked<<' '<<n<<' '<<increasing<<' '<<arbitrary<<'\n';
        return;
    }
    if(near_right) {
        // Condition on the last of the six specified labels starting in the final seven sites.
        std::array<int,720> last_slot{};
        for(int r=0;r<count;++r)
            last_slot[r]=int(std::find(orders.orders[r].begin(),orders.orders[r].end(),5)-orders.orders[r].begin());
        *near_right=0;
        for(std::size_t m=0;m<masks.size();++m) {
            int earlier=__builtin_popcount(unsigned(masks[m]&((1<<(n-7))-1)));
            for(int r=0;r<count;++r) if(last_slot[r]>=earlier)
                *near_right=std::max(*near_right,int(distance[m*count+r]));
        }
        return;
    }
    if(extreme_words) {
        for(State v=0;v<total;++v) if(distance[v]==depth) {
            State current=v;
            std::cout<<"placement";
            for(int d=depth;d>0;--d) {
                const int mask=current/count, rank=current%count;
                bool found=false;
                for(int j=0;j<degree;++j) {
                    auto t=turns[mask*degree+j];
                    State child=t.base+(t.permutation ? t.permutation[rank] : rank);
                    if(distance[child]!=d-1) continue;
                    std::cout<<' '<<(j%2 ? -1 : 1)*(j/2+1);
                    current=child;
                    found=true;
                    break;
                }
                if(!found) throw std::logic_error("No decreasing placement move");
            }
            if(current!=start) throw std::logic_error("Wrong placement endpoint");
            std::cout<<'\n';
        }
        return;
    }
    if(words) {
        Order positions(marked);
        auto encode=[&](const Order& x) {
            Order labels(marked);
            std::iota(labels.begin(),labels.end(),0);
            std::sort(labels.begin(),labels.end(),[&](int i,int j){return x[i]<x[j];});
            int mask=0;
            for(int v:x) {
                if(v<0||v>=n||(mask&(1<<v))) throw std::runtime_error("Invalid marked positions");
                mask|=1<<v;
            }
            return State(index[mask])*count+rank_order(labels);
        };
        while(std::cin>>positions[0]) {
            for(int j=1;j<marked;++j)
                if(!(std::cin>>positions[j])) throw std::runtime_error("Incomplete marked placement");
            int d=distance[encode(positions)];
            std::cout<<"Word "<<d;
            while(d) {
                bool taken=false;
                for(int i=0;i<=n-4 && !taken;++i) for(int sign:{1,-1}) {
                    Order q=positions;
                    for(int& v:q) if(i<=v && v<i+4) v=i+(v-i-sign+4)%4;
                    if(distance[encode(q)]+1!=d) continue;
                    std::cout<<' '<<sign*(i+1);
                    positions.swap(q);taken=true;break;
                }
                if(!taken) throw std::logic_error("No decreasing projection edge");
                --d;
            }
            std::cout<<'\n';
        }
        return;
    }
    int dense=-1;
    for(std::size_t m=0;m<masks.size();++m) {
        int zeros=full^masks[m];
        if(zeros&(zeros>>1)&(zeros>>2)) continue;
        auto first=distance.begin()+m*count;
        dense=std::max(dense,int(*std::max_element(first,first+count)));
    }
    if(!output_directory.empty()) {
        std::ofstream file(output_directory+"/six_center_"+std::to_string(n)+".txt");
        int written=0;
        for(State id=0;id<total;++id) if(distance[id]>n-3) {
            int mask=masks[id/count], j=0;
            const auto& order=orders.orders[id%count];
            Order positions(marked);
            for(int site=0;site<n;++site) if(mask&(1<<site)) positions[order[j++]]=site;
            for(int v:positions) file<<v<<' ';
            file<<int(distance[id])<<'\n';
            ++written;
        }
        file.close();
        if(!file) throw std::runtime_error("Cannot write the centered projection catalogue");
        std::cout<<n<<" sites, centered radius "<<depth<<", placements above n-3 "<<written<<std::endl;
        return;
    }
    if(depth!=2*n-7) throw std::logic_error("Projection radius exceeds the induction budget");
    std::cout<<n<<" sites, "<<total<<" ordered placements, radius "<<depth
             <<", maximum without three consecutive unmarked sites "<<dense<<std::endl;
}
}
int main(int argc,char** argv) {
    SmallOrders orders(default_marks);
    if(argc==3 && std::string(argv[1])=="--line-extreme-bases") {
        // From identity, left and right turns give the same word ball as right turns alone.
        for(int n=6;n<=11;++n) {
            Census census(n);
            const auto distances=census.explore(0);
            const int diameter=*std::max_element(distances.begin(),distances.end());
            if(diameter!=(n*(n-1)/2+4)/3) throw std::logic_error("Unexpected line diameter");
            std::ofstream output(std::string(argv[2])+"/far"+std::to_string(n)+".bin", std::ios::binary);
            if(!output) throw std::runtime_error("Cannot open line sphere output");
            for(State id=0;id<census.total;++id) {
                if(distances[id]==diameter) {
                    for(int rank:census.decode(id)) output.put(static_cast<char>(rank));
                }
            }
            if(!output) throw std::runtime_error("Cannot write line sphere");
        }
        return 0;
    }
    if(argc==2 && std::string(argv[1])=="--rank-locations") {
        for(int n=8;n<=20;++n) check_size(n,orders,"",false,nullptr,false,false,true);
        return 0;
    }
    if(argc==4 && std::string(argv[1])=="--two-ends") {
        int k=std::stoi(argv[2]), n=std::stoi(argv[3]);
        if(k<1||k>6||n<k+3||n>21) return 2;
        SmallOrders requested(k);
        check_size(n,requested,"",false,nullptr,false,true);
        return 0;
    }
    if(argc==3 && std::string(argv[1])=="--right-extremes") {
        int n=std::stoi(argv[2]);
        if(n<8||n>20) return 2;
        check_size(n,orders,"",false,nullptr,true);
        return 0;
    }
    if(argc==2 && std::string(argv[1])=="--near-right") {
        const std::array<int,8> expected{17,19,21,22,24,26,27,29};
        for(int n=13;n<=20;++n) {
            int conditional;
            check_size(n,orders,"",false,&conditional);
            if(conditional!=expected[n-13] || conditional>2*n-9)
                throw std::logic_error("Conditional end-placement bound failed");
            std::cout<<n<<" sites, conditional right-end radius "<<conditional<<std::endl;
        }
        return 0;
    }
    if(argc==3 && std::string(argv[1])=="--place") {
        int n=std::stoi(argv[2]);
        if(n<15||n>23) return 2;
        check_size(n,orders,"",true);
        return 0;
    }
    if(argc==3 && std::string(argv[1])=="--central") {
        for(int n=15;n<=23;++n) check_size(n,orders,argv[2]);
        return 0;
    }
    if(argc!=1) {std::cerr<<"Usage: linear_packet [--central EXISTING_DIRECTORY | --line-extreme-bases EXISTING_DIRECTORY | --place SIZE | --near-right | --right-extremes SIZE | --two-ends MARKS SIZE | --rank-locations]\n";return 2;}
    for(int n=8;n<=20;++n) check_size(n,orders,"");
    return 0;
}
