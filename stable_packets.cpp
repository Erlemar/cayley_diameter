// Stable placement of up to seven extremal labels and a universal wrapped sorter.
// Build with C++17 and -O3. Run: stable_packets verify DIR  or  stable_packets word DIR.
// For word mode, give n followed by the n zero-based images on standard input.
#include "two_cut_census.hpp"
#include "stable_order_rules.hpp"
#include "guarded_stable_rules.hpp"
#include <array>
#include <fstream>
#include <memory>

namespace {
std::int64_t inversions(const Order& p) {
    std::int64_t result=0;
    for (int j=0;j<int(p.size());++j)
        for (int i=0;i<j;++i) result+=p[i]>p[j];
    return result;
}
Order inverse(const Order& p) {
    Order q(p.size());
    for (int i=0;i<int(p.size());++i) q[p[i]]=i;
    return q;
}
Order undo(Order w) {
    std::reverse(w.begin(),w.end());
    for (int& m:w) m=-m;
    return w;
}
void append(Order& a,const Order& b) { a.insert(a.end(),b.begin(),b.end()); }
void turn(Order& a,int letter) {
    int i=std::abs(letter)-1;
    if (i<0 || i+4>int(a.size())) throw std::runtime_error("linear window outside chart");
    std::rotate(a.begin()+i,a.begin()+i+(letter>0?1:3),a.begin()+i+4);
}
int translated(int m,int start) { return m>0 ? m+start : m-start; }
int residual_waste(int distance) {
    const int waste[3]={0,14,10};
    return waste[distance%3];
}
int allowance(int marks) { return marks==7 ? 16 : 14; }
std::int64_t band_budget(int size) {
    std::int64_t groups=(std::int64_t(size)+6)/7;
    return 14*groups+2*std::max<std::int64_t>(0,size-6*groups);
}
int next_batch(int size) {
    std::int64_t groups=(std::int64_t(size)+6)/7;
    return size>6*groups ? 7 : std::min(6,size);
}
struct StablePackets {
    Census graph{12};
    std::vector<unsigned char> distance;

    explicit StablePackets(const std::string& directory):distance(graph.total) {
        std::ifstream file(directory+"/w4_packet_radius_0.bin",std::ios::binary);
        if (!file.read(reinterpret_cast<char*>(distance.data()),distance.size()) ||
                file.peek()!=std::ifstream::traits_type::eof())
            throw std::runtime_error("expected the twelve-site offset-zero distance table");
    }
    Order pad(const Order& p,int left) const {
        Order q(12);
        std::iota(q.begin(),q.end(),0);
        for (int i=0;i<int(p.size());++i) q[left+i]=left+p[i];
        return q;
    }
    // With no output word, certify the inequality at every possible padding.
    bool local(const Order& p,int start,int budget,Order* word) const {
        if (p.empty()) return true;
        int spare=12-int(p.size());
        std::int64_t bound=inversions(p)+budget;
        if (!word) {
            for (int left=0;left<=spare;++left)
                if (3*int(distance[graph.encode(pad(p,left))])>bound) return false;
            return true;
        }
        int left=std::min(start,spare);
        auto q=pad(p,left);
        if (3*int(distance[graph.encode(q)])>bound) return false;
        auto parts=graph.recover(q,[&](State i){return distance[i];});
        append(parts.first,parts.second);
        for (int m:parts.first) word->push_back(translated(m,start-left));
        return true;
    }
    Order insertion(int from,int to) const {
        Order w;
        while (from>=to+3) { from-=3; w.push_back(-(from+1)); }
        while (from<=to-3) { w.push_back(from+1); from+=3; }
        if (from==to) return w;
        int lower=std::min(from,to), width=std::abs(from-to)+1;
        Order p(width);
        std::iota(p.begin(),p.end(),0);
        std::rotate(p.begin(),p.begin()+(from<to?width-1:1),p.end());
        if (!local(p,lower,residual_waste(width-1),&w))
            throw std::runtime_error("short stable insertion exceeded its budget");
        return w;
    }
    bool peel(const Order& original,int start,int budget,Order* word) const {
        int lo=0,hi=original.size();
        while (lo<hi && original[lo]==lo) ++lo;
        while (lo<hi && original[hi-1]==hi-1) --hi;
        Order p(original.begin()+lo,original.begin()+hi);
        for (int& v:p) v-=lo;
        start+=lo;
        int n=p.size();
        if (n<=12) return local(p,start,budget,word);
        for (bool inv:{false,true}) {
            Order q=inv?inverse(p):p;
            for (int target:{0,n-1}) {
                int i=std::find(q.begin(),q.end(),target)-q.begin();
                int waste=residual_waste(std::abs(i-target));
                if (waste>budget) continue;
                Order child,tail;
                for (int v:q) if (v!=target) child.push_back(v-(target==0));
                if (!peel(child,start+(target==0),budget-waste,word?&tail:nullptr)) continue;
                if (word) {
                    Order path=insertion(start+i,start+target);
                    append(path,tail);
                    append(*word,inv?undo(path):path);
                }
                return true;
            }
        }
        return false;
    }
    bool terminal(const Order& p,int start,int budget,int steps,Order* word) const {
        if (peel(p,start,budget,word)) return true;
        if (!steps) return false;
        for (bool inv:{false,true}) {
            Order q=inv?inverse(p):p;
            for (int i=0;i+4<=int(q.size());++i) for (int s:{1,-1}) {
                int pivot=i+(s>0?0:3), crossed=0;
                for (int j=i;j<i+4;++j) if (j!=pivot)
                    crossed+=(s>0?q[pivot]>q[j]:q[pivot]<q[j]);
                int waste=6-2*crossed;
                if (waste>budget) continue;
                Order child=q,tail;
                turn(child,s*(i+1));
                if (!terminal(child,start,budget-waste,steps-1,word?&tail:nullptr)) continue;
                if (word) {
                    Order path{s*(start+i+1)};
                    append(path,tail);
                    append(*word,inv?undo(path):path);
                }
                return true;
            }
        }
        return false;
    }

    void verify() const {
        Order swap(12);
        std::iota(swap.begin(),swap.end(),0);
        std::swap(swap[10],swap[11]);
        if (distance[graph.encode(swap)]!=5) throw std::runtime_error("single-swap distance");
        const Order seven_marks{1,0,3,2,4,7,6,5};
        for (int left=0;left<=4;++left)
            if (distance[graph.encode(pad(seven_marks,left))]!=7)
                throw std::runtime_error("seven-mark obstruction");
        for (int k=1;k<=7;++k) {
            int codes=1;
            for (int i=0;i<k;++i) codes*=3;
            SmallOrders marked(k);
            int budget=allowance(k);
            std::array<int,4> counts{};
            for (int z=0;z<codes;++z) {
                int number=z,n=k;
                Order gaps(k);
                for (int& v:gaps) { v=number%3; number/=3; n+=v; }
                for (const auto& p:marked.orders) {
                    int low=0;
                    Order q;
                    for (int j=0;j<k;++j) {
                        q.push_back(n-k+p[j]);
                        for (int t=0;t<gaps[j];++t) q.push_back(low++);
                    }
                    int test=0;
                    if (n<=12) {
                        if (!local(q,0,budget,nullptr)) throw std::runtime_error("padded order failed");
                    } else {
                        test=1;
                        while (test<=3 && !terminal(q,0,budget,test-1,nullptr)) ++test;
                        if (test>3) throw std::runtime_error("uncovered placement");
                    }
                    if (test>=2) {
                        Order word,check=q;
                        if (!terminal(q,0,budget,test-1,&word))
                            throw std::runtime_error("could not reconstruct terminal path");
                        for (int m:word) turn(check,m);
                        if (!std::is_sorted(check.begin(),check.end()) ||
                                3*std::int64_t(word.size())>inversions(q)+budget)
                            throw std::runtime_error("terminal path failed replay");
                    }
                    ++counts[test];
                }
            }
            std::cout<<k;
            for (int count:counts) std::cout<<' '<<count;
            std::cout<<'\n';
        }
    }

    void verify_residues(const wrapped4_stable::ResidueBounds& bounds) const {
        std::uint64_t checked=0, uniform=0;
        for (int k=1;k<=7;++k) {
            Order marks(k);
            std::iota(marks.begin(),marks.end(),0);
            do {
                for (int code=0;code<bounds.powers[k];++code) {
                    int x=code,sum=0;
                    std::array<int,7> residue{},gaps{};
                    for (int i=0;i<k;++i,x/=3) { residue[i]=x%3;sum+=residue[i]; }
                    int excess=bounds.values[k][code];
                    if (excess==allowance(k)-(allowance(k)-2*(sum%3))%6) { ++uniform;continue; }
                    int following=0,size=k;
                    for (int i=k-1;i>=0;--i) {
                        int smaller=0;
                        for (int j=i+1;j<k;++j) smaller+=marks[j]<marks[i];
                        int suffix=(residue[marks[i]]-smaller+3*k)%3;
                        gaps[i]=(suffix-following+3)%3;
                        size+=gaps[i];
                        following=suffix;
                    }
                    Order terminal_order;
                    int blank=0;
                    for (int i=0;i<k;++i) {
                        terminal_order.push_back(size-k+marks[i]);
                        for (int j=0;j<gaps[i];++j) terminal_order.push_back(blank++);
                    }
                    bool covered=size<=12 ? local(terminal_order,0,excess,nullptr) :
                                           terminal(terminal_order,0,excess,1,nullptr);
                    if (!covered) throw std::runtime_error("conditional batch budget failed");
                    ++checked;
                }
            } while (std::next_permutation(marks.begin(),marks.end()));
        }
        std::cout<<"Conditional terminal orders "<<checked<<" previously uniform "<<uniform<<'\n';
    }

    // Gather the specified labels at the right end of the active line.
    // Unselected labels retain their initial relative order.
    Order gather_right(Order a,const Order& wanted,const wrapped4_stable::ResidueBounds* bounds,
                       std::int64_t& total_excess,wrapped4_stable::OrderedPlacements* ordered) const {
        Order word;
        std::vector<wrapped4_stable::Batch> batches;
        if (ordered) batches=ordered->plan(a,wanted);
        else if (bounds) batches=bounds->plan(a,wanted);
        std::size_t step=0;
        int active=a.size(), todo=wanted.size();
        while (todo>0) {
            int k=bounds ? batches[step].size : next_batch(todo);
            int excess=bounds ? batches[step].excess : allowance(k);
            ++step;
            total_excess+=excess;
            Order rank(a.size(),-1);
            for (int i=0;i<k;++i) rank[wanted[todo-k+i]]=i;
            int lo=0;
            while (lo<active) {
                while (lo<active && rank[a[lo]]<0) ++lo;
                int j=lo;
                while (j+3<=active && (rank[a[j]]>=0 || rank[a[j+1]]>=0 || rank[a[j+2]]>=0)) ++j;
                if (j+3>active) break;
                for (int i=j-1;i>=lo;--i) if (rank[a[i]]>=0) {
                    turn(a,i+1);
                    word.push_back(i+1);
                }
                lo+=3;
            }
            Order p,finish;
            int next=0,n=active-lo;
            for (int i=lo;i<active;++i) {
                int r=rank[a[i]];
                p.push_back(r<0?next++:n-k+r);
            }
            if (!terminal(p,lo,excess,2,&finish)) throw std::runtime_error("terminal word missing");
            for (int m:finish) turn(a,m);
            append(word,finish);
            if (!std::equal(wanted.begin()+todo-k,wanted.begin()+todo,a.begin()+active-k))
                throw std::runtime_error("ordered placement failed");
            active-=k;
            todo-=k;
        }
        return word;
    }
    Order gather_left(Order a,Order wanted,const wrapped4_stable::ResidueBounds* bounds,
                      std::int64_t& total_excess,wrapped4_stable::OrderedPlacements* ordered) const {
        int n=a.size();
        std::reverse(a.begin(),a.end());
        std::reverse(wanted.begin(),wanted.end());
        auto word=gather_right(a,wanted,bounds,total_excess,ordered);
        for (int& m:word) m=(m>0?-1:1)*(n-2-std::abs(m));
        return word;
    }
    std::pair<std::int64_t,Order> sort(const Order& x,int b=-1,
                                      const wrapped4_stable::ResidueBounds* bounds=nullptr,
                                      wrapped4_stable::OrderedPlacements* ordered=nullptr) const {
        int n=x.size();
        if (n<12) throw std::runtime_error("the fixed padding requires at least twelve sites");
        Order identity(n),indices,displacement(n),sigma(n);
        std::iota(identity.begin(),identity.end(),0);
        Order valid=x;
        std::sort(valid.begin(),valid.end());
        if (valid!=identity) throw std::runtime_error("expected a permutation");
        auto compare=[&](int a,int b){return displacement[a]>displacement[b];};
        if (b < -1 || b >= n) throw std::runtime_error("offset outside the circle");
        bool use_free_site=b==-1 && ordered;
        int seam=0;
        if (b == -1) {
            for (int i=0;i<n;++i) displacement[i]=(x[i]-i+n)%n;
            indices=identity;
            std::stable_sort(indices.begin(),indices.end(),compare);
            int lowered=std::accumulate(displacement.begin(),displacement.end(),0LL)/n;
            for (int i=0;i<lowered;++i) displacement[indices[i]]-=n;
            b=*std::max_element(displacement.begin(),displacement.end());
        }
        if (use_free_site)
            while (seam<n && (x[seam]-seam+n)%n!=b) ++seam;
        if (seam==n) throw std::runtime_error("missing fixed site in canonical chart");
        for (int i=0;i<n;++i) {
            sigma[i]=(x[(i+seam)%n]-seam-b+2*n)%n;
            displacement[i]=sigma[i]-i;
        }
        indices=identity;
        std::stable_sort(indices.begin(),indices.end(),[&](int i,int j) {
            if (use_free_site && displacement[i]==displacement[j] && (i==0 || j==0))
                return i!=0 && j==0;
            return compare(i,j);
        });
        std::vector<bool> selected(n);
        std::int64_t area=std::int64_t(b)*(n-b)+inversions(sigma);
        for (int i=0;i<b;++i) { selected[indices[i]]=true; area-=2*displacement[indices[i]]; }
        if (use_free_site && selected[0]) throw std::runtime_error("free site assigned to wrong band");
        Order lower,upper;
        for (int i=0;i<n;++i) (selected[i]?lower:upper).push_back(sigma[i]);
        std::sort(lower.begin(),lower.end());
        std::int64_t excess=0;
        auto word=gather_left(sigma,lower,bounds,excess,ordered);
        auto back=undo(gather_left(identity,upper,bounds,excess,ordered));
        for (int m:back) word.push_back((m>0?1:-1)*(1+(std::abs(m)-1+b)%n));
        if (seam) for (int& m:word) m=(m>0?1:-1)*(1+(std::abs(m)-1+seam)%n);
        Order check=x;
        for (int m:word) {
            int i=std::abs(m)-1;
            std::array<int,4> window;
            for (int j=0;j<4;++j) window[j]=check[(i+j)%n];
            for (int j=0;j<4;++j) check[(i+j)%n]=window[(j+(m>0?1:3))%4];
        }
        if (check!=identity || 3*std::int64_t(word.size())>area+excess ||
            (!bounds && excess!=band_budget(b)+band_budget(n-b)))
            throw std::runtime_error("wrapped word failed");
        return {area,word};
    }
};
}
int main(int argc,char** argv) {
    if (argc<3 || argc>6) {
        std::cerr<<"Usage: stable_packets verify DIR | word DIR [offset] | residues DIR TABLE | adaptive DIR TABLE [offset] | ordered DIR TABLE RULES [offset] | order-rules DIR TABLE RULES | guarded-rules DIR TABLE RULES\n";
        return 2;
    }
    StablePackets p(argv[2]);
    std::string action=argv[1];
    if (action=="verify" && argc==3) { p.verify();return 0; }
    std::unique_ptr<wrapped4_stable::ResidueBounds> bounds;
    bool ordered_mode=action=="ordered" || action=="order-rules" || action=="guarded-rules";
    if ((action=="residues" || action=="adaptive" || ordered_mode) && argc>=4)
        bounds=std::make_unique<wrapped4_stable::ResidueBounds>(argv[3]);
    if (action=="residues" && argc==4) { p.verify_residues(*bounds);return 0; }
    std::unique_ptr<wrapped4_stable::OrderRules> rules;
    std::unique_ptr<wrapped4_stable::OrderedPlacements> ordered;
    if (ordered_mode && bounds && argc>=5) {
        rules=std::make_unique<wrapped4_stable::OrderRules>(*bounds,argv[4]);
        if (action=="guarded-rules" && argc==5) {
            wrapped4_stable::OrderRules guarded=*rules;
            wrapped4_stable::GuardedPlacements placements(*rules,
                [&](const Order& q,int excess){return p.local(q,0,excess,nullptr);});
            placements.fill(guarded);
            for (int k=1;k<=6;++k) for (int code=0;code<rules->powers[k];++code)
                for (int mask=0;mask<4;++mask)
                    if (guarded.costs[k][code][mask]<rules->costs[k][code][mask])
                        std::cout<<k<<' '<<code<<' '<<mask<<' '<<guarded.costs[k][code][mask]<<'\n';
            return 0;
        }
        ordered=std::make_unique<wrapped4_stable::OrderedPlacements>(*rules,
                [&](const Order& q,int excess){ return p.terminal(q,0,excess,1,nullptr); });
        if (action=="order-rules" && argc==5) { ordered->verify();return 0; }
    }
    if (!(action=="word" && argc<=4) && !(action=="adaptive" && bounds && argc<=5) &&
            !(action=="ordered" && ordered)) return 2;
    int arg=ordered?5:(bounds?4:3);
    int offset=argc==arg+1?std::stoi(argv[arg]):-1;
    int n;
    while (std::cin>>n) {
        if (n<12) return 2;
        Order x(n);
        for (int& v:x) if (!(std::cin>>v)) return 2;
        auto [area,word]=p.sort(x,offset,bounds.get(),ordered.get());
        std::cout<<area<<' '<<word.size();
        for (int m:word) std::cout<<' '<<m;
        std::cout<<'\n';
    }
    return 0;
}
