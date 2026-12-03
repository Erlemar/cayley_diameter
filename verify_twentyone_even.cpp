// Certify radius forty for the even permutations of twenty-one labels.
#define WRAPPED4_INVERSE_LIBRARY
#include "verify_twentyone_inverse.cpp"
#include <set>

namespace {
struct WindowProjection {
    using Allowed=std::array<int,9>;
    Row index;
    std::vector<Allowed> rows;
    explicit WindowProjection(const WindowGraph& graph):index(count,-1) {
        for (int m=0; m<count; ++m) if (__builtin_popcount(unsigned(m))==9) {
            index[m]=int(rows.size());
            auto& row=rows.emplace_back();
            for (const auto& e : graph[m]) row[InverseWindows::rank_at(m,e.removed)]|=1<<e.added;
        }
    }
    bool possible(int m,int first,int next) const {
        return rows[index[m]][InverseWindows::rank_at(m,first)] & (1<<next);
    }
    void compare(const std::string& name) const {
        std::ifstream in(name,std::ios::binary);
        std::uint64_t excess=0,missing=0;
        for (const auto& row : rows) {
            Allowed reference;
            if (!in.read(reinterpret_cast<char*>(reference.data()),sizeof(reference)))
                throw std::runtime_error("Incomplete comparison graph");
            for (int i=0; i<9; ++i) {
                excess+=__builtin_popcount(unsigned(reference[i]&~row[i]));
                missing+=__builtin_popcount(unsigned(row[i]&~reference[i]));
            }
        }
        if (in.peek()!=EOF) throw std::runtime_error("Extra comparison records");
        std::cout<<"Comparison with "<<name<<" has "<<excess<<" extra and "<<missing
                 <<" missing edges in the comparison file"<<std::endl;
    }
};

int turn_site(int site,int start,int direction) {
    int i=(site+n-start)%n;
    return i<4 ? (start+(i+4-direction)%4)%n : site;
}
int turn_mask(int mask,int start,int direction) {
    int local=rotate_right(mask,start), v=local&15;
    int rotated=direction==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
    return rotate_right(local^v^rotated,(n-start)%n);
}

struct AdjacentTargets {
    struct Change { int difference, first, next; };
    struct Scheduled { Change change; int start; };
    const WindowProjection& old;
    std::array<std::vector<Change>,2> paired;
    std::array<std::vector<Scheduled>,n> scheduled;
    explicit AdjacentTargets(const WindowProjection& projection):old(projection) {
        constexpr int arc=(1<<9)-1;
        constexpr int near_options[]={ (1<<0)|(1<<1)|(1<<9)|(1<<10),
                                      (1<<20)|(1<<0)|(1<<8)|(1<<9) };
        std::set<std::tuple<int,int,int>> images;
        for (int start=0; start<n; ++start) for (int d : {1,3}) {
            images.emplace(arc^turn_mask(arc,start,d),turn_site(0,start,d),turn_site(9,start,d));
        }
        // A turn fixing the projection still changes the sign.
        for (auto [diff,first,next] : images) {
            Change test{diff,first,next};
            int required=diff|(1<<first)|(1<<next);
            for (int j=0; j<2; ++j) if (!(required & ~near_options[j])) paired[j].push_back(test);
            for (int j=0; j<n; ++j) {
                int depth=j;
                for (int k=0; k<n; ++k) if (required&(1<<k)) {
                    int rank=(j+k)%n;
                    depth=std::max(depth,std::min(rank,(rank+n-9)%n));
                }
                scheduled[depth].push_back({test,j});
            }
        }
    }
    template<class Site>bool possible(const Change& test,int mask,Site site) const {
        for (int bits=test.difference; bits; bits&=bits-1) mask^=1<<site(__builtin_ctz(unsigned(bits)));
        return old.possible(mask,site(test.first),site(test.next));
    }
    bool pair(int m,int out,int in,int v,int l,int r) const {
        auto earlier=[&](int k){return k==0 ? out : k==1 ? (l+1)%n : k==9 ? in : (r+1)%n;};
        auto later=[&](int k){return k==0 ? l : k==8 ? (in+n-1)%n : k==9 ? r : (out+n-1)%n;};
        for (const auto& t : paired[0]) if (!possible(t,m,earlier)) return false;
        for (const auto& t : paired[1]) if (!possible(t,v,later)) return false;
        return true;
    }
    bool compatible(const WindowHistory& history,const std::array<int,n>& pos,int depth) const {
        for (const auto& test : scheduled[depth]) {
            auto site=[&](int k){
                int v=pos[(test.start+k)%n];
                if (v<0) throw std::logic_error("Unassigned target in one-turn certificate");
                return (v+n-test.start)%n;
            };
            if (!possible(test.change,history[test.start][0],site)) return false;
        }
        return true;
    }
    void trim_moves(WindowGraph& graph) const {
        for (int m=0; m<count; ++m) if (!graph[m].empty()) {
            auto& edges=graph[m];
            WindowProjection::Allowed allowed;
            allowed.fill(full^m);
            for (int start=0; start<n; ++start) for (int d : {1,3}) {
                int target=turn_mask(m,start,d);
                const auto& row=old.rows[old.index[target]];
                int i=0;
                for (int bits=m; bits; bits&=bits-1) {
                    int site=turn_site(__builtin_ctz(unsigned(bits)),start,d);
                    allowed[i++] &= turn_mask(row[InverseWindows::rank_at(target,site)],start,4-d);
                }
            }
            edges.erase(std::remove_if(edges.begin(),edges.end(),[&](const Edge& e){
                return !(allowed[InverseWindows::rank_at(m,e.removed)]&(1<<e.added));
            }),edges.end());
        }
    }
};
}

int main(int argc,char** argv) {
    if (argc!=4 && argc!=5) return 2;
    int workers=std::stoi(argv[3]);
    if (workers<1) return 2;
    const Prices prices=read_profiles(argv[1]);
    Bounds bounds;
    for (int w : {9,10}) for (int p : {0,1}) bounds[w-9][p]=mask_bounds(prices,w,p);
    LocalRankPrices a(9,argv[2]),b(12,argv[2]),c(10,argv[2]),d(11,argv[2]);
    OrderedWindow nine(a,b,39),ten(c,d,39);
    nine.add_gatherings();
    ten.add_gatherings();
    Marked marked{MarkedArcs(9,prices[12],bounds[0]),MarkedArcs(10,prices[11],bounds[1])};
    std::unique_ptr<ThreeMarks> triple;
    for (auto& arc : marked) {
        int w=arc.width;
        MarkedTransport transport(arc,MarkedArcs::local(w,prices[n-w]));
        if (w==10) flank_terminals(transport,nine);
        transport.solve(arc,40,[](int,const auto&){});
        if (w==10) triple=std::make_unique<ThreeMarks>(arc,transport,prices,a,b,40,true);
    }
    OrderedTests tests{nine,ten,marked[0]};
    tests.pair=[&](int m,int out,int in,int v,int l,int r){return triple->pair(m,out,in,v,l,r,1);};
    std::unique_ptr<WindowProjection> old;
    {
        Bits active;
        int starts;
        auto graph=build_window_graph(bounds,1,39,&marked,active,starts);
        require_reflections(graph,active);
        tests.trim(graph,active);
        require_reflections(graph,active);
        old=std::make_unique<WindowProjection>(graph);
        if (argc==5) old->compare(std::string(argv[4])+"-39.bin");
    }
    nine.cap=ten.cap=40;
    AdjacentTargets adjacent(*old);
    tests.pair=[&](int m,int out,int in,int v,int l,int r){
        return adjacent.pair(m,out,in,v,l,r) && triple->pair(m,out,in,v,l,r);
    };
    std::unique_ptr<InverseWindows> inverse;
    AdditionalWindows additional{
        [&](WindowGraph& graph,Bits& active) {
            adjacent.trim_moves(graph);
            require_reflections(graph,active);
            tests.trim(graph,active);
            require_reflections(graph,active);
            if (argc==5) WindowProjection(graph).compare(std::string(argv[4])+"-40.bin");
            inverse=std::make_unique<InverseWindows>(graph);
            std::cout<<"Enumerating the remaining even-input windows"<<std::endl;
        },
        [&](const WindowHistory& h,const std::array<int,n>& pos,int step){
            return adjacent.compatible(h,pos,step) && tests.possible(h,pos,step);
        },
        [&](int first,int m){return inverse->canonical(first,m);},
        [&](int first,int step,const auto& labels,int used,const auto& known){
            return inverse->possible(first,step,labels,used,known);
        },
        workers
    };
    exclude(bounds,0,40,3,&marked,true,&additional);
    std::cout<<"Every even permutation on 21 sites sorts within 40 turns.\n";
}
