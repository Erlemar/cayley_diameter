// Inverse mask prefixes with the observed overlap against a fixed root.
// Unknown forward site memberships are stored as unions of their two children.
struct InversePrefixes {
    std::array<std::vector<std::uint16_t>,n> by_origin;
    std::array<std::array<int,n>,n+1> code{};
    std::array<int,n> counts{},arcs{};
    void build(const AgreeingRun& test,int fixed,const std::vector<int>& order,int main) {
        int base=bit(order.size());
        std::array<int,n> digit{};
        for(int i=0;i<int(order.size());++i) digit[order[i]]=bit(int(order.size())-1-i);
        std::vector<int> encode(N);
        for(int m=1;m<N;++m)encode[m]=encode[m&(m-1)]|digit[__builtin_ctz(unsigned(m))];
        for(int o=0;o<n;++o){
            arcs[o]=left(1023,o);
            int forced=0;
            for(int ranks=fixed;ranks;){int r=next(ranks);if(arcs[o]&bit(test.pos[r]))forced|=bit(r);}
            auto &row=by_origin[o];row.assign(2*base,0);
            for(int m=0;m<N;++m) {
                if(test.index[m]<0 || !test.graph[test.index[m]].next) continue;
                int mask=left(m,o);
                if((mask&fixed)==forced && test.possible(m,o,test.labels))
                    row[base+encode[mask]]|=bit(pc(mask&left(1023,main)));
            }
            for(int j=base-1;j>0;--j)row[j]=row[2*j]|row[2*j+1];
        }
        code[0].fill(1);
    }
    bool start(int root){
        for(int o=0;o<n;++o){
            counts[o]=bit(pc(root&arcs[o]));
            if(!(by_origin[o][1]&counts[o]))return false;
        }
        return true;
    }
    bool step(int depth,int site){
        for(int o=0;o<n;++o){
            int c=2*code[depth][o]+bool(arcs[o]&bit(site));
            if(!(by_origin[o][c]&counts[o])) return false;
            code[depth+1][o]=c;
        }
        return true;
    }
};

struct ForwardMasks {
    std::vector<unsigned> feasible;
    std::array<int,n> digit{},arcs{};
    std::array<std::array<int,n>,n+1> state{},priority{};
    std::array<int,n> rank_order{};
    void build(const AgreeingRun& search,int fixed,int used,const std::vector<int>& order) {
        int length=int(order.size()),size=1;
        digit.fill(0);
        std::vector<int> free_sites;
        for(int s=0;s<n;++s) if(!(used&bit(s))) {
            digit[s]=size;size*=3;free_sites.push_back(s);
        }
        feasible.assign(size,0);int binary=1<<length;
        std::vector<int> pattern(binary),mask(binary);
        pattern[0]=size-1;
        for(int z=1;z<binary;++z){
            int b=__builtin_ctz(unsigned(z)),s=free_sites[b],p=z&(z-1);
            pattern[z]=pattern[p]-digit[s];mask[z]=mask[p]|bit(s);
        }
        for(int o=0;o<n;++o){
            arcs[o]=left(1023,o);int force=0;
            for(int ranks=fixed&arcs[o];ranks;)force|=bit(search.pos[next(ranks)]);
            for(int z=0;z<binary;++z){
                int relative=right(force|mask[z],o);int ix=search.index[relative];
                if(ix>=0 && search.graph[ix].next && search.possible(relative,o,search.pos))
                    feasible[pattern[z]]|=bit(o);
            }
        }
        for(int stride=1;stride<size;stride*=3)
            for(int block=0;block<size;block+=3*stride)
                for(int j=block;j<block+stride;++j)feasible[j]=feasible[j+stride]|feasible[j+2*stride];
        state[0].fill(0);
        int assigned=fixed;
        for(int i=0;i<length;++i){
            rank_order[i]=order[i];assigned|=bit(order[i]);
            auto& q=priority[i];std::iota(q.begin(),q.end(),0);
            std::stable_sort(q.begin(),q.end(),[&](int a,int b){
                return std::abs(2*pc(arcs[a]&assigned)-pc(assigned))>std::abs(2*pc(arcs[b]&assigned)-pc(assigned));
            });
        }
    }
    bool step(int d,int site) {
        int key=digit[site],r=rank_order[d];
        for(int o:priority[d]){
            int v=state[d][o]+((arcs[o]&bit(r))?key:2*key);
            if(!(feasible[v]&bit(o)))return false;
            state[d+1][o]=v;
        }
        return true;
    }
};

// Each ten-label interval contains a prescribed number of the ranks of the root interval.
// Keep feasible partial image masks independently on the two sides of the chosen image.
struct RootProjection {
    struct Side {
        std::array<int,n> digits{};
        std::vector<int> full,ternary;
        std::vector<unsigned> allowed;
        std::array<std::array<int,n>,n+1> state{};
        void reset(int sites,const std::array<int,n>& dense) {
            int binary=1,base=1;
            digits.fill(0);std::vector<int> flags;
            for(int bits=sites;bits;) {
                int x=next(bits);digits[x]=base;flags.push_back(bit(dense[x]));
                binary*=2;base*=3;
            }
            full.resize(binary);ternary.resize(binary);full[0]=0;ternary[0]=base-1;
            for(int s=1;s<binary;++s) {
                int b=__builtin_ctz(unsigned(s)),p=s&(s-1);
                full[s]=full[p]|flags[b];
            }
            int stride=1;
            for(int b=0;b<int(flags.size());++b) {
                for(int s=0;s<(1<<b);++s)ternary[s|(1<<b)]=ternary[s]-stride;
                stride*=3;
            }
            allowed.assign(base,0);
            state[0].fill(0);
        }
        void expand(){
            for(int stride=1;stride<int(allowed.size());stride*=3)
                for(int block=0;block<int(allowed.size());block+=3*stride)
                    for(int j=block;j<block+stride;++j)allowed[j]=allowed[j+stride]|allowed[j+2*stride];
        }
    };
    Side inside,outside;
    std::array<unsigned,17> need{};
    std::array<int,n> dense{},rank_order{},arcs{};
    std::vector<unsigned> possible;
    int free_sites=0;
    void build(const ForwardMasks& src,int assigned,int used,const std::vector<int>& order,int origin) {
        arcs=src.arcs;std::copy(order.begin(),order.end(),rank_order.begin());free_sites=full^used;
        need.fill(0);
        for(int o=0;o<n;++o)need[pc(arcs[o]&arcs[origin]&~assigned)]|=bit(o);
        int size=1,ternary=1;
        std::vector<int> keys;
        for(int sites=free_sites;sites;){int s=next(sites);dense[s]=int(keys.size());keys.push_back(ternary);size*=2;ternary*=3;}
        std::vector<int> indexes(size); indexes[0]=ternary-1;
        possible.resize(size);
        for(int s=0;s<size;++s){
            if(s) indexes[s]=indexes[s&(s-1)]-keys[__builtin_ctz(unsigned(s))];
            possible[s]=src.feasible[indexes[s]];
        }
    }
    bool start(int root) {
        inside.reset(free_sites&root,dense);outside.reset(free_sites&~root,dense);
        for(int a=0;a<int(inside.full.size());++a) {
            unsigned accept=need[pc(a)],left=0;
            for(int b=0;b<int(outside.full.size());++b) {
                unsigned kept=possible[inside.full[a]|outside.full[b]]&accept;
                left|=kept;outside.allowed[outside.ternary[b]]|=kept;
            }
            inside.allowed[inside.ternary[a]]=left;
        }
        inside.expand();outside.expand();
        return inside.allowed[0]==full && outside.allowed[0]==full;
    }
    bool step(int d,int site){
        auto& side=inside.digits[site]?inside:outside;
        auto& other=inside.digits[site]?outside:inside;
        other.state[d+1]=other.state[d];
        int key=side.digits[site],r=rank_order[d];
        for(int o=0;o<n;++o){
            int v=side.state[d][o]+((arcs[o]&bit(r))?key:2*key);
            if(!(side.allowed[v]&bit(o)))return false;
            side.state[d+1][o]=v;
        }
        return true;
    }
};
