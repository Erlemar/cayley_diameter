// Signed certificates that depend only on the starting mask and the known arrows of a half-walk.
struct OmissionPatterns {
    struct Test {int base,changed; bool allow_turn;};
    std::array<std::array<std::vector<Test>,11>,2> intervals;
    std::array<std::vector<int>,2> toggles;
    std::array<std::array<int,11>,2> ranks{};
    std::vector<unsigned char> shape;
    std::array<std::unordered_set<std::uint64_t>,8> sorted_runs;
    int n,h,depth,cap,full;

    OmissionPatterns(int size,int length,int budget):shape(1<<size),n(size),h(size/2),depth(length),
            cap(budget%100),full((1<<size)-1) {
        if(n!=21 && n!=9)throw std::invalid_argument("Unsupported physical pattern size");
        if(cap!=37 && cap!=38)throw std::invalid_argument("Unknown signed budget");
        int red=(1<<h)-1;
        for(int dir=0;dir<2;++dir)for(int i=0;i<depth;++i)
            ranks[dir][i]=(i*(dir?n-h:h)+(dir?h:n-1))%n;
        // Width 4 or 5 on nine sites is the independent small-size control.
        for(int w=(n==21?8:4);w<=(n==21?13:5);++w)for(int r=0;r<n;++r) {
            int m=0;for(int i=0;i<w;++i)m|=1<<((r+i)%n);
            shape[m]|=1;
            if(cap==38)for(int a=0;a<n;++a)for(int d:{-1,1}){
                int other=0;for(int bits=m;bits;)other|=1<<turn(next(bits),a,d);
                shape[other]|=2;
            }
        }
        // toggles[k][m] lists precisely the sites whose change gives an allowed target.
        for(auto& v:toggles)v.assign(1<<n,0);
        for(int m=0;m<=full;++m)if(shape[m])for(int x=0;x<n;++x){
            if(shape[m]&1)toggles[0][m^(1<<x)]|=1<<x;
            toggles[1][m^(1<<x)]|=1<<x;
        }
        for(int dir=0;dir<2;++dir) {
            int known=0;for(int i=0;i<depth;++i)known|=1<<ranks[dir][i];
            int loose[2]={red&~known,(full^red)&~known};
            for(int m=0;m<=full;++m)if(shape[m]){
                int base=0;
                if(m&loose[0]){if((loose[0]&m)!=loose[0])continue;base|=1;}
                if(m&loose[1]){if((loose[1]&m)!=loose[1])continue;base|=2;}
                int start=((base&1)?red:0)|((base&2)?(full^red):0);
                int diff=m^start,subset=0;
                for(int j=0;j<depth;++j)if(diff&(1<<ranks[dir][j]))subset|=1<<j;
                int depth_needed=subset?32-__builtin_clz(unsigned(subset)):0;
                if(depth_needed)subset^=1<<(depth_needed-1);
                intervals[dir][depth_needed].push_back({base,subset,bool(shape[m]&1)});
            }
        }
        constexpr int odd_min[11]={3,3,3,3,3,3,4,5,6,6,7};
        constexpr int even_min[11]={3,3,3,3,3,3,4,4,5,5,5};
        for(int off=0;off<n;++off) {
            int dist=std::min(off,n-off);
            int odd=n==21?odd_min[dist]:(dist<=1?3:8);
            int even=n==21?even_min[dist]:odd;
            if (n==21 && budget>=100) {
                // (985) gives all odd straight fives; (992) gives even triples through eight.
                odd=dist<=5?3:(dist==6?4:5);
                even=dist<=8?3:4;
            }
            auto add=[&](int w,int a,int dir){
                if(w>7)return;
                std::uint64_t key=0;
                for(int j=0;j<w;++j){int x=(off+j)%n;if(dir)x=turn(x,a,dir);key=(key<<5)|x;}
                sorted_runs[w].insert(key);
            };
            add(cap==37?odd:even,0,0);
            if(cap==38)for(int a=0;a<n;++a)for(int d:{-1,1})add(odd,a,d);
        }
    }
    int turn(int x,int a,int d) const {
        int j=(x+n-a)%n;
        return j<4?(a+(j+d+4)%4)%n:x;
    }
    bool has_run(const std::array<int,21>& p,int r) const {
        std::uint64_t key=0;
        for(int w=1;w<=std::min(7,depth);++w){
            int x=p[(r+w-1)%n];if(x<0)return false;
            key=(key<<5)|((x+n-r)%n);
            if(w>=3 && sorted_runs[w].count(key))return true;
        }
        return false;
    }
    int forbidden(int root,int dir,int depth_needed,const std::array<int,11>& sites) const {
        int anchors[4]={0,root,full^root,full},rejected=0;
        for(const Test& t:intervals[dir][depth_needed]){
            int target=anchors[t.base];
            for(int b=t.changed;b;)target^=1<<sites[next(b)];
            if(depth_needed)rejected|=toggles[t.allow_turn][target];
            else if(shape[target]&(t.allow_turn?3:1))return full;
        }
        return rejected;
    }
    bool permits_runs(int dir,const std::array<int,11>& sites) const {
        std::array<int,21> p,inv;p.fill(-1);inv.fill(-1);
        for(int i=0;i<depth;++i){p[ranks[dir][i]]=sites[i];inv[sites[i]]=ranks[dir][i];}
        for(int i=0;i<depth;++i)
            if(has_run(p,ranks[dir][i]) || has_run(inv,sites[i]))return false;
        return true;
    }
};
