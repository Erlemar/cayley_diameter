// Exact transport of three virtual rank marks, with a certified terminal
// upper bound for every local ordering in each marked terminal class.
struct ThreeMarks {
    using Field=std::array<std::uint16_t,100>;
    using Groups=std::vector<std::vector<Row>>;
    struct Seed {int mask, first, second, last;};
    std::array<std::vector<Field>,5> good;
    const Row& index;
    Row reflected;

    static Groups local_groups(int w) {
        Census census(w);
        std::vector<Bits> distances;
        for (int e=0; e<=w/2; ++e) distances.push_back(census.explore(e));
        int total=w==10 ? w*w*w : w*w;
        std::vector<std::unordered_set<std::uint64_t>> keys(total);
        for (State s=0; s<census.total; ++s) {
            const auto order=census.decode(s);
            auto at=[&](int rank){return int(std::find(order.begin(),order.end(),rank)-order.begin());};
            int group=w*at(0)+at(1);
            if (w==10) group=w*group+at(w-1);
            State inverse=census.inverse(s);
            std::uint64_t key=distances[0][s]%2;
            for (int e=0; e<=w; ++e) {
                int cost=e<=w/2 ? distances[e][inverse] : distances[w-e][s];
                key=16*key+cost/2;
            }
            keys[group].insert(key);
        }
        Groups result(total);
        for (int g=0; g<total; ++g) {
            std::vector<std::uint64_t> sorted(keys[g].begin(),keys[g].end());
            std::sort(sorted.rbegin(),sorted.rend());
            for (auto key : sorted) {
                int sign=int(key>>(4*(w+1)));
                Row row(w+1);
                for (int e=w; e>=0; --e) {row[e]=2*int(key%16)+(sign+e*(w-e))%2; key/=16;}
                bool dominated=false;
                for (const Row& upper : result[g]) if (upper[0]%2==sign) {
                    int e=0;
                    while (e<=w && upper[e]>=row[e]) ++e;
                    if (e>w) {dominated=true; break;}
                }
                if (!dominated) result[g].push_back(std::move(row));
            }
        }
        return result;
    }

    static void include(Terminals& price,const Row& red,const Row& blue) {
        int w=int(red.size())-1, b=n-w, p=(red[0]+blue[0])%2;
        for (int e=0; e<n; ++e) {
            int best=100;
            for (int i=std::max(0,e-b); i<=std::min(w,e); ++i) {
                int j=e-i;
                best=std::min(best,red[i]+blue[j]+rectangle(w-i,j)+rectangle(i,b-j));
            }
            price[p][e]=std::max(price[p][e],best);
        }
    }

    ThreeMarks(const MarkedArcs& marked,const MarkedTransport& transport,const Prices& prices,
               const LocalRankPrices& nine,const LocalRankPrices& twelve,int cap,bool previous=false)
        : index(marked.index), reflected(count) {
        for (int m=1; m<count; ++m) {
            int b=__builtin_ctz(unsigned(m));
            reflected[m]=reflected[m&(m-1)]|(1<<mirror(b));
        }
        std::array<std::vector<Seed>,80> seeds;
        auto seed=[&](int m,int l,int s,int r,int offset,const Terminals& terminal){
            auto at=[&](int i){return InverseWindows::rank_at(m,i);};
            for (int p=0; p<2; ++p) {
                int c=terminal[p][offset];
                if (c<=0 || c%2!=p) throw std::logic_error("Invalid three-rank terminal");
                seeds[c].push_back({index[m],at(l),at(s),at(r)});
            }
        };
        auto groups=local_groups(10);
        for (int i=0; i<10; ++i) for (int j=0; j<10; ++j) for (int k=0; k<10; ++k) {
            if (i==j || i==k || j==k) continue;
            Terminals price{};
            for (const auto& a : groups[(i*10+j)*10+k]) for (const auto& b : prices[11]) include(price,a,b);
            for (int h=0; h<n; ++h) {
                int e=(n-h)%n, arc=rotate_right((1<<10)-1,e);
                seed(arc,(h+i)%n,(h+j)%n,(h+k)%n,e,price);
            }
        }
        auto leading=local_groups(9);
        for (int side=0; side<2; ++side) {
            std::vector<Terminals> price(9*9*12);
            auto add=[&](int i,int j,const Row& red){
                for (const auto& b : twelve.endpoints) {
                    int outside=side ? b.last : b.first;
                    include(price[(i*9+j)*12+outside],red,b.costs);
                }
            };
            if (side) {
                for (const auto& a : nine.endpoints) add(a.first,a.last,a.costs);
            } else {
                for (int g=0; g<81; ++g) for (const Row& a : leading[g]) add(g/9,g%9,a);
            }
            for (int h=0; h<n; ++h) {
                int arc=rotate_right((1<<9)-1,(n-h)%n);
                for (int i=0; i<9; ++i) for (int j=0; j<9; ++j) if (i!=j) for (int l=0; l<12; ++l) {
                    int x=(h+i)%n, y=(h+j)%n, z=(h+9+l)%n;
                    seed(arc|(1<<z),side?z:x,side?x:y,side?y:z,(side+n-h)%n,price[(i*9+j)*12+l]);
                }
            }
        }
        std::size_t size=transport.masks.size();
        std::array<std::vector<Field>,2> seen{std::vector<Field>(size),std::vector<Field>(size)};
        std::vector<Field> frontier(size),next(size);
        for (int c=0; c<=cap; ++c) {
            for (auto s : seeds[c]) frontier[s.mask][10*s.first+s.second]|=1<<s.last;
            auto& old=seen[c%2];
            for (std::size_t h=0; h<size; ++h) {
                auto& row=frontier[h];
                int any=0;
                for (int i=0; i<100; ++i) {row[i]&=~old[h][i]; old[h][i]|=row[i]; any|=row[i];}
                if (!any || c==cap) continue;
                for (const auto& edge : transport.edges[h]) {
                    const auto& perm=transport.permutations[edge.action];
                    const auto& bits=transport.images[edge.action];
                    auto& dest=next[edge.target];
                    for (int i=0; i<10; ++i) for (int j=0; j<10; ++j)
                        dest[perm[i]*10+perm[j]]|=bits[row[i*10+j]];
                }
            }
            int gap=cap-c;
            if (gap==0 || gap==1 || gap==3 || (previous && (gap==2 || gap==4))) good[gap]=old;
            frontier.swap(next);
            std::fill(next.begin(),next.end(),Field{});
        }
        std::uint64_t remaining=size*720;
        for (const auto& field : good[0]) for (auto bits : field) remaining-=__builtin_popcount(bits);
        if (cap==41 && remaining!=19321116) throw std::logic_error("Incomplete three-rank transport");
        std::cout<<"Three-rank states remaining at "<<cap<<": "<<remaining<<std::endl;
    }

    static int mirror(int site) { return (9-site+n)%n; }
    bool covered(int cost,int m,int first,int second,int last) const {
        auto at=[&](int i){return InverseWindows::rank_at(m,i);};
        return good[cost][index[m]][10*at(first)+at(second)]&(1<<at(last));
    }
    bool escapes(int m,int x,int y,int z,int next,int gap) const {
        return !covered(gap,m,x,y,z) && !covered(gap+1,m^(1<<z)^(1<<next),x,y,next)
               && !covered(gap+3,m,y,x,z);
    }
    bool pair(int m,int out,int in,int v,int after_out,int after_in,int gap=0) const {
        if (!escapes(m|(1<<in),out,(after_out+1)%n,in,(after_in+1)%n,gap)) return false;
        return escapes(reflected[v|(1<<after_in)],mirror(after_in),mirror((in+n-1)%n),
                       mirror(after_out),mirror((out+n-1)%n),gap);
    }
};
