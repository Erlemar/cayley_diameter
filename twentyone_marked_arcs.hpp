// Marked versions of the arc bounds in verify_twentyone_arcs.cpp.
// The caller supplies the same-sign maximal profiles of the complementary arc.
struct MarkedArcs {
    int width;
    Row index;
    std::vector<std::array<unsigned char,2>> costs;

    static std::vector<Terminals> local(int w,const std::vector<Row>& other) {
        Census census(w);
        std::vector<Bits> distances;
        for (int i=0; i<=w/2; ++i) distances.push_back(census.explore(i));
        std::vector<std::unordered_set<uint64_t>> groups(w*w);
        for (State s=0; s<census.total; ++s) {
            State inverse=census.inverse(s);
            uint64_t key=distances[0][s]%2;
            for (int e=0; e<=w; ++e) {
                int length=e<=w/2 ? distances[e][inverse] : distances[w-e][s];
                if (length>=32) throw std::logic_error("Marked profile overflow");
                key=16*key+length/2;
            }
            Order u=census.decode(s);
            int first=int(std::find(u.begin(),u.end(),0)-u.begin());
            int last=int(std::find(u.begin(),u.end(),w-1)-u.begin());
            groups[w*first+last].insert(key);
        }
        int b=n-w;
        std::unordered_map<uint64_t,Terminals> evaluated;
        std::vector<Terminals> maxima(w*w);
        for (int pair=0; pair<w*w; ++pair) for (uint64_t key : groups[pair]) {
            auto entry=evaluated.try_emplace(key,Terminals{});
            auto& prices=entry.first->second;
            if (entry.second) {
                int sign=int(key>>(4*(w+1)));
                Row a(w+1);
                for (int i=w; i>=0; --i) {
                    a[i]=2*int(key%16)+(sign+i*(w-i))%2;
                    key/=16;
                }
                for (const Row& d : other) for (int e=0; e<n; ++e) {
                    int best=100;
                    for (int i=std::max(0,e-b); i<=std::min(w,e); ++i) {
                        int j=e-i;
                        best=std::min(best,a[i]+d[j]+rectangle(w-i,j)+rectangle(i,b-j));
                    }
                    int& h=prices[(sign+d[0])%2][e];
                    h=std::max(h,best);
                }
            }
            for (int p=0; p<2; ++p) for (int e=0; e<n; ++e)
                maxima[pair][p][e]=std::max(maxima[pair][p][e],prices[p][e]);
        }
        return maxima;
    }

    MarkedArcs(int a,const std::vector<Row>& complement,const std::array<Bits,2>& unmarked)
        : width(a), index(count,-1) {
        const auto maxima=local(a,complement);
        int goal=(1<<a)-1;
        Bits distance(count,255);
        std::vector<std::array<unsigned char,n>> slot(count);
        std::iota(slot[goal].begin(),slot[goal].end(),0);
        Row queue{goal};
        distance[goal]=0;
        for (std::size_t k=0; k<queue.size(); ++k) {
            int m=queue[k];
            for (int i=0; i<n; ++i) {
                int word=rotate_right(m,i), v=word&15;
                for (int dir : {1,3}) {
                    int r=dir==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
                    int next=rotate_right(word^v^r,(n-i)%n);
                    if (distance[next]!=255) continue;
                    distance[next]=distance[m]+1;
                    queue.push_back(next);
                    slot[next]=slot[m];
                    for (int j=0; j<4; ++j) slot[next][(i+j)%n]=slot[m][(i+(j+dir)%4)%n];
                }
            }
        }
        costs.resize(queue.size()*a*a);
        for (std::size_t k=0; k<queue.size(); ++k) {
            int m=queue[k];
            index[m]=int(k);
            Row sites;
            for (int j=0; j<n; ++j) if (m&(1<<j)) sites.push_back(j);
            auto* values=costs.data()+k*a*a;
            std::fill_n(values,a*a,std::array<unsigned char,2>{unmarked[0][m],unmarked[1][m]});
            for (int t=0; t<n; ++t) {
                int q=rotate_right(m,t), r=distance[q];
                std::array<int,10> where;
                for (int i=0; i<a; ++i) where[i]=slot[q][(sites[i]+n-t)%n];
                for (int i=0; i<a; ++i) for (int j=0; j<a; ++j) if (i!=j) {
                    const auto& price=maxima[where[i]*a+where[j]];
                    auto& v=values[i*a+j];
                    for (int p=0; p<2; ++p) v[p]=std::min<int>(v[p],r+price[(p+r)%2][(n-t)%n]);
                }
            }
        }
    }

    const auto* row(int mask,int first) const {
        int rank=__builtin_popcount(unsigned(mask&((1<<first)-1)));
        return costs.data()+(std::size_t(index[mask])*width+rank)*width;
    }
    int bound(int mask,int first,int last,int p) const {
        int rank=__builtin_popcount(unsigned(mask&((1<<last)-1)));
        return row(mask,first)[rank][p];
    }
    using FailureRow=std::array<std::uint16_t,10>;
    FailureRow failures(int mask,int budget) const {
        FailureRow result{};
        const auto* v=costs.data()+std::size_t(index[mask])*width*width;
        for (int i=0; i<width; ++i) for (int j=0; j<width; ++j)
            if (i!=j && v[i*width+j][budget%2]>budget) result[i]|=1u<<j;
        return result;
    }

    // A successful certificate after one physical turn gives one at this budget.
    // Each entire layer reads a frozen smaller-budget table.
    void extend(int first_budget,int last_budget) {
        constexpr int expected_masks[2][4]={{267308,226775,162584,86511},{320644,266087,184623,96449}};
        constexpr int expected_pairs[2][4]={{13674103,9466825,5234114,1851498},{18705992,11957013,5916706,1695749}};
        for (int cap=first_budget; cap<=last_budget; ++cap) {
            std::vector<FailureRow> lower(count);
            for (int m=0; m<count; ++m) if (index[m]>=0) lower[m]=failures(m,cap-1);
            int masks=0, pairs=0;
            for (int m=0; m<count; ++m) if (index[m]>=0) {
                auto current=failures(m,cap);
                int any=0;
                for (auto row : current) any|=row;
                if (!any) continue;
                std::array<int,10> sites{};
                int size=0;
                for (int j=0; j<n; ++j) if (m&(1<<j)) sites[size++]=j;
                for (int start=0; start<n && any; ++start) {
                    int z=rotate_right(m,start), v=z&15;
                    for (int dir : {1,3}) {
                        int shifted=dir==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
                        int next=rotate_right(z^v^shifted,(n-start)%n);
                        std::array<int,10> destination{};
                        for (int i=0; i<width; ++i) {
                            int relative=(sites[i]+n-start)%n;
                            int to=relative<4 ? (start+(relative+4-dir)%4)%n : sites[i];
                            destination[i]=__builtin_popcount(unsigned(next&((1<<to)-1)));
                        }
                        any=0;
                        for (int i=0; i<width; ++i) if (current[i]) {
                            int allowed=lower[next][destination[i]], remaining=current[i];
                            while (remaining) {
                                int j=__builtin_ctz(unsigned(remaining));
                                remaining&=remaining-1;
                                if (!(allowed&(1<<destination[j]))) current[i]&=~(1u<<j);
                            }
                            any|=current[i];
                        }
                        if (!any) break;
                    }
                }
                auto* v=costs.data()+std::size_t(index[m])*width*width;
                for (int i=0; i<width; ++i) {
                    pairs+=__builtin_popcount(current[i]);
                    for (int j=0; j<width; ++j) if (i!=j && !(current[i]&(1<<j))) {
                        auto& c=v[i*width+j][cap%2];
                        c=std::min<int>(c,cap);
                    }
                }
                masks+=any!=0;
            }
            int k=cap-40;
            if (k>=0 && k<4 && expected_masks[width-9][k] &&
                (masks!=expected_masks[width-9][k] || pairs!=expected_pairs[width-9][k]))
                throw std::logic_error("Marked one-turn exclusion count mismatch");
            std::cout<<"Width "<<width<<" budget "<<cap<<" surviving masks "<<masks
                     <<" endpoint pairs "<<pairs<<std::endl;
        }
    }
    bool some_last(int mask,int first,int p,int limit) const {
        const auto* v=row(mask,first);
        int skip=__builtin_popcount(unsigned(mask&((1<<first)-1)));
        for (int j=0; j<width; ++j) if (j!=skip && v[j][p]>limit) return true;
        return false;
    }
};
