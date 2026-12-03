// Bounds on a physical window when the two color orders are partially specified.
struct OrderedWindow {
    using Slot=std::array<unsigned char,n>;
    using Costs=std::array<unsigned char,2*n>;
    const LocalRankPrices &red,&blue;
    int w,b,cap;
    std::vector<Slot> slot;
    std::vector<std::vector<Slot>> alternate;
    Bits distance;
    std::vector<Costs> terminal;
    std::array<std::array<int,13>,n> extra{};

    int group(int l,int r,int f,int z) const { return ((l*(w+1)+r)*(b+1)+f)*(b+1)+z; }

    OrderedWindow(const LocalRankPrices& left,const LocalRankPrices& right,int budget)
        : red(left),blue(right),w(left.width),b(right.width),cap(budget),slot(count),distance(count,255),
          terminal((w+1)*(w+1)*(b+1)*(b+1)) {
        for (int e=0; e<n; ++e) for (int i=std::max(0,e-b); i<=std::min(w,e); ++i)
            extra[e][i]=rectangle(w-i,e-i)+rectangle(i,b-e+i);
        for (const auto& a : red.endpoints) for (const auto& v : blue.endpoints) {
            auto& price=terminal[group(a.first,a.last,v.first,v.last)];
            int p=(a.costs[0]+v.costs[0])%2;
            for (int e=0; e<n; ++e) {
                int best=100;
                for (int i=std::max(0,e-b); i<=std::min(w,e); ++i)
                    best=std::min(best,a.costs[i]+v.costs[e-i]+extra[e][i]);
                price[n*p+e]=std::max<int>(price[n*p+e],best);
            }
        }
        for (int l=0; l<w; ++l) for (int r=0; r<w; ++r) if (l!=r)
            for (int f=0; f<b; ++f) for (int z=0; z<b; ++z) if (f!=z) {
                const auto& exact=terminal[group(l,r,f,z)];
                for (int id : {group(l,r,b,z),group(l,r,f,b),group(l,w,f,b),group(w,r,b,z)}) {
                    auto& relaxed=terminal[id];
                    for (int i=0; i<2*n; ++i) relaxed[i]=std::max(relaxed[i],exact[i]);
                }
            }
        int goal=(1<<w)-1;
        Row queue{goal};
        distance[goal]=0;
        std::iota(slot[goal].begin(),slot[goal].end(),0);
        for (std::size_t at=0; at<queue.size(); ++at) {
            int m=queue[at];
            for (int i=0; i<n; ++i) {
                int line=rotate_right(m,i), v=line&15;
                for (int dir : {1,3}) {
                    int shifted=dir==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
                    int next=rotate_right(line^v^shifted,(n-i)%n);
                    if (distance[next]!=255) continue;
                    queue.push_back(next);
                    distance[next]=distance[m]+1;
                    slot[next]=slot[m];
                    for (int j=0; j<4; ++j) slot[next][(i+j)%n]=slot[m][(i+(j+dir)%4)%n];
                }
            }
        }
    }

    void add_gatherings() {
        Row order;
        for (int m=0; m<count; ++m) if (distance[m]!=255) order.push_back(m);
        std::sort(order.begin(),order.end(),[&](int x,int y){return distance[x]<distance[y];});
        auto mix=[](std::uint32_t x) {
            x^=x>>16; x*=0x7feb352du; x^=x>>15; x*=0x846ca68bu; return x^(x>>16);
        };
        auto mirror=[&](int i){ return (w-1-i+n)%n; };
        for (int choice=0; choice<3; ++choice) {
            alternate.emplace_back(count);
            auto& route=alternate.back();
            int goal=(1<<w)-1;
            route[goal]=slot[goal];
            for (int m : order) if (m!=goal) {
                if (choice==0) {
                    int reflected=0;
                    for (int i=0; i<n; ++i) if (m&(1<<i)) reflected|=1<<mirror(i);
                    for (int i=0; i<n; ++i) route[m][i]=mirror(slot[reflected][mirror(i)]);
                    continue;
                }
                int previous=-1, start=0, direction=0;
                std::uint32_t best=~std::uint32_t(0);
                for (int i=0; i<n; ++i) {
                    int line=rotate_right(m,i), v=line&15;
                    for (int dir : {1,3}) {
                        int shifted=dir==1 ? (v>>1)|((v&1)<<3) : ((v<<1)&15)|(v>>3);
                        int next=rotate_right(line^v^shifted,(n-i)%n);
                        if (distance[next]+1!=distance[m]) continue;
                        auto key=mix(std::uint32_t(m)*43u+2*i+(dir==3)+std::uint32_t(choice)*0x9e3779b9u);
                        if (previous<0 || key<best) { previous=next; start=i; direction=dir; best=key; }
                    }
                }
                if (previous<0) throw std::logic_error("Missing shortest gathering");
                route[m]=route[previous];
                for (int j=0; j<4; ++j)
                    route[m][(start+j)%n]=route[previous][(start+(j+4-direction)%4)%n];
            }
        }
    }

    // The sentinel n permits every completion of this endpoint.
    bool escapes(int m,int l,int r,int f,int z) const {
        for (int t=0; t<n; ++t) {
            int d=distance[m], e=(n-t)%n;
            for (std::size_t g=0; g<=alternate.size(); ++g) {
                const auto& sites=g==0 ? slot[m] : alternate[g-1][m];
                auto local=[&](int at,int off,int sentinel) {
                    return at==n ? sentinel : int(sites[(at+n-t)%n])-off;
                };
                int id=group(local(l,0,w),local(r,0,w),local(f,w,b),local(z,w,b));
                int cost=terminal[id][((cap+d)%2)*n+e];
                if (!cost) throw std::logic_error("Missing joint price");
                if (d+cost<=cap) return false;
            }
            m=rotate_right(m,1);
        }
        return true;
    }

    bool prefixes_escape(int m,const std::array<int,n>& pos,int start) const {
        std::array<std::array<int,7>,4> sites{};
        std::array<int,4> lens{};
        for (int side=0; side<4; ++side) for (int i=0; i<7; ++i) {
            int rank=side==0 ? i : side==1 ? w-1-i : side==2 ? w+i : n-1-i;
            int location=pos[(rank+start)%n];
            if (location<0) break;
            sites[side][lens[side]++]=(location+n-start)%n;
        }
        for (int t=0; t<n; ++t) {
            for (std::size_t g=0; g<=alternate.size(); ++g) {
                const auto& loc=g==0 ? slot[m] : alternate[g-1][m];
                auto row=[&](int side)->const LocalRankPrices::Packed& {
                    const auto& data=side<2 ? red : blue;
                    int code=0, used=0;
                    for (int j=0; j<lens[side]; ++j) {
                        int at=loc[(sites[side][j]+n-t)%n]-(side<2 ? 0 : w);
                        if (side%2) at=data.width-1-at;
                        code=LocalRankPrices::append(data.width,j,code,used,at);
                    }
                    return data.prefixes[lens[side]][code];
                };
                const auto& a=row(0); const auto& ar=row(1);
                const auto& v=row(2); const auto& vr=row(3);
                int e=(n-t)%n, d=distance[m], p=(cap+d)%2;
                bool both=true;
                for (int sign=0; sign<2; ++sign) {
                    int s=13*sign, h=13*(p^sign);
                    bool fits=false;
                    for (int i=std::max(0,e-b); i<=std::min(w,e); ++i) {
                        int j=e-i;
                        int price=std::min(a[s+i],ar[s+w-i])+std::min(v[h+j],vr[h+b-j])+extra[e][i];
                        if (price+d<=cap) {fits=true; break;}
                    }
                    if (!fits) {both=false; break;}
                }
                if (both) return false;
            }
            m=rotate_right(m,1);
        }
        return true;
    }
};

struct OrderedTests {
    const OrderedWindow &nine,&ten;
    const MarkedArcs& marked;
    std::function<bool(int,int,int,int,int,int)> pair{};
    void trim(WindowGraph& graph,Bits& active) const {
        for (int m=0; m<count; ++m) {
            auto& edges=graph[m];
            if (!active[m]) {edges.clear(); continue;}
            edges.erase(std::remove_if(edges.begin(),edges.end(),[&](const Edge& e){
                return !active[e.to] || !nine.escapes(m,e.removed,n,e.added,n);
            }),edges.end());
        }
        for (;;) {
            std::vector<Bits> flags(count);
            for (int m=0; m<count; ++m) flags[m].resize(graph[m].size());
            for (int m=0; m<count; ++m) for (std::size_t i=0; i<graph[m].size(); ++i) {
                const auto& e=graph[m][i];
                int v=e.to, last=(e.added+n-1)%n, previous=(e.removed+n-1)%n;
                for (std::size_t j=0; j<graph[v].size(); ++j) {
                    if ((flags[m][i]&1) && (flags[v][j]&2)) continue;
                    const auto& after=graph[v][j];
                    int first=after.removed, next=after.added;
                    if (first==last || previous==next) continue;
                    if (marked.bound(v,first,last,nine.cap%2)<=nine.cap) continue;
                    if (pair && !pair(m,e.removed,e.added,v,first,next)) continue;
                    if (!nine.escapes(v,first,last,next,previous)) continue;
                    if (!ten.escapes(v|(1<<next),first,next,n,previous)) continue;
                    if (!ten.escapes(m|(1<<e.added),e.removed,e.added,(next+1)%n,n)) continue;
                    flags[m][i]|=1;
                    flags[v][j]|=2;
                }
            }
            bool changed=false;
            for (int m=0; m<count; ++m) if (!graph[m].empty()) {
                std::size_t j=0;
                auto& rows=graph[m];
                for (std::size_t i=0; i<rows.size(); ++i) if (flags[m][i]==3) rows[j++]=rows[i];
                changed|=j!=rows.size();
                rows.resize(j);
            }
            if (!changed) break;
        }
        for (int m=0; m<count; ++m) active[m]=!graph[m].empty();
    }

    bool possible(const WindowHistory& history,const std::array<int,n>& pos,int step) const {
        auto loc=[&](int rank,int start){return (pos[rank%n]+n-start)%n;};
        if (pair && step) {
            int j=step-1;
            if (!pair(history[j][0],loc(j,j),loc(j+9,j),history[step][0],loc(step,step),loc(step+9,step))) return false;
        }
        if (step && !nine.escapes(history[step][0],loc(step,step),loc(step+8,step),
                                   loc(step+9,step),loc(step-1,step))) return false;
        if (step>=2) {
            int j=step-1;
            if (!ten.escapes(history[j][1],loc(j,j),loc(j+9,j),loc(j+10,j),loc(j-1,j))) return false;
            for (int start : {0,step,step/2})
                if (!nine.prefixes_escape(history[start][0],pos,start)
                    || !ten.prefixes_escape(history[start][1],pos,start)) return false;
        }
        return true;
    }
};
