// At n=4k+1 the two length-2k walks meet across an edge. The three masks
// there and at the root specify four consecutive k-rank blocks and one rank.
struct MidpointInverse {
    int n,h,k,all,low,high,shapes;
    std::array<int,5> rank_block{};
    std::vector<int> arcs;
    std::vector<std::uint32_t> signatures;
    std::vector<int> highest;
    struct Range {short low=0,high=0;};
    std::array<std::vector<Range>,4> travel;

    explicit MidpointInverse(int size,int lo,int hi) : n(size),h(n/2),k(n/4),all((1<<n)-1),
        low(lo),high(hi),shapes(2*(k+1)*(k+1)*(k+1)),arcs(n),signatures(n*shapes*25) {
        if (n!=4*k+1) throw std::runtime_error("five blocks require n = 4k+1");
        rank_block[4]=1<<(3*k);
        for (int i=0;i<4;++i) rank_block[i]=((1<<k)-1)<<(i*k+(i==3));
        for (int o=0;o<n;++o) for (int j=0;j<h;++j) arcs[o]|=1<<((o+j)%n);
        for (int t=0;t<4;++t) {
            auto &values=travel[t];
            values.resize(1<<n);
            for (int mask=1;mask<=all;++mask) {
                int count=pop(mask);
                if (count>k) continue;
                int rank=t*k+(t==3)+count-1;
                int best=1000,worst=0;
                for (int bits=mask;bits;) {
                    int x=next(bits), delta=std::abs(rank-x);
                    delta=std::min(delta,n-delta);
                    const auto &v=values[mask^(1<<x)];
                    best=std::min(best,delta+v.low); worst=std::max(worst,delta+v.high);
                }
                values[mask]={short(best),short(worst)};
            }
        }
    }
    int shape(int zero,int one,int three,int singleton) const {
        return 2*((zero*(k+1)+one)*(k+1)+three)+singleton;
    }
    int index(int o,int type,int first,int last) const {return ((o*shapes+type)*5+first)*5+last;}

    template<class Vertices>
    void fill(const Vertices &nodes,const std::vector<std::array<int,21>> &ends) {
        highest.assign(signatures.size()*25,-1);
        std::vector<int> order;
        for (int i=0;i<int(nodes.size());++i) order.push_back(i);
        std::sort(order.begin(),order.end(),[&](int a,int b){return nodes[a].priority>nodes[b].priority;});
        for (int o=0;o<n;++o) {
            std::array<int,5> zones{};
            for (int i=0;i<5;++i)
                zones[i]=(rank_block[i]>>o)|((rank_block[i]&((1<<o)-1))<<(n-o));
            for (int i:order) {
                const auto &node=nodes[i];
                int m=node.mask;
                int t=shape(pop(m&zones[0]),pop(m&zones[1]),pop(m&zones[3]),(m&zones[4])!=0);
                // The preceding edge omits blue first; the next edge omits blue last.
                int possible=0, cf=node.edge[1].sites, cz=node.edge[0].sites;
                for (int c=0;c<5;++c) for (int z=0;z<5;++z) {
                    int fs=cf&zones[c],ls=cz&zones[z];
                    if (fs && ls && ((fs|ls)&((fs|ls)-1))) possible|=1<<(5*c+z);
                }
                if (!possible) continue;
                for (int a=0;a<5;++a) {
                    int bs=0;
                    for (int bits=m&zones[a];bits;) bs|=ends[node.raw_index][next(bits)];
                    for (int b=0;b<5;++b) if (bs&zones[b]) {
                        int row=index(o,t,a,b);
                        int fresh=possible&~signatures[row];
                        for (;fresh;fresh&=fresh-1)
                            highest[std::size_t(row)*25+__builtin_ctz(unsigned(fresh))]=node.priority;
                        signatures[row]|=possible;
                    }
                }
            }
        }
    }
    template<class Vertices,class Marks>
    void fill_marked(const Vertices &nodes,const Marks &marks) {
        highest.assign(signatures.size()*25,-1);
        using Zones=std::array<int,5>;
        std::vector<Zones> zones(n);
        for (int o=0;o<n;++o) for (int c=0;c<5;++c)
            zones[o][c]=(rank_block[c]>>o)|((rank_block[c]&((1<<o)-1))<<(n-o));
        std::vector<int> order(nodes.size());
        for (int i=0;i<int(nodes.size());++i) order[i]=i;
        std::sort(order.begin(),order.end(),[&](int a,int b){return nodes[a].priority>nodes[b].priority;});
        for (int i:order) {
            const auto &node=nodes[i];
            int m=node.mask,first=node.edge[1].sites,last=node.edge[0].sites;
            // All four named sites here belong to one inverse window.
            int front[21][21][21]{};
            for (int as=m;as;) {
                int a=next(as);
                for (int bs=marks.rows[i].ends[a];bs;) {
                    int b=next(bs);
                    for (int zs=last;zs;) {
                        int z=next(zs);
                        for (int cs=first&~(1<<z);cs;) {
                            int c=next(cs);
                            if (marks.permits(i,0,a,b,c,z)) front[a][b][z]|=1<<c;
                        }
                    }
                }
            }
            for (int o=0;o<n;++o) {
                const auto &zone=zones[o];
                int t=shape(pop(m&zone[0]),pop(m&zone[1]),pop(m&zone[3]),bool(m&zone[4]));
                int columns=0;
                for (int c=0;c<5;++c) for (int z=0;z<5;++z) {
                    int fs=first&zone[c],ls=last&zone[z];
                    if (fs && ls && pop(fs|ls)>1) columns|=1<<(5*c+z);
                }
                for (int a=0;a<5;++a) for (int b=0;b<5;++b) {
                    int aa=m&zone[a],bb=m&zone[b];
                    if (!aa || !bb || pop(aa|bb)<2) continue;
                    int row=index(o,t,a,b);
                    for (int missing=columns&~signatures[row];missing;) {
                        int col=next(missing),blue=first&zone[col/5],back=last&zone[col%5];
                        bool found=false;
                        for (int as=aa;as && !found;) {
                            int x=next(as);
                            for (int bs=bb&marks.rows[i].ends[x];bs && !found;) {
                                int y=next(bs);
                                for (int zs=back;zs && !found;) found=(front[x][y][next(zs)]&blue)!=0;
                            }
                        }
                        if (found) {
                            signatures[row]|=1<<col;
                            highest[std::size_t(row)*25+col]=node.priority;
                        }
                    }
                }
            }
        }
    }
    bool permits(int root,int v,int w,int e,int threshold) const {
        std::array<int,4> cells{root&v,root&w,w&~root,v&~root};
        int delta=std::abs(3*k-e),minimum=std::min(delta,n-delta),maximum=minimum;
        for (int i=0;i<4;++i) {
            const auto &bound=travel[i][cells[i]];
            minimum+=bound.low; maximum+=bound.high;
        }
        if (low>maximum || high<minimum) return false;
        auto block=[&](int site) {
            int b=1<<site;
            if (b&root) return (b&v)?0:1;
            if (b&v) return 3;
            return site==e?4:2;
        };
        for (int o=0;o<n;++o) {
            int arc=arcs[o];
            int t=shape(pop(arc&cells[0]),pop(arc&cells[1]),pop(arc&cells[3]),(arc>>e)&1);
            int a=block(o),b=block((o+h-1)%n),c=block((o+h)%n),z=block((o+n-1)%n);
            int row=index(o,t,a,b),column=5*c+z;
            if (!(signatures[row]&(1<<column))) return false;
            if (threshold>=0 && highest[std::size_t(row)*25+column]<threshold) return false;
        }
        return true;
    }
};
