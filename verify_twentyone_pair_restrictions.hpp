// Necessary conditions for a 21-site board beyond its signed budget.
// This header is included inside the signed 21-site physical search namespace.
struct PairRestrictions {
    std::vector<unsigned char> sorted;
    struct Costs {unsigned char minimum=0,maximum=0;};
    std::array<std::vector<Costs>,2> tails;
    std::vector<unsigned> small;
    std::vector<std::vector<std::pair<int,int>>> nine;
    int total_known=0;

    void prepare_runs(int cap,bool five_boundary=false,bool odd_five_three=false,bool even_four=false,
                      bool odd_four_pair=false, bool odd_four_three_three=false,
                      bool odd_four_three=false) {
        sorted.assign(1<<n,0);
        auto seed=[&](std::vector<int> widths) {
            auto place=[&](auto&& self,int i,int occupied,int joins)->void {
                if (i==int(widths.size())) {sorted[joins]=1;return;}
                int w=widths[i];
                for (int j=0;j<n;++j) {
                    int positions=left((1<<w)-1,j);
                    if (!(occupied&positions))
                        self(self,i+1,occupied|positions,joins|left((1<<(w-1))-1,j));
                }
            };
            place(place,0,0,0);
        };
        if (cap==38) {seed({6});seed({4,4});if(five_boundary)seed({5,3});}
        else {seed({7});seed({6,3});seed({5,5});seed({5,4,3});seed({4,4,4});}
        if (even_four) {seed({5});seed({4,3,3});seed({3,3,3});} // (788), (809), all at even sign.
        if (odd_five_three) {seed({5,4});seed({5,3,3});seed({4,4,3});} // (788), (809)
        // Two disjoint fours lie either in a six-or-longer run, or in distinct
        // maximal runs. With any five, (940) or the disjoint five and triple (908) applies.
        if (odd_four_pair) seed({5});
        // With an anchored four and two disjoint triples, a maximal five
        // leaves a disjoint triple, and any second disjoint four invokes (959).
        if (odd_four_three_three) {seed({5});seed({4,4});}
        // The fixed four and triple cannot both lie in a maximal five.
        // An additional disjoint triple is covered by the completed (4,3,3) search.
        if (odd_four_three) {seed({5});seed({4,4});seed({4,3,3});}
        for (int mask=0;mask<=full;++mask) {
            if (pc(mask)>=10) sorted[mask]=1; // (681)
            if (pc(mask)==9) {
                int starts=mask&~left(mask,1);
                if (pc(starts)<=3 || pc(starts&right(mask,1))<=1) sorted[mask]=1; // (747), (730)
            }
        }
        for (int w=1;w<=full;w<<=1) for (int block=w;block<=full;block+=2*w)
            for (int j=0;j<w;++j) sorted[block+j]|=sorted[block-w+j];
        small.resize(1<<n);
    }

    void prepare(int used,int assigned,const std::array<int,n>& pos,const std::vector<int>& order,
                 const std::array<int,n>& arcs,int origin) {
        std::vector<int> sites,ranks[2];
        total_known=0;
        for (int i=0;i<n;++i) {
            if (!(used&bit(i))) sites.push_back(i);
            if (assigned&bit(i)) total_known+=AgreeingRun::distance(i,pos[i]);
        }
        for (int r:order) ranks[bool(arcs[origin]&bit(r))].push_back(r);
        int count=1<<sites.size();
        std::vector<int> physical(count);
        for (int s=1;s<count;++s) {
            int j=__builtin_ctz(unsigned(s));
            physical[s]=physical[s&(s-1)]|bit(sites[j]);
            small[physical[s]]=s;
        }
        for (int side:{0,1}) {
            tails[side].assign(count,{});
            for (int s=1;s<count;++s) {
                int remaining=pc(s),offset=int(ranks[side].size())-remaining;
                if (offset<0) continue;
                int low=255,high=0;
                for (int bits=s;bits;bits&=bits-1) {
                    int j=__builtin_ctz(unsigned(bits)),d=AgreeingRun::distance(ranks[side][offset],sites[j]);
                    auto tail=tails[side][s^bit(j)];
                    low=std::min(low,d+tail.minimum);high=std::max(high,d+tail.maximum);
                }
                tails[side][s]={static_cast<unsigned char>(low),static_cast<unsigned char>(high)};
            }
        }
        nine.assign(order.size()+1,{});
        for (int depth=0;depth<=int(order.size());++depth) {
            if (depth) assigned|=bit(order[depth-1]);
            for (int o=0;o<n;++o) {
                int missing=arcs[o]&~assigned;
                if (pc(missing)==1 && (!depth || (arcs[o]&bit(order[depth-1]))))
                    nine[depth].emplace_back(o,__builtin_ctz(unsigned(missing)));
            }
        }
    }
    bool travel(int free,int root,int paid,int cap) const {
        auto a=tails[0][small[free&~root]],b=tails[1][small[free&root]];
        return paid+a.minimum+b.minimum<=(cap==37?183:179) && paid+a.maximum+b.maximum>=(cap==37?124:135);
    }
};
