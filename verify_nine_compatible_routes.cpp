// Sort both lists to a common cyclic order by removing blocks at either end.
#define WRAPPED4_MULTIPLE_GAPS_LIBRARY
#include "verify_eight_multiple_gaps.cpp"

namespace {
#ifndef WRAPPED4_END_BLOCKS
#define WRAPPED4_END_BLOCKS 10
#endif
constexpr int end_blocks=WRAPPED4_END_BLOCKS;
// Uniform searches always mark exactly the pieces of widths 2, 3 and 4.
// Their remaining linear cost depends on these widths and the relative order.
struct UniformLinearCache {
    struct Entry {std::uint64_t key=0;int value=0;};
    std::vector<Entry> entries=std::vector<Entry>(1<<19);
    Entry& at(std::uint64_t key) {return entries[(key*11400714819323198485ull)>>(64-19)];}
};
struct EndRoutes {
    const Order &width;
    int variable,full;
    Packets &packets;
    std::array<int,1<<end_blocks> sums{},cache{};
    Order forward[2][2];
    UniformLinearCache* shared;
    int prefix[2][2][end_blocks]{},position[2][2][end_blocks]{};
    EndRoutes(const Order& src,const Order& dst,const Order& widths,int growing,Packets& prices,
              UniformLinearCache* memo=nullptr):
        width(widths),variable(growing),full((1<<int(width.size()))-1),packets(prices),shared(memo) {
        if (width.size()>end_blocks || (memo && width.size()>11)) throw std::runtime_error("too many fixed-cut blocks");
        for (int m=1;m<=full;++m) sums[m]=sums[m&(m-1)]+width[__builtin_ctz(unsigned(m))];
        for (int side:{0,1}) for (int reverse:{0,1}) {
            auto& order=forward[side][reverse];order=side?dst:src;
            if (reverse) std::reverse(order.begin(),order.end());
            int earlier=0,at=0;
            for (int i:order) {prefix[side][reverse][i]=earlier;position[side][reverse][i]=at++;earlier|=1<<i;}
        }
        cache.fill(-1);cache[0]=0;
    }
    int solve(int mask) {
        int& best=cache[mask];if (best>=0) return best;
        if (!shared) return best=calculate(mask);
        int left=mask,order=0,count=population(left);
        std::uint64_t lengths=1;
        for (int i:forward[0][0]) if (left&(1<<i)) {
            left^=1<<i;
            order=order*count+population(left&prefix[1][0][i]);
            --count;
            lengths=4*lengths+width[i]-1;
        }
        // Up to eleven blocks have fewer than 2^26 relative orders.
        std::uint64_t key=(lengths<<26)|unsigned(order);
        if (shared->at(key).key==key) return best=shared->at(key).value;
        best=calculate(mask);
        shared->at(key)={key,best};
        return best;
    }
    int calculate(int mask) {
        int best=10000;
        int area=0;
        for (int i:forward[1][0]) if (mask&(1<<i))
            area+=width[i]*sums[mask&prefix[0][0][i]&~prefix[1][0][i]];
        if (area==0) return best=0;
        int floor=2*(area%3);
        if (!(mask&variable) && sums[mask]<=9) {
            std::array<int,9> permutation{};int at=0;
            for (int i:forward[0][0]) if (mask&(1<<i)) {
                int start=sums[mask&prefix[1][0][i]];
                for (int j=0;j<width[i];++j) permutation[at++]=start+j;
            }
            best=3*wrapped_packets::local_table.padded(permutation,at)-area;
        }
        for (int side:{0,1}) for (int rev:{0,1}) {
            int left=mask;Band band;
            for (int i:forward[1-side][rev]) if (left&(1<<i)) {
                int depth=sums[left&prefix[side][rev][i]];
                left^=1<<i;
                if (!depth && band.empty()) return best=solve(left);
                band.push_back({representative(width[i]),representative(depth),position[side][rev][i],
                                bool(variable&(1<<i)) || width[i]>4});
                int cost=band.size()==1?rectangle(width[i],depth):packets(band);
                if (cost<best) best=std::min(best,cost+solve(left));
                if (best==floor) return best;
                if (band.size()==3) break;
            }
        }
        if (best<floor || (best-floor)%6) throw std::runtime_error("invalid endpoint route excess");
        return best;
    }
};

std::vector<Order> extensions(int mask,const Order& from,const Order& to) {
    std::array<int,end_blocks> prior{};
    int seen=0;
    for (int x:from) {prior[x]=seen;seen|=1<<x;}
    seen=0;
    for (int x:to) {prior[x]&=seen;seen|=1<<x;}
    std::vector<Order> result;Order chosen;
    auto enumerate=[&](auto&& self,int left)->void {
        if (!left) {result.push_back(chosen);return;}
        for (int x:to) if ((left&(1<<x)) && !(prior[x]&left)) {
            chosen.push_back(x);self(self,left^(1<<x));chosen.pop_back();
        }
    };
    enumerate(enumerate,mask);
    return result;
}

int compatible_price(const Order& from,const Order& to,const Order& width,int colors,int variable,
                     int limit,Packets& prices,int total_area=-1,UniformLinearCache* memo=nullptr) {
    int k=width.size(),full=(1<<k)-1;
    auto lows=extensions(colors,from,to),ups=extensions(full^colors,to,from);
    auto area=[&](const Order& a,const Order& order) {
        std::array<int,end_blocks> rank{};int sum=0;
        for (int i=0;i<k;++i) rank[order[i]]=i;
        for (int i=0;i<k;++i) for (int j=0;j<i;++j) if (rank[a[j]]>rank[a[i]]) sum+=width[a[j]]*width[a[i]];
        return sum;
    };
    int best=10000;
    for (const auto& l:lows) for (const auto& u:ups) {
        Order one=l,two=u;one.insert(one.end(),u.begin(),u.end());two.insert(two.end(),l.begin(),l.end());
        int combined=area(from,one)+area(to,two);
        if (total_area<0) total_area=combined;
        if (combined!=total_area) throw std::runtime_error("incorrect common order");
        int first=EndRoutes(from,one,width,variable,prices,memo).solve(full);
        if (first>=best) continue;
        best=std::min(best,first+EndRoutes(to,two,width,variable,prices,memo).solve(full));
        if (best<=limit) return best;
    }
    return best;
}

int common_price(const std::vector<eight_gap::Piece>& pieces,int n,int seam,int q,int b,int limit,Packets& prices) {
    int k=pieces.size(),colors=0,variable=0;
    Order width(k),from(k),to(k),source(k),target(k);
    for (int i=0;i<k;++i) {
        auto t=pieces[i];source[i]=(t.source-seam+n)%n;target[i]=(t.target-seam+n)%n;
        if (source[i]+t.width>n || target[i]+t.width>n) throw std::runtime_error("cut split an interval");
        if (source[i]==target[i]?t.selected:target[i]>source[i]) colors|=1<<i;
        if (t.expandable) variable|=1<<i;
        width[i]=t.width;from[i]=to[i]=i;
    }
    std::sort(from.begin(),from.end(),[&](int i,int j){return source[i]<source[j];});
    std::sort(to.begin(),to.end(),[&](int i,int j){return target[i]<target[j];});
    return compatible_price(from,to,width,colors,variable,limit,prices,b*(n-b)-q);
}

int profile_price(const Profile& core,int code,int c,int d,int previous,Packets& packets,int runs=9) {
    int f=core.cuts.size(),m=core.permutation.size(),quota=c;
    Order gaps(f-1),chosen(f-1),sites(m);
    std::vector<eight_gap::Piece> parts;
    bool red=c>=2,blue=d>=2;
    for (int i=0;i<f-1;++i) {
        int digit=(code>>(3*i))&7;gaps[i]=1+(digit&3);chosen[i]=digit>>2;
        if (chosen[i]) quota+=gaps[i];
    }
    int shift=0;
    for (int i=0;i<f-1;++i) {
        int start=core.cuts[i]+shift;bool grow=gaps[i]>=2 && (c>=2 || d>=2);
        parts.push_back({start,start,gaps[i],bool(chosen[i]),grow});shift+=gaps[i];
        if (grow) {if (chosen[i]) red=true;else blue=true;}
    }
    int end=m+shift,n=end+c+d,b=quota;
    for (int i=0;i<m;++i) {
        sites[i]=i;
        for (int j=0;j<f-1;++j) if (core.cuts[j]<=i) sites[i]+=gaps[j];
    }
    for (auto t:core.moving(runs)) {
        bool positive=t.destination>t.start;
        parts.push_back({sites[t.start],sites[t.destination],t.width,positive,false});
        if (positive) b+=t.width;
    }
    int e=2*b-n,limit=core.defect+4+((e<0 && red)||(e>0 && blue)?0:e*e/4);
    int best=previous;
    for (int flip:{0,1}) {
        auto pieces=parts;int at=end;
        for (int side:{flip,1-flip}) {
            int w=side?d:c;
            if (w) {pieces.push_back({at,at,w,!side,w>=2});at+=w;}
        }
        Order seams{0};
        for (auto t:pieces) if (t.source==t.target) seams.push_back(t.source);
        for (int seam:seams) {
            best=std::min(best,common_price(pieces,n,seam,core.defect,b,limit,packets));
            if (best<=limit) return 0;
        }
    }
    return best;
}
}

#ifndef WRAPPED4_COMPATIBLE_ROUTES_LIBRARY
int main(int argc,char** argv) {
    Packets prices(9,"");int f,q,m;long long rows=0,closed=0,improved=0;
    if (argc==2 && std::string(argv[1])=="--ends") {
        int k,growing;
        while (std::cin>>k>>growing) {
            if (k<1 || k>10 || growing<0 || growing>=(1<<k)) return 2;
            Order width(k),from(k),to(k);
            for (Order* data:{&width,&from,&to}) for (int& x:*data) if (!(std::cin>>x)) return 2;
            std::cout<<EndRoutes(from,to,width,growing,prices).solve((1<<k)-1)<<'\n';
        }
        return std::cin.eof()?0:1;
    }
    if (argc!=1) return 2;
    while (std::cin>>f>>q>>m) {
        if (f<1 || f>4 || m<1 || m>45) return 2;
        Profile core{Order(m),Order(f),q};
        for (int& x:core.permutation) if (!(std::cin>>x)) return 2;
        for (int& x:core.cuts) if (!(std::cin>>x)) return 2;
        int code,c,d,old;if (!(std::cin>>code>>c>>d>>old)) return 2;
        ++rows;int price=profile_price(core,code,c,d,old,prices);
        if (!price) {++closed;continue;}
        improved+=price<old;std::cout<<f<<' '<<q<<' '<<m;
        for (int x:core.permutation) std::cout<<' '<<x;
        for (int x:core.cuts) std::cout<<' '<<x;
        std::cout<<' '<<code<<' '<<c<<' '<<d<<' '<<price<<'\n';
    }
    std::cerr<<"Compatible routes, profiles "<<rows<<" closed "<<closed<<" improved "<<improved<<" remaining "<<rows-closed<<'\n';
    return std::cin.eof() && std::cout?0:1;
}
#endif
