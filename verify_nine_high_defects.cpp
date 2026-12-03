// Check large relative defects by lifting only the residue classes whose
// uniform nine-run sorting cost can still exceed the available allowance.
#define WRAPPED4_UNIFORM_ENDS_LIBRARY
#include "verify_nine_uniform_ends.cpp"

namespace {
struct LiftType {
    std::array<unsigned char,8> width{};
    int q,fixed; // -1 denotes the absence of an internal fixed run.
};

// For fixed source and target orders and a fixed coloring, q is a quadratic
// polynomial. Only an inverted source pair i<j contributes. Its coefficient
// is sign(i)-sign(j)-1. Increasing just one width is therefore linear.
std::vector<LiftType> possible_lifts(const Order& target,const Order& base,int color,int low,bool tightened=false) {
    constexpr int k=8;
    const int allowance[]={28,32,36,42,44,44,38,30,24};
    const int two_ended[]={28,32,36,36,38,42,36,30,24};
    int high=(tightened?two_ended:allowance)[std::count(base.begin(),base.end(),1)]-5;
    if (high<low) return {};
    int base_sum=std::accumulate(base.begin(),base.end(),0),units=0;
    std::array<int,k> before{},after{},delta{},slope{};
    int coefficient[k][k]{},initial=0;
    for (int i=0;i<k;++i) if (base[i]==1) units|=1<<i;
    for (int b=0;b<k;++b) for (int a=0;a<b;++a) if (target[a]>target[b]) {
        int i=target[b],j=target[a];
        before[i]|=1<<j;after[j]|=1<<i;
        delta[i]+=base[j];delta[j]-=base[i];
        int v=2*((color>>i&1)-(color>>j&1))-1;
        coefficient[i][j]=coefficient[j][i]=v;
        initial+=v*base[i]*base[j];slope[i]+=v*base[j];slope[j]+=v*base[i];
    }
    std::vector<LiftType> out;
    for (int fixed=-1;fixed<k;++fixed) {
        int moving=255^(fixed<0?0:1<<fixed),longer=population(moving&~units);
        if (!(moving&units) || longer<(fixed<0?3:2)) continue; // (710), (713), (723).
        int cap=high+(fixed<0?4:3+base[fixed]);
        int steps=(cap-base_sum)/3;
        if (cap<base_sum) continue;
        int variable=moving&~units;
        bool viable=true;int contribution=0;
        for (int i=0;i<k;++i) {
            int lower=delta[i]-((after[i]&variable)?3*steps:0);
            int upper=delta[i]+((before[i]&variable)?3*steps:0);
            if (i==fixed) viable &= lower<=0 && upper>=0 && delta[i]%3==0;
            else {
                bool positive=color&(1<<i);
                viable &= (positive?upper>0:lower<0);
                if (tightened) {
                    int d=std::max(1,positive?lower:-upper),r=positive?delta[i]:-delta[i];
                    d+=((r-d)%3+3)%3;
                    int w=base[i],t=std::min(w,d);
                    contribution+=w+std::max(w-d,0)+(t-1)*(2*w-t);
                }
            }
        }
        if (!viable || contribution>2*high) continue;
        LiftType row{{},0,fixed};
        std::copy(base.begin(),base.end(),row.width.begin());
        auto enumerate=[&](auto&& self,int bits,int left,int q)->void {
            if (!bits) {
                if (q<low || q>high) return;
                if (fixed<0 && base_sum+3*(steps-left)<=12) return;
                for (int i=0;i<k;++i) {
                    int dis=0;
                    for (int j=before[i];j;j&=j-1) dis+=row.width[__builtin_ctz(unsigned(j))];
                    for (int j=after[i];j;j&=j-1) dis-=row.width[__builtin_ctz(unsigned(j))];
                    if (i==fixed ? dis!=0 : ((color&(1<<i))?dis<=0:dis>=0)) return;
                }
                row.q=q;out.push_back(row);return;
            }
            int i=__builtin_ctz(unsigned(bits)),gain=slope[i];
            for (int j=0;j<i;++j) gain+=coefficient[i][j]*(int(row.width[j])-base[j]);
            for (int added=0;added<=left;++added) {
                row.width[i]=base[i]+3*added;
                self(self,bits&(bits-1),left-added,q+3*added*gain);
            }
            row.width[i]=base[i];
        };
        enumerate(enumerate,variable,steps,initial);
    }
    return out;
}

struct HighDefects {
    Packets& prices;
    std::ostream& residual;
    int low;
    bool audit=false;
    std::uint64_t types=0,residue=0,uniform=0,lifted=0,leaves=0,priced=0,open=0;
    Order last_target,last_base;
    int last_color=-1;
    std::vector<LiftType> allowed;
    std::array<int,3> least_q{};
    bool tightened=false;
    std::uint64_t early=0,empty=0;

    // With the actual displacement signs this is the footrule minus inversions.
    // At representative widths the signed polynomial still gives its residue.
    static int signed_q(const Order &target,const Order &width,int colour,Order &offset) {
        int size=width.size(),at=0;
        Order prefix(size);
        for (int i=0;i<size;++i) {prefix[i]=at;at+=width[i];}
        int result=0;at=0;
        for (int j=0;j<size;++j) {
            int x=target[j];offset[x]=at-prefix[x];at+=width[x];
            result+=width[x]*offset[x]*((colour&(1<<x))?1:-1);
            for (int t=0;t<j;++t) if (target[t]>x) result-=width[target[t]]*width[x];
        }
        return result;
    }
    int geometry_floor(const Order& target,const Widths& type,int colour,int c,int d) {
        if (colour!=last_color || target!=last_target ||
            !std::equal(last_base.begin(),last_base.end(),type.w.begin())) {
            last_target=target;last_base.assign(type.w.begin(),type.w.end());last_color=colour;
            allowed=possible_lifts(target,last_base,colour,low,tightened);
            leaves+=allowed.size();
            least_q.fill(100);
            for (const auto& row:allowed) {
                least_q[2]=std::min(least_q[2],row.q);
                for (int width=1;width<=2;++width)
                    if (row.fixed<0 || last_base[row.fixed]<=width)
                        least_q[width-1]=std::min(least_q[width-1],row.q);
            }
        }
        return least_q[c>1 || d>1 ? 2 : c+d-1]+4;
    }
    void geometry(const Order& target,const Widths& type,int colour,int c,int d,int old) {
        ++types;
        int first=geometry_floor(target,type,colour,c,d)-4;
        const Order& base=last_base;
        if (old<=first+4) {++residue;return;}
        int best=std::min(old,uniform_ends(target,type,colour,c,d,first+4,prices));
        if (best<=first+4) {++uniform;return;}
        ++lifted;
        for (const auto &row:allowed) if (best>row.q+4 &&
                (row.fixed<0 || c>1 || d>1 || base[row.fixed]<=c+d)) {
            int m=0,code=0;
            std::array<int,8> start{};
            for (int x:target) if (x!=row.fixed) {start[x]=m;m+=row.width[x];}
            Profile core{{},{},row.q};
            for (int x=0;x<8;++x) {
                if (x==row.fixed) {
                    core.cuts.push_back(int(core.permutation.size()));
                    code=base[x]-1+4*((colour>>x)&1);
                } else for (int j=0;j<row.width[x];++j) core.permutation.push_back(start[x]+j);
            }
            core.cuts.push_back(m);core.moving(9);++priced;
            int left=profile_price(core,code,c,d,best,prices);
            if (!left) continue;
            ++open;
            residual<<core.cuts.size()<<' '<<row.q<<' '<<m;
            for (int x:core.permutation) residual<<' '<<x;
            for (int x:core.cuts) residual<<' '<<x;
            residual<<' '<<code<<' '<<c<<' '<<d<<' '<<left<<'\n';
        }
    }
    void check(const Order& target,const Widths& type,int colour,int c,int d,int old) {
        ++types;
        int k=target.size();
        Order base(type.w.begin(),type.w.begin()+k),delta(k);
        int initial=signed_q(target,base,colour,delta);
        int first=low+((initial-low)%3+3)%3;
        if (old<=first+4) {++residue;return;}
        int best=std::min(old,uniform_ends(target,type,colour,c,d,first+4,prices));
        if (best<=first+4) {++uniform;return;}
        lift(target,base,colour,c,d,best);
    }
    void lift(const Order& target,const Order& base,int colour,int c,int d,int best) {
        ++lifted;
        int k=target.size(),high=std::min(39,best-5);
        Order width=base,delta(k);
        // Three fixed runs leave at most two internal fixed pieces of
        // representative width at most four. (656) gives moving support <= q+4.
        int cap=high+12,base_sum=std::accumulate(base.begin(),base.end(),0);
        auto enumerate=[&](auto&& self,int i,int total)->void {
            if (total>cap) return;
            if (i!=k) {
                if (base[i]==1) {self(self,i+1,total);return;}
                for (int extra=0;total+extra<=cap;extra+=3) {
                    width[i]=base[i]+extra;self(self,i+1,total+extra);
                }
                width[i]=base[i];
                return;
            }
            ++leaves;
            int q=signed_q(target,width,colour,delta);
            if (q<low || q>high) return;
            int f=1,units=0,m=0,code=0;
            Order cuts,target_start(k);
            for (int j=0;j<k;++j) {
                if ((delta[j]>0 && !(colour&(1<<j))) || (delta[j]<0 && (colour&(1<<j)))) return;
                if (delta[j]) {m+=width[j];units+=width[j]==1;continue;}
                if (width[j]!=base[j] || (c<=1 && d<=1 && width[j]>c+d)) return;
                if (++f>3) return;
                code|=(width[j]-1+4*bool(colour&(1<<j)))<<(3*(f-2));
                cuts.push_back(m);
            }
            if (!units || k+1-f-units<2 || (f==1 && m<=12)) return;
            if (m>q+(9-f)/2) throw std::runtime_error("moving support bound");
            int at=0;
            for (int x:target) if (delta[x]) {target_start[x]=at;at+=width[x];}
            Profile core{{},cuts,q};
            core.cuts.push_back(m);
            for (int x=0;x<k;++x) if (delta[x])
                for (int j=0;j<width[x];++j) core.permutation.push_back(target_start[x]+j);
            core.moving(9);
            ++priced;
            if (audit) {
                residual<<q;
                for (int x:width) residual<<' '<<x;
                residual<<' '<<f<<' '<<code<<' '<<m;
                for (int x:core.permutation) residual<<' '<<x;
                for (int gap:core.cuts) residual<<' '<<gap;
                residual<<'\n';
                return;
            }
            int left=profile_price(core,code,c,d,best,prices);
            if (!left) return;
            ++open;
            residual<<f<<' '<<q<<' '<<m;
            for (int value:core.permutation) residual<<' '<<value;
            for (int gap:core.cuts) residual<<' '<<gap;
            residual<<' '<<code<<' '<<c<<' '<<d<<' '<<left<<'\n';
        };
        enumerate(enumerate,0,base_sum);
    }
};
}
int main(int argc,char** argv) {
    bool early=argc>1 && std::string(argv[argc-1])=="--orbit-geometry";
    bool geometric=early || (argc>1 && std::string(argv[argc-1])=="--geometric");
    if (geometric) --argc;
    if (argc==4 && (std::string(argv[1])=="--lift-control" || std::string(argv[1])=="--geometry-control" ||
                    std::string(argv[1])=="--tight-control")) {
        bool exact=std::string(argv[1])!="--lift-control";
        int low=std::stoi(argv[2]),high=std::stoi(argv[3]);
        if (low<6 || high<low || high>39) return 2;
        Packets prices(9,"");HighDefects test{prices,std::cout,low,true};
        Order width(8),target(8);int colour,c,d;
        while (std::cin>>colour>>c>>d) {
            for (int& x:width) if (!(std::cin>>x) || x<1 || x>4) return 2;
            for (int& x:target) if (!(std::cin>>x)) return 2;
            auto order=target;std::sort(order.begin(),order.end());
            if (order!=Order{0,1,2,3,4,5,6,7} || colour<0 || colour>255 || c<0 || c>4 || d<0 || d>4 || !(c+d)) return 2;
            if (exact) {
                for (const auto& row:possible_lifts(target,width,colour,low,std::string(argv[1])=="--tight-control")) if (row.q<=high &&
                         (row.fixed<0 || c>1 || d>1 || width[row.fixed]<=c+d)) {
                    std::cout<<row.q;
                    for (int x:row.width) std::cout<<' '<<x;
                    std::cout<<'\n';
                }
            } else test.lift(target,width,colour,c,d,high+5);
            std::cout<<"End\n";
        }
        return std::cin.eof()?0:2;
    }
    if (argc!=5) return 2;
    int low=std::stoi(argv[1]),shard=std::stoi(argv[2]),shards=std::stoi(argv[3]);
    if (low<6 || low>39 || shard<0 || shard>=shards) return 2;
    std::ofstream remaining(argv[4]);
    if (!remaining) return 2;
    Packets prices(9,"");HighDefects test{prices,remaining,low};
    CensusOfRuns search(9,prices,low+4);
    if (early) {
        test.tightened=true;search.physical_orders=true;
        search.allowed_floor=[&](const Order& target,const Widths& w,int colour,int c,int d) {
            ++test.early;
            int value=test.geometry_floor(target,w,colour,c,d);
            test.empty+=value==104;
            return value;
        };
    }
    search.inspect=[&](const Order& target,const Widths& w,int colour,int c,int d,int value) {
        if (geometric) test.geometry(target,w,colour,c,d,value);
        else test.check(target,w,colour,c,d,value);
    };
    search.run(shard,shards);
    if (early) std::cout<<"First geometry tests "<<test.early<<" empty "<<test.empty<<'\n';
    std::cout<<"Types "<<test.types<<" modular "<<test.residue<<" uniform "<<test.uniform
             <<" lifted "<<test.lifted<<" vectors "<<test.leaves<<" priced "<<test.priced
             <<" residual "<<test.open<<std::endl;
    return remaining?0:1;
}
