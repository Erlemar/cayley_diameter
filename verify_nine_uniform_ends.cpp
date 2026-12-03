// Uniform two-ended costs with every original long run allowed to grow by triples.
#define WRAPPED4_COMPATIBLE_ROUTES_LIBRARY
#include "verify_nine_compatible_routes.cpp"

namespace {
int uniform_ends(const Order& original,const Widths& type,int colour,int c,int d,int limit,Packets& prices) {
    static UniformLinearCache memo;
    int k=original.size(),best=10000;
    Order width(type.w.begin(),type.w.begin()+k),base(k);
    std::iota(base.begin(),base.end(),0);
    int donor[2]={-1,-1};
    if (c) {donor[0]=int(width.size());colour|=1<<donor[0];width.push_back(c);}
    if (d) {donor[1]=int(width.size());width.push_back(d);}
    int variable=0;
    for (int i=0;i<int(width.size());++i) if (width[i]>1) variable|=1<<i;
    for (int flip:{0,1}) {
        Order from=base,to=original;
        for (int side:{flip,1-flip}) if (donor[side]>=0) {from.push_back(donor[side]);to.push_back(donor[side]);}
        int used=0,other=0,a=0,b=0,j=0;
        for (int i=0;i<int(from.size());++i) {
            if (a==b && !((used^other)&variable)) {
                Order s=from,t=to;
                std::rotate(s.begin(),s.begin()+i,s.end());
                std::rotate(t.begin(),t.begin()+j,t.end());
                int selected=(colour&~(used^other))|(other&~used);
                best=std::min(best,compatible_price(s,t,width,selected,variable,limit,prices,-1,&memo));
                if (best<=limit) return best;
            }
            a+=width[from[i]];used|=1<<from[i];
            while (b<a) {b+=width[to[j]];other|=1<<to[j++];}
        }
        if (!c || !d) break;
    }
    return best;
}
}

#ifndef WRAPPED4_UNIFORM_ENDS_LIBRARY
int main(int argc,char** argv) {
    if (argc==2 && std::string(argv[1])=="--controls") {
        Packets prices(9,"");int k,colour,c,d;
        while (std::cin>>k>>colour>>c>>d) {
            if (k<1 || k>8 || colour<0 || colour>=(1<<k) || c<0 || c>4 || d<0 || d>4 || !(c+d)) return 2;
            Widths w{};Order target(k);
            for (int i=0;i<k;++i) {int x;if (!(std::cin>>x) || x<1 || x>4) return 2;w.w[i]=x;}
            for (int& x:target) if (!(std::cin>>x)) return 2;
            auto sorted=target;std::sort(sorted.begin(),sorted.end());
            for (int i=0;i<k;++i) if (sorted[i]!=i) return 2;
            std::cout<<uniform_ends(target,w,colour,c,d,0,prices)<<'\n';
        }
        return std::cin.eof()?0:2;
    }
    if (argc!=4) return 2;
    int initial=std::stoi(argv[1]),shard=std::stoi(argv[2]),count=std::stoi(argv[3]);
    if (initial<0 || initial>44 || shard<0 || shard>=count) return 2;
    Packets prices(9,"");
    CensusOfRuns search(9,prices,initial);
    long long tested=0,closed=0;
    search.improve=[&](const Order& target,const Widths& w,int colour,int c,int d,int threshold) {
        ++tested;
        int value=uniform_ends(target,w,colour,c,d,threshold,prices);
        closed+=value<=threshold;
        return value;
    };
    search.run(shard,count);
    std::cout<<"Two-ended comparisons "<<tested<<" closed at current threshold "<<closed<<std::endl;
}
#endif
