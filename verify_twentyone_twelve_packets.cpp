// Exhaust the possible cyclic target orders and all 21 physical phases of a prescribed twelve-run profile.
#define WRAPPED4_AGREEING_LIBRARY
#include "verify_twentyone_agreeing_run.cpp"

namespace {
struct TwelvePackets : AgreeingRun {
    using Widths=std::array<int,12>;
    Widths w{},start{};
    std::array<int,21> line{},inverse{};
    std::array<unsigned,21*21*21> three{};
    std::vector<unsigned> live=std::vector<unsigned>(N);
    std::array<std::uint64_t,13> counts{};
    std::uint64_t signed_leaves=0,physical_tests=0;
    bool prefix_windows=false;

    TwelvePackets(int budget,const char* path) : AgreeingRun(budget,path) {
        partial_marks=std::make_unique<PartialMarks>();
        partial_marks->load((std::string(path)+".bin").c_str());
        for(int m=0;m<N;++m) if(pc(m)==10)
            for(int s=0;s<n;++s) {
                int q=index[right(m,s)];
                if(q>=0 && graph[q].next)live[m]|=bit(s);
            }
        std::array<std::array<std::array<bool,n>,n>,n> sorted{};
        for(int d=-5;d<=5;++d) {
            std::array<int,3> v{norm(d),norm(d+1),norm(d+2)};
            sorted[v[0]][v[1]][v[2]]=true;
            if(cap==37)continue;
            for(int a=0;a<n;++a)for(int dir:{-1,1}) {
                auto b=v;
                for(int& x:b){int j=norm(x-a);if(j<4)x=norm(a+(j+dir+4)%4);}
                sorted[b[0]][b[1]][b[2]]=true;
            }
        }
        for(int x=0;x<n;++x)for(int y=0;y<n;++y)for(int z=0;z<n;++z)
            for(int s=0;s<n;++s) if(!sorted[norm(x-s)][norm(y-s)][norm(z-s)])
                three[(x*n+y)*n+z]|=bit(s);
    }
    static Widths canonical(const Widths& a) {
        Widths best=a;
        for(int j=0;j<12;++j)for(int d:{-1,1}){
            Widths b;for(int i=0;i<12;++i)b[i]=a[(j+12+i*(d+12))%12];
            best=std::max(best,b);
        }
        return best;
    }
    int triple(int x,int y,int z,int o) const {
        return three[(norm(x-o)*n+norm(y-o))*n+norm(z-o)];
    }
    bool gain(const std::array<int,6>& a)const{
        int before=0;for(int j=0;j<5;++j)before+=norm(a[j]+1)==a[j+1];
        for(int d:{1,3}){
            auto b=a;for(int j=0;j<4;++j)b[1+j]=a[1+((d+j)%4)];
            int after=0;for(int j=0;j<5;++j)after+=norm(b[j]+1)==b[j+1];
            if(after-before>=(cap==38?1:3))return true;
        }
        return false;
    }
    // An actual inverse ten-window is complete when the contiguous target prefix reaches its last site.
    int extend(int from,int to,int phases)const{
        for(int j=from;j<to && phases;++j){
            if(j>=2)phases&=triple(line[j-2],line[j-1],line[j],j-2);
            if(j>=5){
                std::array<int,6> six;std::copy_n(line.begin()+j-5,6,six.begin());
                if(gain(six))return 0;
            }
            int set=0;
            for(int i=j;i>=0 && j-i<13;--i){
                set|=bit(line[i]);int width=j-i+1;
                if(width>=8 && pc(set&~left(set,1))==1)return 0;
                if(width!=10)continue;
                int m=right(set,i);phases&=live[m];int survived=0;
                for(int choices=phases;choices;) {
                    int s=next(choices),os=norm(i+s),p=right(m,s);
                    int a=norm(line[i]-os),b=norm(line[j]-os);
                    const auto& row=graph[index[p]];
                    if(!(row.ends[pc(p&(bit(a)-1))]&bit(b)))continue;
                    int z=i?norm(line[i-1]-os):-1;
                    if(i && !(row.next&bit(z)))continue;
                    if(!partial_marks->permits(p,a,b,-1,z))continue;
                    if(i>0){
                        int prev_start=norm(os-1),prev_mask=right((set^bit(line[j]))|bit(line[i-1]),prev_start);
                        if(!partial_marks->permits(prev_mask,norm(line[i-1]-prev_start),norm(line[j-1]-prev_start),
                                                   norm(line[j]-prev_start),i>1?norm(line[i-2]-prev_start):-1))continue;
                    }
                    survived|=bit(s);
                }
                phases=survived;
            }
        }
        return phases;
    }
    // Once a consecutive packet prefix is long enough, price one complete inverse
    // window at the actual partial permutation. Its rejection covers all suffixes.
    int tested_windows(int phases,int before,int after) const {
        if(!prefix_windows || !((before<12 && after>=12) || (before<16 && after>=16) ||
                               (before<19 && after>=19)))return phases;
        int origin=after-11,mask=0;
        for(int j=origin;j<origin+10;++j)mask|=bit(line[j]);
        Placement backward,forward;backward.fill(-1);forward.fill(-1);
        int known=0,survived=0;
        for(int j=0;j<after;++j)known|=bit(line[j]);
        for(int bits=phases;bits;){
            int shift=next(bits);
            for(int j=0;j<after;++j){backward[j]=norm(line[j]-shift);forward[line[j]]=norm(j+shift);}
            if(possible(right(mask,norm(origin+shift)),origin,backward) && passes(forward,known))
                survived|=bit(shift);
        }
        return survived;
    }
    void finish(int phases,int sign) {
        if(sign!=cap%2)return;
        for(int choices=phases;choices;){
            int s=next(choices);++signed_leaves;
            int travel=0;
            for(int i=0;i<n;++i){
                labels[norm(i+s)]=line[i];pos[line[i]]=norm(i+s);
                travel+=distance(line[i],norm(i+s));
            }
            if(travel<(cap==37?124:135) || travel>(cap==37?183:179))continue;
            if(!passes(pos,full) || !passes(labels,full))continue;
            ++physical_tests;
            if(!covered_sharp_board(labels.data(),cap))throw std::runtime_error("Unpriced 12-run board");
        }
    }
    // Every triple of ranks newly completed in the forward board is subject to the same signed test.
    int forward_triples(int rank,int width,int phases) const {
        for(int j=rank-2;j<rank+width;++j){
            int a=inverse[norm(j)],b=inverse[norm(j+1)],c=inverse[norm(j+2)];
            if(a<0 || b<0 || c<0)continue;
            int good=triple(a,b,c,norm(j)),survived=0;
            for(int bits=phases;bits;){int shift=next(bits);if(good&bit(norm(-shift)))survived|=bit(shift);}
            phases=survived;
        }
        return phases;
    }
    void descend(int count,int used,int length,int last,int phases,int sign){
        ++counts[count];
        if(count==12){finish(phases,sign);return;}
        for(int bits=4095^used;bits;){
            int id=next(bits);
            if(id==(last+1)%12 || (count==11 && id==11))continue;
            int r=start[id],u=w[id];
            for(int j=0;j<u;++j){line[length+j]=r+j;inverse[r+j]=length+j;}
            int keep=extend(length,length+u,forward_triples(r,u,phases));
            keep=tested_windows(keep,length,length+u);
            if(!keep){for(int j=0;j<u;++j)inverse[r+j]=-1;continue;}
            int odd=0;if(u%2)for(int seen=used&~(bit(id+1)-1);seen;)odd^=w[next(seen)]&1;
            descend(count+1,used|bit(id),length+u,id,keep,sign^odd);
            for(int j=0;j<u;++j)inverse[r+j]=-1;
        }
    }
    int probe(const std::vector<int>& prefix) {
        if(prefix.empty() || prefix.size()>n)throw std::invalid_argument("Invalid prefix length");
        inverse.fill(-1);int phases=full;
        for(int j=0;j<int(prefix.size());++j){
            int r=prefix[j];
            if(r<0 || r>=n || inverse[r]>=0)throw std::invalid_argument("Non-bijective prefix");
            line[j]=r;inverse[r]=j;
            phases=extend(j,j+1,forward_triples(r,1,phases));
        }
        return phases;
    }
    void run(const Widths& widths,int id) {
        w=widths;counts.fill(0);signed_leaves=physical_tests=0;
        for(int j=0,a=0;j<12;++j){start[j]=a;a+=w[j];}
        inverse.fill(-1);for(int j=0;j<w[0];++j)inverse[j]=line[j]=j;
        descend(1,1,w[0],0,extend(0,w[0],full),0);
        std::cout<<"Layout "<<id<<" widths";for(int v:w)std::cout<<' '<<v;
        std::cout<<" prefixes";for(auto x:counts)std::cout<<' '<<x;
        std::cout<<" leaves "<<signed_leaves<<" physical "<<physical_tests<<std::endl;
    }
};
}

int main(int argc,char** argv) {
    if(argc==4 && std::string(argv[3])=="--probe"){
        int cap=std::stoi(argv[1]);if(cap!=37 && cap!=38)return 2;
        TwelvePackets test(cap,argv[2]);
        int count;
        while(std::cin>>count){
            if(count<1 || count>21)return 2;
            std::vector<int> p(count);for(int& r:p)if(!(std::cin>>r))return 2;
            std::cout<<test.probe(p)<<'\n';
        }
        return std::cin.eof()?0:2;
    }
    bool prefix_windows=argc==7 && std::string(argv[6])=="--prefix-windows";
    if(argc!=6 && !prefix_windows)return 2;
    int cap=std::stoi(argv[1]),first=std::stoi(argv[4]),last=std::stoi(argv[5]);
    if(cap!=37 && cap!=38)return 2;
    std::string kind=argv[3],pattern=kind;
    if(pattern=="33")pattern="3322222";
    if(pattern=="43")pattern="432222";
    if(pattern.size()>12)return 2;
    TwelvePackets::Widths w;w.fill(1);
    for(int j=0;j<int(pattern.size());++j){
        if(pattern[j]<'2' || pattern[j]>'9')return 2;
        w[j]=pattern[j]-'0';
    }
    if(std::accumulate(w.begin(),w.end(),0)!=21)return 2;
    std::sort(w.begin(),w.end());
    std::vector<TwelvePackets::Widths> layouts;
    do{if(w==TwelvePackets::canonical(w))layouts.push_back(w);}while(std::next_permutation(w.begin(),w.end()));
    std::cout<<"Class "<<kind<<" layouts "<<layouts.size()<<std::endl;
    if(first<0 || last>int(layouts.size()) || (last>=0 && last<first))return 2;
    if(first==last)return 0;
    TwelvePackets test(cap,argv[2]);test.prefix_windows=prefix_windows;
    if(last<0)last=layouts.size();
    for(int i=first;i<last && i<(int)layouts.size();++i)test.run(layouts[i],i);
}
