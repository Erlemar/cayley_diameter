// Rare winding-one placements at small circular travel on 21 sites.
#define main relative_travel_standalone
#include "verify_twentyone_relative_travel.cpp"
#undef main

namespace {
struct Winding {
    int excess, radius;
    std::ostream& out;
    Board steps{},p{};
    std::array<std::uint64_t,7> totals{};
    unsigned negs=0, images=0;
    int period=0;
    std::uint64_t labeled=0;
    void account() {
        ++totals[1];
        int travel=0, winding=0, longest_arrow=0, inv=0;
        unsigned seen=0;
        for(int i=0;i<n;++i) {
            int d=(p[i]-i+n)%n;
            if(d>n/2) d-=n;
            winding+=d;
            travel+=std::abs(d);
            longest_arrow=std::max(longest_arrow,d);
            inv+=__builtin_popcount(seen>>(p[i]+1));
            seen|=1u<<p[i];
        }
        if (seen!=full || winding!=n || travel!=n+2*excess)
            throw std::logic_error("Incorrect signed lift");
        labeled+=period;
        if (n<21) return;
        if (n+excess-longest_arrow<=radius) { ++totals[2]; return; }
        int longest=1,run=1;
        for(int i=1;i<n+4;++i) {
            run=p[i%n]==(p[(i-1)%n]+1)%n ? run+1 : 1;
            longest=std::max(longest,run);
        }
        if(longest>=((inv&1)?5:4)) { ++totals[3]; return; }
        if(common_interval(p)) { ++totals[4]; return; }
        // Any target phase whose relative circular adjacent distance is at most
        // 18 qualifies. Trying the 21 line cuts already suffices for many rows.
        int current=inv;
        Board back{};
        for(int i=0;i<n;++i) back[p[i]]=i;
        for(int i=0;i<n;++i) {
            if(current<=18) { ++totals[5]; return; }
            int r=(p[i]-i+n)%n, s=(back[i]-i+n)%n;
            current+=2*((r||s)?n-r-s:0);
        }
        if(current!=inv) throw std::logic_error("Inversion cut recurrence");
        ++totals[6];
        out<<excess;
        for(int x:p) out<<' '<<x;
        out<<'\n';
    }
    void match(int site,unsigned sources,unsigned targets,unsigned open,int wrap_to) {
        if (site==n) {
            if(wrap_to<0 || __builtin_popcount(open)!=1 || open==(1u<<n)) return;
            int from=__builtin_ctz(open), distance=n+wrap_to-from;
            if(distance<=0 || distance>n/2) return;
            p[from]=wrap_to;
            account();
            return;
        }
        if(site>n/2 && (open & ((1u<<(site-n/2))-1))) return;
        unsigned here=1u<<site, next=sources&here;
        if(!(targets&here)) {
            match(site+1,sources,targets,open|next,wrap_to);
            return;
        }
        for(unsigned choices=open;choices;choices&=choices-1) {
            unsigned bit=choices&-choices;
            int from=__builtin_ctz(bit);
            if(from!=n) p[from]=site;
            match(site+1,sources,targets,(open^bit)|next,from==n?site:wrap_to);
        }
    }
    void positives(unsigned candidates,unsigned chosen,int take) {
        if(!take) {
            ++totals[0];
            unsigned targets=(chosen|negs)&~images;
            for(int i=0;i<n;++i) if(!(chosen&(1u<<i))) p[i]=i-steps[i];
            match(0,chosen,targets,1u<<n,-1);
            return;
        }
        while(__builtin_popcount(candidates)>=take) {
            unsigned bit=candidates&-candidates;
            candidates^=bit;
            positives(candidates,chosen|bit,take-1);
        }
    }
    void negative_word() {
        for(int i=0;i<n;++i) if(steps[i]>i) return;
        period=n;
        for(int shift=1;shift<n;++shift) {
            Board next{};
            bool eligible=true;
            for(int i=0;i<n;++i) {
                next[i]=steps[(i+shift)%n];
                if(next[i]>i) { eligible=false; break; }
            }
            if(eligible && next<steps) return;
            if(eligible && next==steps) period=std::min(period,shift);
        }
        negs=images=0;
        for(int i=0;i<n;++i) if(steps[i]) {
            unsigned to=1u<<(i-steps[i]);
            if(images&to) return;
            negs|=1u<<i;
            images|=to;
        }
        unsigned forced=images&~negs;
        int negative=__builtin_popcount(negs),required=__builtin_popcount(forced);
        int first=n==21?std::max(required,10-negative):std::max(required,1);
        int last=n==21?n+excess-radius-1:n-negative;
        for(int pos=first;pos<=last;++pos)
            positives(full&~(negs|images),forced,pos-required);
    }
    void words(int at,int left) {
        if(at==n) {
            if(!left) negative_word();
            return;
        }
        for(int k=0;k<=std::min(left,n/2);++k) {
            steps[at]=k;
            words(at+1,left-k);
        }
    }
};
}
int main(int argc,char** argv) {
    if(argc!=4) return 2;
    int excess=std::stoi(argv[1]),radius=std::stoi(argv[2]);
    if(excess<0 || excess>5 || (n==21 && (radius<13 || radius>17))) return 2;
    std::ofstream out(argv[3]);
    if(!out) return 2;
    for(unsigned m=1;m<full;++m)
        contiguous[m]=__builtin_popcount(m^(((m<<1)&full)|(m>>(n-1))))==2;
    Winding seek{excess,radius,out};
    seek.words(0,excess);
    std::cout<<"Winding "<<excess<<" radius "<<radius;
    for(auto number:seek.totals) std::cout<<' '<<number;
    std::cout<<" labeled "<<seek.labeled<<std::endl;
    return out?0:2;
}
