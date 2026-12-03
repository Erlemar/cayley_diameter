// Finite controls for rotation defect, adjacent radii and physical ordered triples.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
int separation(int n,int shift) {return n-1-(n%2==0 && shift%2==0);}
int area(int n,int b) {return b*(n-b);}
int pair_loss(int n,int k) {return (k*k+(n%2==0))/2;}

// Translation by s reverses every mixed pair between ranks [0,n-s) and [n-s,n).
// A mixed pair therefore contributes one inversion across the two permutations.
int subset_minimum(int n,int s) {
    const int full=(1<<n)-1,split=n-s,first=(1<<split)-1;
    std::array<int,24> larger{};
    std::array<std::array<int,24>,24> travel{};
    // On an even shift of an even circle, minimize Q(p) among minimizers.
    // Reversing both axes interchanges the two defects after swapping p and R_s p.
    const bool balanced=(n%2==0 && s%2==0);
    const int scale=balanced?n*n+1:1;
    for(int y=0;y<n;++y){
        larger[y]=(y<split?first:(full^first))&~((2<<y)-1);
        for(int i=0;i<n;++i){
            int first_travel=std::abs(y-i);
            travel[i][y]=scale*(first_travel+std::abs((y+s)%n-i))+(balanced?first_travel:0);
        }
    }
    std::vector<int> best(full+1,std::numeric_limits<int>::max());
    best[0]=0;
    for(int used=0;used<full;++used){
        int i=__builtin_popcount(unsigned(used));
        for(int choices=full^used;choices;choices&=choices-1){
            int y=__builtin_ctz(unsigned(choices)),next=used|(1<<y);
            int inversions=__builtin_popcount(unsigned(used&larger[y]));
            int value=best[used]+travel[i][y]-2*scale*inversions;
            if(balanced)value-=__builtin_popcount(unsigned(used)>>(y+1));
            best[next]=std::min(best[next],value);
        }
    }
    int result=best.back()-scale*s*(n-s);
    if(balanced && result%scale!=n/2-1)throw std::logic_error("Subset equality is unbalanced");
    return result/scale;
}

using Board=std::uint64_t;
int entry(Board board,int i){return (board>>(4*i))&15;}
Board encode(const std::vector<int>& p) {
    Board board=0;
    for(int i=0;i<int(p.size());++i)board|=Board(p[i])<<(4*i);
    return board;
}
int defect(const std::vector<int>& p) {
    int sum=0,seen=0;
    for(int i=0;i<int(p.size());++i){
        sum+=std::abs(i-p[i])-__builtin_popcount(unsigned(seen>>(p[i]+1)));
        seen|=1<<p[i];
    }
    return sum;
}

// Equations (167) and (169), including the two unit rotations.
using PhaseMask=std::uint32_t;
using PhaseCurve=std::array<int,27>;
PhaseCurve physical_curve(const std::vector<int>& distances,int rotation) {
    const int n=int(distances.size());
    PhaseCurve curve{};
    for(int i=0;i<n;++i)for(int r=0;r<3;++r){
        int cost=(3-r)*distances[i]+r*distances[(i+1)%n]+2*(r!=0);
        if(rotation>=0){
            int phase=(3*(i+rotation)+r)%(3*n);
            if(phase==1 || phase==3*n-1)cost+=2;
        }
        curve[3*i+r]=cost;
    }
    return curve;
}

// At each threshold, contain the entire set of eligible phases in the set of
// one rotation or reflection. This tests every target subset simultaneously.
struct PhysicalTargets {
    int n;
    std::uint64_t thresholds=0;
    std::array<std::vector<PhaseMask>,72> witnesses;
    explicit PhysicalTargets(int size):n(size) {
        int h=n/2,T=n*n/4;
        for(int a=0;a<n+2;++a){
            std::vector<int> distances(n);
            for(int i=0;i<n;++i){
                distances[i]=a<n?area(n,(i+a)%n):T-h+(n%2==0 && (i+a)%2==0);
            }
            auto curve=physical_curve(distances,a<n?a:-1);
            for(int t=0;t<int(witnesses.size());++t){
                PhaseMask mask=0;
                for(int i=0;i<3*n;++i)if(curve[i]>=t)mask|=PhaseMask(1)<<i;
                witnesses[t].push_back(mask);
            }
        }
    }
    void check(const std::vector<int>& distances,int rotation) {
        auto curve=physical_curve(distances,rotation);
        std::array<PhaseMask,72> levels{};
        int highest=0;
        for(int i=0;i<3*n;++i){
            int t=curve[i];
            levels.at(t)|=PhaseMask(1)<<i;
            highest=std::max(highest,t);
        }
        PhaseMask mask=0;
        for(int t=highest;t>=0;--t)if(levels[t]){
            mask|=levels[t];
            ++thresholds;
            bool covered=false;
            for(PhaseMask candidate:witnesses[t])if((mask&~candidate)==0){covered=true;break;}
            if(!covered)throw std::logic_error("Physical target set exceeds both dihedral families");
        }
    }
};

void literal_controls(int n) {
    std::vector<int> identity(n);std::iota(identity.begin(),identity.end(),0);
    Board root=encode(identity);
    std::vector<Board> queue{root};
    std::unordered_map<Board,int> distances{{root,0}};
    for(std::size_t i=0;i<queue.size();++i){
        Board p=queue[i];int length=distances.at(p);
        for(int a=0;a<n;++a){
            int b=(a+1)%n;Board change=entry(p,a)^entry(p,b);
            Board child=p^(change<<(4*a))^(change<<(4*b));
            if(distances.emplace(child,length+1).second)queue.push_back(child);
        }
    }
    const int T=n*n/4,h=n/2,full=(1<<n)-1;
    std::vector<int> minimum(n,1000),sums(n),radii(full+1,-1);
    PhysicalTargets physical(n);
    for(Board board:queue){
        std::vector<int> p(n),d(n),q(n);
        for(int i=0;i<n;++i)p[i]=entry(board,i);
        for(int s=0;s<n;++s){
            d[s]=distances.at(encode(p));q[s]=defect(p);
            for(int& y:p)y=(y+1)%n;
        }
        for(int s=1;s<n;++s){
            int sum=q[0]+q[s];
            minimum[s]=std::min(minimum[s],sum);
            sums[s]=std::max(sums[s],d[0]+d[s]);
            if(n%2==0 && sum==n-2 && (q[0]!=h-1 || q[s]!=h-1))
                throw std::logic_error("Unbalanced equality in the even defect bound");
        }
        if(n>=3){
            bool rotation=true;
            for(int i=1;i<n;++i)if(p[i]!=(p[0]+i)%n)rotation=false;
            physical.check(d,rotation?p[0]:-1);
        }
        // At threshold t, the mask contains exactly the rotations at distance at least t.
        std::array<int,32> exact{};
        for(int s=0;s<n;++s)exact[d[s]]|=1<<s;
        int mask=0;
        for(int t=T;t>=0;--t){mask|=exact[t];radii[mask]=std::max(radii[mask],t);}
    }
    for(int s=0;s<n;++s)for(int mask=0;mask<=full;++mask)if(!(mask&(1<<s)))
        radii[mask]=std::max(radii[mask],radii[mask|(1<<s)]);
    for(int s=1;s<n;++s){
        int k=std::min(s,n-s);
        if(minimum[s]!=separation(n,s) || sums[s]!=2*T-std::min(pair_loss(n,k),separation(n,s)))
            throw std::logic_error("Pair minimum or sum of adjacent distances failed");
    }
    for(int set=1;set<=full;++set){
        int parity=0,rotation_radius=0;
        for(int a=0;a<n;++a){
            int near=T;
            for(int s=0;s<n;++s)if(set&(1<<s)){
                near=std::min(near,area(n,(a+s)%n));parity|=1<<(s%2);
            }
            rotation_radius=std::max(rotation_radius,near);
        }
        int reflection_radius=T-h+(n%2==0 && parity!=3);
        if(radii[set]!=std::max(rotation_radius,reflection_radius))throw std::logic_error("Covering radius failed");
    }
    std::cout<<"Circle "<<n<<" literal boards "<<queue.size()<<" nonempty target sets "<<full<<'\n';
    if(n>=3)std::cout<<"Ordered triples "<<n<<" physical threshold sets "<<physical.thresholds<<'\n';
}
}

int main(int argc,char** argv){
    int limit=22;
    if(argc==2)limit=std::atoi(argv[1]);
    if(argc>2 || limit<2 || limit>23)return 2;
    for(int n=2;n<=9;++n)literal_controls(n);
    int checked=0;
    for(int n=2;n<=limit;++n)for(int s=1;s<=n/2;++s){
        if(subset_minimum(n,s)!=separation(n,s))throw std::logic_error("Subset minimum failed");
        ++checked;
    }
    std::cout<<"Signed defect formula through "<<limit<<" at "<<checked<<" unsigned shifts"<<std::endl;
}
