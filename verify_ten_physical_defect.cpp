#define WRAPPED4_TEN_GEOMETRY_LIBRARY
#include "verify_ten_run_geometry.cpp"
#include <random>
#include <set>
namespace {

struct FloorControl {
    PhysicalFloor floor;
    std::array<std::uint64_t,10> physical{},checks{},grown{},nonconstant{};
    std::mt19937 gen{152369};
    void check_order(const Order& width,const Order& order,int units) {
        Widths base;
        int start[k],target[k],at=0;
        for(int i=0;i<k;++i){start[i]=at;at+=width[i];base.w[i]=representative(width[i]);}
        bool expanded=false;int positive=0,fixed=0,max_fixed=1;
        at=0;
        for(int i:order){target[i]=at;at+=width[i];}
        for(int i=0;i<k;++i){
            if(start[i]!=target[i]) {
                if(target[i]>start[i])positive|=1<<i;
                expanded|=width[i]!=base.w[i];
            }else{
                if(width[i]!=base.w[i])return;
                fixed|=1<<i;max_fixed=std::max(max_fixed,width[i]);
            }
        }
        if(population(fixed)>3)return;
        // Compute both statistics by writing out every displaced label.
        int inv=0,foot=0;
        std::uint64_t seen=0;
        for(int i=0;i<k;++i)for(int j=0;j<width[i];++j){
            int x=target[i]+j;
            inv+=__builtin_popcountll(seen>>(x+1));seen|=1ull<<x;
            foot+=std::abs(x-start[i]-j);
        }
        int q=foot-inv;
        if(q<11 || q>27)return;
        ++physical[units];grown[units]+=expanded;
        for(int subset=fixed;;subset=(subset-1)&fixed) {
            for(auto [c,d]:{std::pair{1,0},std::pair{1,1},std::pair{2,0}}) {
                if(c<2 && d<2 && c+d<max_fixed)continue;
                int v=floor(order,base,positive|subset,c,d);
                if(v>q+4)throw std::logic_error("Physical defect floor exceeded an exact literal charge");
                nonconstant[units]+=v>15;++checks[units];
            }
            if(!subset)break;
        }
    }
    void run() {
        for(int units=0;units<=9;++units) {
            std::set<Order> widths;
            for(int sample=0;sample<12;++sample){
                Order w(k,2);
                for(int i=0;i<units;++i)w[i]=1;
                if(sample>1)for(int i=units;i<k;++i){
                    if(gen()%3==0)w[i]+=gen()%3;
                    if(gen()%7==0)w[i]+=3;
                }
                std::shuffle(w.begin(),w.end(),gen);
                if(std::accumulate(w.begin(),w.end(),0)<=43)widths.insert(w);
            }
            for(const auto& w:widths){
                Order ord(k);std::iota(ord.begin(),ord.end(),0);
                do {
                    if(ord.front()==0 || ord.back()==k-1)continue;
                    bool maximal=true;for(int j=1;j<k;++j)if(ord[j]==ord[j-1]+1)maximal=false;
                    if(maximal)check_order(w,ord,units);
                }while(std::next_permutation(ord.begin(),ord.end()));
            }
            std::cout<<"Units "<<units<<" direct "<<physical[units]<<" enlarged "<<grown[units]
                     <<" bounds "<<checks[units]<<" above fifteen "<<nonconstant[units]<<std::endl;
        }
    }
};
}
int main(){FloorControl control;control.run();}
