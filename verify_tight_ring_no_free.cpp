// Resolve corrected c12 rings without a free seam by opening a binary gathering.
#define WRAPPED4_TIGHT_BINARY_LIBRARY
#include "verify_tight_ring_binary_returns.cpp"
#include <functional>
#include <set>
#include <unordered_set>
using namespace binary_returns;

using Key=std::uint64_t;
constexpr Key mask=(Key(1)<<36)-1;
using Run=std::pair<int,int>;
std::string spell(Run r){
    auto [k,v]=r;
    std::string w=std::string(k,'3')+std::string(v,'0');++w.back();return w;
}
int opening_cost(int k){constexpr int end[]={0,5,4};return k/3+end[k%3];}

bool opens(const std::string& w,const std::vector<Run>& runs,const std::array<Machine,3>& m,
           int a,int b,int h) {
    int n=a+b,pos=0;
    std::string front(n,'0'),back(n,'1');
    for(char c:w){
        front[pos]='1';back[(pos-1-(c-'0')/3+n)%n]='0';pos+=1+(c-'0')%3;
    }
    pos=0;
    for(auto [k,v]:runs){
        int start=(pos+n-1)%n, seam=(start+k)%n,add=3*opening_cost(k)+k;
        std::string moved=front;
        std::swap(moved[start],moved[seam]);
        std::string x=moved.substr(seam)+moved.substr(0,seam),y=back.substr(seam)+back.substr(0,seam);
        int I=0;
        for(const auto& z:{x,y}){int ones=0;for(char c:z){if(c=='1')++ones;else I+=ones;}}
        if(I!=a*b-h+k)throw std::runtime_error("Wrong two-band inversion total at opened seam");
        int waste=best(m,x,allowance(a,b))+best(m,y,allowance(a,b));
        if(passes(a*b-h,add+waste,n))return true;
        pos+=k+v+1;
    }
    return false;
}

#ifndef WRAPPED4_NO_FREE_LIBRARY
int main(int argc,char**argv){
    try{
        if(argc!=3)throw std::runtime_error("Supply filtered no-free windows and directory of binary automata");
        std::array<Machine,3> m;
        for(int j=0;j<3;++j)m[j]=read_machine(std::string(argv[2])+"/binary-auto"+std::to_string(j)+".txt",j==2?2840:1034);
        std::ifstream in(argv[1]);std::string s;std::unordered_set<Key> edges;
        while(in>>s){
            if(s.size()!=12)throw std::runtime_error("Invalid window length");
            Key x=0;for(char c:s)x=x*8+c-'0';
            if(!edges.insert(x).second)throw std::runtime_error("Repeated window");
        }
        if(!in.eof() || edges.size()!=133397)throw std::runtime_error("Incomplete no-free graph");
        for(int e=1;e<=11;++e){
            Counts tally{};
            for(int a=e+2;a<=3*e;++a){
                int b=a-e,n=a+b;if(n<21)continue;
                auto scalar=[&](int h){return passes(a*b-h,std::min({2*allowance(a,b)+28,2*allowance(a+1,b-1)+14,(16*n+204)/9}),n);};
                bool needed=false;for(int h=n;h<=2*a;++h)needed|=!scalar(h);
                if(!needed)continue;
                std::vector<Run> runs;std::string w;
                std::function<void(int,int,int,Key)> gen=[&](int period,int room,int h2,Key x){
                    int j=int(runs.size());
                    if(j==b){
                        if(room || b%period || scalar(a+h2))return;
                        Key y=x;
                        for(int i=0;i<11;++i){y=(8*y+w[i%a]-'0')&mask;if(!edges.count(y))return;}
                        ++tally[0];
                        if(opens(w,runs,m,a,b,a+h2))++tally[1];
                        else{++tally[2];std::cout<<"Open "<<e<<' '<<w<<'\n';}
                        return;
                    }
                    Run least=j?runs[j-period]:Run{1,0};
                    for(int extra=0;extra<=room;++extra)for(int z=0;z<=extra;++z){
                        Run r{1+z,extra-z};if(r<least)continue;
                        std::string bits=spell(r);Key y=x;bool valid=true;int k=int(w.size());
                        for(char c:bits){y=(8*y+c-'0')&mask;if(++k>=12 && !edges.count(y)){valid=false;break;}}
                        if(!valid)continue;
                        runs.push_back(r);w+=bits;
                        gen(j==0 || r>least?j+1:period,room-extra,h2+r.first,y);
                        w.resize(w.size()-bits.size());runs.pop_back();
                    }
                };
                gen(1,e,0,0);
            }
            std::cout<<"NoFree "<<e<<' '<<tally[0]<<' '<<tally[1]<<' '<<tally[2]<<std::endl;
        }
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
#endif
