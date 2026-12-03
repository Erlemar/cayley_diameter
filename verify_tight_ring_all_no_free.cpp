// Enumerate every remaining no-free tight ring without any window-graph restriction.
#define WRAPPED4_NO_FREE_LIBRARY
#include "verify_tight_ring_no_free.cpp"

namespace all_no_free {
using Profiles=std::array<std::array<std::array<int,3>,76>,76>;

Profiles read_profiles(const std::string& file){
    Profiles table{};
    std::ifstream in(file);int x,y;
    for(int a=1;a<=75;++a)for(int b=1;b<=75;++b){
        auto& r=table[a][b];
        if(!(in>>x>>y>>r[0]>>r[1]>>r[2]) || x!=a || y!=b)
            throw std::runtime_error("Invalid finite binary population profile");
    }
    std::string extra;
    if(in>>extra || !in.eof())throw std::runtime_error("Extra binary profile records");
    return table;
}

int after_opening(const Profiles& table,int a,int b,int area,int k,bool double_left){
    const auto& x=table.at(a-1).at(b-int(double_left)),y=table.at(a).at(b);
    int waste=-2000000;
    for(int i=0;i<3;++i)waste=std::max(waste,x[i]+y[(area+k-i+3)%3]);
    return 3*opening_cost(k)+k+waste;
}

struct Census {
    const Profiles& table;
    const std::array<Machine,3>& machines;
    int e,b,a,n;
    Counts counts{};
    std::vector<Run> runs;

    Census(const Profiles& tables,const std::array<Machine,3>& automata,int deficit,int left):
        table(tables),machines(automata),e(deficit),b(left),a(b+e),n(a+b),runs(b){}

    bool actual_opening(const std::string& word,int area)const{
        std::string front(n,'0'),back(n,'1');
        int pos=0;
        for(char c:word){
            front[pos]='1';
            back[(pos+n-1-(c-'0')/3)%n]='0';
            pos+=1+(c-'0')%3;
        }
        if(pos!=n)throw std::runtime_error("Incorrect circumference");
        pos=0;
        for(auto [k,v]:runs){
            int start=(pos+n-1)%n,seam=(start+k)%n,extra=k+3*opening_cost(k);
            std::swap(front[start],front[seam]);
            auto x=front.substr(seam)+front.substr(0,seam);
            auto y=back.substr(seam)+back.substr(0,seam);
            std::swap(front[start],front[seam]);
            if(x.front()!='0' || x.back()!='1' || x[n-2]!='1' || (!v && x[1]!='0') ||
               y.front()!='0' || y.back()!='1' || x.find("000")!=x.npos || y.find("111")!=y.npos)
                throw std::runtime_error("Incorrect end colours at the opened seam");
            int first=trimmed_cost(machines,x);
            if(passes(area,extra+first+allowance(a-1,b-1),n) ||
               passes(area,extra+first+trimmed_cost(machines,y),n))return true;
            pos+=k+v+1;
        }
        return false;
    }

    void layer(int z){
        int h=n+z,area=a*b-h;
        int initial=std::min({2*allowance(a,b)+28,2*allowance(a+1,b-1)+14,(16*n+204)/9});
        if(passes(area,initial,n))return;
        std::array<std::array<bool,2>,11> easy{};
        for(int k=1;k<=e+1;++k)for(int t=0;t<2;++t)
            easy[k][t]=passes(area,after_opening(table,a,b,area,k,t),n);
        // With b>e some group has neither extra type of right. With b>z
        // some group has a single skip-two right, whatever its other runs.
        if((b>e && easy[1][1]) || (b>z && easy[1][0]))return;
        auto gen=[&](auto&& self,int j,int period,int twos,int ones)->void{
            if(j==b){
                if(twos || ones || b%period)return;
                ++counts[0];
                for(auto [k,v]:runs)if(easy[k][v==0]){++counts[1];return;}
                std::string word;for(Run r:runs)word+=spell(r);
                if(actual_opening(word,area)){++counts[2];return;}
                ++counts[3];std::cout<<"Open "<<e<<' '<<word<<'\n';return;
            }
            Run low=j?runs[j-period]:Run{1,0};
            for(int u=j+1==b?twos:0;u<=twos;++u)for(int v=j+1==b?ones:0;v<=ones;++v){
                Run r{1+u,v};
                if(r<low)continue;
                runs[j]=r;
                self(self,j+1,j==0 || r>low?j+1:period,twos-u,ones-v);
            }
        };
        gen(gen,0,1,z,e-z);
    }
    void run(){
        for(int z=0;z<=e;++z)layer(z);
        if(counts[0]){
            std::cout<<"NoFree "<<e<<' '<<b;
            for(auto k:counts)std::cout<<' '<<k;
            std::cout<<std::endl;
        }
    }
};
}

int main(int argc,char**argv){
    try{
        if(argc!=5)throw std::runtime_error("Supply automata directory, profiles.txt, first and last deficit");
        int first=std::stoi(argv[3]),last=std::stoi(argv[4]);
        if(first<0 || last<first || last>9)throw std::runtime_error("Expected a subset of deficits 0 through 9");
        auto table=all_no_free::read_profiles(argv[2]);
        std::array<Machine,3> machines;
        for(int i=0;i<3;++i)machines[i]=read_machine(std::string(argv[1])+"/binary-auto"+
            std::to_string(i)+".txt",i==2?2840:1034);
        for(int e=first;e<=last;++e)for(int b=2;2*b+e<110;++b)
            if(2*b+e>=21)all_no_free::Census(table,machines,e,b).run();
    }catch(const std::exception& err){std::cerr<<err.what()<<'\n';return 1;}
}
