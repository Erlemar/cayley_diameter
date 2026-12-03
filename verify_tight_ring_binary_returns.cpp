// Price each first-return seed by two stable ordinary binary gatherings at the fixed seam.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace binary_returns {
using Counts=std::array<std::uint64_t,4>;
struct State { int finish; std::array<int,2> target, excess; };
using Machine=std::vector<State>;

Machine read_machine(const std::string& file,int expected) {
    std::ifstream in(file);
    std::string suffix;
    Machine m;
    State s;
    while(in>>suffix>>s.finish>>s.target[0]>>s.excess[0]>>s.target[1]>>s.excess[1])m.push_back(s);
    if(!in.eof() || int(m.size())!=expected)throw std::runtime_error("Incorrect binary automaton");
    for(const auto& row:m)for(int t:row.target)if(t<0 || t>=expected)throw std::runtime_error("Invalid edge");
    return m;
}

int cost(const Machine& m,const std::string& w,bool reflected) {
    int j=0,total=0,n=int(w.size());
    for(int i=0;i<n;++i) {
        int d=reflected?'1'-w[n-1-i]:w[i]-'0';
        total+=m[j].excess[d];j=m[j].target[d];
    }
    return total+m[j].finish;
}

int allowance(int a,int b) {
    constexpr int count[]={11,13,12}, length[]={36,38,37,38,40,39,37,39,38};
    return std::min({a+count[a%3],b+count[b%3],(a+b+length[3*(a%3)+b%3])/3});
}

bool passes(int area,int waste,int n) {
    int upper=(area+waste)/3;
    upper-=(upper+(area&1))&1;
    return upper<=(n*n/4+4)/3;
}

std::pair<std::string,std::string> colors(const std::string& w,int n,int seam) {
    std::string front(n,'0'),back(n,'1');
    int site=0;
    for(char ch:w) {
        int d=ch-'0',i=(site+n-seam)%n, target=i-1-d/3;
        if(target<0 || target>=n || back[target]=='0')throw std::runtime_error("Invalid free seam");
        front[i]='1';back[target]='0';
        site+=1+d%3;
    }
    if(site!=n)throw std::runtime_error("Invalid circumference");
    return {front,back};
}

int best(const std::array<Machine,3>& machines,const std::string& bits,int upper) {
    for(auto& m:machines)for(bool r:{false,true})upper=std::min(upper,cost(m,bits,r));
    return upper;
}

int trimmed_cost(const std::array<Machine,3>& machines,std::string bits){
    auto trim=[](std::string w){
        auto a=w.find('1'),b=w.rfind('0');
        return a!=std::string::npos && b!=std::string::npos && a<b?w.substr(a,b-a+1):std::string{};
    };
    bits=trim(std::move(bits));
    auto price=[&](const std::string& w){
        if(w.empty())return 0;
        int ones=0,area=0;
        for(char c:w){if(c=='1')++ones;else area+=ones;}
        int cost=binary_returns::best(machines,w,binary_returns::allowance(ones,int(w.size())-ones));
        return cost-(cost-2*(area%3)+6)%6;
    };
    int cost=price(bits);
    std::string reduced;
    for(char c:bits){
        reduced.push_back(c);int j=int(reduced.size());
        if(j>=3 && reduced[j-2]==c && reduced[j-3]==c)reduced.resize(j-3);
    }
    return std::min(cost,price(trim(std::move(reduced))));
}

int price(const std::array<Machine,3>& m,const std::string& w,int delta,int skips) {
    int a=int(w.size()),b=a-delta,n=a+b,area=a*b-skips,limit=allowance(a,b);
    if(passes(area,2*limit,n))return 1;
    auto [front,back]=colors(w,n,n-1);
    if(passes(area,best(m,front,limit)+best(m,back,limit),n))return 2;
    return 3;
}
}
#ifndef WRAPPED4_TIGHT_BINARY_LIBRARY
int main(int argc,char** argv) {
    using namespace binary_returns;
    try {
        if(argc!=2)throw std::runtime_error("Supply the directory of the three certified binary automata; read first returns from standard input");
        std::array<Machine,3> m;
        for(int i=0;i<3;++i)m[i]=read_machine(std::string(argv[1])+"/binary-auto"+std::to_string(i)+".txt",i==2?2840:1034);
        std::array<Counts,10> stats{};
        const std::string pure="24131";
        std::string kind,w;
        int phase,j,e;
        while(std::cin>>kind>>phase>>j>>e>>w) {
            if(kind!="Return" || phase || j<0 || j>=5 || e<3 || e>9 || w[0]!='1')throw std::runtime_error("Malformed return");
            if(e<6)continue;
            ++stats[e][0];
            if(j)w+=pure.substr(j);
            int a=int(w.size()),gaps=0,skips=a;
            for(char c:w){int d=c-'0';gaps+=d%3;skips+=d/3;}
            if(a-gaps!=e || w.substr(w.size()-11)!="12413124131")throw std::runtime_error("Incorrect completed return");
            for(int r=0;r<6;++r){
                int type=price(m,w,e,skips);++stats[e][type];
                if(type==3)std::cout<<"Open "<<e<<' '<<r<<' '<<w<<'\n';
                w+=pure;skips+=7;
            }
        }
        if(!std::cin.eof())throw std::runtime_error("Invalid return stream");
        for(int e=6;e<=9;++e){std::cout<<"Total "<<e;for(auto c:stats[e])std::cout<<' '<<c;std::cout<<'\n';}
    }catch(const std::exception& err){std::cerr<<err.what()<<'\n';return 1;}
}
#endif
