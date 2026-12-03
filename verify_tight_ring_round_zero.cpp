// Audit the two omitted block-mode junctions against the original round-zero function domain.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using Count = std::uint64_t;
constexpr int vertices=10077696; // 6^9
constexpr int edges=6*vertices;
void require(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
int height(int a){return 1+a/3;}
int gap(int a){return a%3;}
bool tight(int a,int b){return gap(a)<=height(b) && height(b)<=gap(a)+height(a);}
int digits(const std::string& s,int initial=1){
    int key=initial;
    for(char c:s){require(c>='0' && c<='5',"invalid digit");key=key*6+c-'0';}
    return key;
}
int seam(int id,int before,int h,int g,int offset,int wide){return ((((id*3+before)*2+h-1)*3+g)*4+offset)*2+wide;}

struct Audit {
    bool corrected=false;
    std::ostream* new_cycles=nullptr;
    std::array<std::unordered_set<int>,36> omitted_suffixes;
    std::array<Count,36> missed{};
    std::unordered_set<int> universal;
    std::vector<unsigned char> flags=std::vector<unsigned char>(edges);
    std::array<int,10> word{};
    std::array<Count,3> bad{};
    Count legal=0;
    void extensions(std::unordered_set<int>& dst,int key,int length){
        dst.insert(key);
        if(length==5)return;
        for(int a=0;a<6;++a)extensions(dst,6*key+a,length+1);
    }
    void functions(const char* file){
        std::ifstream src(file);std::string line,ctx;int total=0;
        std::unordered_set<std::string> contexts;
        while(std::getline(src,line)){
            auto p=line.find(' '),q=line.find(' ',p+1);ctx=line.substr(p+1,q-p-1);
            if(ctx=="-")ctx.clear();
            contexts.insert(ctx);++total;
            if(ctx.empty())continue;
            int first=ctx[0]-'0';
            for(int a=0;a<6;++a)for(int b=0;b<6;++b){
                if(!tight(b,first))continue;
                bool left=gap(a)==0 && gap(b)==0 && height(a)==height(b) && height(b)==height(first);
                bool right=ctx.size()>=2 && gap(b)==0 && gap(first)==0 && height(b)==height(first) && height(first)==height(ctx[1]-'0');
                if(!(left||right))continue;
                int tail=6*a+b;
                ++missed[tail];
                auto& dst=omitted_suffixes[tail];int key=1;
                dst.insert(key);
                for(int i=0;i<std::min<int>(5,ctx.size());++i){key=6*key+ctx[i]-'0';dst.insert(key);}
                if(ctx.size()<5)extensions(dst,key,ctx.size());
            }
        }
        require(src.eof() && total==11941 && contexts.size()==8130,"round-zero function dump mismatch");
    }
    void ledger(const char* file){
        std::ifstream src(file);std::string line;int rows=0,affected=0;Count pairs=0;
        while(std::getline(src,line)){
            std::istringstream in(line);std::string letters,punct;int ga,h,g,o,k,tag,wide,t,passed,fail,unknown;
            require(bool(in>>ga>>h>>g>>letters>>o>>k>>tag>>wide>>punct>>t>>passed>>fail>>unknown),"invalid seam row");
            require(punct==":" && int(letters.size())==k && k>=2 && k<=8 && passed+fail+unknown==t,"inconsistent seam counts");
            ++rows;
            if(!t||fail||unknown)continue;
            require(universal.insert(seam(digits(letters),ga,h,g,o,wide)).second,"duplicate universal key");
            int tail=digits(letters.substr(k-2),0);
            if(missed[tail]){++affected;pairs+=missed[tail];}
        }
        require(src.eof() && rows==987114 && universal.size()==(corrected?549121u:555576u),"round-zero ledger mismatch");
        if(corrected)return;
        require(affected==197879 && pairs==517603872,"omitted round-zero function count differs");
        std::cout<<"Universal seams with omitted functions "<<affected<<" omitted seam/function pairs "<<pairs<<std::endl;
    }
    void mark(){
        std::array<bool,3> good{};
        int ga=gap(word[0]),h=height(word[1]),g=gap(word[1]),need=2-ga;
        for(int o=0;o<4;++o){
            if(g<need||o<need||4-h<=need)continue;
            int total=g;
            for(int j=1;j<=6;++j){
                total+=gap(word[1+j]);
                if(total<std::max(5,o+3))continue;
                int k=j+2,id=1,suffix=1;
                for(int i=2;i<2+k;++i)id=id*6+word[i];
                if(universal.count(seam(id,ga,h,g,o,0))){
                    int tail=6*word[k]+word[1+k];
                    for(int i=2+k;i<10;++i)suffix=suffix*6+word[i];
                    good[0]=true;
                    good[1]|=!omitted_suffixes[tail].count(suffix);
                    good[2]|=!missed[tail];
                }
                break;
            }
        }
        int id=0;for(int x:word)id=6*id+x;
        ++legal;
        for(int m=0;m<3;++m)if(!good[m]){++bad[m];flags[id]|=1<<m;}
    }
    void visit(int depth){
        if(depth==10){mark();return;}
        for(int a=0;a<6;++a)if(!depth||tight(word[depth-1],a)){word[depth]=a;visit(depth+1);}
    }
    void compare(const char* file,int expected=1199279){
        std::ifstream src(file);std::string s;int count=0;
        while(src>>s){require(s.size()==10,"bad archived window");int id=digits(s,0);
            require(!(flags[id]&8),"duplicate archived window");flags[id]|=8;++count;}
        require(src.eof() && count==expected,"reference domain size mismatch");
    }
    void trim(int mode,const char* emit){
        int bit=1<<mode;
        std::vector<unsigned char> in(vertices),out(vertices),dead(vertices);
        for(int e=0;e<edges;++e)if(flags[e]&bit){++in[e%vertices];++out[e/6];}
        std::queue<int> todo;
        auto drop=[&](int v){if(!dead[v]&&(!in[v]||!out[v])){dead[v]=1;todo.push(v);}};
        for(int v=0;v<vertices;++v)if(in[v]||out[v])drop(v);
        while(!todo.empty()){
            int v=todo.front();todo.pop();
            for(int a=0;a<6;++a){
                int e=6*v+a,u=e%vertices;
                if((flags[e]&bit)&&!dead[u]){--in[u];drop(u);}
                e=a*vertices+v;u=e/6;
                if((flags[e]&bit)&&!dead[u]){--out[u];drop(u);}
            }
        }
        Count survivors=0,added=0;std::ofstream dest;
        if(mode==1&&emit){dest.open(emit);require(bool(dest),"cannot open export");}
        for(int e=0;e<edges;++e){
            bool alive=(flags[e]&bit)&&!dead[e/6]&&!dead[e%vertices];
            bool old=bool(flags[e]&8);
            require(mode?(!old||alive):old==alive,"archived comparison failed");
            if(!alive)continue;
            ++survivors;added+=!old;
            if(mode==1 || corrected)flags[e]|=16;
            if(mode==1 && emit){std::string w(10,'0');int v=e;for(int i=9;i>=0;--i){w[i]+=(v%6);v/=6;}dest<<w<<'\n';}
        }
        const std::array<Count,3> initial{3242413,3545721,3833029},left{1199279,2359958,2704471};
        if(corrected)require(bad[mode]==3253133 && survivors==1225457,"corrected round-zero census differs");
        else require(bad[mode]==initial[mode] && survivors==left[mode],"conservative round-zero census differs");
        std::cout<<"Mode "<<mode<<" initial candidates "<<bad[mode]<<" after pruning "<<survivors<<" added "<<added<<std::endl;
    }
    void cycles(int length,int pos,Count& total,std::string& first){
        if(pos<length){
            for(int a=0;a<6;++a)if(!pos||tight(word[pos-1],a)){word[pos]=a;cycles(length,pos+1,total,first);}
            return;
        }
        if(!tight(word[length-1],word[0]))return;
        std::string w;for(int j=0;j<length;++j)w+=char('0'+word[j]);
        for(int j=1;j<length;++j)if(w.substr(j)+w.substr(0,j)<=w)return;
        bool added=false;
        for(int start=0;start<length;++start){
            int e=0;
            for(int j=0;j<10;++j)e=e*6+word[(start+j)%length];
            if(!(flags[e]&16))return;
            if(!(flags[e]&8))added=true;
        }
        if(added){if(first.empty())first=w;++total;if(new_cycles)*new_cycles<<w<<'\n';}
    }
};
}
int main(int argc,char** argv){
    if((argc==5 || argc==6) && std::string(argv[1])=="--corrected"){
        Audit a;std::ofstream output;
        if(argc==6){output.open(argv[5]);require(bool(output),"cannot open necklace list");a.new_cycles=&output;}
        a.corrected=true;a.ledger(argv[2]);a.visit(0);a.compare(argv[3],1225457);
        require(a.legal==5053977,"tight word count");
        a.trim(0,nullptr);
        for(auto &f:a.flags)f&=~8;
        a.compare(argv[4]);
        for(int n=1;n<=10;++n){
            Count total=0;std::string first;a.cycles(n,0,total,first);
            std::cout<<"New corrected primitive necklaces of length "<<n<<" count "<<total<<" first "<<first<<'\n';
        }
        return 0;
    }
    if(argc!=4 && argc!=5)return 2;
    Audit a;a.functions(argv[1]);a.ledger(argv[2]);a.visit(0);a.compare(argv[3]);
    require(a.legal==5053977 && a.bad[0]==3242413,"original ten-letter screen differs");
    for(int m=0;m<3;++m)a.trim(m,argc==5?argv[4]:nullptr);
    const std::array<Count,10> expected{0,0,2,4,44,122,179,444,4405,33451};
    for(int n=1;n<=10;++n){
        Count total=0;std::string first;a.cycles(n,0,total,first);
        require(total==expected[n-1],"primitive cyclic control differs");
        std::cout<<"Additional primitive necklaces of length "<<n<<" count "<<total<<" first "<<first<<std::endl;
    }
}
