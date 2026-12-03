// Count signed central five completions under twelve or sixteen marked windows.
// Each endpoint is a distinguished arrow with its actual physical site retained.
#define WRAPPED4_FIVE_WINDOW_LIBRARY
#include "verify_twentyone_five_run_windows.cpp"
#include <cstdint>
#include <random>

namespace central_windows {
using Word=std::uint64_t;
using Marks=std::array<int,6>;
constexpr int len=16, half=8;
constexpr int factorials[]={1,1,2,6,24,120,720,5040,40320};
int bit(int x){return 1<<x;}
struct Features {
    int overlap=0, inside=0, low=0;
    unsigned pairs=0;
    Word id() const {
        return unsigned(overlap)|(Word(inside)<<4)|(Word(low)<<10)|(Word(pairs)<<16);
    }
};
std::uint64_t ways(const Features& f,int nmarks,const Marks& domain,const Marks& range,
                   const std::array<int,4>& additional) {
    int n=f.overlap, cells[]={n,half-n,half-n,n},paired=0;
    for(int i=0;i<nmarks;++i){
        int j=(f.pairs>>(3*i))&7;
        if(j)paired|=bit(j-1);
        --cells[2*(domain[i]>=half)+!(f.low&bit(i))];
    }
    for(int j=0;j<nmarks;++j)if(!(paired&bit(j)))
        --cells[2*!(f.inside&bit(j))+(range[j]>=half)];
    std::uint64_t nways=1;
    for(int i=0;i<4;++i){
        int size=cells[i]-additional[i];
        if(size<0 || size>half)throw std::logic_error("Invalid quadrant count");
        nways*=factorials[size];
    }
    return nways;
}
struct Row {
    std::array<std::uint32_t,len> count{};
    std::array<std::int32_t,len> sign{};
    std::uint64_t completions=0;
    std::uint32_t corner_count=0;
    std::int32_t corner_sign=0;
};
using Rows=std::unordered_map<Word,Row>;

struct Projection {
    Enumerator e;
    int k;
    bool inverse,exclude_triples;
    Marks domain{7,8,6,9,0,10}, range{7,8,6,9,15,5};
    std::array<int,len> fixed_target{};
    std::array<int,len> required{};
    std::array<int,4> additional{};
    std::vector<int> additional_order;
    int reserved=0, required_low=0;
    Rows rows;
    std::uint64_t leaves=0;
    Projection(const SignedWindowScreen& g,int shift,int marks,bool inv,bool trim=false,
               const std::vector<std::pair<int,int>>& prescribed={}):e(g,shift,5,inv,false),k(marks),inverse(inv),exclude_triples(trim){
        required.fill(-1);
        for(auto [x,y]:prescribed){
            if(x<0 || x>=len || y<0 || y>=len)throw std::invalid_argument("Invalid exterior arrow");
            if(std::find(domain.begin(),domain.begin()+k,x)==domain.begin()+k &&
               std::find(range.begin(),range.begin()+k,y)==range.begin()+k){
                ++additional[2*(x>=half)+(y>=half)];
                additional_order.push_back(inv?x:y);
            }
            if(inv)std::swap(x,y);
            if(required[x]>=0 || (reserved&bit(y)))throw std::invalid_argument("Repeated exterior arrow");
            required[x]=y;
            reserved|=bit(y);
            if(x<half)required_low|=bit(y);
        }
        if(inverse)std::swap(domain,range);
        fixed_target.fill(-1);
        for(int j=0;j<k;++j)fixed_target[range[j]]=j;
    }

    // Order the two sides as marked domain labels, their unpaired marked
    // targets, then unmarked labels in each of the four cells.
    int orientation(int u,const Marks& images) const {
        int used=0,parity=0;
        auto write=[&](int x){
            if(used&bit(x))throw std::logic_error("Repeated orientation label");
            parity^=pop(used>>(x+1))&1;
            used|=bit(x);
        };
        if(!inverse){
            for(int i=0;i<k;++i)write(images[i]);
            for(int j=0;j<k;++j)if(!(used&bit(range[j])))write(range[j]);
        }else{
            for(int i=0;i<k;++i)write(range[i]);
            for(int j=0;j<k;++j)if(!(used&bit(images[j])))write(images[j]);
        }
        for(int j:additional_order)write(j);
        for(int cell=0;cell<4;++cell)for(int j=0;j<len;++j)if(!(used&bit(j))){
            bool source_high=inverse?j>=half:!(u&bit(j));
            bool target_high=inverse?!(u&bit(j)):j>=half;
            if(2*int(source_high)+int(target_high)==cell)write(j);
        }
        if(used!=65535)throw std::logic_error("Incomplete orientation order");
        return parity?-1:1;
    }

    void add(int u){
        if(exclude_triples){
            int begin=inverse?5:6;
            for(int i=begin;i<begin+3;++i)
                if(e.locations[i]+1==e.locations[i+1] && e.locations[i+1]+1==e.locations[i+2])return;
        }
        Features f;
        Marks images{};
        f.overlap=pop(u&255);
        for(int i=0;i<k;++i){
            int y=e.locations[domain[i]];
            images[i]=y;
            if(u&bit(range[i]))f.inside|=bit(i);
            if(y<half)f.low|=bit(i);
            int j=fixed_target[y];
            if(j>=0){
                int row=inverse?j:i,col=inverse?i:j;
                f.pairs|=unsigned(col+1)<<(3*row);
            }
        }
        if(inverse)std::swap(f.low,f.inside);
        auto [it,created]=rows.try_emplace(f.id());
        auto& row=it->second;
        if(created)row.completions=ways(f,k,inverse?range:domain,inverse?domain:range,additional);
        int endpoint=images[4];
        ++row.count[endpoint];
        bool corner=inverse && endpoint==0 && e.locations[6]==15;
        row.corner_count+=corner;
        if(row.completions==1){
            int z=orientation(u,images);
            row.sign[endpoint]+=z;
            if(corner)row.corner_sign+=z;
        }
        ++leaves;
    }

    void visit(int depth,int u,int free){
        if(depth==2 && !e.windows(2,u))return;
        if(depth==3 && !e.windows(1,u^bit(e.locations[7])))return;
        if(depth==4 && !e.windows(3,u|bit(e.locations[8])))return;
        if(depth==6){
            // For shift-five ranks, the two extreme tests also read a remote
            // endpoint. Both this endpoint and the outer center mark are now fixed.
            int inside=inverse?u^bit(e.locations[7])^bit(e.locations[6]):
                               u|bit(e.locations[8])|bit(e.locations[9]);
            if(!e.windows(inverse?0:4,inside))return;
        }
        if(depth==k){add(u);return;}
        int x=domain[depth];
        int available=free&(x<half?u:65535^u);
        available&=required[x]<0?~reserved:bit(required[x]);
        for(int bits=available;bits;bits&=bits-1){
            int y=__builtin_ctz(unsigned(bits));
            e.locations[x]=y;
            visit(depth+1,u,free^bit(y));
        }
    }
    void run(){for(int u=0;u<65536;++u)if(pop(u)==half && (u&reserved)==required_low)visit(0,u,65535);}
};

struct Joint {
    std::array<std::array<std::uint64_t,len>,len> all{};
    std::array<std::array<std::int64_t,len>,len> difference{};
    std::uint64_t corner_count=0;
    std::int64_t corner_difference=0;
};
Joint merge(const Projection& f,const Projection& b){
    Joint joint;
    for(const auto& [key,row]:f.rows){
        auto it=b.rows.find(key);if(it==b.rows.end())continue;
        const auto& inverse=it->second;
        if(row.completions!=inverse.completions)throw std::logic_error("Transposed cell weight mismatch");
        joint.corner_count+=std::uint64_t(row.count[15])*inverse.corner_count*row.completions;
        if(row.completions==1)joint.corner_difference+=std::int64_t(row.sign[15])*inverse.corner_sign;
        for(int i=0;i<len;++i)if(row.count[i])for(int j=0;j<len;++j)if(inverse.count[j]){
            joint.all[i][j]+=std::uint64_t(row.count[i])*inverse.count[j]*row.completions;
            if(row.completions==1)joint.difference[i][j]+=std::int64_t(row.sign[i])*inverse.sign[j];
        }
    }
    return joint;
}
void literal(const SignedWindowScreen& graph){
    Projection f(graph,10,6,false),b(graph,10,6,true);
    using Perm=std::array<int,len>;
    Perm p{},inv{};
    std::iota(p.begin(),p.end(),0);
    std::mt19937 rng(211610);
    int singleton_positive=0,singleton_negative=0;
    for(int trial=0;trial<700;++trial){
        std::shuffle(p.begin(),p.end(),rng);
        if(trial%2){
            std::vector<int> unmarked_source,unmarked_target;
            for(int j=0;j<len;++j){
                if(std::find(f.domain.begin(),f.domain.end(),j)==f.domain.end())unmarked_source.push_back(j);
                if(std::find(f.range.begin(),f.range.end(),j)==f.range.end())unmarked_target.push_back(j);
            }
            std::shuffle(unmarked_source.begin(),unmarked_source.end(),rng);
            std::shuffle(unmarked_target.begin(),unmarked_target.end(),rng);
            for(int j=0;j<6;++j){p[f.domain[j]]=unmarked_target[j];p[unmarked_source[j]]=f.range[j];}
            for(int j=6;j<10;++j)p[unmarked_source[j]]=unmarked_target[j];
        }
        if(trial%7==0){std::iter_swap(p.begin(),std::find(p.begin(),p.end(),15));std::iter_swap(p.end()-1,std::find(p.begin(),p.end(),6));}
        for(int i=0;i<len;++i)inv[p[i]]=i;
        int fw=0,bw=0;
        for(int i=0;i<half;++i){fw|=bit(p[i]);bw|=bit(inv[i]);}
        f.rows.clear();b.rows.clear();
        for(int i=0;i<len;++i){f.e.locations[i]=p[i];b.e.locations[i]=inv[i];}
        f.add(fw);b.add(bw);
        Perm fixed;fixed.fill(-1);
        for(int i:f.domain)fixed[i]=p[i];
        for(int j:f.range)fixed[inv[j]]=j;
        int fixed_images=0;
        for(int y:fixed)if(y>=0)fixed_images|=bit(y);
        int cnt=0,sign=0;
        std::function<void(int,int,int)> walk=[&](int i,int used,int parity){
            if(i==len){++cnt;sign+=parity?-1:1;return;}
            int ys=fixed[i]<0?(65535^fixed_images):bit(fixed[i]);
            ys&=(i<half?fw:65535^fw)&((bw&bit(i))?255:65280)&~used;
            for(int bits=ys;bits;bits&=bits-1){
                int y=__builtin_ctz(unsigned(bits));walk(i+1,used|bit(y),parity^(pop(used>>(y+1))&1));
            }
        };
        walk(0,0,0);
        auto joint=merge(f,b);bool corner=p[0]==15 && p[15]==6;
        if(joint.all[p[0]][inv[15]]!=unsigned(cnt)||joint.difference[p[0]][inv[15]]!=sign ||
           joint.corner_count!=unsigned(corner?cnt:0)||joint.corner_difference!=(corner?sign:0))
            throw std::logic_error("Literal signed completion control failed");
        singleton_positive+=sign==1;singleton_negative+=sign==-1;
    }
    if(std::min(singleton_positive,singleton_negative)<10)throw std::logic_error("Too few signed singleton controls");
    std::cerr<<"Literal projection controls 700, positive and negative singleton signs "<<singleton_positive<<' '<<singleton_negative<<std::endl;
}

}

#ifndef WRAPPED4_CENTRAL_WINDOW_LIBRARY
int main(int argc,char**argv){
    if(argc!=4 && argc!=5){std::cerr<<"Supply the budget-37 graph directory, shift (8,9,10) and window count (12,16), optionally --no-triples or --control.\n";return 2;}
    int d=std::stoi(argv[2]),w=std::stoi(argv[3]);
    if(d<8||d>10||(w!=12&&w!=16))return 2;
    int k=w==12?5:6;
    SignedWindowScreen g(argv[1],37);
    if(argc==5 && std::string(argv[4])=="--control"){central_windows::literal(g);return 0;}
    bool trim=argc==5 && std::string(argv[4])=="--no-triples";
    if(argc==5 && (!trim || w!=16))return 2;
    central_windows::Projection f(g,d,k,false,trim),b(g,d,k,true,trim);
    f.run();std::cerr<<"Forward assignments "<<f.leaves<<" signatures "<<f.rows.size()<<std::endl;
    b.run();std::cerr<<"Inverse assignments "<<b.leaves<<" signatures "<<b.rows.size()<<std::endl;
    auto joint=central_windows::merge(f,b);
    std::array<std::array<std::int64_t,21>,21> odd{};
    std::int64_t total=0,nonext=0,delta=0;
    for(int i=0;i<16;++i)for(int j=0;j<16;++j){
        auto num=std::int64_t(joint.all[i][j])-joint.difference[i][j];
        if(num<0 || num%2)throw std::logic_error("Invalid joint parity");
        int u=(d+5+i)%21,v=(d-1-j+21)%21;
        odd[u][v]=num/2;total+=num/2;delta+=joint.difference[i][j];
        if(i!=0 && j!=15)nonext+=num/2;
    }
    for(int i=0;i<21;++i)for(int j=0;j<21;++j){
        if(odd[i][j]!=odd[j][i])throw std::logic_error("Reflection-inverse endpoint counts differ");
        if(odd[i][j])std::cout<<"Cell "<<i<<' '<<j<<' '<<odd[i][j]<<'\n';
    }
    if(w==12 && ((d==8 && nonext!=1504946993530LL)||(d==9 && nonext!=2456069768459LL)||(d==10 && nonext!=4237203543310LL)))
        throw std::logic_error("Independent twelve-window control failed");
    std::int64_t corner=(std::int64_t(joint.corner_count)-joint.corner_difference)/2;
    if(corner<0 || corner>odd[(d-1)%21][(d-1)%21])throw std::logic_error("Incorrect corner subdivision");
    std::cout<<"Corner "<<(d-1)<<" endpoint exterior index six odd "<<corner<<'\n';
    std::cout<<"Shift "<<d<<" windows "<<w<<" trim "<<trim<<" odd "<<total<<" even-minus-odd "<<delta<<" nonextending "<<nonext<<std::endl;
}
#endif
