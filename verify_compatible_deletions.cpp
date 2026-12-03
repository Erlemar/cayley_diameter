// Exhaust the compressed permutations with specified outgoing heights.
// The independent audit enumerates ordinary permutations directly through S_11.
#include <algorithm>
#include <atomic>
#include <memory>
#include <mutex>
#include <thread>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Mask = std::uint64_t;
constexpr int max_sites = 60;
constexpr int max_levels = 20;
using Slots = std::array<int,max_sites>;
using Levels = std::array<Mask,max_levels>;
using Counts = std::array<int,max_levels>;

Mask bit(int site){ return Mask(1) << site; }
int size(Mask sites){ return __builtin_popcountll(sites); }
int first(Mask sites){ return __builtin_ctzll(sites); }

struct Case {
    int defect, moved, zeros, maximum, middle, budget, least_n, n;
    Counts counts{};
};

struct ZeroLayout {
    Mask fixed, sources, targets, incident_two, near_lower;
    int winding;
};

struct ZeroLayouts {
    int zeros, period, positives, moved, winding, moved_zeros;
    std::array<int,max_sites+1> gaps{},source{},target{},slack{};
    std::array<std::vector<ZeroLayout>,max_sites+1> by_incidence;

    ZeroLayouts(int z,int maximum,int m,int s):zeros(z),period(z+m),positives(m),
        moved(s),winding(period-maximum),moved_zeros(s-m){
        gaps[0]=winding;
        necklaces(1,1,positives);
    }

    // Generate the lexicographically greatest gap strings up to cyclic rotation.
    // Each group of three successive gaps contains at most winding positives.
    void necklaces(int j,int repeat,int left){
        if(left<0||left>winding*(zeros+1-j))return;
        if(j==zeros+1){
            if(zeros%repeat||gaps[zeros-1]+gaps[zeros]+gaps[1]>winding||
               gaps[zeros]+gaps[1]+gaps[2]>winding)return;
            int site=0;
            for(int i=0;i<zeros;++i){
                source[i]=site;site+=1+gaps[i+1];
                int previous=0;
                for(int k=1;k<=3;++k)previous+=gaps[1+(i+zeros-k)%zeros];
                slack[i]=winding-previous;
            }
            zero_targets(0,moved_zeros);
            return;
        }
        int copy=gaps[j-repeat], largest=copy;
        if(j>=3)largest=std::min(largest,winding-gaps[j-1]-gaps[j-2]);
        for(int v=largest;v>=0;--v){
            gaps[j]=v;
            necklaces(j+1,v==copy?repeat:j,left-v);
        }
    }

    void zero_targets(int j,int left){
        if(left<0||left>zeros-j)return;
        if(j<zeros){
            int least=j?std::max(0,target[j-1]-source[j]+1):0;
            for(int shift=least;shift<=slack[j];++shift){
                target[j]=source[j]+shift;
                zero_targets(j+1,left-(shift!=0));
            }
            return;
        }
        if(target[zeros-1]>=target[0]+period)return;
        ZeroLayout layout{};
        for(int i=0;i<zeros;++i){
            layout.sources|=bit(source[i]);layout.targets|=bit(target[i]%period);
            if(source[i]==target[i])layout.fixed|=bit(source[i]);
            layout.winding+=target[i]>=period;
        }
        Mask all=bit(period)-1;
        auto next=[all,this](Mask mask){return ((mask<<1)&all)|(mask>>(period-1));};
        if(layout.fixed&next(layout.fixed)&next(next(layout.fixed)))return;
        Slots sites{},e{};int count=0;
        for(Mask v=all^layout.fixed;v;v&=v-1)sites[count++]=first(v);
        for(int i=0;i<moved;++i)e[i]=(sites[(i+1)%moved]-sites[i]+period-1)%period;
        for(int i=0;i<moved;++i){
            int before=e[(i+moved-1)%moved],after=e[(i+1)%moved];
            if(before+e[i]>=2)layout.incident_two|=bit(sites[i]);
            if(before+e[i]+after)layout.near_lower|=bit(i);
        }
        by_incidence[size(layout.incident_two)].push_back(layout);
    }
};

struct Shape {
    Mask marks,incident_two,near_lower;
};

struct Totals {
    std::uint64_t shapes=0,nodes=0,unresolved=0;
    void add(const Totals& t){shapes+=t.shapes;nodes+=t.nodes;unresolved+=t.unresolved;}
};

// Cases with the same occupied levels can share every common prefix of
// descending multiplicities. Each edge records one exact population.
struct Histograms {
    std::vector<std::map<int,int>> next{1};
    int incidence_limit=0;
    void insert(const Case& c){
        int node=0,above=0,levels=0;
        for(int h=1;h<c.maximum/3;++h)if(c.counts[h]&&++levels>c.budget)above+=c.counts[h];
        incidence_limit=std::max(incidence_limit,above);
        for(int h=c.maximum/3-1;h>=1;--h)if(int multiplicity=c.counts[h]){
            auto found=next[node].find(multiplicity);
            if(found!=next[node].end()){node=found->second;continue;}
            int child=int(next.size());
            next[node].emplace(multiplicity,child);next.emplace_back();node=child;
        }
    }
};

struct Search {
    const Case& c;
    const Histograms& histograms;
    bool audit;
    int d, winding, marked_zeros, levels=0;
    Mask all,rank_mask;
    Counts height{};
    Levels source{},target{}; // Positions with original height below a given cut.
    Shape shape{};
    Mask zeros,zero_targets;int zero_wrap;
    Slots low_target{},source_order{},target_order{};
    std::array<Mask,max_sites> required_left{},required_right{};

    Slots position{},image{},assigned_height{};
    Totals totals;

    Search(const Case& row,const Histograms& tree,bool census):c(row),histograms(tree),audit(census),d(c.zeros+c.middle),
        winding(d-c.maximum),marked_zeros(c.moved-c.middle),all(bit(d)-1),rank_mask(bit(c.moved)-1){
        for(int h=1;h<c.maximum/3;++h)if(c.counts[h])height[++levels]=h;
        height[++levels]=c.maximum/3; // Rows at this level have already been deleted.
    }

    Mask clockwise(Mask mask)const{return ((mask<<1)&all)|(mask>>(d-1));}

    // Three consecutive low sites after ignoring sites beyond the upper cut.
    bool triple(Mask low,Mask keep)const{
        if(size(low)<3)return false;
        if(keep==all)return low&clockwise(low)&clockwise(clockwise(low));
        if(keep==low)return true;
        Mask before=bit(first(keep&~low))-1;
        int run=0;
        for(Mask part:{keep&~before,keep&before})for(;part;part&=part-1){
            if(!(part&-part&low))run=0;
            else if(++run==3)return true;
        }
        return false;
    }

    bool covered(int at,const Levels& remaining)const{
        Counts cost{};
        for(int a=levels-1;a>=at;--a){
            Mask low=remaining[a+1];
            if((low&shape.incident_two) || 3*size(low)>2*c.n)continue;
            cost[a]=1+cost[a+1];
            for(int b=a+2;b<=levels;++b){
                if(2+cost[b]<cost[a] && triple(low,remaining[b]))cost[a]=2+cost[b];
            }
        }
        if(at+cost[at]<=c.budget)return true;
        // Lower fixed sites are eligible even before the first cut.
        for(int b=at+1;b<=levels;++b){
            if(2+cost[b]<=c.budget && triple(all^shape.marks,remaining[b]))return true;
        }
        return false;
    }

    bool enough_upper_sites(Mask a,Mask b)const{
        Mask forced=0,edges=0;
        auto following=[this](Mask v){return (v>>1)|((v&1)<<(c.moved-1));};
        for(Mask eligible:{a,b}){
            Mask low=0;
            for(int j=0;j<c.moved;++j)if(eligible&bit(position[j]))low|=bit(j);
            Mask pairs=low&following(low);
            forced|=pairs&shape.near_lower;
            edges|=pairs&following(pairs);
        }
        int needed=size(forced);
        edges&=~(forced|following(forced));
        if(edges==rank_mask)needed+=(c.moved+1)/2;
        else if(edges){
            int cut=first(rank_mask&~edges);
            Mask path=((edges>>cut)|(edges<<(c.moved-cut)))&rank_mask;
            while(path){
                ++needed;
                path&=~(Mask(3)<<first(path));
            }
        }
        return needed<=c.n-d;
    }

    void start_shape(const ZeroLayout& temp){
        shape={all^temp.fixed,temp.incident_two,temp.near_lower};
        zeros=temp.sources;zero_targets=temp.targets;zero_wrap=temp.winding;
        if(!audit && (shape.incident_two&(zeros|zero_targets)))return;
        if(!audit && c.budget>=2 && (triple(zeros,all)||triple(zero_targets,all)))return;
        int rank=0,ns=0,nt=0;Slots xs,ys;
        for(Mask v=shape.marks;v;v&=v-1)position[rank++]=first(v);
        for(int i=0;i<d;i++){
            source_order[i]=ns;target_order[i]=nt;
            if(zeros&bit(i))xs[ns++]=i;
            if(zero_targets&bit(i))ys[nt++]=i;
        }
        auto open_interval=[this](int i,int j){
            if(i<j)return bit(j)-bit(i+1);
            return (all^(bit(i+1)-1))|(bit(j)-1);
        };
        for(int j=0;j<ns;j++){
            int source=xs[j],r=j+zero_wrap,dest=ys[r%ns];
            low_target[source]=dest+d*(r/ns);
            required_left[source]=open_interval(xs[(j+ns-3)%ns],source)&~zeros;
            required_right[source]=open_interval(dest,ys[(r+3)%ns])&~zero_targets;
        }
        ++totals.shapes;
        place_level(levels-1,all,all,winding,0);
    }

    struct Arrow {int site,dest,value;};

    void choose(const std::array<Arrow,max_sites>& arrows,int choices,int start,int needed,
                int level,Mask a,Mask b,int turns,int node){
        if(!needed){
            if(turns>=0)place_level(level-1,a,b,turns,node);
            return;
        }
        for(int j=start;j+needed<=choices;++j){
            const auto& arrow=arrows[j];
            image[arrow.site]=arrow.value;
            assigned_height[arrow.site]=3*height[level];
            choose(arrows,choices,j+1,needed-1,level,a^bit(arrow.site),b^bit(arrow.dest),
                   turns-(arrow.value>=d),node);
        }
    }

    void finish(int turns,const Slots& sites,const Slots& values,int count){
        if(turns<0||turns>=count)return;
        for(int j=0;j<count;++j){
            int site=sites[j],r=j+turns,v=values[r%count]+d*(r/count);
            if(!(zeros&bit(site))||low_target[site]!=v)return;
            image[site]=v;assigned_height[site]=0;
        }
        // Independently recompute all outgoing counts and the winding of this leaf.
        int total_winding=0,total_length=0,support=0;Mask seen=0;
        for(int i=0;i<d;++i){
            int inv=0;
            for(int j=i+1;j<image[i];++j)inv+=image[j%d]+d*(j/d)<image[i];
            if(inv!=assigned_height[i])throw std::logic_error("Wrong reconstructed height");
            seen|=bit(image[i]%d);total_winding+=image[i]>=d;total_length+=inv;
            support+=image[i]%d!=i;
        }
        if(seen!=all || support!=c.moved || total_winding!=winding ||
           c.maximum*winding-total_length!=c.defect)
            throw std::logic_error("Invalid reconstructed bounded permutation");
        if(!audit && totals.unresolved<3){
            std::cerr<<"Unresolved bounded image at size "<<c.n<<", defect "<<c.defect<<":";
            for(int i=0;i<d;++i)std::cerr<<" "<<image[i];
            std::cerr<<"\n";
        }
        ++totals.unresolved;
    }

    void place_level(int level,Mask a,Mask b,int turns,int node){
        ++totals.nodes;
        source[level+1]=a;target[level+1]=b;
        if(!audit){
            if(covered(level,source)||covered(level,target))return;
            if(level==c.budget&&!enough_upper_sites(a,b))return;
        }
        int w=size(a);
        for(Mask v=zeros;v;v&=v-1){
            int x=first(v),y=low_target[x];
            int capacity=turns+size(a&(bit(x)-1))-size(b&(bit(y%d)-1))-w*(y/d);
            if(std::max(size(a&required_left[x]),size(b&required_right[x]))>capacity)return;
        }
        Slots sites{},values{};
        int width=0;
        for(Mask v=a;v;v&=v-1)sites[width++]=first(v);
        int used=0;
        for(Mask v=b;v;v&=v-1)values[used++]=first(v);
        if(!level){finish(turns,sites,values,width);return;}
        for(auto [count,child]:histograms.next[node]){
            select_level(level,a,b,turns,width,sites,values,count,child);
        }
    }

    void select_level(int level,Mask a,Mask b,int turns,int width,const Slots& sites,
                      const Slots& values,int count,int child){
        int h=height[level],shift=turns+3*h;
        if(shift<0||shift>=2*width)return;
        Mask forced_a=0,forced_b=0;
        if(!audit && level-1<=c.budget){
            forced_a=a&shape.incident_two;forced_b=b&shape.incident_two;
        }
        if(level==1){forced_a|=a&~zeros;forced_b|=b&~zero_targets;}
        std::array<Arrow,max_sites> options;
        int choices=0,needed=count;
        Mask next_a=a,next_b=b;
        int next_turns=turns;
        for(int i=0;i<width;++i){
            int site=sites[i],rank=i+shift,dest=values[rank%width],value=dest+d*(rank/width);
            if((zeros&bit(site))||(zero_targets&bit(dest))||value<=site||value>=site+d)continue;
            int low_inversions=target_order[dest]+c.zeros*(rank/width)-zero_wrap-source_order[site];
            int smaller=size(a&~zeros)-count;
            if(low_inversions>3*h||low_inversions<std::max(3,3*h-smaller))continue;
            if((forced_a&bit(site))||(forced_b&bit(dest))){
                --needed;next_a^=bit(site);next_b^=bit(dest);next_turns-=value>=d;
                image[site]=value;assigned_height[site]=3*h;
            }else options[choices++]={site,dest,value};
        }
        if(needed<0||needed>choices||(next_a&forced_a)||(next_b&forced_b))return;
        choose(options,choices,0,needed,level,next_a,next_b,next_turns,child);
    }


};

using Key=std::vector<int>;
Key key(const Case& c){
    Key result={c.defect,c.moved,c.zeros,c.maximum,c.middle,c.budget,c.least_n,c.n};
    for(int h=1;h<c.maximum/3;++h)result.push_back(c.counts[h]);
    return result;
}

Case decode(const Key& v){
    if(v.size()<8)throw std::invalid_argument("Incomplete case");
    Case c{v[0],v[1],v[2],v[3],v[4],v[5],v[6],v[7]};
    int d=c.zeros+c.middle;
    if(c.maximum<3||c.maximum%3||c.maximum/3>=max_levels||d>=max_sites||c.moved>=d||
       c.moved<2||c.moved<c.middle||c.zeros<3||c.budget<0||c.least_n<d||
       c.n<c.least_n||c.maximum>=d||v.size()!=std::size_t(7+c.maximum/3))
        throw std::invalid_argument("Invalid case dimensions");
    for(int h=1;h<c.maximum/3;++h)c.counts[h]=v[7+h];
    return c;
}

Totals walk(const Case& c,const Histograms& tree,const ZeroLayouts& catalogue,bool audit,int threads){
    int limit=audit?c.moved:tree.incidence_limit;
    std::vector<std::pair<int,std::size_t>> chunks;
    constexpr std::size_t chunk=32;
    for(int i=0;i<=limit;++i){
        for(std::size_t j=0;j<catalogue.by_incidence[i].size();j+=chunk)chunks.emplace_back(i,j);
    }
    std::atomic<std::size_t> counter{0};
    std::vector<Totals> partial(threads);
    std::vector<std::thread> workers;
    std::mutex error_mutex;std::exception_ptr error;
    auto worker=[&](int id){
        try{
            Search search(c,tree,audit);
            for(std::size_t j;(j=counter.fetch_add(1))<chunks.size();){
                auto [i,start]=chunks[j];
                const auto& block=catalogue.by_incidence[i];
                for(auto k=start;k<std::min(block.size(),start+chunk);++k)search.start_shape(block[k]);
            }
            partial[id]=search.totals;
        }catch(...){
            counter.store(chunks.size());
            std::lock_guard<std::mutex> guard(error_mutex);error=std::current_exception();
        }
    };
    for(int i=1;i<threads;++i)workers.emplace_back(worker,i);
    worker(0);
    for(auto& w:workers)w.join();
    if(error)std::rethrow_exception(error);
    Totals sum;for(auto v:partial)sum.add(v);return sum;
}

// Enumerate actual integer targets first. This audit uses no recursive height
// reconstruction and does not apply any diameter or occupied-upper tests.
void audit(int last_period){
    std::map<Key,std::uint64_t> expected;
    std::uint64_t total=0,permutations=0;
    for(int d=4;d<=last_period;++d){
        Slots p{},f{};std::iota(p.begin(),p.begin()+d,0);
        do{
            ++permutations;
            int turns=0;std::vector<int> marks;
            for(int i=0;i<d;++i){
                f[i]=p[i]+d*(p[i]<i);turns+=p[i]<i;
                if(p[i]!=i)marks.push_back(i);
            }
            int s=int(marks.size()),M=d-turns;
            if(!s||s==d||M%3)continue;
            for(int i=0;i<d;i++)if(p[i]==i&&p[(i+1)%d]==(i+1)%d&&p[(i+2)%d]==(i+2)%d){s=0;break;}
            if(!s)continue;
            Counts counts{};int length=0;bool valid=true;std::vector<int> zero;
            for(int i=0;i<d&&valid;++i){
                int out=0;
                for(int j=i+1;j<f[i];++j)out+=f[j%d]+d*(j/d)<f[i];
                if(out%3||out>=M)valid=false;
                else{++counts[out/3];length+=out;if(!out)zero.push_back(i);}
            }
            if(!valid||!length||zero[0])continue;
            int z=zero.size();std::vector<int> gaps(z);
            for(int j=0;j<z;j++)gaps[j]=(zero[(j+1)%z]-zero[j]+d-1)%d;
            bool canonical=true;
            for(int k=1;k<z&&canonical;k++)for(int j=0;j<z;j++)if(gaps[(j+k)%z]!=gaps[j]){
                canonical=gaps[(j+k)%z]<gaps[j];break;
            }
            if(!canonical)continue;
            Case c{M*turns-length,s,counts[0],M,d-counts[0],0,d,d,counts};
            ++expected[key(c)];++total;
        }while(std::next_permutation(p.begin(),p.begin()+d));
    }
    for(const auto& pair:expected){
        auto c=decode(pair.first);
        Histograms tree;tree.insert(c);
        ZeroLayouts layouts(c.zeros,c.maximum,c.middle,c.moved);
        if(walk(c,tree,layouts,true,1).unresolved!=pair.second)
            throw std::logic_error("Ordinary permutation enumeration disagrees with height deletion");
    }
    std::cout<<"Direct audit: "<<permutations<<" permutations, "<<expected.size()
             <<" nonempty parameter groups and "<<total<<" compressed compatible maps.\n";
}
}

int main(int argc,char** argv){
    try{
        if(argc==2&&std::string(argv[1])=="--audit"){audit(11);return 0;}
        if(argc==2&&std::string(argv[1])=="--audit-12"){audit(12);return 0;}
        int threads=argc==2?std::stoi(argv[1]):1;
        if(argc>2||threads<1||threads>32)return 2;
        std::string line;
        std::map<Key,std::vector<Case>> groups;
        while(std::getline(std::cin,line)){
            std::istringstream in(line);Key v;int value;
            while(in>>value)v.push_back(value);
            if(v.empty())continue;
            Case c=decode(v);int occupied=0;
            for(int i=1;i<c.maximum/3;++i)if(c.counts[i])occupied|=1<<i;
            groups[{c.defect,c.moved,c.zeros,c.maximum,c.middle,c.budget,c.n,occupied}].push_back(c);
        }
        if(groups.empty())return 2;
        std::map<int,Totals> totals;std::unique_ptr<ZeroLayouts> layouts;
        Key previous;int done=0;
        for(const auto& entry:groups){
            const Case& c=entry.second.front();Key geometry={c.moved,c.zeros,c.maximum,c.middle};
            if(geometry!=previous){
                layouts.reset();layouts=std::make_unique<ZeroLayouts>(c.zeros,c.maximum,c.middle,c.moved);
                previous=geometry;
            }
            Histograms tree;
            for(const auto& row:entry.second)tree.insert(row);
            Totals result=walk(c,tree,*layouts,false,threads);
            totals[c.defect].add(result);done+=int(entry.second.size());
            std::cout<<"Completed "<<done<<" histograms, defect "<<c.defect<<", "
                     <<result.nodes<<" nodes, "<<result.unresolved<<" unresolved"<<std::endl;
        }
        bool resolved=true;
        for(const auto& pair:totals){
            const Totals& t=pair.second;
            std::cout<<"Defect "<<pair.first<<", shapes "<<t.shapes<<", nodes "<<t.nodes
                     <<", unresolved "<<t.unresolved<<std::endl;
            resolved&=t.unresolved==0;
        }
        return resolved?0:1;
    }catch(const std::exception& e){std::cerr<<e.what()<<std::endl;return 2;}
}
