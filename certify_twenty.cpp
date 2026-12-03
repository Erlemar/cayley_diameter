#include "twenty_ordered.hpp"
#include "packet_tail_tree.hpp"
#include <fcntl.h>
#include <memory>
#include <random>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
using namespace twenty;
template<class T>struct Mapping {
    const T* data=nullptr;size_t size=0;
    void open(const std::string& path,size_t length){
        int fd=::open(path.c_str(),O_RDONLY);if(fd<0)throw std::runtime_error("Opening "+path+" failed");
        struct stat st{};if(fstat(fd,&st)||std::uint64_t(st.st_size)!=length*sizeof(T))throw std::runtime_error("File size "+path);
        auto a=mmap(nullptr,length*sizeof(T),PROT_READ,MAP_PRIVATE,fd,0);close(fd);
        if(a==MAP_FAILED)throw std::runtime_error("Mapping "+path+" failed");
        data=static_cast<const T*>(a);size=length;
    }
    const T& operator[](size_t i)const{return data[i];}
    ~Mapping(){if(data)munmap(const_cast<T*>(data),size*sizeof(T));}
};
#include "twenty_transport.hpp"
#include "twenty_solver.hpp"
#include "twenty_exact_route.hpp"
#include "twenty_conditional.hpp"
#include "twenty_language.hpp"
#include "twenty_neighbor.hpp"
#include "twenty_cover.hpp"
#include "twenty_classes.hpp"
#include "twenty_joined.hpp"
#include "twenty_consistency.hpp"
#include "twenty_constraints.hpp"
#include "twenty_nine.hpp"
int main(int argc,char**argv){
    try{
        if(argc<4)return 2;std::string action=argv[1],dir=argv[2];int b=std::stoi(argv[3]);
        if(action=="raw"){raw_file(dir);return 0;}
        if(action=="nine-audit"){NeighborWindows().audit(b);NineStage::audit_rectangle(b);
            std::cout<<"Verified one-turn projections and rectangular signatures on "<<b<<" permutations"<<std::endl;return 0;}
        if(action=="nine"){
            if(argc!=9 && argc!=10)return 2;
            int transpose=0;
            if(argc==10){
                std::string mode=argv[9];
                if(mode=="square")transpose=9;
                else if(mode=="transpose")transpose=8;
                else return 2;
            }
            int passes=std::stoi(argv[7]),threads=std::stoi(argv[8]);
            if(passes<0||threads<1||threads>32)return 2;
            Prefixes pr;Language current(pr),lower(pr);
            current.from_file(file(dir,b,argv[4]));lower.from_file(file(dir,b-1,argv[5]));
            FastBits lookup(lower,threads);std::vector<unsigned>().swap(lower.bad);
            NineStage(current,lookup).run(passes,threads,transpose);save(file(dir,b,argv[6]),current.bad);
            std::cout<<"Remaining "<<current.count()<<std::endl;return 0;
        }
        if(action=="conditional"){
            if(b<0||b>6)return 2;ConditionalTable().make(dir,b);return 0;
        }
        if(action=="conditional-audit"){
            Geometry g;g.transitions();ExactEight ex(g);Solver solver(dir,g,ex,false);
            ConditionalRoutes tables(dir);audit_conditional(solver,tables,b);return 0;
        }
        if(action=="neighbors"||action=="extensions"){
            if(argc!=8)return 2;int threads=std::stoi(argv[7]);if(threads<1||threads>32)return 2;
            Prefixes pr;Language current(pr),lower(pr);
            current.from_file(file(dir,b,argv[4]));lower.from_file(file(dir,b-1,argv[5]));
            auto before=current.count();
            if(action=="neighbors"){
                Geometry geom;geom.transitions();ExactEight ex(geom);neighbor_step(current,lower,ex,threads);
            }else neighbor_extensions(current,lower,threads);
            auto count=current.count();save(file(dir,b,argv[6]),current.bad);
            std::cout<<"Excluded by one move "<<before-count<<" remaining "<<count<<std::endl;return 0;
        }
        if(action=="merge"){
            if(argc!=8)return 2;
            int other=std::stoi(argv[5]);if(other>b||(b-other)%2)return 2;
            Prefixes pr;Language lang(pr);lang.from_file(file(dir,b,argv[4]));
            Mapping<unsigned> add;add.open(file(dir,other,argv[6]),nodes);
            for(int i=0;i<nodes;++i)lang.bad[i]&=add[i];
            save(file(dir,b,argv[7]),lang.bad);
            std::cout<<"Remaining "<<lang.count()<<std::endl;return 0;
        }
        if(action=="ordered-audit"){
            if(b<0||b>6)return 2;int threads=argc>4?std::stoi(argv[4]):6;
            if(threads<1||threads>32)return 2;
            Geometry g;g.transitions();ExactEight ex(g);Census child(m);Mapping<Byte> line,ds;
            line.open(dir+"/w4_packet_radius_0.bin",child.total);ds.open(file(dir,b,"ordered"),full_layouts);
            Transfers t(child,line.data);t.extend(b);t.extend(-b);
            std::map<int,std::vector<Byte>> root;
            for(auto v:ex.roots(t,b)){
                auto& row=root[int(v.id/full_orders)];if(row.empty())row.assign(full_orders,255);
                row[v.id%full_orders]=std::min<int>(row[v.id%full_orders],v.cost);
            }
            std::atomic<std::uint64_t> failures{0};
            worker_chunks(g.masks.size(),threads,8,[&](int,std::size_t lo,std::size_t hi){
                for(auto h=lo;h<hi;++h){
                    const auto start=ds.data+h*full_orders;auto seed=root.find(int(h));
                    std::vector<std::pair<const Byte*,const std::uint16_t*>> edges;
                    for(const auto& e:g.edges[h])
                        edges.emplace_back(ds.data+std::size_t(e.other)*full_orders,ex.maps[e.product].to.data());
                    for(int r=0;r<full_orders;++r){
                        int v=start[r];if(v>=64){++failures;continue;}
                        if(seed!=root.end()&&seed->second[r]==v)continue;
                        bool ok=false;for(auto [near,action]:edges)if(near[action[r]]+1==v){ok=true;break;}
                        if(!ok)++failures;
                    }
                }
            });
            std::cout<<"Ordered paths at offset "<<b<<" checked "<<full_layouts<<" invalid "<<failures<<std::endl;
            return failures!=0;
        }
        if(action=="joined"){
            if(argc!=11)return 2;
            int upper=std::stoi(argv[4]),limit=std::stoi(argv[5]),samples=std::stoi(argv[6]);
            int keys=std::stoi(argv[7]),threads=std::stoi(argv[8]);
            if(upper<1||limit<1||samples<1||keys<1||threads<1||threads>32)return 2;
            Prefixes pr;Language lang(pr);lang.from_file(file(dir,b,argv[9]));
            Geometry g;g.transitions();ExactEight ex(g);Solver solver(dir,g,ex,true);
            joined_classes(solver,lang,b,upper,limit,samples,keys,threads);
            save(file(dir,b,argv[10]),lang.bad);
            std::cout<<"Remaining "<<lang.count()<<std::endl;return 0;
        }
        if(action=="classes" || action=="refine"){
            if(argc<8)return 2;
            int upper=std::stoi(argv[4]),threads=std::stoi(argv[5]);
            if(threads<1||threads>32||upper<0)return 2;
            Prefixes pr;Language lang(pr);lang.from_file(file(dir,b,argv[6]));
            if(action=="classes"){
                Geometry g;g.transitions();ExactEight ex(g);Solver solver(dir,g,ex,true);
                ClassStage stage(solver,lang,b,upper,threads);
                bool ordered=false,dual=false;
                for(int i=8;i<argc;++i){
                    if(std::string(argv[i])=="ordered")ordered=true;
                    else if(std::string(argv[i])=="dual")dual=true;
                    else if(std::string(argv[i])=="inverse-prefixes")stage.fast.enable_inverse_prefixes();
                    else return 2;
                }
                std::unique_ptr<ConditionalRoutes> bounds;
                if(dual)bounds=std::make_unique<ConditionalRoutes>(dir);
                stage.run(upper,threads,ordered,bounds.get());
            }else{
                Signatures signatures;
                for(int i=0;i<upper;++i){
                    auto a=signatures.refine(lang,threads),d=lang.trim(threads);
                    std::cout<<"Absent inverse signatures "<<a<<" dead ends or reflections "<<d<<std::endl;
                    if(!a&&!d)break;
                }
            }
            save(file(dir,b,argv[7]),lang.bad);
            std::cout<<"Remaining "<<lang.count()<<std::endl;return 0;
        }
        if(action=="cover"){
            int threads=argc>4?std::stoi(argv[4]):6,limit=argc>5?std::stoi(argv[5]):-1;
            if(threads<1||threads>32)return 2;
            Prefixes prefixes;Language language(prefixes);language.from_file(file(dir,b,argc>6?argv[6]:"language"));
            Geometry g;g.transitions();ExactEight exact(g);Solver solver(dir,g,exact,true);
            Completion search(language,solver,b);auto stats=search.run(threads,limit);
            std::cout<<"Prefix masks "<<(limit<0?prefixes.masks.size():std::size_t(limit))
                     <<" nodes "<<stats.nodes<<" orbits "<<stats.reps<<" orbit sum "<<stats.perms
                     <<" unresolved "<<stats.unknown<<std::endl;
            for(auto& p:search.missing){for(auto v:p)std::cout<<int(v)<<' ';std::cout<<'\n';}
            return stats.unknown!=0;
        }
        if(action=="csp"){
            if(argc<7)return 2;int threads=std::stoi(argv[4]),holes=std::stoi(argv[5]);
            if(threads<1||threads>32||holes<2||holes>3)return 2;
            Prefixes pr;Language lang(pr);lang.from_file(file(dir,b,argv[6]));
            Geometry g;g.transitions();ExactEight ex(g);Solver solver(dir,g,ex,true);
            ConstraintSearch search(lang,solver,b,holes);
            auto stats=search.run(threads,argc>7?std::stoi(argv[7]):-1);
            std::cout<<"Constraint search nodes "<<stats.nodes<<" orbits "<<stats.reps<<" orbit sum "<<stats.perms
                     <<" unresolved "<<stats.unknown<<std::endl;
            for(auto& p:search.missing){for(int v:p)std::cout<<v<<' ';std::cout<<'\n';}
            return stats.unknown!=0;
        }
        if(action=="language"){
            int threads=argc>4?std::stoi(argv[4]):6,passes=argc>5?std::stoi(argv[5]):3;
            if(threads<1||threads>32||passes<0)return 2;
            Geometry g;Prefixes prefixes;Language p(prefixes);p.initialize(dir,b,g,threads);
            std::cout<<"Initial ordered windows "<<p.count()<<std::endl;
            for(int j=0;j<passes;++j){
                auto removed=p.trim(threads);std::cout<<"Removed "<<removed<<" windows"<<std::endl;
                if(!removed)break;
            }
            save(file(dir,b,"language"),p.bad);std::cout<<"Remaining "<<p.count()<<std::endl;
            return 0;
        }
        if(action=="replay" || action=="word"){
            Geometry g;g.transitions();ExactEight exact(g);Solver solver(dir,g,exact,true);
            if(action=="replay"){
                ExactRoute rapid(solver);
                std::mt19937 gen(607173);Circle p;std::iota(p.begin(),p.end(),0);int largest=0;
                for(int i=0;i<b;++i){
                    std::shuffle(p.begin(),p.end(),gen);int s=gen()%n,d=gen()%7;
                    auto a=solver.word(p,s,d,false),c=solver.word(p,s,d,true);
                    auto t=window(p,s);auto fast=rapid.get(exact.identify(t),d),slow=solver.trace(t,d,true);
                    if(fast.d!=slow.d||fast.g!=slow.g||fast.tape!=slow.tape)
                        throw std::logic_error("Ordered rank transport differs from physical path");
                    largest=std::max({largest,int(a.size()),int(c.size())});
                }
                std::cout<<"Physically replayed "<<2*b<<" projected words, maximum length "<<largest<<std::endl;
            }else{
                int first;
                while(std::cin>>first){
                    Circle p;int used=0;
                    for(int j=0;j<n;++j){
                        int v=first;if(j&&!(std::cin>>v))return 2;
                        if(v<0||v>=n||(used&(1<<v)))return 2;p[j]=v;used|=1<<v;
                    }
                    Order path;if(!solver.public_word(p,b,path)){std::cout<<"unresolved\n";continue;}
                    std::cout<<path.size();for(int mv:path)std::cout<<' '<<mv;std::cout<<'\n';
                }
            }
            return 0;
        }
        if(action=="tape" || action=="audit"){
            if(b<0||b>6)return 2;
            Geometry g;g.transitions();Census child(m);Mapping<Byte> line;
            line.open(dir+"/w4_packet_radius_0.bin",child.total);
            Transfers transfers(child,line.data);transfers.extend(b);transfers.extend(-b);
            Transport(g).run(dir,b,transfers,action=="audit");return 0;
        }
        if(action=="build" || action=="ordered"){
            if(b<0||b>6)return 2;int threads=argc>4?std::stoi(argv[4]):6;
            if(threads<1||threads>32)return 2;
            Geometry g;g.transitions();Census graph(m);Mapping<Byte> line;
            line.open(dir+"/w4_packet_radius_0.bin",graph.total);
            Transfers transfers(graph,line.data);transfers.extend(b);transfers.extend(-b);
            if(action=="ordered"){
                ExactEight exact(g);
                auto answer=search_packet_layers(exact,full_orders,exact.roots(transfers,b),threads,true,false);
                save(file(dir,b,"ordered"),answer.cost);
                return 0;
            }
            auto roots=transfers.roots(g,b);
            auto answer=search_packet_layers(g,orders,roots,threads);
            save(file(dir,b,"cost"),answer.cost);save(file(dir,b,"back"),answer.back);
            return 0;
        }
        return 2;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
