// A permutation matrix and its transpose must induce the same partial
// bijection on any two seven-site intervals, read in opposite directions.
struct IntersectionPart {
    std::array<unsigned,n> forward{},transposed{};
};
struct IntersectionTables {
    std::vector<IntersectionPart> first=std::vector<IntersectionPart>(6859);
    std::vector<IntersectionPart> last=std::vector<IntersectionPart>(130321);
    static constexpr int words=(1<<21)/64;
    IntersectionTables(){fill(first,0,3);fill(last,3,4);}
    static void fill(std::vector<IntersectionPart>& data,int start,int count){
        for(int id=0;id<int(data.size());id++){
            int z=id;auto& entry=data[id];
            for(int i=start+count-1;i>=start;i--){
                int v=mod(i+z%n);z/=n;
                for(int j=0;j<k;j++){
                    int off=mod(v-j);
                    entry.forward[off]|=unsigned(7^j)<<(3*i);
                    entry.transposed[off]|=unsigned(7^i)<<(3*j);
                }
            }
        }
    }
    template<class Fn>static void workers(int threads,Fn fn){
        std::atomic<int> cursor{0};std::vector<std::thread> jobs;
        for(int h=0;h<threads;h++)jobs.emplace_back([&,h]{
            for(;;){int lo=cursor.fetch_add(2048);if(lo>=base6)break;
                for(int v=lo;v<std::min(base6,lo+2048);v++)fn(h,v);
            }
        });
        for(auto& t:jobs)t.join();
    }
    std::uint64_t refine(Patterns& p,int threads)const{
        // Each base-eight digit is 0 for an absent entry and 7 XOR j for
        // an entry in column j. Thus zero means an empty intersection.
        std::vector<std::vector<std::uint64_t>> local(threads,std::vector<std::uint64_t>(n*words));
        workers(threads,[&](int h,int v){
            unsigned bits=p.bad[v];if(!bits)return;
            const auto& x=first[v/6859].forward;int low=(v%6859)*n;
            while(bits){int d=__builtin_ctz(bits);bits&=bits-1;
                const auto& y=last[low+d].forward;
                for(int j=0;j<n;j++){
                    unsigned s=x[j]|y[j];local[h][j*words+(s>>6)]|=std::uint64_t(1)<<(s&63);
                }
            }
        });
        auto& seen=local[0];for(int h=1;h<threads;h++)
            for(std::size_t i=0;i<seen.size();i++)seen[i]|=local[h][i];
        std::vector<std::uint64_t> deleted(threads);
        workers(threads,[&](int h,int v){
            unsigned bits=p.bad[v];if(!bits)return;
            const auto& x=first[v/6859].transposed;int low=(v%6859)*n;
            while(bits){int d=__builtin_ctz(bits);bits&=bits-1;
                const auto& y=last[low+d].transposed;
                for(int j=0;j<n;j++){
                    unsigned sig=x[j]|y[j];
                    if(!(seen[negate(j)*words+(sig>>6)]&(std::uint64_t(1)<<(sig&63)))){
                        p.bad[v]&=~(1u<<d);++deleted[h];break;
                    }
                }
            }
        });
        return std::accumulate(deleted.begin(),deleted.end(),std::uint64_t(0));
    }
    void close(Patterns& p,int threads,int passes=3)const{
        for(int j=0;j<passes;j++){
            auto trimmed=refine(p,threads);if(!trimmed)break;auto sinks=p.core();
            std::cout<<"Incompatible inverse intersections "<<trimmed<<" dead-end edges "<<sinks<<std::endl;
        }
    }
};
