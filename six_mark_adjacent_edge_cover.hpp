// Included after the signed chart menu and join routines in opposite_marked_gap_transfer.cpp.
struct CensusGap {
    int first, second, third;
    std::string word;
};
using ProfileGroups = std::map<Row,std::vector<int>>;

void adjacent_edge_cover(Menus& menus, const char* residual_path) {
    std::vector<std::string> gap;
    for(int r=0;r<6;++r) for(const char* x:{"","B","BB","C","CC"})
        gap.push_back("M"+std::string(r,'A')+x);
    const int k=static_cast<int>(gap.size());
    std::array<std::vector<CensusGap>,18> right;
    std::array<ProfileGroups,18> groups;
    for(int u=0;u<k;++u) for(int v=0;v<k;++v) for(int w=0;w<k;++w) {
        auto word=gap[u]+gap[v]+gap[w];
        int h=3*(swaps(word)%6)+residue(word);
        groups[h][menus(word)].push_back(static_cast<int>(right[h].size()));
        right[h].push_back({u,v,w,word});
    }

    std::map<std::string,int> ids;
    std::vector<std::string> names;
    auto id=[&](std::string s) {
        if(s=="_") s.clear();
        auto pair=ids.emplace(s,static_cast<int>(names.size()));
        if(pair.second) names.push_back("M"+s);
        return pair.first->second;
    };
    std::ifstream graph(residual_path);
    std::vector<std::pair<int,int>> edges;
    std::string a,b;
    int price_at_one;
    while(graph>>a>>b>>price_at_one) {
        int x=id(a), y=id(b);
        edges.emplace_back(x,y);
    }
    require(graph.eof() && edges.size()==27971 && names.size()==3382,"unexpected residual graph");
    std::vector<std::vector<int>> pred(names.size()), succ(names.size());
    for(int e=0;e<static_cast<int>(edges.size());++e) {
        pred[edges[e].second].push_back(e);
        succ[edges[e].first].push_back(e);
    }

    // A shifted three-gap half is either one marked edge with one complement gap,
    // or one path vertex with two complement gaps. Its price row is shared by every use.
    std::vector<Row> edge_left(edges.size()*k), edge_right(edges.size()*k);
    for(std::size_t e=0;e<edges.size();++e) {
        auto pair=names[edges[e].first]+names[edges[e].second];
        for(int j=0;j<k;++j) {
            edge_left[e*k+j]=menus(pair+gap[j]);
            edge_right[e*k+j]=menus(gap[j]+pair);
        }
    }
    std::vector<Row> vertex_left(names.size()*k*k), vertex_right(names.size()*k*k);
    for(std::size_t i=0;i<names.size();++i) {
        for(int u=0;u<k;++u) for(int v=0;v<k;++v) {
            auto index=(i*k+u)*k+v;
            vertex_left[index]=menus(names[i]+gap[u]+gap[v]);
            vertex_right[index]=menus(gap[u]+gap[v]+names[i]);
        }
    }
    std::cout<<"Computed shifted price rows for "<<edges.size()<<" edges and "<<names.size()
             <<" endpoints."<<std::endl;

    std::array<ProfileGroups,36> failed_right;
    std::array<std::uint64_t,5> totals{};
    std::uint64_t paths=0,miss=0;
    for(std::size_t mid=0;mid<names.size();++mid) {
        for(int e:pred[mid]) for(int f:succ[mid]) {
            auto x=edges[e].first, z=edges[f].second;
            auto left=names[x]+names[mid]+names[z];
            Row prices=menus(left);
            int fiber=3*(swaps(left)%6)+residue(left);
            ++paths;
            for(int odd=0;odd<2;++odd) {
                int cap=3*odd;
                int h=3*((6+cap-fiber/3)%6)+(3-fiber%3)%3;
                auto found=failed_right[2*fiber+odd].try_emplace(prices);
                auto& failed=found.first->second;
                if(found.second) {
                    for(const auto& group:groups[h]) {
                        if(!join(prices,group.first,cap))
                            failed.insert(failed.end(),group.second.begin(),group.second.end());
                    }
                }
                totals[0]+=right[h].size();
                totals[1]+=right[h].size()-failed.size();
                for(int j:failed) {
                    const auto& c=right[h][j];
                    if(join(edge_left[f*k+c.first],vertex_right[(x*k+c.second)*k+c.third],cap)) ++totals[2];
                    else if(join(vertex_left[(z*k+c.first)*k+c.second],edge_right[e*k+c.third],cap)) ++totals[3];
                    else if(menus.circular(left+c.word,cap)) ++totals[4];
                    else {
                        if(miss<12) std::cerr<<"uncovered "<<left+c.word<<" allowance "<<cap<<'\n';
                        ++miss;
                    }
                }
            }
        }
    }
    std::cout<<"Adjacent paths "<<paths<<"; compatible "<<totals[0]<<"; three closed cuts "
             <<totals[1]<<' '<<totals[2]<<' '<<totals[3]<<"; circular "<<totals[4]
             <<"; uncovered "<<miss<<std::endl;
    const std::array<std::uint64_t,5> expected{
        9054285192ULL, 8956544525ULL, 93027025, 4193168, 520474
    };
    require(paths==3018307 && totals==expected && miss==0,"adjacent-edge census incomplete");
}
