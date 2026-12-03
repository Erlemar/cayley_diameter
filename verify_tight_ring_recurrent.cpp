// Identify the directed components of a supplied overlap graph, including transient edges.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Id = std::uint32_t;
using Key = std::uint64_t;
constexpr Id absent = std::numeric_limits<Id>::max();
using Edges = std::array<Id,6>;

Key encode(const std::string& s) {
    Key key=0;
    for(char c:s) {
        if(c<'0'||c>'5')throw std::invalid_argument("Unknown digit");
        key=(key<<3)+unsigned(c-'0');
    }
    return key;
}

struct Components {
    std::vector<Id> label;
    Id total=0;
};

Components decompose(const std::vector<Edges>& edges) {
    struct Frame { Id u; int next; };
    std::vector<Frame> dfs;
    std::vector<Id> stack, index(edges.size(),absent), low(edges.size());
    Components result{std::vector<Id>(edges.size(),absent),0};
    Id clock=0;
    auto enter=[&](Id u){
        index[u]=low[u]=clock++;
        stack.push_back(u);
        dfs.push_back({u,0});
    };
    for(Id root=0;root<edges.size();++root) {
        if(index[root]!=absent)continue;
        enter(root);
        while(!dfs.empty()) {
            auto& frame=dfs.back();
            Id u=frame.u;
            if(frame.next<6) {
                Id v=edges[u][frame.next++];
                if(v==absent)continue;
                if(index[v]==absent)enter(v);
                else if(result.label[v]==absent)low[u]=std::min(low[u],index[v]);
                continue;
            }
            if(low[u]==index[u]){
                Id v;
                do {
                    v=stack.back(); stack.pop_back(); result.label[v]=result.total;
                } while(v!=u);
                ++result.total;
            }
            dfs.pop_back();
            if(!dfs.empty()){
                Id parent=dfs.back().u;
                low[parent]=std::min(low[parent],low[u]);
            }
        }
    }
    return result;
}

int main(int argc,char** argv) {
    // An optional potential, numerator, denominator and pure-edge rebate filter to zero slack.
    if(argc!=6 && argc!=10 && argc!=11)return 2;
    int width=std::stoi(argv[1]);
    std::string period=argv[2];
    auto wanted_edges=std::stoull(argv[4]), wanted_vertices=std::stoull(argv[5]);
    if(width<2 || width>20 || period.empty() || wanted_vertices>=absent)return 2;
    std::vector<Edges> edges;
    edges.reserve(wanted_vertices);
    std::vector<Key> keys;
    if(argc==11)keys.reserve(wanted_vertices);
    std::vector<Id> phases;
    std::uint64_t count=0;
    {
        std::unordered_map<Key,Id> ids;
        ids.reserve(wanted_vertices);
        const Key mask=(Key{1}<<(3*(width-1)))-1;
        auto vertex=[&](Key k){
            auto [at,created]=ids.emplace(k,Id(edges.size()));
            if(created) {
                if(edges.size()>=wanted_vertices)throw std::runtime_error("Excess vertices");
                edges.emplace_back();edges.back().fill(absent);
                if(argc==11)keys.push_back(k);
            }
            return at->second;
        };
        std::ifstream in(argv[3]);
        std::string word;
        while(in>>word) {
            if(int(word.size())!=width)throw std::runtime_error("Incorrect window width");
            Key k=encode(word);
            Id u=vertex(k>>3),v=vertex(k&mask);
            if(edges[u][k&7]!=absent)throw std::runtime_error("Duplicate window");
            edges[u][k&7]=v;
            ++count;
        }
        if(!in.eof() || edges.size()!=wanted_vertices || count!=wanted_edges)
            throw std::runtime_error("Graph census mismatch");
        std::string ring=period;
        while(ring.size()<period.size()+width)ring+=period;
        for(unsigned i=0;i<period.size();++i)phases.push_back(ids.at(encode(ring.substr(i,width-1))));
        for(unsigned i=0;i<phases.size();++i)
            if(edges[phases[i]][ring[i+width-1]-'0']!=phases[(i+1)%phases.size()])
                throw std::runtime_error("Missing period edge");
        if(argc>=10) {
            const int numerator=std::stoi(argv[7]),denominator=std::stoi(argv[8]),rebate=std::stoi(argv[9]);
            if(denominator<=0 || rebate<0)throw std::invalid_argument("Invalid costs");
            std::vector<int> potential(edges.size()),pure(edges.size(),-1);
            std::vector<bool> recorded(edges.size());
            std::ifstream source(argv[6]);
            int value;
            while(source>>word) {
                if(int(word.size())!=width-1 || !(source>>value))throw std::runtime_error("Invalid potential row");
                Id u=ids.at(encode(word));
                if(recorded[u])throw std::runtime_error("Repeated potential vertex");
                recorded[u]=true;potential[u]=value;
            }
            if(!source.eof())throw std::runtime_error("Cannot read potential");
            for(unsigned i=0;i<phases.size();++i)pure[phases[i]]=ring[i+width-1]-'0';
            std::uint64_t tight=0;
            for(Id u=0;u<edges.size();++u)for(int digit=0;digit<6;++digit){
                Id v=edges[u][digit];if(v==absent)continue;
                std::int64_t weight=std::int64_t(denominator)*(digit%3)-numerator-(digit==pure[u]?rebate:0);
                auto slack=std::int64_t(potential[v])-potential[u]-weight;
                if(slack<0)throw std::runtime_error("Negative edge slack");
                if(slack==0)++tight;else edges[u][digit]=absent;
            }
            std::cout<<"Verified "<<count<<" inequalities, tight edges "<<tight<<'\n';
            count=tight;
        }
    }
    auto comps=decompose(edges);
    std::vector<Id> sizes(comps.total),inside(comps.total);
    Id critical=comps.label[phases.front()];
    for(Id u:phases)if(comps.label[u]!=critical)throw std::runtime_error("Split critical cycle");
    std::uint64_t recurring=0,to_period=0,from_period=0;
    for(Id u=0;u<edges.size();++u) {
        Id a=comps.label[u];++sizes[a];
        for(Id v:edges[u])if(v!=absent) {
            Id b=comps.label[v];
            if(a==b){++inside[a];++recurring;}
            else {to_period+=b==critical;from_period+=a==critical;}
        }
    }
    std::uint64_t recurrent_vertices=0;
    Id cyclic=0,largest=Id(std::max_element(sizes.begin(),sizes.end())-sizes.begin());
    for(Id a=0;a<comps.total;++a)if(inside[a]){++cyclic;recurrent_vertices+=sizes[a];}
    std::cout<<"Edges "<<count<<" vertices "<<edges.size()<<" components "<<comps.total
             <<" cyclic "<<cyclic<<" recurrent vertices "<<recurrent_vertices
             <<" recurrent edges "<<recurring<<" transient edges "<<count-recurring<<'\n';
    std::cout<<"Largest component vertices "<<sizes[largest]<<" edges "<<inside[largest]<<'\n';
    std::cout<<"Marked component vertices "<<sizes[critical]<<" edges "<<inside[critical]
             <<" incoming "<<to_period<<" outgoing "<<from_period<<'\n';
    if(cyclic<=20)for(Id a=0;a<comps.total;++a)if(inside[a])
        std::cout<<"Cyclic component vertices "<<sizes[a]<<" edges "<<inside[a]<<'\n';
    if(argc==11){
        std::vector<Key> recurrent;
        for(Id u=0;u<edges.size();++u)for(int d=0;d<6;++d){
            Id v=edges[u][d];
            if(v!=absent && comps.label[u]==comps.label[v])recurrent.push_back((keys[u]<<3)+unsigned(d));
        }
        std::sort(recurrent.begin(),recurrent.end());
        std::ofstream out(argv[10]);
        for(Key k:recurrent){
            std::string w(width,'0');
            for(int j=width-1;j>=0;--j){w[j]+=k&7;k>>=3;}
            out<<w<<'\n';
        }
        out.close();
        if(!out)throw std::runtime_error("Cannot write recurrent windows");
    }
}
