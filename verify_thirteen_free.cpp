// Exact near-diameter layers on the 13-site line, and wrapped words for a fixed complement.
// Pass the certified twelve-site BFS at offset zero and the word bank.
#define WRAPPED4_EIGHT_INTERVAL_LIBRARY
#include "verify_twentyone_eight_intervals.cpp"

namespace thirteen_free {
using Line=std::array<Byte,13>;
std::array<Line,4> symmetries(const Line& x) {
    std::array<Line,4> out;
    for (int i=0; i<13; ++i) {
        out[0][i]=x[i]; out[1][12-i]=12-x[i];
        out[2][x[i]]=i; out[3][12-x[i]]=12-i;
    }
    return out;
}
Line canonical(const Line& x) {
    auto v=symmetries(x);
    return *std::min_element(v.begin(),v.end());
}
int inversions(const Line& x) {
    int count=0;
    for (int i=0; i<13; ++i) for (int j=i+1; j<13; ++j) count+=x[i]>x[j];
    return count;
}
struct LineTable {
    Census graph{12};
    Bits distance;
    eight_interval::Paths paths=eight_interval::pivot_paths();
    explicit LineTable(const std::string& path) : distance(graph.total) {
        std::ifstream f(path,std::ios::binary);
        require(bool(f.read(reinterpret_cast<char*>(distance.data()),distance.size())) &&
                f.peek()==std::char_traits<char>::eof(),"Incomplete twelve-site line table");
        require(*std::max_element(distance.begin(),distance.end())==23,"Incorrect twelve-site diameter");
    }
    int one_endpoint(const Line& x) const {
        int i=std::find(x.begin(),x.end(),0)-x.begin();
        const auto& trip=paths[i][0];
        Order remaining(12);
        for (int j=0; j<12; ++j) remaining[j]=x[trip.remaining[j]]-1;
        return trip.length+distance[graph.encode(remaining)];
    }
    bool endpoints(const Line& x,int budget) const {
        for (const Line& y : symmetries(x)) if (one_endpoint(y)<=budget) return true;
        return false;
    }
    bool after_one(const Line& x,int budget) const {
        auto shapes=symmetries(x);
        for (const Line& v : {x,shapes[2]}) for (int j=0; j<=9; ++j) for (int d : {1,3}) {
            Line y=v;
            std::rotate(y.begin()+j,y.begin()+j+d,y.begin()+j+4);
            if (endpoints(y,budget-1)) return true;
        }
        return false;
    }
    std::set<Line> exceptions(int cap) const {
        std::array<std::vector<int>,24> eligible;
        for (int d=0; d<=23; ++d) for (int i=0; i<13; ++i) {
            int cost=d+paths[i][0].length;
            if (cost>cap && (cost-cap)%2==0) eligible[d].push_back(i);
        }
        std::set<Line> result;
        std::array<int,3> counts{};
        for (State v=0; v<graph.total; ++v) {
            const auto& sites=eligible[distance[v]];
            if (sites.empty()) continue;
            auto order=graph.decode(v);
            for (int i : sites) {
                ++counts[0];
                Line x;
                x[i]=0;
                for (int j=0; j<12; ++j) x[paths[i][0].remaining[j]]=order[j]+1;
                if (endpoints(x,cap)) continue;
                ++counts[1];
                if (after_one(x,cap)) continue;
                ++counts[2];
                require(inversions(x)>3*cap,"Unexplained failure on the line");
                result.insert(canonical(x));
            }
        }
        const std::array<std::array<int,3>,3> expected{{{210560,32036,30005},{21084,1451,1352},{1022,12,12}}};
        require(counts==expected.at(cap-23),"Incorrect thirteen-site extreme layers");
        std::cout<<"Line budget "<<cap<<", first pivot "<<counts[0]<<", four endpoints "<<counts[1]
                 <<", actual exceptions "<<counts[2]<<", symmetry classes "<<result.size()<<'\n';
        return result;
    }
};
using WordBank=std::map<std::pair<int,int>,std::set<Line>>;
WordBank read_words(const char* path) {
    std::ifstream file;
    const bool from_stdin=std::string(path)=="-";
    if (!from_stdin) file.open(path);
    std::istream& f=from_stdin ? std::cin : static_cast<std::istream&>(file);
    require(bool(f),"Cannot open fixed-complement word bank");
    WordBank bank;
    std::string line;
    while (std::getline(f,line)) {
        if (line.empty() || line.front()=='#') continue;
        std::istringstream row(line);
        int circle,cap;
        require(bool(row>>circle>>cap) && circle>=13 && circle<=22 && cap>=23 && cap<=25,"Invalid word header");
        Line x;
        std::vector<int> y(circle);
        std::iota(y.begin(),y.end(),0);
        int seen=0;
        for (int i=0; i<13; ++i) {
            int v;
            require(bool(row>>v) && v>=0 && v<13 && !(seen&(1<<v)),"Invalid free order");
            x[i]=v; y[i]=v; seen|=1<<v;
        }
        int length;
        require(bool(row>>length) && length>=0 && length<=cap,"Invalid word length");
        for (int j=0; j<length; ++j) {
            int g;
            require(bool(row>>g) && g && g>=-circle && g<=circle,"Invalid physical generator");
            int start=std::abs(g)-1,shift=g>0 ? 1 : 3;
            std::array<int,4> before;
            for (int k=0; k<4; ++k) before[k]=y[(start+k)%circle];
            for (int k=0; k<4; ++k) y[(start+k)%circle]=before[(k+shift)%4];
        }
        std::string extra;
        require(!(row>>extra) && std::is_sorted(y.begin(),y.end()),"Physical word missed its endpoint");
        require(bank[{circle,cap}].insert(canonical(x)).second,"Duplicate exceptional word");
    }
    return bank;
}
void run(const char* table,const char* words) {
    LineTable local(table);
    auto bank=read_words(words);
    std::map<int,std::set<Line>> residual;
    for (int cap : {25,24,23}) residual[cap]=local.exceptions(cap);
    const std::set<std::pair<int,int>> wanted{{19,23},{19,24},{20,25},{21,25}};
    for (auto key : wanted) require(bank.count(key),"Missing physical family");
    for (const auto& item : bank) {
        auto [circle,cap]=item.first;
        require(item.second==residual.at(cap),"The physical words do not cover the line exceptions");
        std::cout<<"All completions with thirteen consecutive free labels on "<<circle
                 <<" sites of parity "<<(cap%2)<<" sort within "<<cap<<".\n";
    }
}
}
int main(int argc,char** argv) {
    require(argc==3,"Pass the twelve-site zero-offset BFS and the fixed-complement words");
    thirteen_free::run(argv[1],argv[2]);
}
