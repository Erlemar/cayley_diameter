// Apply the signed 21-site necessary conditions at all destinations of each supplied necklace.
#include "twentyone_signed_window_screen.hpp"

namespace tight_destinations {
constexpr int size = 21;
using Board = std::array<int,size>;

int radius(const Board& p) {
    // Width-score recurrence (529), also used in verify_twentyone_doubling.cpp.
    int q=0, negative=0;
    unsigned used=0;
    std::array<int,size> fixed{};
    for (int i=0;i<size;++i) {
        int x=p[i], d=x-i;
        q+=std::abs(d)-__builtin_popcount(used>>(x+1));
        used|=1u<<x;
        negative+=d<0;
        ++fixed[(size-d)%size];
    }
    int score=-q, best=score;
    for (int w=1;w<size;++w) {
        score+=2*negative;
        best=std::max(best,score);
        negative-=fixed[w];
    }
    return best;
}

int run(int cap,const char* graphs,const char* input,const char* output,int first_size) {
    if (cap!=37 && cap!=38) return 2;
    const bool odd=cap==37;
    SignedWindowScreen screen(graphs,cap);
    std::ifstream source(input);
    std::ofstream out(output);
    if (!source || !out) throw std::runtime_error("Cannot open ring data");
    std::array<std::array<std::uint64_t,5>,size+1> count{};
    std::string word;
    while (source>>word) {
        if (word.size()>=size) throw std::runtime_error("Wrong word length");
        Board p{}, inverse{};
        unsigned used=0;
        int sign=0;
        for (int& x:p) {
            if (!(source>>x) || x<0 || x>=size || (used&(1u<<x))) throw std::runtime_error("Invalid board");
            sign^=__builtin_popcount(used>>(x+1))%2;
            used|=1u<<x;
        }
        if (sign!=int(odd)) continue;
        auto& tally=count[word.size()];
        std::array<int,size> run{};
        int cuts=0, longest=0, triples=0;
        for (int i=0;i<size;++i) {
            if (p[i]==(p[(i+size-1)%size]+1)%size) continue;
            int h=1;
            while (h<size && p[(i+h)%size]==(p[i]+h)%size) ++h;
            ++cuts;
            longest=std::max(longest,h);
            triples+=h>=3;
            int e=(p[i]-i+size)%size;
            run[e]=std::max(run[e],h);
        }
        if (!cuts || (!odd && (cuts<=12 || longest>=4)) ||
            (odd && (cuts<=11 || longest>=7 || (longest>=5 && (triples>=2 || cuts==12))))) {
            tally[0]+=size;
            continue;
        }
        std::array<bool,size> single{};
        for (int e=0;e<size;++e) if (run[e]>=3) {
            for (int t=0;t<size;++t) {
                int d=(e+t)%size;
                d=std::min(d,size-d);
                // Use only the earlier run bounds (671), (798), (893)--(895).
                // This independently tests the new odd shift-nine and even shift-seven results.
                constexpr int need[11]={3,3,3,3,3,3,4,5,5,6,7};
                if (run[e]>=(odd?need[d]:(d<=6?3:4))) single[t]=true;
            }
        }
        for (int t=0;t<size;++t) {
            if (single[t]) { ++tally[0]; continue; }
            Board x{};
            int travel=0;
            for (int i=0;i<size;++i) {
                x[i]=(p[i]+t)%size;
                int h=std::abs(i-x[i]);
                travel+=std::min(h,size-h);
                inverse[x[i]]=i;
            }
            if (travel<(odd?124:135) || travel>(odd?183:179)) { ++tally[1]; continue; }
            if (!screen.all(x) || !screen.all(inverse)) { ++tally[2]; continue; }
            int d2=radius(x);
            if (d2<(odd?79:82) || d2>(odd?99:98)) { ++tally[3]; continue; }
            ++tally[4];
            out<<word<<' '<<t;
            for (int v:x) out<<' '<<v;
            out<<'\n';
        }
    }
    if (!source.eof()) throw std::runtime_error("Incomplete ring input");
    for (int a=first_size;a<size;++a) {
        std::cout<<cap<<' '<<a;
        for (auto v:count[a]) std::cout<<' '<<v;
        std::cout<<'\n';
    }
    out.close();
    return out?0:1;
}
}

int main(int argc,char** argv) {
    if (argc!=5 && (argc!=6 || std::string(argv[5])!="--all-populations")) return 2;
    return tight_destinations::run(std::stoi(argv[1]),argv[2],argv[3],argv[4],argc==6?1:7);
}
