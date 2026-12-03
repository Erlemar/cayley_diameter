// Verify sorting costs for all width-two orders on a line of at most twelve sites.
// Pad each input by fixed sites on its right. All search moves stay on the twelve-site line.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Word = std::uint64_t;
constexpr int width = 12;

int entry(Word word, int site) {
    return int((word >> (4*site)) & 15);
}

int main() {
    Word identity = 0;
    for (int i=0; i<width; ++i) identity |= Word(i) << (4*i);
    std::unordered_map<Word,int> distance{{identity,0}};
    std::vector<Word> layer{identity};
    for (int depth=1; depth<=13 && !layer.empty(); ++depth) {
        std::vector<Word> next;
        for (Word state : layer) {
            for (int start=0; start<=width-4; ++start) {
                unsigned window = (state >> (4*start)) & 65535;
                unsigned forward = (window >> 4) | ((window & 15) << 12);
                unsigned backward = ((window << 4) & 65535) | (window >> 12);
                for (unsigned moved : {forward,backward}) {
                    bool allowed = true;
                    for (int j=0; j<4; ++j) {
                        if (std::abs(entry(moved,j)-(start+j))>3) allowed = false;
                    }
                    if (!allowed) continue;
                    Word child = state ^ (Word(window ^ moved) << (4*start));
                    if (distance.emplace(child,depth).second) next.push_back(child);
                }
            }
        }
        layer.swap(next);
    }

    std::array<int,width+1> worst{};
    int checked = 0;
    auto visit = [&](auto&& recurse,int i,unsigned used,Word state) -> void {
        if (i==width) {
            ++checked;
            auto found = distance.find(state);
            if (found==distance.end()) throw std::runtime_error("Uncovered width-two order");
            int active = width;
            while (active && entry(state,active-1)==active-1) --active;
            for (int h=active; h<=width; ++h) worst[h]=std::max(worst[h],found->second);
            return;
        }
        for (int label=std::max(0,i-2); label<=std::min(width-1,i+2); ++label) {
            unsigned bit = 1u << label;
            if (!(used & bit)) recurse(recurse,i+1,used|bit,state|(Word(label)<<(4*i)));
        }
    };
    visit(visit,0,0,0);
    const std::array<int,width+1> expected{0,0,5,5,5,5,6,6,7,8,9,10,11};
    if (worst!=expected || checked!=11854 || distance.size()!=183988)
        throw std::runtime_error("Local certificate count mismatch");
    std::cout<<"Verified "<<checked<<" orders in "<<distance.size()<<" reached states. Maximum costs";
    for (int value : worst) std::cout<<' '<<value;
    std::cout<<'\n';
}
