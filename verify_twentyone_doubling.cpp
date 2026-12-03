// Exact distance of multiplication by two on the labeled 21-site circle.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_set>

namespace {
constexpr int n=21;
using Board=std::array<unsigned char,n>;
struct Hash {
    std::size_t operator()(const Board& board) const {
        std::uint64_t value=1469598103934665603ULL;
        for(int site:board)value=(value^std::uint64_t(site))*1099511628211ULL;
        return value;
    }
};

// Evaluate the maximum in (529) by the one-step identity for Q.
int adjacent(const Board& board){
    int defect=0,negatives=0;
    unsigned seen=0;
    std::array<int,n> fixed{};
    for(int i=0;i<n;++i){
        int v=board[i], displacement=v-i;
        defect+=std::abs(displacement)-__builtin_popcount(seen>>(v+1));
        seen|=1u<<v;
        negatives+=displacement<0;
        ++fixed[(n-displacement)%n];
    }
    int score=-defect,best=score;
    for(int j=1;j<n;++j){
        score+=2*negatives;
        best=std::max(best,score);
        negatives-=fixed[j];
    }
    return best;
}

Board moved(Board board,int move){
    int start=std::abs(move)-1;
    for(int j=0;j<3;++j){
        int a=(start+(move>0?j:2-j))%n;
        std::swap(board[a],board[(a+1)%n]);
    }
    return board;
}

bool within_nineteen(const Board& board,int remaining,std::unordered_set<Board,Hash>& visited){
    int length=adjacent(board);
    if(length>3*remaining)return false;
    if(!length)return true;
    // From the root of adjacent length 55, every retained board has length
    // in [3*remaining-2,3*remaining]. Its remaining depth is determined.
    if(length<3*remaining-2)throw std::logic_error("Adjacent bound is inconsistent");
    if(!visited.insert(board).second)return false;
    for(int i=1;i<=n;++i)for(int m:{i,-i})
        if(within_nineteen(moved(board,m),remaining-1,visited))return true;
    return false;
}
}

int main(){
    Board board{},identity{};
    for(int i=0;i<n;++i)board[i]=2*i%n;
    std::iota(identity.begin(),identity.end(),0);
    constexpr std::array<int,21> word{-9,-10,-11,-12,-13,-14,-15,-6,18,4,-7,-2,-4,10,-7,13,10,8,6,15,16};
    auto sorted=board;
    for(int m:word)sorted=moved(sorted,m);
    if(sorted!=identity || adjacent(board)!=55)throw std::logic_error("Doubling upper word failed");
    std::unordered_set<Board,Hash> visited;
    if(within_nineteen(board,19,visited) || visited.size()!=57614)
        throw std::logic_error("Doubling lower traversal failed");
    std::cout<<"Adjacent distance 55, distinct retained boards at cap 19 "<<visited.size()
             <<", verified physical distance "<<word.size()<<'\n';
}
