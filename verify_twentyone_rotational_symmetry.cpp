// Certify the two parity maxima for boards commuting with a seven-site rotation.
#define WRAPPED4_INTERVAL_LIBRARY
#include "verify_twentyone_interval_pairs.cpp"
#define WRAPPED4_SHORT_INTERVAL_LIBRARY
#include "verify_short_interval_extensions.cpp"

namespace {
Board representative7(const Board& x) {
    Board best = x, y{};
    for (const Board& board : {x,inverse_board(x)}) {
        for (int t = 0; t < 7; ++t) for (int d : {1,-1}) {
            for (int j = 0; j < n; ++j)
                y[(2*n+d*(j-t))%n] = (2*n+d*(int(board[j])-t))%n;
            best = std::min(best,y);
        }
    }
    return best;
}

template<class Test> bool after_one(const Board& x, const Board& inv, int cap, Test test) {
    for (const Board& base : {x,inv}) {
        for (int t = 0; t < 7; ++t) for (int d : {1,3}) {
            Board y = move(base,t,d);
            if (test(y,cap-1) || test(inverse_board(y),cap-1)) return true;
        }
    }
    return false;
}
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Pass the profile text, twelve-site table directory, and physical words.\n";
        return 2;
    }
    auto words = verified_physical_words(argv[3],37,representative7);
    auto prices = short_intervals::after_four_crossings();
    Charts charts(read_profiles(argv[1]),argv[2]);
    auto mask = [&](const Board& y,int cap) { return certified_interval_mask(prices,y,cap,n); };
    auto physical = [&](const Board& y,int cap) { return charts.alternative(y,cap,false); };
    std::array<int,2> total{}, failed_mask{}, mask_move{}, direct{}, chart_move{}, terminal{};
    std::array<int,7> residue{0,1,2,3,4,5,6};
    do {
        int sign = 0;
        for (int j = 0; j < 7; ++j) for (int i = 0; i < j; ++i) sign ^= residue[i]>residue[j];
        int cap = 38-sign;
        for (int code = 0; code < 2187; ++code) {
            ++total[sign];
            int digits = code;
            Board x{}, inv{};
            for (int j = 0; j < 7; ++j) {
                int shift = digits%3;
                digits /= 3;
                for (int k = 0; k < 3; ++k) {
                    int target = residue[j] + 7*((k+shift)%3);
                    x[j+7*k] = target;
                    inv[target] = j+7*k;
                }
            }
            if (certified_interval_mask(prices,x,cap,7) || certified_interval_mask(prices,inv,cap,7)) continue;
            ++failed_mask[sign];
            if (representative7(x)!=x) continue;
            if (after_one(x,inv,cap,mask)) { ++mask_move[sign]; continue; }
            if (physical(x,cap) || physical(inv,cap)) { ++direct[sign]; continue; }
            if (after_one(x,inv,cap,physical)) { ++chart_move[sign]; continue; }
            require(words.erase(x)==1,"Missing terminal sorting word");
            ++terminal[sign];
        }
    } while (std::next_permutation(residue.begin(),residue.end()));
    require(words.empty(),"Unused period-seven word");
    for (int s : {0,1})
        std::cout << (s?"Odd":"Even") << " boards " << total[s] << " after initial masks " << failed_mask[s]
                  << " representative orbits certified by one mask move " << mask_move[s]
                  << " by a physical chart " << direct[s] << " by a turn and chart " << chart_move[s]
                  << " by a replayed word " << terminal[s] << '\n';
    require(total == std::array<int,2>{5511240,5511240} && terminal == std::array<int,2>{0,54},
            "Unexpected coverage census");
}
