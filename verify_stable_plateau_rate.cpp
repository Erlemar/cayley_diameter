// Verify the single-phase and three-phase rates of the stable placement graph.
#include "stable_order_rules.hpp"
#include <array>
#include <iostream>

namespace {
constexpr int width = 8;
using History = std::array<int, 3*width>;
using Groups = std::vector<std::vector<History>>;

// A per-phase translation changes every continuation by that same amount.
bool dominates(const History& a, const History& b, int phases) {
    int sum = 0;
    for (int p = 0; p < phases; ++p) {
        int least = 10000;
        for (int j = p*width; j < (p+1)*width; ++j) least = std::min(least, a[j]-b[j]);
        sum += least;
    }
    return sum >= 0;
}
void retain(std::vector<History>& dest, const History& h, int phases) {
    for (const auto& a : dest) if (dominates(a,h,phases)) return;
    dest.erase(std::remove_if(dest.begin(), dest.end(), [&](const History& a) {
        return dominates(h,a,phases);
    }), dest.end());
    dest.push_back(h);
}
Groups normalize(Groups all, int phases, int increment) {
    for (auto& group : all) {
        for (auto& h : group) {
            int sum = -increment;
            for (int p = 0; p < phases-1; ++p) {
                int shift = h[(p+1)*width-1];
                for (int j = p*width; j < (p+1)*width; ++j) h[j] -= shift;
                sum += shift;
            }
            for (int j = (phases-1)*width; j < phases*width; ++j) h[j] += sum;
        }
        std::sort(group.begin(), group.end());
    }
    return all;
}

void read_prices(wrapped4_stable::OrderRules& rules, const char* filename) {
    std::ifstream in(filename);
    for (int k = 1; k <= 7; ++k) for (int r = 0; r < rules.powers[k]; ++r)
        for (int mask = 0; mask < 4; ++mask) {
            int size, code, m, value, sum = 0;
            for (int t = r; t; t/=3) sum += t%3;
            if (!(in >> size >> code >> m >> value) || size != k || code != r || m != mask
                || value < 0 || value > rules.costs[k][r][mask] || (value-2*sum)%6)
                throw std::runtime_error("invalid placement table");
            rules.costs[k][r][mask] = value;
        }
    std::string extra;
    if (in >> extra) throw std::runtime_error("extra price records");
}

struct Rate {
    int phases, first, period, increment, slope_numerator, slope_denominator, intercept;
    std::size_t histories;
};

using NeighborPrices = std::array<std::vector<std::array<int,16>>,8>;

NeighborPrices read_neighbors(const wrapped4_stable::OrderRules& rules, const char* filename,
                              bool both=false) {
    NeighborPrices prices;
    std::ifstream in(filename);
    for (int k = 1; k <= 7; ++k) {
        prices[k].resize(rules.powers[k]);
        for (int r = 0; r < rules.powers[k]; ++r) for (int m = 0; m < 16; ++m) {
            int size, code, key, value, sum = 0;
            if (!(in >> size >> code >> key >> value) || size != k || code != r || key != m)
                throw std::runtime_error("invalid neighbor table");
            for (int digits = r; digits; digits /= 3) sum += digits%3;
            // Three distinct labels cannot make a U-turn in two adjacent steps.
            bool possible = !both || k<3 || (m!=7 && m!=11);
            for (int j = 0; j < std::min(2,k-1); ++j) {
                int digits = r/rules.powers[j];
                bool increasing = m & (4<<j);
                if (!(m & (1<<j))) continue;
                int expected = (digits/3%3+(increasing ? 0 : 2))%3;
                if ((!both && !increasing) || digits%3 != expected) possible=false;
            }
            if (value < 0 || value > rules.costs[k][r][m/4]
                || (possible && (value-2*sum)%6) || (m%4 == 0 && value != rules.costs[k][r][m/4]))
                throw std::runtime_error("inconsistent neighbor price");
            prices[k][r][m] = value;
        }
    }
    std::string extra;
    if (in >> extra) throw std::runtime_error("extra neighbor records");
    return prices;
}

void verify(const wrapped4_stable::OrderRules& rules, const Rate& rate,
            const NeighborPrices* neighbors = nullptr, bool ears=false) {
    const int suffixes = rules.powers[width-1];
    const int types = ears ? 4 : neighbors ? 3 : 2;
    const int scale = ears ? 3 : 1;
    std::vector<std::array<History,16>> batch(3*suffixes);
    for (int word = 0; word < 3*suffixes; ++word) for (int pair = 0; pair < types*types; ++pair)
        for (int p = 0; p < rate.phases; ++p) {
            int before = pair/types, last = pair%types;
            auto increasing=[](int v){return v==1 || v==2;};
            int mask = 2*increasing(before)+increasing(last), claims = 2*(before>=2)+(last>=2);
            int code = 0, t = word;
            for (int k = 1; k <= width; ++k) {
                code += ((t%3+p)%3)*rules.powers[k-1];
                t /= 3;
                batch[word][pair][(p+1)*width-k] = neighbors && k <= 7
                    ? (*neighbors)[k][code][4*mask+claims] : rules.costs[k][code][mask];
            }
        }
    History initial{};
    for (int p = 0; p < rate.phases; ++p) std::fill_n(initial.begin()+p*width,width-1,1000);
    Groups current(types*suffixes), checkpoint, earlier(ears ? types*suffixes : 0);
    current[0].push_back(initial);
    int intercept = 0;
    for (int s = 1; s <= rate.first+rate.period; ++s) {
        Groups next(types*suffixes);
        for (int g = 0; g < types*suffixes; ++g) {
            if (current[g].empty()) continue;
            int suffix = g/types;
            for (int r = 0; r < 3; ++r) for (int bit = 0; bit < types; ++bit) {
                if (bit == 2 && (s == 1 || r != suffix%3)) continue;
                // Type 3 marks a decreasing adjacent pair inside a reversed
                // three-site interval. Its predecessor is an unmarked ascent.
                if (bit==3 && (s<3 || g%types!=1 || r!=(suffix%3+2)%3)) continue;
                if (bit==2 && g%types==3) continue;
                int word = 3*suffix+r;
                const auto& price = batch[word][types*(g%types)+bit];
                auto& dest = next[types*(word%suffixes)+bit];
                bool plateau = rate.phases == 3 && s > 1 && bit && r == suffix%3;
                int reward = plateau && g%types!=3 ? scale*(1+(bit==2)) : 0;
                // Both neighboring comparisons are unclaimed. Refund a
                // plateau already counted on the left and book 1/3 for the pair.
                if (bit==3) reward=1-scale*(suffix%3==suffix/3%3);
                for (const auto& old : current[g]) {
                    History h{};
                    for (int p = 0; p < rate.phases; ++p) {
                        int start = p*width, best = 10000;
                        for (int j = start; j < start+width; ++j) best = std::min(best, old[j]+scale*price[j]);
                        std::copy_n(old.begin()+start+1,width-1,h.begin()+start);
                        h[start+width-1] = best;
                    }
                    // Book the comparison reward once, independently of the batch division.
                    for (int j = 0; j < width; ++j) h[j] += reward;
                    retain(dest,h,rate.phases);
                }
            }
        }
        current.swap(next);
        int maximum = 0;
        for (const auto& group : current) for (const auto& h : group) {
            int sum = 0;
            for (int p = 0; p < rate.phases; ++p) sum += h[(p+1)*width-1];
            maximum = std::max(maximum,sum);
        }
        intercept = std::max(intercept,rate.slope_denominator*maximum-rate.slope_numerator*s);
        if (ears && s>=20 && s%5==0) {
            auto candidates=normalize(current,3,rate.slope_numerator*s/rate.slope_denominator);
            bool enlarged=false;
            for (std::size_t g=0; g<candidates.size(); ++g) for (const auto& h : candidates[g]) {
                auto& old=earlier[g];
                if (std::any_of(old.begin(),old.end(),[&](const History& a){return dominates(a,h,3);}))
                    continue;
                enlarged=true;
                retain(old,h,3);
            }
            if (!enlarged) {
                std::size_t size=0;
                for (const auto& group : earlier) size+=group.size();
                if (s!=rate.first || intercept!=rate.intercept || size!=rate.histories)
                    throw std::runtime_error("incorrect decreasing-pair recurrence");
                std::cout<<"Every length-"<<s<<" history is covered by earlier lengths. "
                         <<size<<" normalized histories, scaled intercept "<<intercept<<'\n';
                return;
            }
        } else if (!ears && s == rate.first) checkpoint = normalize(current,rate.phases,0);
    }
    if (ears) throw std::runtime_error("decreasing-pair recurrence did not close");
    std::size_t count = 0;
    for (const auto& group : current) count += group.size();
    if (count != rate.histories || intercept != rate.intercept
        || checkpoint != normalize(current,rate.phases,rate.increment))
        throw std::runtime_error("the complete history sets or the intercept differ");
    std::cout << rate.phases << " phase(s), lengths " << rate.first << " and "
              << rate.first+rate.period << ", increment " << rate.increment
              << ", " << count << " histories, intercept " << intercept << '\n';
}
}

#ifndef WRAPPED4_STABLE_RATE_LIBRARY
int main(int argc, char** argv) {
    bool ears=argc==5 && std::string(argv[4])=="ears";
    if (argc != 3 && argc != 4 && !ears) {
        std::cerr << "Usage: verify_stable_plateau_rate ONE_GUARD_TABLE TWO_GUARD_TABLE [NEIGHBOR_TABLE [ears]]\n";
        return 2;
    }
    wrapped4_stable::ResidueBounds base("stable_residue_bounds.txt");
    wrapped4_stable::OrderRules one(base, "stable_order_rules.txt"), two = one;
    read_prices(one,argv[1]);
    read_prices(two,argv[2]);
    if (ears) {
        auto prices=read_neighbors(two,argv[3],true);
        verify(two,{3,90,0,0,48,5,264,394533},&prices,true);
        return 0;
    }
    verify(one, {1,50,5,6,6,5,64,15394});
    verify(two, {1,55,7,8,8,7,62,15090});
    verify(two, {3,54,6,18,3,1,18,148311});
    if (argc == 4) {
        auto prices = read_neighbors(two,argv[3]);
        verify(two, {3,48,30,96,16,5,88,156639}, &prices);
    }
}
#endif
