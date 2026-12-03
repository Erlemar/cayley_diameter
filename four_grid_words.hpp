#pragma once
#include "four_grid_local.hpp"
#include <zlib.h>

namespace four_grid {
struct WordRecord {
    int n, e;
    Order bins, moves;
};
inline bool read_record(gzFile input, WordRecord& r) {
    unsigned char head[3], data[512];
    int count = gzread(input, head, 3);
    if (count == 0 && gzeof(input)) return false;
    if (count != 3) throw std::runtime_error("Incomplete four-grid word header");
    r.n = head[0];
    r.e = head[1];
    int k = r.n/4, length = head[2];
    if (r.n%4 || k < 4 || k > 8 || r.e < 0 || r.e > r.n || gzread(input, data, k+length) != k+length)
        throw std::runtime_error("Invalid four-grid word record");
    r.bins.clear();
    r.moves.clear();
    for (int j = 0; j < k; ++j) {
        if (data[j] >= 24) throw std::runtime_error("Invalid four-site order");
        r.bins.push_back(10+data[j]);
    }
    for (int j = 0; j < length; ++j) {
        int m = data[k+j];
        if (m < 1 || m > 2*r.n) throw std::runtime_error("Invalid wrapped turn");
        r.moves.push_back(m <= r.n ? m : r.n-m);
    }
    return true;
}
inline void write_record(gzFile file, const WordRecord& r) {
    std::vector<unsigned char> bytes{static_cast<unsigned char>(r.n), static_cast<unsigned char>(r.e),
                                     static_cast<unsigned char>(r.moves.size())};
    for (int b : r.bins) bytes.push_back(b-10);
    for (int m : r.moves) bytes.push_back(m>0 ? m : r.n-m);
    if (gzwrite(file, bytes.data(), bytes.size()) != int(bytes.size())) throw std::runtime_error("Bank write failed");
}
inline int mod(int a, int n) { int z=a%n; return z < 0 ? z+n : z; }
inline int translate_move(int move, int by, int n) {
    return (move > 0 ? 1 : -1)*(1+mod(std::abs(move)-1+by,n));
}
inline void apply_turn(Order& x, int move) {
    int n = int(x.size()), s = std::abs(move)-1;
    int p[4] = {s, (s+1)%n, (s+2)%n, (s+3)%n};
    std::array<int,4> old{x[p[0]],x[p[1]],x[p[2]],x[p[3]]};
    for (int i=0; i<4; ++i) x[p[i]]=old[(i+(move>0?1:3))%4];
}
inline int advance_cut(int c, int move, int n, bool right) {
    int inside=mod(c-std::abs(move)+1,n);
    if (!inside || inside>3) return c;
    if (right) return c+(move>0 ? 4-inside : 1);
    return c-(move>0 ? 1 : inside);
}
struct WordBank {
    using Costs = std::array<unsigned char,8>;
    std::unordered_map<Code, Costs> entries[9][17];
    const Alphabet& alphabet;
    int records = 0;
    explicit WordBank(const Alphabet& a) : alphabet(a) {}
    // Recompute both the endpoint and the two one-sided cut trajectories.
    // Each key in the result retains the actual simultaneous pair of guards.
    bool add(const WordRecord& record) {
        bool changed = false;
        int n = record.n, k = n/4;
        for (bool invert : {false,true}) for (bool reflect : {false,true}) {
            int e = record.e;
            auto y = record.bins, w = record.moves;
            if (invert) {
                for (int& b : y) b = alphabet.inv[b];
                std::reverse(w.begin(),w.end());
                for (int& m : w) m = translate_move(-m,-e,n);
                e = n-e;
            }
            if (reflect) {
                std::reverse(y.begin(),y.end());
                for (int& b : y) b = alphabet.mirror[b];
                for (int& m : w) m = (m>0 ? -1 : 1)*(1+mod(n-4-(std::abs(m)-1),n));
                e = n-e;
            }
            // The stored orientation is also checked when it has the larger offset.
            if (e>n/2 && (invert || reflect)) continue;
            Order state = alphabet.expand(y);
            for (int& z : state) z=(z+e)%n;
            for (int m : w) apply_turn(state,m);
            if (state != identity(n)) throw std::runtime_error("Four-grid word misses endpoint");
            if (e>n/2) continue;
            Order guards;
            for (int i=0; i<k; ++i) {
                int l=4*i,r=l;
                for (int m : w) { l=advance_cut(l,m,n,false); r=advance_cut(r,m,n,true); }
                if (l>=4*i+e-n && r<=4*i+e) guards.push_back(i);
            }
            auto& table=entries[k][n/2-e];
            for (int i : guards) {
                Order origin=y;
                std::rotate(origin.begin(),origin.begin()+i,origin.end());
                auto [it,inserted]=table.try_emplace(Alphabet::code(origin));
                if (inserted) it->second.fill(255);
                for (int j : guards) {
                    auto& old=it->second[mod(j-i,k)];
                    if (w.size()<old) { old=static_cast<unsigned char>(w.size()); changed=true; }
                }
            }
        }
        ++records;
        return changed;
    }
    void read(const std::string& path) {
        gzFile f=gzopen(path.c_str(),"rb");
        if (!f) throw std::runtime_error("Missing four-grid word bank");
        WordRecord record;
        while (read_record(f,record)) add(record);
        if (gzclose(f)!=Z_OK) throw std::runtime_error("Four-grid gzip error");
    }
    int charge(int k,int d,Code word,int cut=0) const {
        const auto& table=entries[k][d];
        auto it=table.find(word);
        int e=2*k-d;
        if (it==table.end() || it->second[cut]==255) return infinity;
        return 3*it->second[cut]-e*(4*k-e);
    }
};
} // namespace four_grid
