// Unrestricted exceptions to two neighboring rotation offsets on the 21-cycle.
#define WRAPPED4_CENTRAL_LAYER_LIBRARY
#include "verify_twentyone_adjacent_layers.cpp"

bool covered_sharp_board(const int*, int);

namespace {
struct NearTwo {
    const Graph& odd;
    const Graph& even;
    const int errors, first_offset, last_offset;
    Board q{}, bad{}, missing{};
    int period = 0;
    uint64_t shapes = 0, templates = 0;
    array<uint64_t,2> labeled{};
    uint64_t agreement = 0, tails = 0, windows = 0, charts = 0;

    NearTwo(const Graph& g, const Graph& h, int k, int first, int last)
        : odd(g), even(h), errors(k), first_offset(first), last_offset(last) {}

    void test(int zeros, int ones) {
        int parity=0, used=0;
        for (int v : q) {
            parity ^= __builtin_popcount(unsigned(used >> (v+1))) & 1;
            used |= bit(v);
        }
        if (used != all) throw runtime_error("Repeated image");
        ++templates;
        labeled[parity] += period;
        if (max(zeros,ones) >= 12) {
            agreement += last_offset-first_offset+1;
            return;
        }
        const auto& g = parity ? odd : even;
        for (int r=first_offset; r<=last_offset; ++r) {
            Board p;
            int travel = 0;
            for (int i=0; i<n; ++i) {
                p[i] = norm(q[i]+r);
                int d = abs(p[i]-i);
                travel += min(d,n-d);
            }
            if (parity ? (travel<=120 || travel>=184) : (travel<=134 || travel>=180)) {
                ++tails; continue;
            }
            if (!g.escapes(p) || !g.escapes(inverse_of(p))) { ++windows; continue; }
            ++charts;
            if (!covered_sharp_board(p.data(),parity ? 37 : 38)) {
                cout << "Unresolved";
                for (int v : p) cout << ' ' << v;
                cout << endl;
                throw runtime_error("Uncovered two-offset board");
            }
        }
    }

    void assign(int i, int available, int zeros, int ones) {
        if (i == errors) { test(zeros,ones); return; }
        int row = bad[i];
        for (int s=available; s; s &= s-1) {
            int b = s & -s;
            int v = missing[__builtin_ctz(unsigned(b))];
            if (v==row || v==norm(row+1)) continue;
            q[row]=v;
            assign(i+1,available^b,zeros,ones);
        }
    }

    void runs(int i, int zeros) {
        if (i == errors) {
            assign(0, bit(errors)-1, zeros, n-errors-zeros);
            return;
        }
        int start=norm(bad[i]+1), next=bad[(i+1)%errors];
        int length=norm(next-start);
        for (int z=0; z<=length; ++z) {
            for (int j=0; j<length; ++j) {
                int row=norm(start+j);
                q[row] = j<z ? row : norm(row+1);
            }
            missing[i]=norm(start+z);
            runs(i+1,zeros+z);
        }
    }

    void run() {
        if (!errors) {
            period=1; shapes=1;
            for (int shift : {0,1}) {
                for (int i=0; i<n; ++i) q[i]=norm(i+shift);
                test(shift ? 0 : n,shift ? n : 0);
            }
        } else {
            for (int subset=1; subset<=all; ++subset) {
                if (__builtin_popcount(unsigned(subset))!=errors) continue;
                period=1;
                int m=clockwise(subset);
                while (m>subset) { ++period; m=clockwise(m); }
                if (m!=subset) continue;
                int k=0;
                for (int s=subset; s; s&=s-1) bad[k++]=__builtin_ctz(unsigned(s));
                ++shapes;
                runs(0,0);
            }
        }
        if (agreement+tails+windows+charts != templates*(last_offset-first_offset+1))
            throw runtime_error("Incomplete offset records");
        cout << "Errors " << errors << " offsets " << first_offset << ' ' << last_offset
             << " shapes " << shapes << " templates " << templates << " labeled even " << labeled[0]
             << " odd " << labeled[1] << " agreement " << agreement << " travel " << tails
             << " windows " << windows << " charts " << charts << " unresolved 0" << endl;
    }
};
}
int main(int argc,char** argv) {
    if (argc!=6) return 2;
    int k=stoi(argv[3]),lo=stoi(argv[4]),hi=stoi(argv[5]);
    if (k<0 || k>7 || lo<0 || lo>hi || hi>=n) return 2;
    Graph odd(argv[1]),even(argv[2]);
    NearTwo(odd,even,k,lo,hi).run();
}
