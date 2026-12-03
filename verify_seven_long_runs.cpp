// Enumerate seven-run moving orders and the positions of their marked fixed gaps.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using Shape = pair<vector<int>, vector<int>>;
struct MovingRunCensus {
    int fixed, k, high, minimum, runs_required;
    static constexpr int max_moving=9;
    array<int,max_moving> w{}, src{}, dst{};
    struct Order {
        vector<int> p;
        vector<pair<int, int>> inv;
    };
    vector<Order> orders;
    map<Shape, int> found;
    bool prefix_search=false;
    bool mixed_widths_only=false;
    int required_singletons=-1;
    int minimum_defect=0;
    std::function<void(int,const vector<int>&,const vector<int>&)> accept;
    int support_cap=10000,minimum_support=0;
    MovingRunCensus(int f, int maximum_defect, int min_width, int runs=7)
        : fixed(f), k(runs-f), high(maximum_defect), minimum(min_width), runs_required(runs) {
        if (k<1 || k>max_moving) throw std::invalid_argument("Unsupported number of moving runs");
        vector<int> p(k);
        iota(p.begin(), p.end(), 0);
        do {
            if (p.front() == 0 || p.back() == k - 1)
                continue;
            bool merge = false;
            for (int j = 1; j < k; j++)
                if (p[j] == p[j - 1] + 1)
                    merge = true;
            if (f == 1 && merge)
                continue;
            Order o{p, {}};
            for (int j = 1; j < k; j++)
                for (int h = 0; h < j; h++)
                    if (p[h] > p[j])
                        o.inv.emplace_back(p[h], p[j]);
            orders.push_back(o);
        } while (next_permutation(p.begin(), p.end()));
    }
    void record(int m, int q, const vector<int> &perm, vector<int> cuts) {
        cuts.push_back(m);
        if (accept) {
            // Every cut is a common block boundary. A moving-to-fixed join
            // would force the adjacent moving site itself to be fixed.
            for (int i=1;i<k;++i)
                if (dst[i-1]+w[i-1]==dst[i] && !binary_search(cuts.begin(),cuts.end(),src[i]) &&
                    !binary_search(cuts.begin(),cuts.end(),dst[i])) return;
            accept(q,perm,cuts);
            return;
        }
        int n = m + 3 * fixed, shift = 0;
        vector<int> slot(m), layout(n);
        iota(layout.begin(), layout.end(), 0);
        for (int i = 0; i < m; i++) {
            if (binary_search(cuts.begin(), cuts.end(), i))
                shift += 3;
            slot[i] = i + shift;
        }
        for (int i = 0; i < m; i++)
            layout[slot[i]] = slot[perm[i]];
        int runs = 0;
        for (int i = 0; i < n; i++)
            runs += layout[(i + 1) % n] != (layout[i] + 1) % n;
        if (runs != runs_required)
            return;
        auto [at, added] = found.emplace(Shape{perm, cuts}, q);
        if (!added && at->second != q)
            throw runtime_error("inconsistent defect");
    }
    void register_order(int m,int q) {
        if (q<minimum_defect) return;
        vector<int> common;
        for (int i = 1; i < k; i++)
            if (find(dst.begin(), dst.begin() + k, src[i]) != dst.begin() + k)
                common.push_back(src[i]);
        if (int(common.size()) < fixed - 1)
            return;
        vector<int> perm;
        for (int i = 0; i < k; i++)
            for (int j = 0; j < w[i]; j++)
                perm.push_back(dst[i] + j);
        if (fixed == 1)
            record(m, q, perm, {});
        if (fixed == 2)
            for (int a : common)
                record(m, q, perm, {a});
        if (fixed == 3)
            for (int a : common)
                for (int b : common)
                    if (a < b)
                        record(m, q, perm, {a, b});
        if (fixed == 4)
            for (int a : common)
                for (int b : common) if (a < b)
                    for (int c : common) if (b < c)
                        record(m, q, perm, {a, b, c});
        if (fixed == 5)
            for (int a : common) for (int b : common) if (a < b)
                for (int c : common) if (b < c)
                    for (int d : common) if (c < d)
                        record(m, q, perm, {a, b, c, d});
    }
    void check(int m) {
        int left = 0;
        for (int i = 0; i < k; i++) {
            src[i] = left;
            left += w[i];
        }
        for (const auto &o : orders) {
            int head = 0;
            for (int i : o.p) {
                dst[i] = head;
                head += w[i];
            }
            int q = 0, positive = 0;
            bool zero = false;
            for (int i = 0; i < k; i++) {
                int d = dst[i] - src[i];
                if (d == 0) {
                    zero = true;
                    break;
                }
                positive += d > 0;
                q += w[i] * abs(d);
            }
            if (zero)
                continue;
            for (auto [i, j] : o.inv)
                q -= w[i] * w[j];
            if (q > high || (runs_required==8 && q<8) || (runs_required==9 && q<6))
                continue;
            if (m > q + min(positive, k - positive))
                throw runtime_error("moving support exceeds its proved limit");
            register_order(m,q);
        }
    }
    void search_prefixes(int m) {
        const int full=(1<<k)-1, impossible=10000;
        array<int,1<<max_moving> sums{},suffix{};
        for (int mask=1;mask<=full;++mask)
            sums[mask]=sums[mask&(mask-1)]+w[__builtin_ctz(unsigned(mask))];
        for (int i=0;i<k;++i) src[i]=sums[(1<<i)-1];
        auto increment=[&](int used,int i) {
            int crossed=sums[used&~((2<<i)-1)];
            return w[i]*(abs(sums[used]-src[i])-crossed);
        };
        // The start of the next target interval and the inversion products it
        // creates depend only on the set of preceding intervals.
        for (int used=full-1;used>=0;--used) {
            int best=impossible;
            for (int bits=full^used;bits;bits&=bits-1) {
                int i=__builtin_ctz(unsigned(bits)),next=used|(1<<i);
                if (sums[used]!=src[i] && suffix[next]<impossible)
                    best=min(best,increment(used,i)+suffix[next]);
            }
            suffix[used]=best;
        }
        auto visit=[&](auto&& self,int used,int last,int q)->void {
            if (q+suffix[used]>high || suffix[used]==impossible) return;
            if (used==full) {if (q>=6) register_order(m,q);return;}
            for (int bits=full^used;bits;bits&=bits-1) {
                int i=__builtin_ctz(unsigned(bits));
                if (sums[used]==src[i] || (fixed==1 && i==last+1)) continue;
                dst[i]=sums[used];
                self(self,used|(1<<i),i,q+increment(used,i));
            }
        };
        visit(visit,0,-2,0);
    }
    void widths(int i, int m,int singles=0) {
        if (required_singletons>=0 && (singles>required_singletons || singles+k-i<required_singletons)) return;
        if (i == k) {
            if (m<minimum_support) return;
            if (mixed_widths_only && (singles==0 || singles>k-2)) return;
            if ((required_singletons>=0 || mixed_widths_only) && fixed==1 && m<=12) return;
            if (prefix_search) search_prefixes(m);
            else if (runs_required>=8 || minimum > 1 || find(w.begin(), w.begin() + k, 1) != w.begin() + k)
                check(m);
            return;
        }
        int maximum_support=high+k/2;
        if (runs_required==9 && minimum>1) maximum_support-=(minimum-1)*(minimum-1);
        int maxw = min(maximum_support,support_cap) - m - minimum * (k - i - 1);
        for (w[i] = minimum; w[i] <= maxw; w[i]++)
            widths(i + 1, m + w[i],singles+(w[i]==1));
    }
    void run() {
        widths(0, 0);
        for (const auto &[key, q] : found) {
            cout << fixed << ' ' << q << ' ' << key.first.size();
            for (int i : key.first)
                cout << ' ' << i;
            for (int i : key.second)
                cout << ' ' << i;
            cout << '\n';
        }
    }
};
#ifndef WRAPPED4_MOVING_CENSUS_LIBRARY
int main(int argc, char **argv) {
    if ((argc==4 || argc==5) && (string(argv[1])=="--nine-defects" || string(argv[1])=="--nine-defect-control")) {
        int f=stoi(argv[2]),high=stoi(argv[3]);
        int low=argc==5?stoi(argv[4]):6;
        if (f<1 || f>3 || low<6 || high<low || high>39) return 2;
        MovingRunCensus search(f,high,1,9);
        search.minimum_defect=low;
        search.prefix_search=string(argv[1])=="--nine-defects";search.mixed_widths_only=true;
        if (!search.prefix_search) search.support_cap=search.k+6;
        search.run();
        return 0;
    }
    if (argc==4 && (string(argv[1])=="--nine-singletons" || string(argv[1])=="--nine-refined" ||
                    string(argv[1])=="--nine-control-singletons")) {
        int f=stoi(argv[2]),s=stoi(argv[3]);
        if (f<1 || f>4 || s<0 || s>9-f) return 2;
        const int allowance[]={40,40,40,42,44,44,40,40,40};
        const int sharper[]={28,32,36,42,44,44,38,30,24};
        const int* bound=string(argv[1])=="--nine-refined"?sharper:allowance;
        MovingRunCensus search(f,*max_element(bound+s,bound+s+f)-5,1,9);
        search.prefix_search=string(argv[1])!="--nine-control-singletons";
        if (!search.prefix_search) search.support_cap=search.k+6;
        search.required_singletons=s;search.run();
        return 0;
    }
    if (argc==4 && (string(argv[1])=="--nine-wide-gaps" || string(argv[1])=="--nine-prefixes" || string(argv[1])=="--nine-control")) {
        int fixed=stoi(argv[2]),minimum=stoi(argv[3]);
        if (fixed<1 || fixed>4 || minimum<2 || minimum>5) return 2;
        MovingRunCensus search(fixed,fixed==4?37:35,minimum,9);
        search.prefix_search=string(argv[1])=="--nine-prefixes";
        if (string(argv[1])=="--nine-control") search.support_cap=minimum*(9-fixed)+2;
        search.run();
        return 0;
    }
    if (argc==2 && string(argv[1])=="--nine-four-gaps") {
        MovingRunCensus(4,43,1,9).run();
        return 0;
    }
    if (argc==3 && string(argv[1])=="--eight-gaps") {
        int fixed=stoi(argv[2]);
        if (fixed!=2 && fixed!=3) return 2;
        MovingRunCensus(fixed,35,1,8).run();
        return 0;
    }
    if (argc < 2 || argc > 4)
        return 2;
    int f = stoi(argv[1]);
    int high = argc >= 3 ? stoi(argv[2]) : 31;
    bool bound_ok = high == 31 || high == 37 || (f == 2 && high == 59) ||
                    (f == 3 && high == 63);
    bool mobile = argc == 4 && string(argv[3]) == "moving-singleton";
    if (argc == 4 && !mobile)
        return 2;
    if (f < 1 || f > 3 || (mobile ? (high < 0 || high > 79) : !bound_ok))
        return 2;
    MovingRunCensus c(f, high, mobile ? 1 : 2);
    c.run();
}
#endif
