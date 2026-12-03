// Enumerate the relative orders after deleting all stationary ordered triples.
#include <algorithm>
#include <array>
#include <string>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <vector>

template<int Singles> struct Layout {
    std::vector<int> triples;
    std::array<int, Singles> singletons{};
};

template<int Singles> std::vector<Layout<Singles>> layouts(int triples) {
    std::vector<Layout<Singles>> result;
    const int items = triples + Singles;
    for (int mask = 0; mask < (1 << items); ++mask) {
        if (__builtin_popcount(unsigned(mask)) != Singles) continue;
        Layout<Singles> layout;
        int position = 0;
        int single = 0;
        for (int i = 0; i < items; ++i) {
            if (mask & (1 << i)) {
                layout.singletons[single++] = position++;
            } else {
                layout.triples.push_back(position);
                position += 3;
            }
        }
        result.push_back(layout);
    }
    return result;
}

template<int Singles> void enumerate(const Layout<Singles>& source, const Layout<Singles>& target,
                                  const std::array<int, Singles>& order, int low, int high) {
    const int count = static_cast<int>(source.triples.size());
    const int n = 3*count + Singles;
    std::vector<int> image(n);
    int foot = 0;
    int singles_moved = 0;
    for (int i = 0; i < Singles; ++i) {
        const int a = source.singletons[i], b = target.singletons[order[i]];
        image[a] = b;
        foot += std::abs(a-b);
        singles_moved += a != b;
    }

    // These disjoint local contributions are lower bounds for twice the defect.
    auto extend = [&](auto&& self, int i, int used, int lower, int travel) -> void {
        if (lower + 5*(count-i) > 2*high) return;
        if (i == count) {
            int inversions = 0;
            for (int a = 0; a < n; ++a)
                for (int b = a+1; b < n; ++b) inversions += image[a] > image[b];
            if (travel-inversions < low || travel-inversions > high) return;
            std::cout << count;
            for (int a : source.singletons) std::cout << ' ' << a;
            for (int a = 0; a < n; ++a) std::cout << ' ' << image[a];
            std::cout << '\n';
            return;
        }
        for (int j = 0; j < count; ++j) {
            if (used & (1 << j)) continue;
            const int a = source.triples[i], b = target.triples[j];
            const int distance = std::abs(a-b);
            if (!distance) continue;
            const int local = distance == 1 ? 5 : distance == 2 ? 8 : 9;
            for (int z = 0; z < 3; ++z) image[a+z] = b+z;
            self(self, i+1, used | (1<<j), lower+local, travel+3*distance);
        }
    };
    extend(extend, 0, 0, singles_moved, foot);
}

template<int Singles> void census(int low,int high) {
    for (int k=0;k<=2*high/5;++k) {
        const auto choices=layouts<Singles>(k);
        for (const auto& source:choices) for (const auto& target:choices) {
            std::array<int,Singles> order{};
            for (int i=0;i<Singles;++i) order[i]=i;
            do {enumerate<Singles>(source,target,order,low,high);}
            while (std::next_permutation(order.begin(),order.end()));
        }
    }
}

// Target only requested five-label strata. Internal crossings of a translated
// triple number zero, two or three at displacement magnitude one, two or more.
using Parameter=std::array<int,4>; // defect, moving singles, positive triples, positive singles
struct FiveOrder {std::array<int,5> order;int inversions;};
void targeted_five(int k,const std::set<Parameter>& requested) {
    const auto choices=layouts<5>(k);
    std::vector<FiveOrder> permutations;
    std::array<int,5> o{0,1,2,3,4};
    do {
        int inv=0;
        for (int i=0;i<5;++i) for (int j=0;j<i;++j) inv+=o[j]>o[i];
        permutations.push_back({o,inv});
    } while (std::next_permutation(o.begin(),o.end()));
    std::vector<int> crossing_limit(k+1,-1);
    bool sign_types[6][6]{};
    for (auto [q,t,p,sp]:requested) {
        crossing_limit[p]=std::max(crossing_limit[p],q-std::max(3*p+sp,3*(k-p)+t-sp));
        sign_types[t][sp]=true;
    }
    std::vector<int> match(k);
    for (const auto& src:choices) for (const auto& dst:choices) {
        struct Singles {const FiveOrder* perm;int moving,positive,foot;};
        std::vector<Singles> allowed;
        for (const auto& item:permutations) {
            int t=0,sp=0,foot=0;
            for (int i=0;i<5;++i) {
                int d=dst.singletons[item.order[i]]-src.singletons[i];
                t+=d!=0;sp+=d>0;foot+=std::abs(d);
            }
            if (sign_types[t][sp]) allowed.push_back({&item,t,sp,foot});
        }
        if (allowed.empty()) continue;
        auto visit=[&](auto&& self,int i,int used,int positive,int crossings,int triple_term)->void {
            bool feasible=false;
            for (int p=positive;p<=positive+k-i;++p) if (crossing_limit[p]>=crossings) {feasible=true;break;}
            if (!feasible) return;
            if (i<k) {
                for (int j=0;j<k;++j) if (!(used&(1<<j))) {
                    int d=dst.triples[j]-src.triples[i],a=std::abs(d);
                    if (!a) continue;
                    match[i]=j;
                    int inv=__builtin_popcount(unsigned(used>>(j+1)));
                    self(self,i+1,used|(1<<j),positive+(d>0),crossings+(a==1?0:a==2?2:3),
                         triple_term+3*a-9*inv);
                }
                return;
            }
            int mixed[5][5]{};
            for (int a=0;a<5;++a) for (int b=0;b<5;++b) for (int j=0;j<k;++j)
                if ((src.singletons[a]<src.triples[j])!=(dst.singletons[b]<dst.triples[match[j]]))
                    mixed[a][b]+=3;
            for (const auto &s:allowed) {
                int q=triple_term+s.foot-s.perm->inversions;
                for (int a=0;a<5;++a) q-=mixed[a][s.perm->order[a]];
                if (!requested.count({q,s.moving,positive,s.positive})) continue;
                std::vector<int> image(3*k+5);
                for (int a=0;a<5;++a) image[src.singletons[a]]=dst.singletons[s.perm->order[a]];
                for (int j=0;j<k;++j) for (int z=0;z<3;++z) image[src.triples[j]+z]=dst.triples[match[j]]+z;
                std::cout<<k;
                for (int a:src.singletons) std::cout<<' '<<a;
                for (int y:image) std::cout<<' '<<y;
                std::cout<<'\n';
            }
        };
        visit(visit,0,0,0,0,0);
    }
}
int main(int argc,char** argv) {
    std::ios::sync_with_stdio(false);
    if (argc==1) {census<3>(0,19);return 0;}
    if (argc==2 && std::string(argv[1])=="--target-five") {
        int k,q,t,p,sp;std::map<int,std::set<Parameter>> by_count;
        while (std::cin>>k>>q>>t>>p>>sp) {
            if (k<0 || k>11 || q<6 || q>33 || t<0 || t>5 || p<0 || p>k || sp<0 || sp>t) return 2;
            by_count[k].insert({q,t,p,sp});
        }
        if (!std::cin.eof()) return 2;
        for (const auto& [count,params]:by_count) targeted_five(count,params);
        return 0;
    }
    if (argc!=4) return 2;
    const std::string mode=argv[1];
    int low=std::stoi(argv[2]),high=std::stoi(argv[3]);
    if (low<0 || high<low || high>33) return 2;
    if (mode=="--four") census<4>(low,high);
    else if (mode=="--five") census<5>(low,high);
    else return 2;
}
