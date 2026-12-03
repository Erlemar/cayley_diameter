// Enumerate reduced pairwise-crossing matchings and test fixed-count gathers.
// Input charges are generated independently from the nine-site word metric.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using List = std::vector<int>;

struct ChargeTable {
    std::array<List,9> values;
    explicit ChargeTable(const char* file) {
        std::ifstream in(file);
        int size=3;
        for (auto& row:values) {
            row.resize(size);
            for (int& v:row) if (!(in>>v)) throw std::runtime_error("Incomplete gathering table");
            size*=3;
        }
    }
};

List least_order(const List& input) {
    List best=input, candidate=input;
    for (int sense=0;sense<2;++sense) {
        for (std::size_t i=0;i<input.size();++i) {
            best=std::min(best,candidate);
            std::rotate(candidate.begin(),candidate.begin()+1,candidate.end());
        }
        std::reverse(candidate.begin(),candidate.end());
    }
    return best;
}

struct Test {
    List front,back;
    static int lookup(const ChargeTable& costs, const List& cuts, const List& prefix) {
        int key=0;
        for (std::size_t j=1;j<cuts.size();++j) {
            int d=prefix[cuts[j]]-prefix[cuts[j-1]];
            key=3*key+(d<0 ? d+3 : d);
        }
        return costs.values[cuts.size()-2][key];
    }
    bool passes(const ChargeTable& c,const List& prefix,int limit) const {
        int a=lookup(c,front,prefix);
        return a<=limit && a+lookup(c,back,prefix)<=limit;
    }
};

// At rank j the two cuts can be placed independently among their fixed sites.
// In a list of boundary indices, consecutive differences are moving-run lengths.
std::vector<Test> tests(const List& population) {
    int r=int(population.size())/2;
    std::vector<Test> out;
    for (int j=0;j<r;++j) {
        for (int a=0;a<=population[j];++a) for (int b=0;b<=population[j+r];++b) {
            List u{j},v{j+r};
            u.insert(u.end(),a,j);
            v.insert(v.end(),population[j+r]-b,j+r);
            for (int h=1;h<r;++h) {
                u.insert(u.end(),population[j+h],j+h);
                v.insert(v.end(),population[(j+r+h)%(2*r)],j+r+h);
            }
            u.insert(u.end(),b,j+r);
            v.insert(v.end(),population[j]-a,j+2*r);
            u.push_back(j+r);v.push_back(j+2*r);
            if (u.size()<=10 && v.size()<=10) out.push_back({u,v});
        }
    }
    // Three or six fixed sites have uniformly small charges.
    auto priority=[](const Test& t) {
        constexpr int worst[]{0,28,22,6,28,26,12,30,32};
        return worst[t.front.size()-2]+worst[t.back.size()-2];
    };
    std::stable_sort(out.begin(),out.end(),[&](const Test& a,const Test& b){
        return priority(a)<priority(b);
    });
    return out;
}

struct Census {
    int f, minimum;
    const ChargeTable& costs;
    std::set<List> remaining;
    std::uint64_t base=0,typed=0,passed=0;
    Census(int fixed,const ChargeTable& c):f(fixed),minimum((21-fixed)/2),costs(c) {}

    static List gaps(const List& colors,const List& lengths) {
        int r=int(lengths.size());
        List g;
        for (int i=0;i<2*r;++i) {
            g.insert(g.end(),colors[i],0);
            if (g.empty()) continue;
            g.back()+=lengths[i%r];
        }
        // Moving sites before the first fixed site belong to the final gap.
        for (int i=0;!colors[i];++i) g.back()+=lengths[i%r];
        return least_order(g);
    }

    bool covered(const std::vector<Test>& checks,const List& lengths,List& prefix) const {
        int r=int(lengths.size());
        for (int j=0;j<3*r;++j) prefix[j+1]=(prefix[j]+lengths[j%r])%3;
        int limit=f*f/4+4-2*(prefix[r]!=0);
        for (const auto& test:checks) if (test.passes(costs,prefix,limit)) return true;
        return false;
    }

    void lengths(const List& color) {
        if (least_order(color)!=color) return;
        int r=int(color.size())/2;
        auto checks=tests(color);
        List ds(r,1),prefix(3*r+1);
        do {
            if (std::accumulate(ds.begin(),ds.end(),0)>minimum+2) {
                ++typed;
                if (covered(checks,ds,prefix)) ++passed;
                else remaining.insert(gaps(color,ds));
            }
            int j=r-1;
            while (j>=0 && ds[j]==3) ds[j--]=1;
            if (j<0) break;
            ++ds[j];
        } while (true);
    }

    void colors(List& u,int i,int left) {
        int r=int(u.size())/2;
        if (i==r) {
            if (left==0) lengths(u);
            return;
        }
        for (int count=1;count<=left-(r-i-1);++count)
            for (int a=0;a<=count;++a) {
                u[i]=a;u[i+r]=count-a;colors(u,i+1,left-count);
            }
    }

    void small(List& g,int j,int left,int k) {
        if (j+1<f) {
            for (int a=0;a<=left;++a) {g[j]=a;small(g,j+1,left-a,k);}
            return;
        }
        g[j]=left;
        if (least_order(g)!=g) return;
        ++base;
        List cells(2*k),ds(k,1),prefix(3*k+1);
        int pos=0;
        for (int d:g) {++cells[pos%(2*k)];pos+=d;}
        if (!covered(tests(cells),ds,prefix)) remaining.insert(g);
    }
    void run() {
        List g(f);
        for (int k=minimum;k<=minimum+2;++k) small(g,0,2*k,k);
        for (int r=1;r<=f;++r) {
            List color(2*r);
            colors(color,0,f);
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    int fixed=std::stoi(argv[1]);
    if (fixed<4 || fixed>11) return 2;
    ChargeTable table(argv[2]);
    Census c(fixed,table);
    c.run();
    std::ofstream out(argv[3]);
    if (!out) throw std::runtime_error("Cannot save remaining gap lists");
    for (const auto& g:c.remaining) {
        for (std::size_t j=0;j<g.size();++j) out<<(j?" ":"")<<g[j];
        out<<'\n';
    }
    std::cout<<"Fixed sites "<<fixed<<" small representatives "<<c.base
             <<" normalized lengths "<<c.typed<<" passed "<<c.passed
             <<" remaining distinct lists "<<c.remaining.size()<<'\n';
}
