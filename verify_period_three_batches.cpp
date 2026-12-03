// Read the finite charts emitted by verify_period_three.py and certify both stable gatherings.
// Compile with C++17 and run from this directory, which contains the three price/word files.
#include "stable_residue_bounds.hpp"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>

namespace {
using List = std::vector<int>;
constexpr int infinity = 1000000;

int modulo(int v, int n) { return (v%n+n)%n; }

int inversions(const List& order) {
    int result=0;
    for (int i=0;i<int(order.size());++i)
        for (int j=0;j<i;++j) result+=order[j]>order[i];
    return result;
}

int verify_word(List order, std::istream& input) {
    int move, length=0;
    while (input>>move) {
        int i=std::abs(move)-1;
        if (i<0 || i+4>int(order.size())) throw std::logic_error("Nonlinear letter in local word");
        std::rotate(order.begin()+i,order.begin()+i+(move>0?1:3),order.begin()+i+4);
        ++length;
    }
    if (!input.eof()) throw std::logic_error("Invalid local word");
    for (int i=0;i<int(order.size());++i)
        if (order[i]!=i) throw std::logic_error("Wrong endpoint in local bank");
    return length;
}

struct Removed {
    List tree;
    explicit Removed(int n) : tree(n+1,0) {}
    int before(int i) const {
        int result=0;
        for (;i>0;i-=i&-i) result+=tree[i];
        return result;
    }
    void add(int i) {
        for (++i;i<int(tree.size());i+=i&-i) ++tree[i];
    }
};

struct Prices {
    wrapped4_stable::ResidueBounds residues{"stable_residue_bounds.txt"};
    std::map<std::string,int> batches, padded;
    int longest=0;

    Prices() {
        std::ifstream words("period_three_batches.txt"), pads("period_three_padding.txt");
        if (!words || !pads) throw std::runtime_error("Missing period-three word bank");
        std::string line;
        while (std::getline(words,line)) {
            auto split=line.find('|');
            if (split==std::string::npos) throw std::logic_error("Missing batch delimiter");
            std::istringstream shape(line.substr(0,split)), path(line.substr(split+1));
            List order;
            int value;
            while (shape>>value) order.push_back(value);
            int e=3*verify_word(order,path)-inversions(order);
            for (int k=3;k<=int(order.size());k+=3) {
                if (order.front()>=k || order.back()>=k) continue;
                List blanks;
                std::string positions(k,0);
                for (int i=0;i<int(order.size());++i) {
                    if (order[i]<k) positions[order[i]]=char(i);
                    else blanks.push_back(order[i]);
                }
                if (!std::is_sorted(blanks.begin(),blanks.end())) continue;
                auto old=batches.find(positions);
                if (old==batches.end() || e<old->second) batches[positions]=e;
                longest=std::max(longest,k);
            }
        }
        std::map<std::string,std::set<int>> placements;
        while (std::getline(pads,line)) {
            std::istringstream row(line);
            std::string symbols,key;
            int at;
            if (!(row>>symbols>>at) || symbols.empty() || at<0 || at+symbols.size()>12)
                throw std::logic_error("Invalid twelve-site padding");
            List p(12),shape;
            std::iota(p.begin(),p.end(),0);
            for (char ch:symbols) {
                int v=ch>='a'?ch-'a'+10:ch-'0';
                if (v<0 || v>=int(symbols.size())) throw std::logic_error("Invalid padded rank");
                p[at+shape.size()]=at+v;
                shape.push_back(v);
                key.push_back(char(v));
            }
            int e=3*verify_word(p,row)-inversions(shape);
            padded[key]=std::max(padded[key],e);
            if (!placements[key].insert(at).second) throw std::logic_error("Repeated padding");
        }
        for (const auto& [key,positions]:placements)
            if (positions.size()!=13-key.size()) throw std::logic_error("Incomplete padding bank");
    }

    int padding_cost(const List& positions) const {
        const int k=positions.size();
        if (k>12) return infinity;
        List order(k);
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a,int b){return positions[a]<positions[b];});
        std::string terminal;
        int previous=-1, blank=k;
        for (int i:order) {
            int gap=(positions[i]-previous-1)%3;
            if (previous<0 && k%3==0) gap=0;
            if (terminal.size()+gap+1>12) return infinity;
            for (int j=0;j<gap;++j) terminal.push_back(char(blank++));
            terminal.push_back(char(i));
            previous=positions[i];
        }
        auto found=padded.find(terminal);
        return found==padded.end()?infinity:found->second;
    }

    int gather(const List& places,int n,bool use_padding) const {
        const int count=places.size();
        Removed initial(n),removed(n);
        List advance, best(count+1,infinity);
        for (int p:places) {
            advance.push_back(p-initial.before(p));
            initial.add(p);
        }
        best[0]=0;
        for (int j=0;j<count;++j) {
            List positions;
            int code=0,low=n,high=-1;
            for (int k=1;k<=longest && j+k<=count;++k) {
                const int p=places[j+k-1],v=p-removed.before(p);
                positions.push_back(v);
                low=std::min(low,v);
                high=std::max(high,v);
                int e=infinity;
                if (k<=7) {
                    code=3*code+advance[j+k-1]%3;
                    e=residues.values[k][code];
                }
                if (k%3==0 && high-low<128) {
                    if (high-low==k-1 && std::is_sorted(positions.begin(),positions.end())) e=0;
                    std::string key;
                    for (int offset:positions) key.push_back(char(offset-low));
                    auto found=batches.find(key);
                    if (found!=batches.end()) e=std::min(e,found->second);
                }
                if (use_padding) e=std::min(e,padding_cost(positions));
                best[j+k]=std::min(best[j+k],best[j]+e);
            }
            removed.add(places[j]);
        }
        return best.back();
    }
};

bool certify(const Prices& price,int m,const List& shift,int b,bool use_padding) {
    const int n=3*m, cap=(n*n/4+4)/3;
    for (int rot=0;rot<3;++rot) {
        List sigma(n),inverse(n),fixed;
        int positive=0,footrule=0;
        for (int i=0;i<n;++i) {
            sigma[i]=modulo(i+shift[(rot+i)%3],n);
            inverse[sigma[i]]=i;
            positive+=sigma[i]>i;
            footrule+=std::abs(sigma[i]-i);
            if (sigma[i]==i) fixed.push_back(i);
        }
        int quota=b-positive;
        if (quota<0 || quota>int(fixed.size())) throw std::logic_error("Infeasible ordinary chart");
        const int adjacent=b*(n-b)-footrule+inversions(sigma);
        const int budget=3*(cap-((cap-adjacent)&1)+2)-1-adjacent;
        std::set<std::string> tried;
        for (int step:{2,4,1,3,6,8,12}) {
            for (int start=0;start<(use_padding?step:std::min(step,3));++start) {
                for (int reverse=0;reverse<2;++reverse) {
                    std::string selected(n,0);
                    for (int i=0;i<n;++i) selected[i]=sigma[i]>i;
                    int remaining=quota;
                    for (int j=0;j<step && remaining;++j) {
                        for (int h=(j+start)%step;h<int(fixed.size()) && remaining;h+=step) {
                            selected[fixed[reverse?fixed.size()-1-h:h]]=1;
                            --remaining;
                        }
                    }
                    if (!tried.insert(selected).second) continue;
                    List front,back;
                    for (int i=0;i<n;++i) {
                        if (selected[inverse[i]]) front.push_back(inverse[i]);
                        if (!selected[i]) back.push_back(sigma[i]);
                    }
                    int first=price.gather(front,n,use_padding);
                    if (first<=budget && first+price.gather(back,n,use_padding)<=budget) return true;
                }
            }
        }
    }
    return false;
}
}

int main() {
    Prices price;
    int m,b,total=0,second=0;
    List shift(3);
    while (std::cin>>m>>shift[0]>>shift[1]>>shift[2]>>b) {
        ++total;
        if (certify(price,m,shift,b,false)) continue;
        ++second;
        if (!certify(price,m,shift,b,true)) throw std::logic_error("Uncovered period-three input");
    }
    if (!std::cin.eof() || total!=53317) throw std::logic_error("Incomplete finite list");
    std::cout<<"Verified "<<total<<" charts, including "<<second<<" using the padded local bank.\n";
}
