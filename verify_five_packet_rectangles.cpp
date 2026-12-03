// Decide whether reduced adjacent rectangle exchanges sort a periodic list
// of marked packets with a specified total excess. Unmarked packets are triples.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
constexpr int maximum_groups=12;
using Row=std::array<int,maximum_groups>;
struct Bracket { int failed=-1, passed=10000; };
std::unordered_map<std::string,Bracket> cache;

int toll(int a,int b) {
    if (a==1 && b==1) return 14;
    int r=a*b%3;
    return 2*r+6*(r!=0 && std::min(a,b)==1);
}

bool fits(int n,const Row& targets,const Row& widths,int budget) {
    int minimum=*std::min_element(targets.begin(),targets.begin()+n);
    std::string key;
    for (int i=0;i<n;++i) {
        key.push_back(char(targets[i]-minimum));
        key.push_back(char(widths[i]));
    }
    auto &bounds=cache[key]; // Hash table rehashes preserve references to entries.
    if (budget<=bounds.failed) return false;
    if (budget>=bounds.passed) return true;
    bool ordered=true;
    for (int i=0;i<n;++i) if (targets[i]>=targets[(i+1)%n]+(i+1==n?n:0)) ordered=false;
    if (ordered) {bounds.passed=0;return true;}
    for (int paid=0;paid<=1;++paid) for (int start=0;start<n;++start) {
        Row ranks{},sizes{};
        for (int j=0;j<n;++j) {
            ranks[j]=targets[(start+j)%n]+(start+j>=n?n:0);
            sizes[j]=widths[(start+j)%n];
        }
        int high=ranks[0],left=0;
        for (int a=1;a<n;++a) {
            high=std::min(high,ranks[a-1]);left+=sizes[a-1];
            int right=0;
            for (int end=a+1;end<=n;++end) {
                if (ranks[end-1]>=high) break;
                right+=sizes[end-1];
                int cost=toll(left,right);
                if (cost>budget || (cost!=0)!=paid) continue;
                Row next=ranks,weights=sizes;
                std::rotate(next.begin(),next.begin()+a,next.begin()+end);
                std::rotate(weights.begin(),weights.begin()+a,weights.begin()+end);
                if (fits(n,next,weights,budget-cost)) {
                    bounds.passed=std::min(bounds.passed,budget);
                    return true;
                }
            }
        }
    }
    bounds.failed=std::max(bounds.failed,budget);
    return false;
}

struct Block {int width,target,sign;};
using Blocks=std::vector<Block>;

bool donor_word(const Blocks& marked,int bits,int width,int lower,int budget) {
    // Before the marked packets, both sides see the same retained donor prefix.
    // Use every division into at most three alternating winding bands, as in (385).
    for (int first:{0,1}) {
        int count=first?lower:width-lower;
        for (int a=0;a<=count;++a) {
            Row targets{},sizes{},flags{};
            int t=0;
            for (auto [len,flag]:std::array<std::pair<int,int>,3>{{{a,first},{width-count,1-first},{count-a,first}}}) {
                if (len) {targets[t]=t;sizes[t]=len;flags[t++]=flag;}
            }
            int n=t+int(marked.size());
            if (n>maximum_groups) throw std::runtime_error("too many marked groups");
            for (int j=0;j<int(marked.size());++j) {
                targets[t+j]=t+marked[j].target;sizes[t+j]=marked[j].width;
                flags[t+j]=(bits>>j)&1;
            }
            for (int j=0;j<n;++j) targets[j]-=n*flags[j];
            if (fits(n,targets,sizes,budget)) return true;
        }
    }
    return false;
}

bool rich(const Blocks& marked,int donors,int residue,int budget) {
    int forced=0,free=0;
    for (int i=0;i<int(marked.size());++i) {
        if (marked[i].sign>0) forced|=1<<i;
        if (!marked[i].sign) free|=1<<i;
    }
    for (int chosen=free;;chosen=(chosen-1)&free) {
        int bits=forced|chosen,quota=0;
        for (int i=0;i<int(marked.size());++i) if ((bits>>i)&1) quota+=marked[i].width;
        for (int d=0;d<=3*donors;d+=3) for (int e=(residue-quota%3+3)%3;e<=d;e+=3)
            if (donor_word(marked,bits,d,e,budget)) return true;
        if (!chosen) break;
    }
    return false;
}
}

#ifndef WRAPPED4_FIVE_RECTANGLE_LIBRARY
int main() {
    std::ios::sync_with_stdio(false);
    char mode;
    while (std::cin>>mode) {
        int n,budget;
        if (!(std::cin>>n>>budget) || n<1 || n>maximum_groups || budget<0) return 2;
        bool result=false;
        if (mode=='P') {
            Row ranks{},widths{};
            for (int j=0;j<n;++j) if (!(std::cin>>ranks[j]>>widths[j]) || widths[j]<=0) return 2;
            result=fits(n,ranks,widths,budget);
        } else if (mode=='E') {
            int donors,lower,bits=0;
            if (!(std::cin>>donors>>lower) || donors<0 || donors>3 || lower<0 || lower>3*donors) return 2;
            Blocks marked(n);
            std::vector<bool> used(n);
            for (int i=0;i<n;++i) {
                int flag;
                auto& b=marked[i];
                if (!(std::cin>>b.width>>b.target>>flag) || b.width<1 || b.target<0 || b.target>=n ||
                    used[b.target] || (flag!=0 && flag!=1)) return 2;
                used[b.target]=true;b.sign=flag;
                bits|=flag<<i;
            }
            result=donor_word(marked,bits,3*donors,lower,budget);
        } else if (mode=='G') {
            int donors,residue;
            if (!(std::cin>>donors>>residue) || donors<0 || donors>3 || residue<0 || residue>2) return 2;
            Blocks marked(n);
            std::vector<bool> used(n);
            for (auto &b:marked) {
                if (!(std::cin>>b.width>>b.target>>b.sign) || b.width<1 || b.width>3 ||
                    b.target<0 || b.target>=n || used[b.target] || std::abs(b.sign)>1) return 2;
                used[b.target]=true;
            }
            result=rich(marked,donors,residue,budget);
        } else return 2;
        std::cout<<int(result)<<'\n';
        if (cache.size()>850000) cache.clear();
    }
    return std::cin.eof()?0:2;
}
#endif
