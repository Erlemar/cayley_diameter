// Enumerate the nearest-reflection adjacent radius at a prescribed circular footrule.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef REFLECTED_TRAVEL_SIZE
#define REFLECTED_TRAVEL_SIZE 21
#endif

namespace {
constexpr int n=REFLECTED_TRAVEL_SIZE, half=n/2;
static_assert(n%2==1 && n<=21);
using Board=std::array<int,n>;
using Pair=std::array<std::int64_t,2>;

struct Partition {
    std::array<int,half+1> count{};
    int sites=0;
};

void partitions(std::vector<std::vector<Partition>>& table,Partition& parts,int sum,int least) {
    table[sum].push_back(parts);
    if (parts.sites==n) return;
    for (int j=least;j<=half && sum+j<int(table.size());++j) {
        ++parts.count[j];++parts.sites;
        partitions(table,parts,sum+j,j);
        --parts.count[j];--parts.sites;
    }
}

int exact_zero_blocks(const std::array<int,2*n+1>& histogram,int count_pairs) {
    std::vector<int> terms,frequency,stride;
    int size=1,nontrivial=0;
    for(int i=1;i<=n;++i){
        int diff=histogram[n+i]-histogram[n-i];
        if(!diff)continue;
        terms.push_back(diff>0?i:-i);frequency.push_back(std::abs(diff));
        stride.push_back(size);size*=1+std::abs(diff);nontrivial+=std::abs(diff);
    }
    if(!nontrivial)return count_pairs;
    std::vector<unsigned char> best(size);
    for(int state=1;state<size;++state){
        int sum=0,m=0;
        for(unsigned j=0;j<terms.size();j++){
            int k=(state/stride[j])%(frequency[j]+1);
            if(!k)continue;
            sum+=k*terms[j];m=std::max(m,int(best[state-stride[j]]));
        }
        best[state]=m+(sum==0);
    }
    return count_pairs+best.back();
}

// A balanced periodic lift has at most F-s+c inversions per period. Every
// nontrivial cycle uses both signs, and a two-cycle uses opposite equal lengths.
int radius_bound(const Board& displacements,int winding,int cutoff,bool zero_blocks) {
    int best=n*n;
    for (int step=0;step<n;++step) {
        int offset=winding+(step%2 ? -(step+1)/2 : step/2);
        int wraps=winding-offset;
        std::array<int,2*n+1> freq{};
        int travel=0,positive=0,negative=0;
        for (int j=0;j<n;++j) {
            int x=displacements[j]-offset;
            if (wraps>0 && j>=n-wraps) x-=n;
            if (wraps<0 && j<-wraps) x+=n;
            assert(std::abs(x)<=n);
            ++freq[n+x];travel+=std::abs(x);
            positive+=x>0;negative+=x<0;
        }
        int support=positive+negative,pairs=0;
        for (int j=1;j<=n;++j) pairs+=std::min(freq[n-j],freq[n+j]);
        int cycles=std::min({positive,negative,(support+pairs)/3});
        // Pairing opposite entries leaves at least one further block if any entries remain.
        // Compute the exact maximum only when that interval straddles the cutoff.
        if (zero_blocks && travel-support+cycles>=cutoff &&
            travel-support+pairs+(2*pairs<support)<cutoff)
            cycles=exact_zero_blocks(freq,pairs);
        best=std::min(best,travel-support+cycles);
        if (best<cutoff) break;
    }
    return best;
}

int minimum_variance(const Board& histogram) {
    int sum=0,squared=0;
    for (int j=0;j<n;++j) {sum+=j*histogram[j];squared+=j*j*histogram[j];}
    assert(sum%n==0);
    int best=squared-sum*(sum/n);
    for (int j=0;j+1<n;++j) {
        squared+=n*(2*j+n)*histogram[j];
        sum+=n*histogram[j];
        best=std::min(best,squared-sum*(sum/n));
    }
    return best;
}

struct Enumeration {
    int length;
    std::array<int,2> cutoff;
    std::ofstream& leaves;
    Board board{},step{},remaining{};
    int kinds=0,variance=0,upper=0;
    Pair rooted{},rooted_far{},realized{},far{};
    Pair written{};
    std::array<int,2> maximum{-1,-1};

    void accept() {
        int inversions=0,squared=0;
        for (int i=0;i<n;++i) {
            squared+=(board[i]-i)*(board[i]-i);
            for (int j=0;j<i;++j) inversions+=board[j]>board[i];
        }
        assert((variance-squared)%n==0);
        int radius=inversions+(variance-squared)/n,sign=inversions%2;
        assert(0<=radius && radius<=upper && radius%2==sign);
        ++rooted[sign];
        maximum[sign]=std::max(maximum[sign],radius);
        if (radius<cutoff[sign]) return;
        ++rooted_far[sign];++written[sign];
        leaves<<length;
        for (int v:board) leaves<<' '<<(n-v)%n;
        leaves<<'\n';
    }

    // Within each cycle start at its smallest site. The first has a prescribed
    // outgoing length at site zero. Later cycle minima increase strictly.
    void follow(int at,int root,int next_root,unsigned used,int left) {
        if (at==root) {
            if (left==0) {accept();return;}
            for (int start=next_root;start<n;++start) {
                if (used&(1u<<start)) continue;
                for (int j=0;j<kinds;++j) {
                    int y=(start+step[j]+n)%n;
                    if (!remaining[j] || y<=start || (used&(1u<<y))) continue;
                    --remaining[j];board[start]=y;
                    follow(y,start,start+1,used|(1u<<start)|(1u<<y),left-1);
                    board[start]=start;++remaining[j];
                }
            }
            return;
        }
        for (int j=0;j<kinds;++j) {
            int y=(at+step[j]+n)%n;
            if (!remaining[j] || (y!=root && (y<root || (used&(1u<<y))))) continue;
            --remaining[j];board[at]=y;
            follow(y,root,next_root,used|(1u<<y),left-1);
            board[at]=at;++remaining[j];
        }
    }

    void histogram(const Board& ds,int bound) {
        Board freq{};int support=0;
        for (int x:ds) {++freq[(x+n)%n];support+=x!=0;}
        assert(support>0);
        variance=minimum_variance(freq);upper=bound;kinds=0;
        for (int i=1;i<n;++i) if (freq[i]) {
            step[kinds]=i<=half?i:i-n;remaining[kinds++]=freq[i];
        }
        int first=int(std::min_element(remaining.begin(),remaining.begin()+kinds)-remaining.begin());
        int frequency=remaining[first],target=(step[first]+n)%n;
        rooted={};rooted_far={};
        for (int i=0;i<n;++i) board[i]=i;
        --remaining[first];board[0]=target;
        follow(target,0,1,1u|(1u<<target),support-1);
        ++remaining[first];
        for (int sign=0;sign<2;++sign) {
            assert(n*rooted[sign]%frequency==0 && n*rooted_far[sign]%frequency==0);
            realized[sign]+=n*rooted[sign]/frequency;
            far[sign]+=n*rooted_far[sign]/frequency;
        }
    }
};

void level(int length,const std::array<int,2>& cutoff,std::ofstream& leaves,
           const std::vector<std::vector<Partition>>& parts,bool zero_blocks) {
    int floor=std::min(cutoff[0],cutoff[1]);
    std::int64_t total=0,retained=0;
    Enumeration search{length,cutoff,leaves};
    for (int w=0;w*n<=length;++w) {
        if ((length-w*n)%2) continue;
        for (const auto& pos:parts[(length+w*n)/2]) {
            for (const auto& neg:parts[(length-w*n)/2]) {
                if (pos.sites+neg.sites>n) continue;
                ++total;
                if (!w && length-std::max(pos.sites,neg.sites)<floor) continue;
                Board ds{};int j=0;
                for (int x=half;x>=1;--x) for (int t=0;t<neg.count[x];++t) ds[j++]=-x;
                j+=n-pos.sites-neg.sites;
                for (int x=1;x<=half;++x) for (int t=0;t<pos.count[x];++t) ds[j++]=x;
                assert(j==n);
                int cap=radius_bound(ds,w,floor,zero_blocks);
                if (cap<floor) continue;
                ++retained;search.histogram(ds,cap);
            }
        }
    }
    std::cout<<length<<' '<<total<<' '<<retained;
    for (const auto counts:{search.realized,search.far,search.written})
        for (auto value:counts) std::cout<<' '<<value;
    for (int value:search.maximum) std::cout<<' '<<value;
    std::cout<<std::endl;
}
}

int main(int argc,char** argv) {
    const bool zero_blocks=argc==7 && std::string(argv[6])=="--zero-blocks";
    if (argc!=6 && !zero_blocks) return 2;
    int low=std::stoi(argv[1]),high=std::stoi(argv[2]);
    std::array<int,2> cutoff{std::stoi(argv[3]),std::stoi(argv[4])};
    if (low<0 || high<low || high>n*half || std::min(cutoff[0],cutoff[1])<1) return 2;
    std::ofstream leaves(argv[5]);
    if (!leaves) return 1;
    std::vector<std::vector<Partition>> parts(high+1);
    Partition part;
    partitions(parts,part,0,1);
    for (int l=low;l<=high;++l) level(l,cutoff,leaves,parts,zero_blocks);
    leaves.close();
    return leaves?0:1;
}
