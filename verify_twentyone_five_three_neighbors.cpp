// Count one-turn neighbors of two fixed increasing rank intervals, with no straight four.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

using Vector = std::vector<int>;
using Pair = std::array<std::int64_t,2>;

int circular(int x,int n) { return (x%n+n)%n; }
int pop(int mask) { return __builtin_popcount(unsigned(mask)); }

std::set<Vector> normalized_shapes(int n,int first,int second) {
    std::set<Vector> shapes;
    for (int start=first;start<=n-second;++start) {
        Vector sorted;
        for (int i=0;i<first;++i) sorted.push_back(i);
        for (int i=0;i<second;++i) sorted.push_back(start+i);
        for (int site=0;site<n;++site) for (int direction:{-1,1}) {
            Vector shape=sorted;
            for (int &x:shape) {
                int j=circular(x-site,n);
                if (j<4) x=(site+circular(j+direction,4))%n;
            }
            int origin=shape[0];
            for (int &x:shape) x=circular(x-origin,n);
            shapes.insert(shape);
        }
    }
    return shapes;
}

int append_run(int last,int tail,int value,int n) {
    return value==(last+1)%n ? tail+1 : 1;
}

bool contains_run(const Vector& tokens,int width=4) {
    int n=int(tokens.size());
    for (int i=0;i<n;++i) if (tokens[i]>=0) {
        bool four=true;
        for (int j=1;j<width;++j)
            four=four && tokens[(i+j)%n]==(tokens[i]+j)%n;
        if (four) return true;
    }
    return false;
}

Pair literal(Vector tokens,int forbidden=4) {
    int n=int(tokens.size());
    Vector missing,holes;
    for (int i=0;i<n;++i) {
        if (tokens[i]<0) holes.push_back(i);
        if (std::find(tokens.begin(),tokens.end(),i)==tokens.end()) missing.push_back(i);
    }
    Pair counts{};
    do {
        for (int i=0;i<int(holes.size());++i) tokens[holes[i]]=missing[i];
        if (contains_run(tokens,forbidden)) continue;
        int parity=0;
        for (int i=0;i<n;++i) for (int j=0;j<i;++j) parity^=tokens[j]>tokens[i];
        ++counts[parity];
    } while (std::next_permutation(missing.begin(),missing.end()));
    return counts;
}

struct Exterior {
    Vector tokens,holes,free_rank,seen_fixed,free_mask;
    std::vector<Pair> memo;
    int n,full,limit,initial_tail=0;
    bool cut_is_broken=false;

    Exterior(Vector p,int forbidden):tokens(std::move(p)),n(int(tokens.size())),limit(forbidden-1) {
        // Start just after a forced break if one is available. Rotation is even at odd n.
        assert(n%2 && tokens[0]>=0);
        for (int i=0;i<n;++i) {
            const int prev=tokens[(i+n-1)%n];
            if (prev>=0 && tokens[i]>=0 && tokens[i]!=(prev+1)%n) {
                std::rotate(tokens.begin(),tokens.begin()+i,tokens.end());
                cut_is_broken=true;
                break;
            }
        }
        int known=0;
        for (int i=0;i<n;++i) {
            if (tokens[i]<0) { holes.push_back(i); seen_fixed.push_back(known); }
            else known|=1<<tokens[i];
        }
        for (int i=0;i<n;++i) if (!(known&(1<<i))) free_rank.push_back(i);
        assert(holes.size()==free_rank.size() && !holes.empty());
        full=(1<<free_rank.size())-1;
        free_mask.resize(full+1);
        for (int s=1;s<=full;++s)
            free_mask[s]=free_mask[s&(s-1)] | (1<<free_rank[__builtin_ctz(unsigned(s))]);
        memo.resize((full+1)*n*limit);
        holes.push_back(n);
    }

    Pair finish(int used,int last,int tail) {
        if (used==full) return {append_run(last,tail,tokens[0],n)==initial_tail,0};
        Pair& result=memo[(used*n+last)*limit+tail-1];
        if (result[0]>=0) return result;
        result={0,0};
        const int depth=pop(used), prefix=seen_fixed[depth]|free_mask[used];
        for (int available=full^used;available;available&=available-1) {
            int bit=available&-available;
            int rank=free_rank[__builtin_ctz(unsigned(bit))];
            int length=append_run(last,tail,rank,n), sign=pop(prefix>>(rank+1))%2;
            int seen=prefix|(1<<rank);
            for (int i=holes[depth]+1;length<=limit && i<holes[depth+1];++i) {
                int x=tokens[i];
                length=append_run(rank,length,x,n);
                sign^=pop(seen>>(x+1))%2;
                seen|=1<<x;
                rank=x;
            }
            if (length>limit) continue;
            Pair child=finish(used|bit,rank,length);
            result[0]+=child[sign];
            result[1]+=child[1-sign];
        }
        return result;
    }

    Pair count() {
        Pair total{};
        for (initial_tail=1;initial_tail<=(cut_is_broken?1:limit);++initial_tail) {
            std::fill(memo.begin(),memo.end(),Pair{-1,0});
            int tail=initial_tail, sign=0, seen=1<<tokens[0];
            for (int i=1;tail<=limit && i<holes[0];++i) {
                tail=append_run(tokens[i-1],tail,tokens[i],n);
                sign^=pop(seen>>(tokens[i]+1))%2;
                seen|=1<<tokens[i];
            }
            if (tail>limit) continue;
            Pair value=finish(0,tokens[holes[0]-1],tail);
            total[0]+=value[sign];
            total[1]+=value[1-sign];
        }
        return total;
    }
};

void census(int n,int first,int second,int second_rank,bool direct,int forbidden=4) {
    auto shapes=normalized_shapes(n,first,second);
    Pair total{};
    int possible=0;
    for (const auto& shape:shapes) {
        Vector p(n,-1);
        for (int i=0;i<first;++i) p[shape[i]]=i;
        for (int i=0;i<second;++i) p[shape[first+i]]=second_rank+i;
        if (contains_run(p,forbidden)) {
            if (direct) assert(literal(p,forbidden)==Pair{});
            continue;
        }
        ++possible;
        Pair result=Exterior(p,forbidden).count();
        if (direct) assert(result==literal(p,forbidden));
        for (int sign:{0,1}) total[sign]+=n*result[sign];
    }
    std::int64_t factorial=1;
    for (int i=2;i<=n-first-second;++i) factorial*=i;
    const auto even_family=n*factorial/2*std::int64_t(shapes.size());
    const char* run=forbidden==4?"four":"triple";
    std::cout<<"Sites "<<n<<" rank intervals "<<first<<" and "<<second<<" at "<<second_rank
             <<" normalized shapes "<<shapes.size()<<" without a forced "<<run<<' '<<possible
             <<" all even "<<even_family<<" without any straight "<<run<<" even "<<total[0]<<" odd "<<total[1]<<std::endl;
    if (n==21 && first==5 && second==3) {
        assert(shapes.size()==312 && even_family==20399720140800LL);
        const std::array<Pair,7> expected{{
            {8274207902310LL,8274207908232LL},{7960474330536LL,7960474333182LL},
            {7952489924442LL,7952489924904LL},{7954729092156LL,7954729093710LL},
            {7954628068254LL,7954628072580LL},{7954621338951LL,7954621342479LL},
            {7954622418309LL,7954622419275LL}}};
        int representative=std::min(second_rank,23-second_rank);
        assert(possible==(representative==5?138:144) && total==expected.at(representative-5));
    }
}

void witness() {
    Vector p{13,10,11,12,14,18,16,17,15,19,3,0,1,2,20,4,5,9,7,8,6};
    assert(!contains_run(p));
    Vector shape;
    for (int rank:{0,1,2,3,4,11,12,13}) shape.push_back(circular(p[rank]-p[0],21));
    assert(normalized_shapes(21,5,3).count(shape));
    int maximum=0;
    for (int width=0;width<21;++width) {
        int footrule=0,inversions=0;
        for (int i=0;i<21;++i) {
            int x=circular(p[i]-width,21);
            footrule+=std::abs(x-i);
            for (int j=0;j<i;++j) inversions+=circular(p[j]-width,21)>x;
        }
        maximum=std::max(maximum,width*(21-width)-footrule+inversions);
    }
    assert(maximum==104);
    const std::array<int,36> word{-12,15,14,-2,5,4,-8,-16,3,20,13,-10,2,20,19,-5,1,-11,
                                  18,-7,-12,1,-14,-15,-16,13,10,-17,9,-19,8,6,-20,4,-17,-17};
    for (int move:word) {
        const int start=std::abs(move)-1;
        auto old=p;
        for (int i=0;i<4;++i)
            p[(start+i)%21]=old[(start+circular(i+(move>0?1:-1),4))%21];
    }
    assert(std::is_sorted(p.begin(),p.end()));
}

int main(int argc,char** argv) {
#ifdef NDEBUG
    std::cerr<<"Enable assertions.\n";
    return 2;
#endif
    if (argc==2 && std::string(argv[1])=="--four-four") {
        for(int forbidden:{3,4}) {
            census(11,4,4,4,true,forbidden);
            census(11,4,4,6,true,forbidden);
            census(13,4,4,8,true,forbidden);
            for (int r=4;r<=17;++r) census(21,4,4,r,false,forbidden);
        }
        return 0;
    }
    if (argc!=1) return 2;
    census(9,3,2,4,true);
    census(11,3,3,5,true);
    census(13,4,3,7,true);
    witness();
    for (int r=5;r<=18;++r) census(21,5,3,r,false);
}
