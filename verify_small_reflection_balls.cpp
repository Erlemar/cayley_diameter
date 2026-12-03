// Exact two-sided membership in a ball of the wrapped four-cycle graph (up to 15 sites).
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

using Word=std::uint64_t;
struct Window {
    std::array<int,4> from{}, to{};
    Word keep=~Word(0);

    Word apply(Word p) const {
        Word q=p&keep;
        for(int k=0;k<4;++k) q|=((p>>from[k])&15)<<to[k];
        return q;
    }
};

std::vector<Window> wrapped_turns(int n) {
    std::vector<Window> turns;
    for(int start=0;start<n;++start) for(int direction:{1,3}) {
        Window move;
        for(int k=0;k<4;++k) {
            move.to[k]=4*((start+k)%n);
            move.from[k]=4*((start+(k+direction)%4)%n);
            move.keep&=~(Word(15)<<move.to[k]);
        }
        turns.push_back(move);
    }
    return turns;
}

int half_census(int n) {
    if(n<5 || n>10)return 2;
    const int a=n/2;
    auto factorial=[](int w) {
        int f=1;for(int i=2;i<=w;++i) f*=i;
        return f;
    };
    int required=factorial(a)*factorial(n-a), processed=0;
    const int total=factorial(n);
    Word identity=0;
    for(int i=0;i<n;++i)identity|=Word(i)<<(4*i);
    const auto turns=wrapped_turns(n);
    std::unordered_set<Word> seen{identity};
    seen.reserve(total);
    std::vector<Word> front{identity}, next;
    for(int depth=0;!front.empty();++depth) {
        int count=0;
        for(Word p:front) {
            bool preserves=true;
            for(int i=0;i<a && preserves;++i)preserves=((p>>(4*i))&15)<unsigned(a);
            count+=preserves;
        }
        std::cout<<"Half "<<n<<" distance "<<depth<<" boards "<<count<<" full "<<front.size()<<std::endl;
        required-=count;
        processed+=int(front.size());
        if(processed==total)break;
        next.clear();
        for(Word p:front)for(const auto& rotation:turns) {
            Word q=rotation.apply(p);
            if(seen.insert(q).second)next.push_back(q);
        }
        front.swap(next);
    }
    return required==0 && processed==total ? 0 : 1;
}

int main(int argc,char** argv) {
    if(argc!=3)return 2;
    if(std::string(argv[1])=="--half")return half_census(std::stoi(argv[2]));
    int n=std::stoi(argv[1]),budget=std::stoi(argv[2]);
    if(n<5 || n>15 || budget<1 || budget>16)return 2;
    int left=budget/2, right=budget-left;
    Word identity=0;
    for(int i=0;i<n;++i)identity|=Word(i)<<(4*i);
    const auto turns=wrapped_turns(n);
    std::unordered_set<Word> balls{identity};
    std::vector<Word> states{identity};
    std::size_t begin=0, count_left=1;
    for(int depth=1;depth<=right;++depth) {
        std::size_t end=states.size();
        for(std::size_t j=begin;j<end;++j) {
            Word p=states[j];
            for(const auto& rotation:turns) {
                Word next=rotation.apply(p);
                if(balls.insert(next).second)states.push_back(next);
            }
        }
        begin=end;
        if(depth==left)count_left=states.size();
    }
    std::cout<<"Balls "<<n<<' '<<budget<<' '<<count_left<<' '<<balls.size()<<std::endl;
    // Composition on the left relabels each nibble. Translate two labels per lookup.
    int first;
    while(std::cin>>first) {
        std::array<int,16> p{};
        p[0]=first;
        for(int i=1;i<n;++i)if(!(std::cin>>p[i]))return 2;
        int used=0;
        for(int i=0;i<n;++i) {
            if(p[i]<0 || p[i]>=n || (used&(1<<p[i])))return 2;
            used|=1<<p[i];
        }
        std::array<Word,256> translate{};
        for(int k=0;k<256;++k)translate[k]=p[k&15]+16*p[k>>4];
        bool reached=false;
        Word keep=(Word(1)<<(4*n))-1;
        for(std::size_t i=0;i<count_left && !reached;++i) {
            Word composed=0, value=states[i];
            for(int offset=0;offset<4*n;offset+=8,value>>=8)
                composed|=translate[value&255]<<offset;
            reached=balls.count(composed&keep);
        }
        std::cout<<"Within "<<reached<<' '<<first;
        for(int i=1;i<n;++i)std::cout<<' '<<p[i];
        std::cout<<std::endl;
    }
    return std::cin.eof()?0:2;
}
