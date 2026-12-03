// Check prescribed tight-ring destinations by circumference and mover count.
#define WRAPPED4_TIGHT_BINARY_LIBRARY
#include "verify_tight_ring_binary_returns.cpp"
#include <unordered_map>

namespace finite_rings {
using binary_returns::Machine;
using Mask = std::uint64_t;
using Profile = std::array<int,3>;
using PopulationTable = std::array<std::array<Profile,76>,76>;
using Counts = std::array<std::uint64_t,6>;

PopulationTable read_profiles(const std::string& file) {
    PopulationTable table{};
    std::ifstream input(file);
    for (int a=1; a<=75; ++a) for (int b=1; b<=75; ++b) {
        auto& row=table[a][b];
        int x,y;
        if (!(input>>x>>y>>row[0]>>row[1]>>row[2]) || x!=a || y!=b)
            throw std::runtime_error("Incorrect population table");
    }
    std::string extra;
    if (input>>extra || !input.eof()) throw std::runtime_error("Extra population table records");
    return table;
}

bool follows(int digit,int next) {
    int gap=digit%3, skip=1+digit/3, next_skip=1+next/3;
    return gap<=next_skip && next_skip<=gap+skip;
}

Mask reflect(Mask bits,int n) {
    constexpr Mask ones=0x5555555555555555ULL, twos=0x3333333333333333ULL;
    constexpr Mask nibbles=0x0f0f0f0f0f0f0f0fULL;
    bits=((bits&ones)<<1)|((bits>>1)&ones);
    bits=((bits&twos)<<2)|((bits>>2)&twos);
    bits=((bits&nibbles)<<4)|((bits>>4)&nibbles);
    return __builtin_bswap64(bits)>>(64-n);
}

struct Census {
    int n,a=0,b=0;
    Mask all;
    std::vector<unsigned char> saved;
    std::unordered_map<Mask,unsigned char> sparse;
    const PopulationTable& table;
    std::array<Machine,3> machines;
    std::array<int,64> digits{};
    Counts counts{};

    Census(int size,const std::string& directory,const PopulationTable& profiles)
        : n(size),all(~Mask{0}>>(64-n)),saved(n<=26 ? std::size_t{1}<<n : 0,0),table(profiles) {
        for (int i=0;i<3;++i) machines[i]=binary_returns::read_machine(
            directory+"/binary-auto"+std::to_string(i)+".txt",i==2?2840:1034);
    }

    Mask rotate(Mask bits,int seam) const {
        return seam ? ((bits>>seam)|(bits<<(n-seam)))&all : bits;
    }

    int price(Mask bits) {
        auto& value=saved.empty() ? sparse[bits] : saved[bits];
        if (value) return value-1;
        std::string word(n,'0');
        for (int i=0;i<n;++i) word[i]+=int((bits>>i)&1);
        if (word.front()!='0' || word.back()!='1' || word.find("000")!=word.npos)
            throw std::runtime_error("Invalid source or reflected target word at a free cut");
        int cost=binary_returns::trimmed_cost(machines,word);
        if (cost<0 || cost>=255) throw std::runtime_error("Invalid cost");
        value=static_cast<unsigned char>(cost+1);
        return cost;
    }

    void check(int period,Mask sources,Mask skip_two) {
        counts[0]+=period;
        ++counts[1];
        // A right source crosses its preceding seam and, at skip two, the previous seam.
        Mask cuts=all&~(sources|rotate(skip_two,1));
        if (!cuts) { ++counts[2]; return; }
        int area=a*b-a-__builtin_popcountll(skip_two);
        if (area<0) throw std::runtime_error("Negative area at a free cut");
        const auto& upper=table[a][b];
        int waste=-2000000;
        for (int r=0;r<3;++r) waste=std::max(waste,upper[r]+upper[(area+3-r)%3]);
        if (binary_returns::passes(area,waste,n)) { ++counts[3]; return; }
        Mask targets=rotate(sources^skip_two,1)|rotate(skip_two,2);
        for (Mask rest=cuts; rest; rest&=rest-1) {
            int s=__builtin_ctzll(rest);
            // The second gather has zeros at the right targets. Reverse and complement it.
            int excess=price(rotate(sources,s))+price(reflect(rotate(targets,s),n));
            if (binary_returns::passes(area,excess,n)) { ++counts[4]; return; }
        }
        ++counts[5];
        std::cout<<"Open "<<n<<' ';
        for (int j=1;j<=a;++j) std::cout<<digits[j];
        std::cout<<'\n';
    }

    void generate(int i,int period,int gaps,Mask sources,Mask skip_two) {
        if (i>a) {
            if (a%period==0 && gaps==b && follows(digits[a],digits[1]))
                check(period,sources,skip_two);
            return;
        }
        int repeated=digits[i-period],site=i-1+gaps;
        for (int digit=repeated;digit<6;++digit) {
            int next=gaps+digit%3;
            if (next>b || next+2*(a-i)<b || (i>1 && !follows(digits[i-1],digit))) continue;
            digits[i]=digit;
            Mask bit=Mask{1}<<site;
            generate(i+1,digit==repeated?period:i,next,sources|bit,skip_two|(digit>=3?bit:0));
        }
    }

    void run(int first,int last) {
        for (a=first;a<=last;++a) {
            b=n-a; counts.fill(0);
            generate(1,1,0,0,0);
            std::cout<<"Layer "<<n<<' '<<a;
            for (auto value:counts) std::cout<<' '<<value;
            std::cout<<std::endl;
        }
    }
};
}

int main(int argc,char** argv) {
    try {
        if (argc!=4 && argc!=5) throw std::runtime_error("Supply circumference, automata directory, profile file and optional right count");
        int n=std::stoi(argv[1]);
        if (n<22 || n>36 || (argc==4 && n>26))
            throw std::runtime_error("Use a right-count layer for circumferences from 27 to 36");
        int first=argc==5 ? std::stoi(argv[4]) : (n+2)/3;
        int last=argc==5 ? first : n-1;
        if (first<(n+2)/3 || last>=n)
            throw std::runtime_error("Right count outside the supported range");
        auto profiles=finite_rings::read_profiles(argv[3]);
        finite_rings::Census(n,argv[2],profiles).run(first,last);
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';return 1;
    }
}
