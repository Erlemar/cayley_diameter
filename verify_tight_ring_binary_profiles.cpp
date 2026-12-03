// Bound each stable gathering of a tight ring at its actual inversion residue.
#define WRAPPED4_TIGHT_BINARY_LIBRARY
#include "verify_tight_ring_binary_returns.cpp"
#include <limits>

namespace profiles {
using binary_returns::Machine;
using Residues = std::array<int,3>;
using Table = std::vector<std::vector<Residues>>;
constexpr int missing = -1000000;

Table empty_table(int limit, int initial) {
    return Table(limit+1,std::vector<Residues>(limit+1,Residues{initial,initial,initial}));
}

// The internal word begins with 1 and ends with 0. At most two copies of
// the selected bit may occur in a row. Tabulate the greatest certified
// cost of this particular algorithm, keeping the inversion count modulo 3.
Table envelope(const Machine& machine, int limit, int capped) {
    Table bound = empty_table(limit, missing);
    const int stride = 3*int(machine.size());
    std::vector<Residues> previous((limit+1)*stride,Residues{missing,missing,missing});
    auto current = previous;
    for (int ones=1; ones<=limit; ++ones) {
        std::fill(current.begin(),current.end(),Residues{missing,missing,missing});
        if (ones==1) current[3*machine[0].target[1]+int(capped==1)][0]=machine[0].excess[1];
        for (int zeros=0; zeros<=limit; ++zeros) {
            for (int bit=1; bit>=0; --bit) {
                if (!bit && !zeros) continue;
                const auto& before = bit ? previous : current;
                const int src = (zeros-int(!bit))*stride, dst=zeros*stride;
                const int increment = bit ? 0 : ones%3;
                for (int id=0; id<int(machine.size()); ++id) {
                    const auto& row=machine[id];
                    int next=3*row.target[bit], cost=row.excess[bit];
                    for (int run=0; run<3; ++run) {
                        if (bit==capped && run==2) continue;
                        auto& output=current[dst+next+(bit==capped?run+1:0)];
                        const auto& input=before[src+3*id+run];
                        for (int residue=0; residue<3; ++residue) {
                            if (input[residue]==missing) continue;
                            int end=(residue+increment)%3;
                            output[end]=std::max(output[end],input[residue]+cost);
                        }
                    }
                }
            }
            for (int id=0; id<int(machine.size()); ++id) for (int run=0; run<3; ++run) {
                if ((run>0)!=(capped==0)) continue;
                for (int residue=0; residue<3; ++residue) {
                    int value=current[zeros*stride+3*id+run][residue];
                    if (value!=missing)
                        bound[ones][zeros][residue]=std::max(bound[ones][zeros][residue],value+machine[id].finish);
                }
            }
        }
        previous.swap(current);
    }
    return bound;
}

Table gather(const std::array<Machine,3>& machines,int limit) {
    Table internal=empty_table(limit,std::numeric_limits<int>::max());
    for (const auto& machine:machines) {
        auto forward=envelope(machine,limit,0), reflected=envelope(machine,limit,1);
        for (int i=1; i<=limit; ++i) for (int j=1; j<=limit; ++j) for(int r=0;r<3;++r) {
            // Reverse and complement preserves inversions and exchanges the counts.
            if ((forward[i][j][r]==missing)!=(reflected[j][i][r]==missing))
                throw std::runtime_error("Inconsistent reflected language");
            int cap=binary_returns::allowance(i,j);
            cap-=(cap-2*r+6)%6;
            internal[i][j][r]=std::min({internal[i][j][r],forward[i][j][r],reflected[j][i][r],cap});
        }
    }
    Table upper=empty_table(limit,missing);
    for (int a=1;a<=limit;++a) for (int b=1;b<=limit;++b) {
        // All-zero and all-one remainders both have zero excess. Including
        // the sorted word unconditionally only enlarges the upper envelope.
        upper[a][b][0]=0;
        for(int zeros=std::max(1,b-2);zeros<b;++zeros)
            for(int ones=1;ones<a;++ones)for(int r=0;r<3;++r)
                upper[a][b][r]=std::max(upper[a][b][r],internal[ones][zeros][r]);
    }
    return upper;
}

int inversions(const std::string& bits) {
    int ones=0,area=0;
    for(char c:bits) { if(c=='1') ++ones; else area+=ones; }
    return area;
}

void controls(const std::array<Machine,3>& machines,const Table& upper) {
    std::uint64_t tested=0;
    for (int n=2;n<=16;++n) for (unsigned mask=0;mask<(1u<<(n-2));++mask) {
        std::string bits(n,'0');bits.back()='1';
        for (int i=1;i<n-1;++i) bits[i]=char('0'+((mask>>(i-1))&1));
        if(bits.find("000")!=std::string::npos)continue;
        int a=int(std::count(bits.begin(),bits.end(),'1')),b=n-a;
        auto start=bits.find('1'),last=bits.rfind('0');
        std::string inner=start<last?bits.substr(start,last-start+1):"";
        int area=inversions(bits),length=int(inner.size());
        int ones=int(std::count(inner.begin(),inner.end(),'1'));
        int best = inner.empty()?0:binary_returns::best(machines,inner,binary_returns::allowance(ones,length-ones));
        best-=(best-2*(area%3)+6)%6;
        if (inversions(inner)!=area || best>upper.at(a).at(b)[area%3])
            throw std::runtime_error("Failed literal trimmed-word control");
        ++tested;
    }
    std::cerr<<"Checked "<<tested<<" literal trimmed binary words.\n";
}
}

int main(int argc,char** argv) {
    try {
        if(argc!=3)throw std::runtime_error("Supply the binary automata directory and maximum of the two populations");
        int limit=std::stoi(argv[2]);
        if(limit<16 || limit>200)throw std::runtime_error("Expected a population limit between 16 and 200");
        std::array<binary_returns::Machine,3> machines;
        for(int i=0;i<3;++i)machines[i]=binary_returns::read_machine(
            std::string(argv[1])+"/binary-auto"+std::to_string(i)+".txt",i==2?2840:1034);
        auto table=profiles::gather(machines,limit);
        profiles::controls(machines,table);
        for(int a=1;a<=limit;++a)for(int b=1;b<=limit;++b){
            std::cout<<a<<' '<<b;
            for(int value:table[a][b])std::cout<<' '<<value;
            std::cout<<'\n';
        }
    } catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}
}
