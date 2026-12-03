// Reuse the independently calibrated fixed-arrow projection with two prescribed triples.
#define main agy14_command_line
#include "agy_branch/verify_twentyone_triple_shift8.cpp"
#undef main

int main(int argc,char** argv) {
    if(argc!=2)return 2;
    if(std::string(argv[1])=="--census") {
        using namespace triple_shift8_census_windows;
        check_literal_shift(7,3,2);
        check_literal_shift(9,3,4);
        for(int d:{9,10}) {
            auto single=count_single_shift_union(21,3,d),either=count_pm_shift_union(21,3,d);
            std::cout<<"Opposite shifts "<<d<<" even "<<dec128(2*single.even-either.even)
                     <<" odd "<<dec128(2*single.odd-either.odd)<<std::endl;
        }
        return 0;
    }
#ifdef WRAPPED4_TRIPLE_SHIFT8_STANDALONE
    return 2;
#else
    using namespace triple_shift8_physical;
    SharedTables tables(38,argv[1],false);
    Worker worker(tables);
    int d,r,e;
    while(std::cin>>d>>r>>e) {
        if(d<9 || d>12 || e<9 || e>12 || r<3 || r>18)return 2;
        std::vector<std::pair<int,int>> arrows;
        for(int i=0;i<3;++i)arrows.emplace_back(r+i,(r+e+i)%21);
        auto tag=std::to_string(r)+" "+std::to_string(e);
        std::cout<<worker.certify_arrows(d,tag,arrows,2)<<std::endl;
    }
    return std::cin.eof()?0:2;
#endif
}
