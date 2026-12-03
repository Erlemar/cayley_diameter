// Bound all ten-run excesses using the actual inversion-order sign constraints.
#define WRAPPED4_PACKET_MAX_RUNS 10
#define WRAPPED4_END_BLOCKS 11
#define WRAPPED4_UNIFORM_ENDS_LIBRARY
#include "verify_nine_uniform_ends.cpp"

int main(int argc,char** argv) {
    bool rectangles=argc==5 && std::string(argv[4])=="--rectangles";
    bool subset=argc==7 && std::string(argv[4])=="--two-ended-units";
    if (argc!=4 && !rectangles && !subset) return 2;
    int floor=std::stoi(argv[1]),part=std::stoi(argv[2]),parts=std::stoi(argv[3]);
    if (floor<0 || floor>150 || part<0 || part>=parts) return 2;
    Packets prices(9,"");
    CensusOfRuns search(10,prices,floor,rectangles);
    search.physical_orders=true;
    std::uint64_t tests=0,closed=0;
    if (subset) {
        search.minimum_units=std::stoi(argv[5]);search.maximum_units=std::stoi(argv[6]);
        if (search.minimum_units<0 || search.minimum_units>search.maximum_units || search.maximum_units>9) return 2;
        search.improve=[&](const Order& target,const Widths& w,int color,int c,int d,int threshold) {
            ++tests;
            int cost=uniform_ends(target,w,color,c,d,threshold,prices);
            closed+=cost<=threshold;
            return cost;
        };
    }
    search.run(part,parts);
    if (subset) std::cout<<"Two-ended comparisons "<<tests<<" closed at current threshold "<<closed<<'\n';
}
