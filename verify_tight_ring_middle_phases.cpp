#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_set>
#include <utility>
#include <vector>

// Six simultaneous readings of one width string, preceded by 0,...,5 unit widths.
// Coordinates store an automaton index and its accumulated line charge.
using State = std::array<int,7>;
using Case = std::array<int,9>;
using Option = std::array<int,3>;
using Row = std::array<std::pair<int,int>,9>;

struct Hash {
    std::size_t operator()(const State& state) const {
        std::uint64_t hash=1469598103934665603ULL;
        for (int x : state) hash=(hash^static_cast<unsigned>(x))*1099511628211ULL;
        return hash;
    }
};

class Machine {
    std::vector<Row> rows;
public:
    explicit Machine(std::istream& input) {
        Row row;
        while (input>>row[0].first>>row[0].second) {
            for (int i=1;i<9;++i) {
                input>>row[i].first>>row[i].second;
                assert(input);
            }
            rows.push_back(row);
        }
        assert(rows.size()==10647);
    }

    int append(int coordinate,int width) const {
        auto [index,delta]=rows.at(coordinate/256).at(width-1);
        int charge=coordinate%256+delta;
        assert(index>=0 && index<static_cast<int>(rows.size()) && charge>=0 && charge<256);
        return index*256+charge;
    }

    State advance(State state,int width) const {
        for (int i=0;i<6;++i) state[i]=append(state[i],width);
        state[6]=(state[6]+1)%6;
        return state;
    }
};

int main(int argc,char** argv) {
    assert(argc==3);
    std::ifstream input(argv[1]), cases(argv[2]);
    assert(input && cases);
    Machine machine(input);
    std::map<Case,std::vector<Option>> options;
    Case key;
    while (cases>>key[0]) {
        for (int i=1;i<9;++i) cases>>key[i];
        Option entry;
        cases>>entry[0]>>entry[1]>>entry[2];
        assert(cases && entry[0]>=0 && entry[0]<6 && entry[1]>=0 && entry[1]<6);
        options[key].push_back(entry);
    }
    assert(options.size()==5);
    std::map<Case,int> worst;
    for (const auto& item : options) worst[item.first]=-10000;
    constexpr int offset=100;
    std::array<std::unordered_set<State,Hash>,9> layers;
    State start{};
    start[0]=offset;
    for (int i=1;i<6;++i) start[i]=machine.append(start[i-1],1);
    layers[0].insert(start);

    for (int weight=0;weight<=8;++weight) {
        auto& states=layers[weight];
        {
            // All zero-weight edges are deterministic. Close each incoming path up to its first repeat.
            std::vector<State> incoming(states.begin(),states.end());
            for (State state : incoming) {
                do { state=machine.advance(state,1); } while (states.insert(state).second);
            }
        }
        std::cout<<"layer "<<weight<<' '<<states.size()<<'\n';
        for (const auto& state : states) {
            for (const auto& [parameters,choices] : options) {
                if (parameters[7]!=weight || parameters[8]!=state[6]) continue;
                int bound=10000;
                for (const auto& [left,right,charge] : choices) {
                    int z=state[left];
                    for (int i=0;i<right;++i) z=machine.append(z,1);
                    bound=std::min(bound,charge+3*(z%256-offset));
                }
                worst[parameters]=std::max(worst[parameters],bound);
            }
            for (int cost=1;cost+weight<=8;++cost)
                layers[weight+cost].insert(machine.advance(state,cost+1));
        }
        states.clear();
        states.rehash(0);
    }
    for (const auto& [parameters,value] : worst) {
        assert(value>-10000);
        std::cout<<"case";
        for (int j=0;j<6;++j) std::cout<<' '<<parameters[j];
        std::cout<<' '<<value<<'\n';
    }
}
