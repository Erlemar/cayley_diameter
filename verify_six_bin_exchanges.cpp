// Check the local exchanges used for six-site bins. Supply the offset-zero
// twelve-site table from certify_packet.cpp. The eleven-site line is rebuilt.
#include "two_cut_census.hpp"
#include <fstream>

namespace {
int inversions(const Order& order) {
    int result = 0;
    for (std::size_t i = 0; i < order.size(); ++i)
        for (std::size_t j = i+1; j < order.size(); ++j)
            result += order[i] > order[j];
    return result;
}

int parity_bound(int area) {
    return area/3 + area%3;
}

Order exchange_order(int width, int start, const Order& left, const Order& right) {
    Order order(width);
    std::iota(order.begin(), order.end(), 0);
    int at = start;
    for (int x : left) order[at++] = start + int(right.size()) + x;
    for (int x : right) order[at++] = start + x;
    return order;
}

void check_eleven() {
    const Census line(11);
    const auto distance = line.explore(0);
    unsigned pairs = 0;
    for (const auto& small : line.low.orders) {
        for (const auto& large : line.high.orders) {
            const auto source = exchange_order(11, 0, small, large);
            if (distance[line.encode(source)] != parity_bound(inversions(source)))
                throw std::runtime_error("five-by-six equality failed");
            ++pairs;
        }
    }
    std::cout << "Five-by-six distance on the unpadded line: " << pairs << " pairs\n";
}

void check_padded(const char* filename) {
    const Census line(12);
    std::ifstream input(filename, std::ios::binary);
    std::vector<unsigned char> distance(line.total);
    if (!input.read(reinterpret_cast<char*>(distance.data()), distance.size())
        || input.peek() != std::char_traits<char>::eof())
        throw std::runtime_error("expected the complete offset-zero twelve-site table");
    unsigned placements = 0;
    for (int width = 0; width <= 6; ++width) {
        const SmallOrders short_orders(width);
        for (const auto& half : short_orders.orders) {
            int local = inversions(half);
            for (const auto& mover : line.high.orders) {
                int internal = inversions(mover);
                int cap = 2*width + parity_bound(14 + internal%2 + local);
                for (bool mover_first : {false, true}) {
                    for (int pad = 0; pad <= 6-width; ++pad) {
                        const auto source = exchange_order(12, pad, mover_first ? mover : half,
                                                           mover_first ? half : mover);
                        int length = distance[line.encode(source)];
                        if (length > cap) throw std::runtime_error("exchange price failed");
                        if (width == 3 && (local == 1 || local == 2)
                            && internal <= 3-local && (internal+local)%2 == 1 && length > 7)
                            throw std::runtime_error("three-site residual allocation failed");
                        if (width >= 5 && length != 2*width + parity_bound(internal+local))
                            throw std::runtime_error("exact exchange price failed");
                        ++placements;
                    }
                }
            }
        }
    }
    std::cout << "Checked both orders and every twelve-site padding: "
              << placements << " placements\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: verify_six_bin_exchanges PATH_TO_w4_packet_radius_0.bin\n";
        return 2;
    }
    check_padded(argv[1]);
    check_eleven();
}
