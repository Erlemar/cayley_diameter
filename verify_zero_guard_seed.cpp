// Verify every allowance in the legacy zero-guard table against independent
// physical certificates. See two_guard_certificate.txt for the input tables.
#define main wrapped4_legacy_driver
#include "agy_branch/certify_w8_and_rates.cpp"
#undef main
#include <zlib.h>

namespace {
std::vector<unsigned char> read_table(const char* path, unsigned size) {
    gzFile input = gzopen(path, "rb");
    if (!input) throw std::runtime_error(std::string("cannot open ") + path);
    std::vector<unsigned char> bytes(size + 1);
    int count = gzread(input, bytes.data(), bytes.size());
    int status = gzclose(input);
    if (count != int(size) || status != Z_OK)
        throw std::runtime_error(std::string("invalid table length or checksum in ") + path);
    bytes.resize(size);
    return bytes;
}

int least_excess(int code) {
    int sum = 0;
    for (; code; code /= 3) sum += code % 3;
    return 2 * (sum % 3);
}

int comparison_mask(const Order& order) {
    const auto position = inverse_perm(order);
    int mask = 0;
    for (int rank = 1; rank < int(order.size()); ++rank)
        if (position[rank - 1] < position[rank]) mask |= 1 << (rank - 1);
    return mask;
}

struct Certificates {
    const FastCertifier& physical;
    std::vector<unsigned char> certified;
    std::array<int, 9> powers{1}, offsets{};
    std::unordered_map<std::uint64_t, bool> memo;

    Certificates(const FastCertifier& line, const std::vector<unsigned char>& four_claims)
        : physical(line) {
        for (int k = 1; k <= 8; ++k) {
            powers[k] = 3 * powers[k - 1];
            if (k < 8) offsets[k + 1] = offsets[k] + powers[k] * (1 << (k - 1));
        }
        for (std::size_t i = 0; i < four_claims.size(); i += 4)
            certified.push_back(four_claims[i]);
    }

    int index(int k, int code, int mask) const {
        return offsets[k] + code * (1 << (k - 1)) + mask;
    }

    bool proves(const Order& order, int code, int budget) {
        int k = order.size();
        if (least_excess(code) > budget) return false;
        if (certified[index(k, code, comparison_mask(order))] <= budget) return true;

        std::uint64_t key = (std::uint64_t(k) << 56) | (std::uint64_t(rank_order(order)) << 24)
                          | (std::uint64_t(code) << 8) | std::uint64_t(budget);
        auto old = memo.find(key);
        if (old != memo.end()) return old->second;

        // Gather the higher ranks first. A split preserves each child's order
        // and its corresponding digits of the depth-residue code.
        bool ok = false;
        for (int low_size = 1; low_size < k && !ok; ++low_size) {
            int high_code = code / powers[low_size], low_code = code % powers[low_size];
            int minimum_high = least_excess(high_code), maximum_high = budget - least_excess(low_code);
            if (minimum_high > maximum_high) continue;
            auto children = wrapped4_stable::OrderedPlacements::split_order(order, low_size);
            for (int high = minimum_high; high <= maximum_high && !ok; high += 6)
                ok = proves(children.first, high_code, high) &&
                     proves(children.second, low_code, budget - high);
        }
        if (!ok) ok = physical.terminal(terminal_order(order, code), budget, 2);
        if (k < 8) memo.emplace(key, ok);
        return ok;
    }
};
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: verify_zero_guard_seed PACKET0 ZERO_GUARD_PHYSICAL LEGACY_ZERO_GUARD\n";
        return 2;
    }
    FastCertifier physical(argv[1]);
    Certificates proof(physical, read_table(argv[2], 4031076));
    const auto claimed = read_table(argv[3], 1007769);
    long rules = 0, orders = 0;

    for (int k = 1; k <= 8; ++k) {
        int masks = 1 << (k - 1);
        std::vector<std::vector<Order>> groups(masks);
        Order order(k);
        std::iota(order.begin(), order.end(), 0);
        do {
            groups[comparison_mask(order)].push_back(order);
        } while (std::next_permutation(order.begin(), order.end()));

        for (int code = 0; code < proof.powers[k]; ++code) {
            for (int mask = 0; mask < masks; ++mask) {
                int i = proof.index(k, code, mask);
                int budget = claimed[i];
                if (proof.certified[i] <= budget) continue;
                ++rules;
                for (const auto& candidate : groups[mask]) {
                    ++orders;
                    if (!proof.proves(candidate, code, budget)) {
                        std::cerr << "Unproved at width " << k << ", code " << code
                                  << ", mask " << mask << ", order " << rank_order(candidate) << '\n';
                        return 1;
                    }
                }
                proof.certified[i] = budget;
            }
        }
        proof.memo.clear();
    }
    std::cout << "Verified " << claimed.size() << " zero-guard allowances, including "
              << rules << " smaller allowances on " << orders << " compatible orders.\n";
}
