#ifndef UTILS_RING
#define UTILS_RING

#include <cstddef>
#include <cstdint>
#include <unordered_set>
#include <utility>

// Hash of a pair of node identifiers, for the sets that remove duplicate
// answers. Both values are mixed (a plain XOR of both made (a, b) and (b, a)
// collide and sent every (a, a) to 0).
struct pair_hash {
    std::size_t operator()(const std::pair<uint64_t, uint64_t> &v) const {
        uint64_t h = v.first * 0x9E3779B97F4A7C15ULL;
        h ^= v.second + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

typedef std::unordered_set<std::pair<uint64_t, uint64_t>, pair_hash> pair_set;

#endif
