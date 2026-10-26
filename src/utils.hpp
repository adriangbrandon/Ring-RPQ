#ifndef UTILS_RING
#define UTILS_RING


// A hashing function on pairs of uint64_t

namespace std {
    template <> struct hash<std::pair<uint64_t, uint64_t>> {
        inline size_t operator()(const std::pair<uint64_t, uint64_t> &v) const {
            std::hash<uint64_t> int_hasher;
            return int_hasher(v.first) ^ int_hasher(v.second);
        }
    };
}

#endif
