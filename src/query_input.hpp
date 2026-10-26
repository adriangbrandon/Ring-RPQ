#ifndef RING_RPQ_QUERY_INPUT_HPP
#define RING_RPQ_QUERY_INPUT_HPP

// Reading of dictionaries and query files, shared by the query drivers.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include "rpq_query.hpp"


// Loads a dictionary file with one "id string" entry per line.
inline dictionary_type load_dictionary(const std::string &path) {
    dictionary_type dict;
    std::ifstream in(path);
    std::string data;
    while (std::getline(in, data)) {
        auto space = data.find(' ');
        dict[data.substr(space + 1)] = std::stoull(data.substr(0, space));
    }
    return dict;
}

// Writes the result line of a query and, if requested, all its solutions
// as "query subject object" (used by tests/regression.py).
inline void report_query(uint64_t q, std::vector<std::pair<uint64_t, uint64_t>> &output,
                         std::chrono::high_resolution_clock::duration elapsed,
                         std::ofstream &solutions) {
    using namespace std::chrono;
    duration<double> time_span = duration_cast<microseconds>(elapsed);
    std::cout << q << ";" << output.size() << ";"
              << (uint64_t) (time_span.count() * 1000000000ULL) << std::endl;
    if (solutions.is_open()) {
        std::sort(output.begin(), output.end());
        for (const auto &sol : output)
            solutions << q << " " << sol.first << " " << sol.second << "\n";
        solutions.flush();
    }
}

inline void report_skipped(uint64_t q) {
    std::cout << q << ";0;0" << std::endl;
}

#endif
