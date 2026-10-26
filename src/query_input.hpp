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
#include "RpqAutomata.hpp"

typedef std::unordered_map<std::string, uint64_t> dictionary_type;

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

// A query line "<subject> <rpq> <object>" with its constants and predicates
// mapped to identifiers, plus the features the drivers use to plan it.
struct query_line {
    bool valid = false;           // false if a constant or predicate is unknown
    bool subject_is_const = false;
    bool object_is_const = false;
    uint64_t subject_id = 0;
    uint64_t object_id = 0;
    std::string rpq;              // the RPQ, with inverse predicates written <%...>
    dictionary_type pred_map;     // predicates of the RPQ -> identifiers
    std::string query_type;       // the operators of the RPQ, without parentheses
    uint64_t n_predicates = 0;
    uint64_t n_operators = 0;
    bool is_negated_pred = false; // some predicate is inverse
    bool is_a_path = true;        // only concatenations
    bool is_or = true;            // only disjunctions
    uint64_t first_pred_id = 0;
    uint64_t last_pred_id = 0;
};

inline query_line parse_query_line(const std::string &raw, const dictionary_type &map_SO,
                                   const dictionary_type &map_P) {
    query_line ql;
    // Accept both LF and CRLF line endings.
    const auto end = raw.find_last_not_of(" \t\r\n");
    if (end == std::string::npos) return ql;
    const std::string line = raw.substr(0, end + 1);
    const auto first_space = line.find(' ');
    const auto last_space = line.rfind(' ');
    if (first_space == std::string::npos || first_space == last_space) return ql;
    const std::string subject = line.substr(0, first_space);
    const std::string object = line.substr(last_space + 1);
    const std::string rpq = line.substr(first_space + 1, last_space - first_space - 1);

    if (subject[0] != '?') {
        ql.subject_is_const = true;
        auto it = map_SO.find(subject);
        if (it == map_SO.end()) return ql;
        ql.subject_id = it->second;
    }
    if (object[0] != '?') {
        ql.object_is_const = true;
        auto it = map_SO.find(object);
        if (it == map_SO.end()) return ql;
        ql.object_id = it->second;
    }

    for (uint64_t i = 0; i < rpq.size(); i++) {
        const char c = rpq[i];
        if (c == '<') {
            const auto close = rpq.find('>', i);
            if (close == std::string::npos) return ql;
            const std::string pred = rpq.substr(i, close - i + 1);  // <iri> or <%iri>
            i = close;
            std::string name = pred;
            if (pred[1] == '%') {
                name = "<" + pred.substr(2);
                ql.is_negated_pred = true;
            }
            auto it = map_P.find(name);
            if (it == map_P.end()) return ql;
            ql.rpq += pred;
            ql.last_pred_id = ql.pred_map[name] = it->second;
            ql.n_predicates++;
            if (ql.n_predicates == 1) ql.first_pred_id = it->second;
        } else if (c == '/') {
            ql.n_operators++;
            ql.query_type += c;
            ql.is_or = false;
        } else if (c != ' ') {
            ql.n_operators++;
            if (c == '^') {
                ql.rpq += '%';
            } else {
                ql.rpq += c;
                if (c != '(' && c != ')') ql.query_type += c;
                ql.is_a_path = false;
                if (c != '|') ql.is_or = false;
            }
        }
    }

    ql.valid = true;
    return ql;
}

// Number of states of the Glushkov automaton of the query. Every automaton
// the index builds for the query (reversed, or for a part of it when it is
// split) has at most this many states.
inline uint64_t automaton_states(const query_line &ql) {
    std::unordered_map<std::string, uint64_t> ids;
    for (auto at = ql.rpq.find('<'); at != std::string::npos; at = ql.rpq.find('<', at + 1)) {
        const std::string pred = ql.rpq.substr(at, ql.rpq.find('>', at) - at + 1);
        ids.emplace(pred, ids.size() + 1);
    }
    RpqAutomata automaton(ql.rpq, ids);
    return automaton.isValid() ? automaton.states() : 0;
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
