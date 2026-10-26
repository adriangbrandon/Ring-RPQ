#ifndef RING_RPQ_QUERY_INPUT_HPP
#define RING_RPQ_QUERY_INPUT_HPP

// Reading of dictionaries and query files, shared by the query drivers.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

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

inline query_line parse_query_line(std::string line, const dictionary_type &map_SO,
                                   const dictionary_type &map_P) {
    query_line ql;
    bool skip_flag = false;
    std::string s_aux;
    std::stringstream X(line);

    if (line.at(0) == '?') {
        X >> s_aux;
        if (line.at(line.size() - 3) == '?') {
            line.pop_back();
            line.pop_back();
            line.pop_back();
        } else {
            ql.object_is_const = true;
            std::string s_aux_2;
            uint64_t i = line.size() - 1;
            while (line.at(i) != ' ') i--;
            i++;
            while (i < line.size() - 1)
                s_aux_2 += line.at(i++);
            auto it = map_SO.find(s_aux_2);
            if (it != map_SO.end()) {
                ql.object_id = it->second;
                for (i = 0; i < s_aux_2.size() + 1; i++) line.pop_back();
            } else
                skip_flag = true;
        }
    } else {
        ql.subject_is_const = true;
        X >> s_aux;
        auto it = map_SO.find(s_aux);
        if (it != map_SO.end())
            ql.subject_id = it->second;
        else
            skip_flag = true;

        if (line.at(line.size() - 3) == '?') {
            line.pop_back();
            line.pop_back();
            line.pop_back();
        } else {
            ql.object_is_const = true;
            std::string s_aux_2;
            uint64_t i = line.size() - 2;
            while (line.at(i) != ' ') i--;
            i++;
            while (i < line.size() - 1)
                s_aux_2 += line.at(i++);
            auto it_o = map_SO.find(s_aux_2);
            if (it_o != map_SO.end()) {
                ql.object_id = it_o->second;
                for (i = 0; i < s_aux_2.size() + 1; i++) line.pop_back();
            } else
                skip_flag = true;
        }
    }
    if (skip_flag) return ql;

    std::stringstream X_a(line);
    X_a >> s_aux;  // the subject
    X_a >> s_aux;
    do {
        for (uint64_t i = 0; i < s_aux.size(); i++) {
            const char c = s_aux.at(i);
            if (c == '<') {
                std::string s_aux_2, s_aux_3;
                while (s_aux.at(i) != '>') s_aux_2 += s_aux.at(i++);
                s_aux_2 += s_aux.at(i);
                if (s_aux_2[1] == '%') {
                    s_aux_3 = "<" + s_aux_2.substr(2, s_aux_2.size() - 1);
                    ql.is_negated_pred = true;
                } else {
                    s_aux_3 = s_aux_2;
                }
                auto it = map_P.find(s_aux_3);
                if (it == map_P.end()) return ql;
                ql.rpq += s_aux_2;
                ql.last_pred_id = ql.pred_map[s_aux_3] = it->second;
                ql.n_predicates++;
                if (ql.n_predicates == 1) ql.first_pred_id = it->second;
            } else if (c != '/' && c != ' ') {
                ql.n_operators++;
                if (c == '^') {
                    ql.rpq += '%';
                } else {
                    ql.rpq += c;
                    if (c != '(' && c != ')') ql.query_type += c;
                    ql.is_a_path = false;
                    if (c != '|') ql.is_or = false;
                }
            } else if (c == '/') {
                ql.n_operators++;
                ql.query_type += c;
            }
        }
    } while (X_a >> s_aux);

    ql.valid = true;
    return ql;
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
