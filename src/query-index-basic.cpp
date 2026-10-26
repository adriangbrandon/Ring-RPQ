#include <iostream>
#include "ring_rpq_basic.hpp"
#include "query_input.hpp"

using namespace std;
using namespace std::chrono;

int main(int argc, char **argv) {

    if (argc < 3) {
        cerr << "  Usage: " << argv[0] << " <ring-index-file> <queries-file> [solutions-file]" << endl;
        exit(1);
    }

    ring_rpq_basic_bfs graph;
    graph.load(string(argv[1]));
    cout << "  Index loaded " << (float) graph.size() / (graph.n_triples() / 2) << " bytes per triple" << endl;

    const dictionary_type map_SO = load_dictionary(string(argv[1]) + ".SO");
    const dictionary_type map_P = load_dictionary(string(argv[1]) + ".P");
    std::ifstream ifs_q(argv[2]);
    std::ofstream ofs_solutions;
    if (argc > 3) ofs_solutions.open(argv[3]);

    std::vector<std::pair<uint64_t, uint64_t>> query_output;
    std::vector<word_t> B_array(4 * graph.n_labels(), 0);
    std::string line;
    uint64_t q = 0;

    while (std::getline(ifs_q, line)) {
        q++;
        if (line.find_first_not_of(" \t\r") == std::string::npos) continue;  // blank line
        query_line ql = parse_query_line(line, map_SO, map_P);
        if (!ql.valid) {
            report_skipped(q);
            continue;
        }
        if (automaton_states(ql) > 8 * sizeof(word_t)) {
            // The traversal stores sets of NFA states in word_t (B7).
            cerr << "query " << q << " skipped: its automaton has " << automaton_states(ql)
                 << " states, at most " << 8 * sizeof(word_t) << " are supported" << endl;
            report_skipped(q);
            continue;
        }
        query_output.clear();
        const std::string &query = ql.rpq;
        const std::string &query_type = ql.query_type;
        auto start = high_resolution_clock::now();
        if (!ql.subject_is_const and !ql.object_is_const) {
            if (query_type.size() == 0)
                graph.rpq_var_to_var_so(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, false);
            else if (query_type == "/*")
                graph.rpq_var_to_var_so(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, false);
            else if (query_type == "+" or query_type == "*")
                graph.rpq_var_to_var_so(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, false);
            else if (query_type == "|")
                graph.or_query_var_to_var(query, 2, ql.pred_map, query_output);
            else if (query_type == "||")
                graph.or_query_var_to_var(query, 3, ql.pred_map, query_output);
            else if (ql.is_or and ql.n_predicates > 3)
                graph.or_query_var_to_var(query, ql.n_predicates, ql.pred_map, query_output);
            else if (query_type[query_type.size() - 1] == '*' and query_type[0] != '*')
                graph.rpq_var_to_var_so(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, false);
            else if (query_type[0] == '*' or query_type[0] == '+')
                graph.rpq_var_to_var_os(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, false);
            else if (graph.pred_selectivity(ql.first_pred_id) <= graph.pred_selectivity(ql.last_pred_id))
                graph.rpq_var_to_var_so(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, ql.is_a_path);
            else
                graph.rpq_var_to_var_os(query, ql.pred_map, B_array, query_output, ql.n_predicates,
                                        ql.is_negated_pred, ql.n_operators, ql.is_a_path);
        } else if (ql.subject_is_const and ql.object_is_const) {
            graph.rpq_const_s_to_const_o(query, ql.pred_map, B_array, ql.subject_id, ql.object_id,
                                         query_output);
        } else if (ql.subject_is_const) {
            graph.rpq_const_s_to_var_o(query, ql.pred_map, B_array, ql.subject_id, query_output,
                                       ql.n_predicates, ql.is_negated_pred, ql.n_operators, ql.is_a_path);
        } else {
            graph.rpq_var_s_to_const_o(query, ql.pred_map, B_array, ql.object_id, query_output,
                                       ql.n_predicates, ql.is_negated_pred, ql.n_operators, ql.is_a_path);
        }
        report_query(q, query_output, high_resolution_clock::now() - start, ofs_solutions);
    }

    return 0;
}
