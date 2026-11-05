# Refactoring plan

Goal: a clean, maintainable code base without losing the performance reported
in the paper (VLDBJ 2023, "Optimizing RPQs over a Compact Graph
Representation").

Rules for every step:

1. `tests/regression.py` must pass: same solutions for every query, both
   variants. A step that fixes a bug re-records the golden files in its own
   commit, and the diff of `tests/golden` must only touch the queries that
   now agree with the oracle.
2. `tests/benchmark.py --compare` must stay within ±3 % of the baseline.
3. Bug fixes and refactoring go in separate commits.

## Phases

| Phase | Content | Status |
|---|---|---|
| 0 | Safety net (oracle, golden files, benchmark) and build system | done |
| 1 | Fix the bugs listed below; remove dead code | done (B10 deferred to phase 5) |
| 2 | Merge `ring_rpq_basic`/`ring_rpq_split`; one generic traversal engine | done |
| 3 | Move query parsing and planning out of the index and the drivers | done |
| 4 | Bring the RPQ primitives into the project (SDSL untouched) | done |
| 5 | Hot-path optimisations, each one measured separately | done |

## Phase 0

- `CMakeLists.txt` rewritten: `Release` by default (the old file forced
  `Debug`, so the README build had no `-O3`), no hard-coded `x86_64` (it did not
  link on Apple Silicon), SDSL located through `-DSDSL_ROOT=<prefix>`
  (default `$HOME`). Flags as in the paper: `-O3 -funroll-loops`, plus
  `-msse4.2` on x86-64. The old `-ffast-math` was dropped (it only affects the
  floating-point selectivity estimates and was never active in practice).
- The query drivers accept an optional third argument where every solution is
  written as `query subject object` (sorted per query). Nothing else changed
  in the sources; the golden files therefore describe the original behaviour.
- `tests/`: oracle, dataset generator, regression suite, benchmark (see
  `tests/README.md`).

## Phase 1

All bugs below are fixed, one commit each, except B10 (deferred: its
effect on performance must be measured first). B13 and B14 were found
during the phase. Both variants now agree with the oracle on every query
of the suite. Dead code removed: about 3,400 lines (unused overloads with
a result bound, unused helpers and heuristics, commented-out code, unused
files). Timing, interleaved against `phase0-baseline` on the queries
whose results did not change: basic x0.999, split x1.016 (tolerance 3 %).

Follow-up noted for phase 5: the hash of pairs used to remove duplicates
was a plain XOR (fixed there).

## Phase 2

- One index class, `ring_rpq` (`src/ring_rpq.hpp`), replaces
  `ring_rpq_basic` and `ring_rpq_split`. The structure for splitting RPQs
  (`wt_pred_s`) is optional: `build-index-basic` omits it,
  `build-index-split` builds it and `load()` detects it. Index files are
  byte-for-byte the same as before.
- One traversal of the product graph: `next_step`/`traverse`, parameterised
  by a visitor, with three entry points (`objects_reached`, `reach_from`,
  `reaches`) instead of three copies of the step and of its loop.
- Query entry points share `marked_predicates` (RAII marking of array B),
  `object_side_automaton`/`subject_side_automaton`,
  `solve_without_automaton`, `var_to_var` and `solve_split`.
- The sets of NFA states use 16, 32 or 64-bit words, chosen per query:
  RPQs with up to 64 states are answered (B7 is now fully solved). The
  index owns the B arrays; the drivers no longer pass them.
- C++17 (the NFA library's `byte` typedef was renamed).
- `ring_rpq.hpp` is 1,300 lines, from 5,990 in the two original files.

Timing, interleaved against the end of phase 1: basic x1.004, split
x1.001 (each step was also measured on its own; all within noise).

## Phase 3

Source layout after this phase:

| File | Role |
|---|---|
| `src/rpq_query.hpp` | `rpq_query`: a parsed RPQ (constants, predicate list, predicate map, features) and the expressions its automata are built from |
| `src/planner.hpp` | `solve(index, query, mode, output)`: every decision on how to evaluate an RPQ; modes `basic` (Ring/RingA), `split` (RingAB), `split_always` and `all_splits` (experiments) |
| `src/ring_rpq.hpp` | the index: construction, storage and evaluation primitives (product-graph traversal, shortcuts without automaton, split planning with Eq. (9) and split evaluation) |
| `src/query_driver.hpp`, `src/build_driver.hpp` | command-line drivers; the six executables are one-line mains |
| `src/bwt*.hpp`, `src/selectivity.hpp`, `src/rpq_wavelet.hpp` | wavelet-tree wrappers, the selectivity estimation and (since phase 4) the wavelet-tree algorithms of Sections 4.1-4.2 |

- The index no longer parses strings nor receives the predicate map and
  flags separately: it takes an `rpq_query`.
- The strategy choices that were repeated in the drivers (and partly in
  the index) are in the planner, branch by branch as in the original code.
- B13b: `RpqTree` also used IRIs as regular expressions (fixed, unit test).
- The index construction driver read the triples with a `while (!eof)`
  loop compensated by dropping a repeated last triple; fixed.

Golden files, index files and the experiment drivers' output unchanged.
Timing, interleaved against the end of phase 2: basic x0.995, split
x1.012.

## Phase 4

The wavelet-tree algorithms of Sections 4.1 and 4.2 (marking array B,
listing the active predicates, listing the subjects not yet visited and
updating array S) are now project code in `src/rpq_wavelet.hpp`, written
over the public interface of SDSL's wavelet matrix. The extended SDSL
library is not modified and still provides them, but the project no longer
calls those versions. It still depends on the extended library for generic
utilities: `wm_int::all_values_in_range`, `wm_int::count_range_search_2d`
and `initializable_array` (`sdsl/init_array.hpp`).

The project's own helpers that were declared in namespace `sdsl`
(`markD`, `intersect_nofreq`) moved to namespace `rpq_wavelet`.

Golden files and experiment drivers' output unchanged. Timing,
interleaved against the end of phase 3: basic x0.984, split x0.996 (the
marking no longer computes unused ranks).

## Phase 5

Each change was measured on its own, interleaved against the previous
commit (`tests/benchmark.py --against-build`, 5 runs; Apple M1 Pro,
synthetic benchmark). Ratios new/previous on the queries over 1 ms (total
time, geometric mean) and, since setup costs show there, on the queries
under 1 ms (geometric mean).

| Change | basic | split | under 1 ms | Kept |
|---|---|---|---|---|
| B10: `unmark` clears the leaf | 0.986 / 0.984 | 0.982 / 0.988 | - | yes |
| Reuse the buffers of each traversal step | 0.936 / 0.970 | 0.936 / 0.976 | - | yes |
| Own array S (`visited_states`), allocated per traversal | ~2 | ~2 | - | no: `calloc` zeroes recycled memory |
| ... and reused (O(1) reset) by every traversal | 0.921 / 0.881 | 0.908 / 0.879 | - | yes |
| Automaton transitions in a vector instead of `unordered_map` | 0.996 / 0.998 | 0.991 / 1.001 | - | no: noise |
| Automaton pattern built without `std::regex` | 1.000 / 0.994 | 0.998 / 1.005 | 0.39 / 0.37 | yes |
| Read the clock every 1024 iterations in output loops | 1.002 / 0.997 | 0.996 / 0.992 | - | no: noise (re-measure on Linux) |
| Mixed hash of answer pairs (was XOR) | 1.001 / 0.999 | 0.991 / 0.997 | - | replaced: neutral here, but it slows down answer sets of hundreds of millions of pairs on Wikidata (see below) |

The validation on Wikidata showed that the mixed hash was a mistake: it
scatters clustered identifiers across the table, so RingAB got slower on
queries with many answers (x1.21 on the 73 complex RPQs). It was replaced by
`31a+b`, which keeps nearby pairs in nearby buckets and has none of the bad
cases of the XOR. Insertion with clustered pairs, ns per pair (patterns A, B,
C, D; g++ 13, the compiler of the server): `31a+b` 226, 80, 73, 254; mixed 748,
313, 368, 277; XOR 110, 90, 216, more than 60 s in total for D.

Checked on Wikidata with `validation/hash_check.sh` (RingAB, 103 queries that
use the answer set and have at least one million answers, commit `21ca97f`).
The results are identical to the mixed hash on all 103, and to the original on
100; the other 3 have the same counts and differ by B5. Against the mixed hash:
total x0.78, geometric mean x0.88 (x0.63 with more than 100 M answers). Against
the original:

| Queries | Total | Geometric mean |
|---|---|---|
| 50 of the 73 complex RPQs | x0.93 | x0.97 |
| 29 disjunctions of `paths` | x1.16 | x1.14 |
| 21 paths of two predicates of `paths` | x1.07 | x1.05 |
| All 100 with the same results | x0.99 | x1.03 |

Those ratios use, for each query, the best time of the original across this run
and the earlier validation, because the original depends on the queries run
before in the same process: with the reduced query file q5 takes 72 s instead
of 11 s, q7 50 s instead of 5 s. The cause is unknown. The refactored code does
not show it (1503 s against 1502 s on the 50 queries).

The disjunctions are slower on all 29. `validation/disjunction_check.sh` splits
that cost with the current code and only the hash changed (tag
`phase5-xor-hash`): original to XOR x1.068 (1 run), XOR to `31a+b` x1.072 (3
runs), x1.14 in all, with identical results and memory. So the hash explains
about half. The other half is uniform across the queries; the loop of
`or_query_var_to_var` is the same in the source, and the only different flag is
`-std`, so code generation is suspected but not checked.

`pair_hash` is not `noexcept`, so libstdc++ stores the hash in every node, as it
did in the original. With `noexcept`, 40 M synthetic pairs (g++ 13.3, arm64) use
42.1 instead of 58.1 bytes per pair and insert at the same speed or faster.

Applied and checked on Wikidata with `validation/noexcept_check.sh` (2 runs on
the 103 queries, same results): x0.95 against the same code without it, and no
query more than x1.01 slower. Peak memory goes from 52.5 to 48.2 GiB when all the
queries finish; on three of the four queries that reach the limit it drops
10-13% with 8-9% more answers. Against the best time of the original, the 100 queries
with identical results are x0.95 in total and x0.995 in geometric mean: the 50 of
the 73 are x0.88 and x0.93, the 21 paths x1.03 and x1.02, and the 29 disjunctions
x1.14 and x1.11, so `noexcept` barely helps those.

Memory depends on the answers
kept, not on the hash: 52.3 against 52.5 GiB when all the queries finish. Three
queries that reach the limit get further and use 63 against 125 GiB. At that
limit `31a+b` gets fewer answers than the mixed hash on two of them (one run).

Final validation on Wikidata with this version (`validation/final_validation.sh`,
first run of each version, queries with identical results; total, geometric mean
of queries of at least 1 ms):

| System | Total | Geometric mean | Timeouts |
|---|---|---|---|
| Ring, `paths` | x0.881 | x0.712 | 156 -> 109 |
| RingA, `paths` | x0.940 | x0.840 | 112 -> 78 |
| RingAB, `paths` | x0.964 | x0.919 | 101 -> 75 |
| RingA, 73 complex RPQs | x0.514 | x0.395 | 14 -> 11 |
| RingAB, 73 complex RPQs | x0.869 | x0.931 | 9 -> 7 |

The original depends on the order of the queries, so on the queries that are in
both files the prudent figures are x0.62 for RingA and x0.97 for RingAB. Still
slower: disjunctions with more than 1 M answers (x1.12-1.14) and single-predicate
queries (x1.10-1.12), which use no set. Peak memory of RingAB on the 73 RPQs is
183.4 GiB, against 101.9 GiB in the original and 214.9 GiB with the mixed hash.

The whole-phase figures below were measured with the mixed hash.

Whole phase, against the end of phase 4: basic 0.835 / 0.833, split
0.847 / 0.846, queries under 1 ms 0.383 / 0.374.

Whole refactoring, against `phase0-baseline` (queries whose results did
not change): basic 0.834 / 0.817, split 0.860 / 0.880, queries under 1 ms
0.238 / 0.240. The 63 split queries that were wrong before now take
longer (4.7 s to 7.3 s in total) because they compute all the answers.

Memory: the reused array S keeps its touched pages between queries (+3-4
MB peak on the benchmark; bounded by the size of S, which the old code
reserved on every traversal). The project no longer uses
`sdsl::initializable_array`.

## Bugs found

Confirmed by the regression suite (the golden files contain them):

| # | Variant | Problem | Example |
|---|---|---|---|
| B1 | both | The query drivers abort with `std::out_of_range` when the query file ends with a newline (`do { getline; line.at(0) } while (!eof)`), i.e. SIGABRT. | every dataset (`exit -6` in `*.golden`) |
| B2 | both | Query files must have CRLF line endings: the drivers strip the last character of each line. | `src/utilities/queries-prepare.cpp` exists only to add `\r` |
| B3 | both | Constant-to-constant queries ignore the object constant and return everything reachable from the subject. 8 queries of `data/wikidata/paths.tsv` have this form. | `rand-small` q70 |
| B4 | both | `?x ^p <c>` returns `(c, x)` instead of `(x, c)` (counts are right). | `rand-small` q130 |
| B5 | split | Variable-to-variable queries: pairs reversed for some shapes (`^p`, `(p)+`, `(p)?`, ...), results lost when the expression has a top-level `|` or accepts the empty word, duplicates otherwise. | `metro` q2: `?x (l1)+\|(l2)+\|(l5)+ ?y` gives 0 results instead of 19 |
| B6 | split | Queries with a constant whose expression accepts the empty word report the pair `(c, c)` twice (count +1). Affects the most frequent shape of the Wikidata log, `?x (p)* <c>`, whenever the constant itself is a solution. | `rand-small` q20 |

Found by reading the code, still to be confirmed with a dedicated test:

| # | Problem | Where |
|---|---|---|
| B7 | `word_t` is `uint16_t` but the automaton uses 64-bit masks: `(word_t) A.next(...)` silently truncates expressions with more than 15 positions. | `src/query_config.hpp` |
| B8 | With more than one slice of table T, `next()` always uses `fwdTrans[0]` / `bwdTrans[0]` instead of `[i]`. | `nfa/src/RpqAutomata.cpp:47,50` |
| B9 | `predicates_map[x]` (`operator[]`) inserts unknown predicates with id 0 instead of failing. | `src/parse_query.cpp`, `src/ring_rpq_*.hpp` |
| B10 | `unmark` did not clear the leaf, leaving stale bits in B for the next query (extra work, the results stay correct). Fixed in phase 5 (1.5 % faster). | `src/rpq_wavelet.hpp` (was the SDSL fork) |
| B11 | `while (!fp_C.eof())` reads the last value of C twice. | `src/bwt-C-nose.hpp:123` |
| B16 | Automata of more than 64 states overflow a heap buffer when the NFA code builds their bit masks (`regularLoadMasks`). It went unnoticed on macOS and crashed the drivers on Linux when they built such an automaton just to count its states before rejecting the query. Fixed: `RpqAutomata::countStates` counts them from the syntax tree; such automata are never built. Found by the validation on the server, reproduced with AddressSanitizer. | `nfa/src/regular.cpp`, `src/rpq_query.hpp` |
| B13 | Predicate IRIs were used as regular expressions when building the NFA pattern (`.` matched any character). | `nfa/src/RpqAutomata.cpp` |
| B14 | The planner treated variable-to-variable concatenations of 4 or more predicates as disjunctions (`is_or` not cleared by `/`). | `src/query_input.hpp` |
| B12 | Memory from `new Tree*[m]` is released with `free()` (undefined behaviour); the NFA code mixes `malloc`/`new` throughout. | `nfa/src/RpqAutomata.cpp:62-67` |

## Baseline

The performance baseline is in `tests/baseline/` (see `tests/README.md` for
how it was produced and how to regenerate it on another machine). Synthetic
dataset: 50,000 nodes, 40 predicates, 120,000 edges, 412 queries with the
shapes of the benchmark logs. Apple M1 Pro: basic 16.1 s, split 8.5 s per run.

The synthetic data does not replace the real datasets: before closing the
refactoring, the final version must also be compared with the original one on
Wikidata and YAGO2s.
