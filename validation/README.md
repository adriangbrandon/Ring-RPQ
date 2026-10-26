# Validation on the datasets of the paper

These scripts compare, on a server, the original code with the refactored
one on the real datasets (Wikidata and YAGO2s): results of every query,
query times, index construction time, memory and index size.

- **baseline**: tag `phase0-baseline`, the published algorithm with only a
  working Release build (the original `CMakeLists.txt` always compiled
  without `-O3`) and the option to dump the solutions.
- **candidate**: the refactored code (by default, the commit checked out).

Both versions are run interleaved (alternating which one goes first) so
that the state of the machine affects both alike.

## Requirements

- Linux, `git`, `cmake` >= 3.12, a C++17 compiler, `python3` and GNU time
  (`/usr/bin/time -v`, package `time`) for the peak memory.
- The repository with the tag `phase0-baseline` and the refactoring
  branch (push them, or copy this directory to the server).
- The extended SDSL (github.com/adriangbrandon/sdsl-lite); `build.sh` can
  install it.
- Memory: the paper built the Wikidata index with 73 GB of RAM (104 GB with
  the splitting support); the query drivers also load the node dictionary
  (`.dat.SO`, 13 GB of strings for Wikidata) into memory.

## Datasets

From https://zenodo.org/record/7254968. Each one comes as `<name>.tar.gz`
(identifiers in lexicographic order) and `<name>.bfs.tar.gz` (BFS order,
Section 5.1). Extract each archive in its own directory; it must contain
`<name>.dat`, `<name>.dat.SO` and `<name>.dat.P`. The systems of the paper
are:

| System | Dataset | Variant |
|---|---|---|
| Ring | `<name>` | `basic` |
| RingA | `<name>.bfs` | `basic` |
| RingAB | `<name>.bfs` | `split` |

## Running

```bash
# 1. Build both versions (once). --install-sdsl clones and installs the
#    extended SDSL into --sdsl-root if it is not there.
validation/build.sh --sdsl-root "$HOME/sdsl" --install-sdsl

# 2. Wikidata (2,110 queries, Table 2 and Fig. 12 of the paper)
validation/run.sh /data/wikidata --variants basic              # Ring
validation/run.sh /data/wikidata.bfs                           # RingA and RingAB

# 3. Wikidata, the 73 complex RPQs of Fig. 13 (slow: ~2 h per run in the
#    paper, so a single run; it reuses the indexes of step 2)
validation/run.sh /data/wikidata.bfs --queries data/wikidata/paths-split-73.tsv \
    --reps 1 --reuse-indexes

# 4. YAGO2s (55 queries)
validation/run.sh /data/yago2s.bfs                             # RingA and RingAB
```

Options of `run.sh` (`--help`): `--reps N` (runs of each version, default
3), `--variants basic,split`, `--queries F1,F2`, `--name NAME` (label of the
results, default the directory name), `--build-both` (also build the
indexes with the baseline, to compare construction time and memory and
check that the files are identical), `--reuse-indexes`, `--keep-solutions`.

The indexes are built once per variant with the candidate and used by both
versions: their files are byte-for-byte identical (checked by the
refactoring tests; `--build-both` checks it on the real data).

Rough duration of step 2 with the default 3 runs: the paper reports 0.7 s
per query on average for RingA on Wikidata, so about 25 minutes per run
and version, about 5 hours for both variants, plus the index construction
(about 1 hour each).

## What to send

For each dataset, `validation-out/results-<name>.tar.gz` (a few MB: times,
memory, logs and one digest per query; not the solutions). The
`summary.md` inside gives a first look:

- index construction time, peak memory and size;
- for each variant and query file: times of both versions, the
  candidate/baseline time ratio on the queries with the same results,
  timeouts, and the queries whose results differ, each one labelled with
  the bug fix of `docs/REFACTORING.md` that explains it (B3, B4, B5, ...)
  or as UNEXPLAINED.

`summary.json` has the same data in full, including times by query shape.

## Expected differences

- The baseline ends with exit status 134 (bug B1: it aborts after the last
  query); all its results are printed before.
- Results differ where the baseline was wrong: constant-to-constant queries
  (B3), `?x ^p <c>` and `<c> p ?y` (B4), and many variable-to-variable
  queries of the split variant (B5, B6). Any UNEXPLAINED difference needs a
  look.
- Queries whose results differ do different work, so they are left out of
  the time ratios and listed apart.
