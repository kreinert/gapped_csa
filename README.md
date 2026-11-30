# gapped_csa — Compressed suffix array for (gapped) k-mer → sorted positions

An implementation of the data structure from the note *"Compressed SA for gapped
shapes"* (K. Reinert): map every k-mer or **gapped** k-mer (arbitrary shape) to
the sorted list of its positions in a text, by

1. building a **gapped suffix array** for the shape via the DisLex transform
   (Horton 2008), using a linear-time integer-alphabet **SA-IS** for the suffix
   sorting, then
2. **differentially compressing** the suffix array using LCP intervals, storing
   the result as a byte-packed hash table with two entries per shape
   (`H_offset` + `H_rest`) over a compressed position array `C`.

## Layout

```
gapped_csa/
├── src/
│   ├── shape.hpp        # shape parsing + order-preserving gapped-k-mer naming
│   ├── sais.hpp         # linear-time SA-IS for integer alphabets
│   ├── gapped_sa.hpp    # DisLex lextext, gapped SA (SA-IS), Kasai LCP
│   ├── compress.hpp     # LCP-interval differential compression + query
│   ├── serialize.hpp    # byte-level H array + select bitvector (S_H) encoding
│   ├── index_file.hpp   # save/load a compression result (gcsa --index-out, bench_lookup --index)
│   ├── lookup.hpp       # query-ready layouts of H (middle/compact/fast/semifixed) + RapMap baselines
│   ├── bench_lookup.cpp # lookup speed + size of those layouts vs the uncompressed SA
│   ├── main.cpp         # CLI: build / validate / query / size report
│   ├── compare_algos.cpp
│   ├── ilp_baseline.cpp # exact |C| ILP over candidate set (cbc/glpsol)
│   └── validate.cpp     # prints the full SA/LCP table (reproduces the note)
├── external/            # (legacy) libdivsufsort — no longer a build dependency
├── third_party/         # header-only libraries for bench_lookup (see third_party/README.md)
└── Makefile
```

## Build

Header-only; no external libraries are required (`bench_lookup` uses header-only
libraries vendored in `third_party/`):

```bash
make
```

## Usage

```bash
./gcsa                                  # runs the note's #.# example + all self-tests
./gcsa -g genome.fasta -s "##.##"       # build for a shape, report compression + verify
./gcsa -g genome.fasta -s "#.#" -q CTTAAC --table
./gcsa -g genome.fasta -s "#####" -r reads.fasta   # locate reads (like kmer/locate.cpp)
./validate "ACGT..." "#.#"              # print the gapped SA + LCP table

# Simulate FASTA: x concatenated copies of a random motif of length y
./simulate_repeats -x 50 -y 200 -o repeats.fasta
./simulate_repeats -x 100 -y 200 --seed 1 -o /tmp/rep.fasta

# Repetition benchmark: concat a 200-bp motif 10..100×; weight-30 shapes with ≥20 consecutive #
./bench_repetition
./bench_repetition --min-rep 10 --max-rep 100 --step 10 --seed 1

# Compare / choose compression heuristic (g / gd / d / p / pi)
./compare_algos
./gcsa --algo greedy-size
./gcsa --algo greedy-degree        # richer graph (cand_cache), degree-based greedy MWIS
./gcsa --algo dep-order
./gcsa --algo pseudoforest-dp             # exact DP on the preference pseudoforest (single-fire) + Phase II
./gcsa --algo pseudoforest-dp-iterate     # same DP, iterated to a fixed point, + Phase II
./gcsa --algo run-dp                      # exact tree DP on the run (full-link) forest, then
                                          # priced partial links for the roots, + Phase II
./gcsa --algo run-pfdp                    # run-dp's forest + pseudoforest-dp's exact DP for the
                                          # roots, before any full link is placed, + Phase II
# run-dp's root handling (see "Run-aware compression" below):
#   GCSA_RUNDP_ROOTS_FIRST=2  priced (default)   =1 greedy roots first   =0 DP first
# run-dp's full links reach any kept ancestor by default (their adds can go
# far past --max-add; --max-add then only caps the partial-link search):
#   GCSA_RUNDP_REACH=bounded  cap full links at --max-add too (tree DP)
# Retarget composes adds (d.add += cand.add), so a run at --max-add A can end
# with links far past A (on n1 at A=8: up to add 45, over half the links).
# Make --max-add a hard limit -- and lower_bound's OPT(A) a valid bound for
# the converged run -- with:
GCSA_STRICT_MAX_ADD=1 ./gcsa -g genome.fasta -s 21 --algo run-dp --max-add 32
# Phase II (dirty-set unpin/retarget, then the exact cluster LNS) runs after
# every algorithm's Phase I -- see run_phase2_and_lns_ in compress.hpp. Each
# pass has its own switch, so all four combinations are reachable and each
# pass's contribution can be isolated:
GCSA_DISABLE_RETARGET=1 ./gcsa --algo dep-order -g /tmp/ex.fa -s "#.#"   # LNS alone
GCSA_DISABLE_LNS=1      ./gcsa --algo dep-order -g /tmp/ex.fa -s "#.#"   # retarget alone
GCSA_DISABLE_RETARGET=1 GCSA_DISABLE_LNS=1 ./gcsa --algo dep-order -g /tmp/ex.fa -s "#.#"
                                                                          # Phase I output as-is
# Both are value-checked: =0, =false, =no and =off all mean "run this pass",
# so they can be forced back on from an inherited environment. GCSA_LNS_ONLY
# and GCSA_DISABLE_PHASE2 are deprecated spellings of GCSA_DISABLE_RETARGET
# (neither ever disabled the LNS); they still work, print a note, and keep
# their old presence-only semantics, and GCSA_DISABLE_RETARGET overrides both.
GCSA_TRACE_PFDP=1 ./gcsa -g /tmp/ex.fa -s "#.#" --algo pseudoforest-dp
GCSA_TIMING=1    ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp   # stage timings
GCSA_THREADS=8   ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp   # parallel pref/DP (default=hw)

# The gapped SA depends only on (text, shape), so every --algo / --max-add run
# of one pair rebuilds the identical array. On the 2026-09 sweeps that was 47.9h
# of 130.2h total. --sa-cache builds it once and reuses it (content-addressed on
# the cleaned text + shape, so a regenerated-but-identical input still hits):
./gcsa -g genome.fasta -s "##.##" --sa-cache /scratch/sa --prepare-only   # build the blob
./gcsa -g genome.fasta -s "##.##" --sa-cache /scratch/sa --algo dep-order # reuse it
# --sa-load names a blob outright and needs no -g at all -- the blob carries the
# text -- so a benchmark sweep never has to open (or generate, or delete) the
# genome. A missing or wrong-shape blob is refused, never silently rebuilt:
./gcsa -s "##.##" --sa-load /scratch/sa/<hash>.gsa --algo dep-order
# Regular mode (a bare k for -s, plain character SA) is cached the same way.
# The plain SA does not depend on k -- only the LCP >= k grouping applied at
# compression time does -- so it is keyed "plain": one blob per text serves
# every k, and it never collides with the "#####..." lextext blob of the same
# k-mer. Loading either kind as the other is refused.
./gcsa -g genome.fasta -s 21 --sa-cache /scratch/sa --prepare-only   # builds the plain blob
./gcsa -g genome.fasta -s 30 --sa-cache /scratch/sa --algo dep-order # reuses it for k=30
# bench/run_suite.py follows suit: all integer shapes of a dataset share one
# sidecar, sa/meta/<dataset>__plain.json, so `--prepare-run --shapes 21` also
# prepares k=30 (and every other k), and --prepare-run builds each plain SA once
# even when several integer shapes are requested across shards.
# The compression result can be saved too, so lookup experiments (bench_lookup
# --index) reuse it instead of recompressing (src/index_file.hpp). The file
# holds which SA ranks were removed and each k-mer's link -- m/8 bytes plus 24
# per link, a tenth of the SA blob -- and is read together with that same SA.
# --index-cache names it after the text and every setting that changes the
# result (-s, --algo, --max-add, --phase2-iters, --min-coverage, GCSA_*
# variables other than TIMING/QUIET/SKIP_SELFTEST/THREADS/TRACE_*), and does not
# rewrite an existing file; --index-out writes exactly the path given:
./gcsa -s 21 --sa-load /scratch/sa/<hash>.gsa --algo run-dp --index-cache /scratch/gci
./gcsa -s 21 --sa-load /scratch/sa/<hash>.gsa --algo run-dp --index-out ecoli_21_rundp.gci
# run_suite.py --index-cache DIR does the same for every run of a sweep, plus a
# readable sidecar DIR/meta/<dataset>__<shape>__<algo>__ma<A>.json naming the
# file (bench/run_suite.py read_index_meta finds it).
# Phase II runs a fixed 100 dirty generations (or fewer, if it reaches a fixed
# point first). A budget below the fixed point may increase |C|:
./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp --phase2-iters 25
GCSA_PHASE2_MAX_ITERS=2 ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp
# Those set BOTH Phase II passes. The two cost very differently -- a retarget
# generation is one sweep of the dirty set, an LNS generation is a pass of exact
# cluster solves -- so each has its own override, which wins over the shared
# ones. Give the retarget sweep room to reach its fixed point without paying
# for 100 LNS generations to find out:
GCSA_RETARGET_ITERS=100 GCSA_LNS_ITERS=1 ./gcsa -g genome.fasta -s "#####" --algo dep-order
# The retarget sweep is ALSO capped by wall clock (~Phase I's duration), which
# makes |C| depend on how fast and how loaded the machine was -- on one input,
# 10 identical runs with the cap landing mid-work gave 10 different |C| between
# 26188 and 37858; with the cap off, 7000 every time. Drop it whenever a number
# has to be comparable across machines (the LNS has no wall-clock cap):
GCSA_DISABLE_RETARGET_TIMEOUT=1 ./gcsa -g genome.fasta -s "#####" --algo dep-order
# Optional adaptive early-stop, disabled by default (STALL=0). Stops when
# consecutive dirty generations each reduce |C| by < MIN_GAIN kept positions;
# the iteration budget still applies:
# GCSA_PHASE2_MIN_GAIN=2 GCSA_PHASE2_STALL=2 ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp

# Exact |C| ILP baseline on small texts (needs cbc or glpsol on PATH)
./ilp_baseline "ACGTCTTAAACCCTCGTCTTAAACCCAACGTCTTAAACCC" "#.#"
./ilp_baseline "GCCTTTAAAGGCCTTTAAAGGCCTTTAAAG" "#.#" --max-add 8
# Smaller, faster, NOT a valid lower bound — for inspecting the heuristics' view:
./ilp_baseline "GCCTTTAAAGGCCTTTAAAGGCCTTTAAAG" "#.#" --universe legacy
# Drop intra-interval links from the heuristics' candidate sets (pre-unification):
GCSA_INTRA_LINKS=0 ./gcsa --algo greedy-size
# Let the heuristics' own candidate search merge source runs across an LCP dip
# (not just numeric adjacency, which is what correctness actually needs; off
# by default -- see "Link universe" below):
GCSA_CROSS_LCP=1 ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp
# --algo pseudoforest-dp-iterate above is the first-class way to iterate the
# DP; the old env-var toggle still works as a legacy override on plain
# pseudoforest-dp, for scripts that set it:
GCSA_PFDP_ITERATE=1 ./gcsa -g genome.fasta -s "#####" --algo pseudoforest-dp
```

Shapes use `#` (care) and `.` (don't care), e.g. `#.#`, `##.##`, `#..#..#`.
Contiguous shapes (`#####`) give ordinary k-mers.

### Lookup speed: `bench_lookup`

`bench_lookup` takes one compressed index -- from a file saved by gcsa
(`--index`), or by compressing itself -- lays out the per-k-mer table in
several ways (`src/lookup.hpp`), builds each layout a second time from the
*uncompressed* SA (every k-mer stored as a plain range of C, no links), adds
the two RapMap index designs as reference baselines, checks every lookup of
every structure against the SA, then times queries.

```bash
make bench_lookup        # adds -march=native when the compiler accepts it
./bench_lookup genome.fasta 21 8 run-dp                      # plain SA, k=21
./bench_lookup genome.fasta "#####################" 8 run-dp # lextext
./bench_lookup cached_plain_sa.gsa 21 8 run-dp              # cached plain SA blob
./bench_lookup genome.fasta 21 8 run-dp --layouts middle,fast,rapmap-hash \
    --step1 names --queries 1000000 --reps 5 --csv bench_out/lookup.csv --tag ecoli
# reuse a saved compression (gcsa --index-out / --index-cache): no compression
# here, so a rerun takes seconds instead of the compression time
./bench_lookup cached_plain_sa.gsa 21 8 run-dp --index /scratch/gci/<hash>.gci
```

With `--index`, the input must be the SA the file was computed on (the same
blob, or the same FASTA), and `SHAPE|K`, `MAX_ADD` and `ALGO` must match the
file; anything else is refused. The settings recorded in the file are printed.

Arguments are `INPUT SHAPE|K MAX_ADD ALGO` as in `link_stats`; `GCSA_*`
environment variables apply as usual. Options:

- `--index FILE`: use a saved compressed index instead of compressing.
- `--layouts L,..`: any of `middle, compact, fast, semifixed, rapmap-hash,
  rapmap-mphf` (default: all).
- `--step1 names|mphf|both`: how our layouts find a k-mer's slot (default
  `both`, so each layout is built once per choice).
- `--mphf pthash|bbhash`: the perfect hash, for our layouts and `rapmap-mphf`
  (default `pthash`; `bbhash` is what RapMap itself uses).
- `--block B` (compact block size, default 16), `--queries N`, `--reps R`
  (median is reported), `--verify N|all` (default: all k-mers when there are at
  most 2M, else a 1M sample), `--no-baseline` (skip the uncompressed
  structures), `--csv PATH` (appends),
  `--tag T`, `--seed S`.

Exit code 2 means a verification failure.

**A lookup is two steps:**
1. **k-mer → slot number**, and whether the k-mer is in the index at all.
2. **slot number → entry** (H_offset and/or H_rest), then the positions from C.

All structures of one index share the same packed C: positions in pb bytes, the
fewest that hold the largest value.

**Step 1** (`--step1`):

| choice | how | membership | slot order |
|---|---|---|---|
| `names` | Elias-Fano over the sorted k-mer names; slot = rank of the name. Costs about 2 + 2w − log₂ K bits per k-mer for w care positions | exact (the names are stored) | name order = SA order |
| `mphf` | minimal perfect hash, about 2.5–4 bits per k-mer whatever w is | names are not stored: decode one position of the slot's k-mer and compare the k-mer at that text position with the query, using the text at 2 bits per base | arbitrary |

**Step 2**, our layouts:

| layout | entry encoding | entry start | rest_pos |
|---|---|---|---|
| `middle` | current marker byte + variable-width fields (as `serialize.hpp`) | S_H: Elias-Fano over entry starts | stored |
| `compact` | marker + fields, **no rest_pos**; blocks of B entries with the running rest sum in a header | S_B: Elias-Fano over block starts, then a scan of ≤ B−1 entries | implicit (running sum); needs step 1 = `names` |
| `fast` | 16-byte slot: 2 flag bits + 30-bit num, then off_pos, add (or rest_pos); entries with *both* a link and a rest put (rest_pos, rest_num) in an overflow table | direct: slot[i] | stored |
| `semifixed` | 2 flag bits + 30-bit num, then a 32-bit word per present field | S_H over word offsets | stored |

`rest_pos` can be dropped in `compact` because with step 1 = `names` slots are
in SA order, and C is in SA order too, so `rest_pos(i) = rest_pos(i−1) + rest_num(i−1)`.
With a perfect hash the slots are in arbitrary order, so `compact` is skipped.
`fast` and `semifixed` use 32-bit fields, so they need |C|, positions and
add < 2^32 and counts < 2^30 (the constructors throw otherwise).

**RapMap baselines** (uncompressed only; both use the same packed full SA):

| layout | step 1 | step 2 |
|---|---|---|
| `rapmap-hash` | `spp::sparse_hash_map` from the name to its SA interval; the name is stored, so membership is exact | (begin, end), 4 bytes each. Size measured from the heap (glibc); elsewhere only the entries are counted |
| `rapmap-mphf` | perfect hash + the same text check as above | begin in pb bytes + 1-byte length; lengths ≥ 255 go in a sparse_hash_map |

These follow RapMap's two index variants: the default dense index and
`--perfectHash` (`FrugalBooMap`). Two differences: our names are the
order-preserving names from `shape.hpp`, which also works for gapped shapes,
instead of 2-bit packed k-mers; and the SA is packed in pb bytes instead of
int32, so the comparison measures the design rather than the packing.

The libraries are vendored under `third_party/`, header-only; see
`third_party/README.md` for versions and licenses. S_H and S_B use
`bits::elias_fano` (from the PTHash authors), the perfect hashes are PTHash and
BBHash, and the hash map is sparsepp. The `names` Elias-Fano is our own
(`SampledEliasFano` in `lookup.hpp`): on the pangenome test its membership query
took ~45 ns, against ~105 ns for `bits::elias_fano::next_geq`, whose `get` is in
turn the faster one for S_H.

**Output.** Query sets: `kmer` (uniform over distinct k-mers), `occurrence`
(uniform over text positions, so frequent k-mers are drawn more often) and
`absent` (random names not in the index). Ops: `cnt` (count only) and `loc`
(count + write all positions). The `(step 1)` rows time step 1 alone, without
the text check. Sizes: `step1 B` is the names Elias-Fano or the perfect hash,
and `text` is the 2-bit text, counted only for structures that need it to
reject absent k-mers.

CSV columns: `tag, input, shape, algo, max_add, m, kmers, stored, layout,
sa (compressed|uncompressed|shared), bytes_total, bytes_C, bytes_H,
bytes_select, bytes_names, bytes_overflow, query_set, op, ns_per_query,
positions_per_query, queries, reps, block, verify, step1, bytes_text,
index_file`.
- `sa`: `compressed` rows use the index from `algo`; `uncompressed` rows store
  the whole SA (`algo` is then only the run's label); `shared` marks the
  step-1-only timing rows.
- The array is `bytes_C`. The lookup structure is `bytes_H + bytes_select
  (S_H/S_B) + bytes_names (step 1) + bytes_overflow + bytes_text`.
- `step1` is `names`, `pthash`, `bbhash` or `hash`; `index_file` is the
  `--index` file, if any.

## How it works

### Naming (shape.hpp)
Each gapped k-mer of weight `w` is named by its lexicographic rank among all
valid k-mers over `{$,A,C,G,T}` with `$ < A < C < G < T` and `$` only allowed as
a suffix (it comes from padding past the text end). The closed form uses
`g(i)=1+σ·g(i+1)`; this is order-preserving and reproduces the note's arithmetic
codes exactly (`$$=0, AA=2, AC=3, C$=6, TT=20`, name space `21` for `#.#`), so no
separate rank-determination pass is needed.

### Gapped SA (gapped_sa.hpp + sais.hpp)
The DisLex "lextext" is the sequence of k-mer names laid out grouped by
`p mod span`. Its suffix array is the gapped suffix array. The names are a large
integer alphabet (up to ~2⁶²), so we sort them directly with a **linear-time
SA-IS** (induced sorting) for integer alphabets — no byte-encoding blow-up. The
distinct names are first **order-preservingly remapped to compact ranks
`0..k-1`** (sort-unique + `lower_bound`) so the SA-IS alphabet is dense and
small; the original arithmetic names are kept in `G.lex` for hashing/lookup.
SA-IS uses the end-of-string-is-smallest convention (a unique smallest sentinel,
handled internally), which is exactly libdivsufsort's ordering — a randomized
cross-check confirms `sais_int` produces byte-for-byte the same SA on 4000 random
integer strings. LCP is computed in symbol space with Kasai. This reproduces the
note's SA/orig/LCP table exactly.

### Differential compression (compress.hpp)
In the gapped SA, all positions with k-mer `c` form one interval `I_c` (its
"sorted positions"). Prepending `add` symbols to a suffix preserves relative
order and shifts the text position by `+add·span`. So an **LCP-interval** of
depth `≥ add+1` whose symbol at depth `add` is `c` maps (bijectively,
order-preserving) onto the subset of `I_c` that shares that left context. We drop
those positions and store a single pointer:

- `H_offset = (pos, add, num)` — recover `num` positions as `C[pos+t] + add·span`
- `H_rest   = (pos, num)`     — `num` positions stored directly in `C`

`C` is the compressed suffix array (kept positions in rank order). The v1 source
selection is an availability-aware greedy that prefers the largest coverage and,
on ties, the deeper LCP interval (so intervals fall back to deep, stable sources
— exactly the trick in the note). Links are accepted only when coverage is
**≥ 3** (`kMinCoverage` in `compress.hpp`; all heuristics + Phase II share
this floor). On the note's example it keeps **29/41** positions and returns
identical query results.

**Run-aware compression (`--algo run-dp`).** Call word `u` the *parent* of
word `v` when every occurrence of `v` is preceded, one add step back, by the
same symbol: then the add-1 sources of `I_v` are one contiguous block of `I_u`
of size `|I_v|`, a full-coverage link. Following parents `a` steps gives `v`'s
full link at add `a`. Parent positions are strictly smaller, so this is a
forest. Its unary paths are the runs (a repeat of length L gives L−k+1 words
with the same occurrences, one add apart). Its branchings are run words that
also occur elsewhere, i.e. the parent's block is only part of `I_u`.
Restricted to full links, each word is kept whole or deleted by a link to a
kept ancestor at most `max_add` up; the words in between may be deleted too.
Minimising the kept mass is a tree DP in O(words·max_add), which on one run
keeps every (A+1)-th word. Full links are found from the forest rather than
by trying adds, so by default (`GCSA_RUNDP_REACH` unset) their reach is
unlimited and the optimum is simply "keep the roots", O(words); only the
partial links below are capped by `--max-add`. Roots have only partial links, whose sources are
often run words, so before the final DP each root (size-first) claims the
partial link maximising coverage − price. The price is the exact rise in the
forest optimum from forcing the source word whole, from an outside pass of the
same DP. Words pinned that way are forced whole, and a greedy pass then fills
the remaining partial links. On run-structured inputs the Phase I result is
within 1–2 % of `lower_bound` (98.6–99.1 % deletion efficiency on n1 and the
repeat inputs, against 69–81 % for the other algorithms).

**run-dp's forest with an exact root step (`--algo run-pfdp`).** run-dp's
weak point is the roots: on lextext and gapped shapes most words are roots,
and run-dp gives them one greedy, size-first pass. run-pfdp keeps run-dp's
forest and unlimited-reach full links, and settles the roots with
pseudoforest-dp's exact DP instead (`compress_pseudoforest_dp_`, `run_pfdp`):
- **Stage R**, in rounds: every run word poses its full link to its topmost
  intact ancestor; every other word poses its best link net of price. A link
  reading run word `u` costs `|I_u|`, split over the words whose top link
  reads `u` (`GCSA_RUNPFDP_SHARE=0`: not split). A link reading a non-run
  word `S`, usually another root, costs `S`'s own best link coverage, split
  over every word with an available link reading `S`
  (`GCSA_RUNPFDP_ROOTPRICE=0` turns this off). The pseudoforest DP decides
  all of them together. A run word has a conflict edge only to its own parent
  (deeper ones re-anchor), and a leaf run word gets a keep credit, its best
  partial link's coverage, as its fallback. Only the non-run words' chosen
  links are accepted, so the roots' ranks stay unpinned and a root that loses
  a round can try another link.
- **Stage F**: full links, top-down, to the topmost intact ancestor (run-dp's
  rule).
- Then ordinary pseudoforest-dp-iterate rounds on the rest, the leftover
  sweep and Phase II.

The root-source price (added 2026-11-27) is there because the DP only sees
the readers whose one posed link reads a source. Without it, it linked
sources that several other roots could have read, and those roots lost
their fallback for good. On kestrel, plain k = 21, run-pfdp went from 0.7 %
more positions than run-dp after Phase I to 0.2 % fewer. It does not change
the cached-index format, but `.gci` names for run-pfdp carry a revision
(`gci_algo_revision`), so an index cached by the earlier version is not
reused.

Phase I, max-add 8, with the root-source price (|C| against run-dp):

| input | plain 21 | plain 30 | lextext 21 | gapped 11/18 | gapped 11/16 |
|---|---|---|---|---|---|
| E. coli, 1 genome | −0.00 % | −0.00 % | −0.00 % | −0.01 % | −0.01 % |
| E. coli, 10 genomes | −0.08 % | −0.05 % | −6.1 % | −4.9 % | −5.0 % |
| kestrel | −0.18 % | −0.16 % | −0.73 % | −1.8 % | −2.3 % |

Converged (retarget and LNS run to their fixed point), max-add 8: 10 genomes
plain 21 −0.01 %, lextext 21 −0.19 %, gapped 11/18 −3.1 %; kestrel gapped
11/18 −1.3 %, but kestrel plain 21 +0.9 %: Phase II gains more starting from
run-dp's solution there. run-pfdp takes 1.3–5× run-dp's Phase I time.
The graph build of all pseudoforest-dp variants is deterministic since
2026-11-26: results no longer depend on the thread count.

**Choosing the LCP intervals optimally is the open research core of the project**
(see below); the greedy here is a correct, reasonable baseline.

### Byte-level encoding (serialize.hpp)
The hash table is packed into a byte array `H` with a marker byte per entry:

```
bit7   : H_offset present     bit2   : H_rest present
bit6-5 : offset count bytes-1 bit1-0 : rest count bytes-1
bit4-3 : offset add bytes-1
```

Positions use `pb = ⌈log2(max)/8⌉` bytes; `add`/`num` use 1–4 bytes. A
select-supported bitvector `S_H` marks entry starts; `select(i)` locates entry
`i`, where `i` is the rank of the k-mer name (binary search over the sorted
names, i.e. the note's rank/EF-bitvector lookup). The marker byte reproduces the
note's worked example: `(2000000,16,300),(3000000000,24) → 10100100`, 13 bytes.

### What the size report compares against

Every build prints three lines of size accounting:

```
pb(bytes/pos)=4  |C|*pb=...  H=...  S_H=...  names=...  total=...  (full SA would be ... bytes; 126.7%)
baseline (full SA + rest-only H): pb=4  m*pb=...  H=...  S_H=...  names=...  total=...
vs. baseline: 88.4%  (C -...  H +...  S_H +0  names +0  total -...)
```

The **"full SA"** percentage on the first line compares the index against a bare
uncompressed suffix array. Keep it for continuity with archived logs, but do not
quote it as the compression ratio: a bare SA does not answer our query. It has
no k-mer → interval map at all, so locating a k-mer in it is a binary search
over the text, not a constant-time lookup. Against that yardstick the index
looks *bigger* than what it replaces (126.7% on the human frequent-k-mer input)
purely because the hash table has no counterpart on the other side.

The **baseline** line is the like-for-like competitor — the *uncompressed* index
with the same query interface:

- the full suffix array (all `m` positions, nothing shared between k-mers), plus
- a hash table in which every k-mer's entry is a single `H_rest = (pos, num)`
  pointing at that k-mer's own interval `I_c`. No `H_offset` ever appears,
  because nothing is reconstructed from anything else.

Everything else is held fixed on purpose — same marker-byte layout, same
variable-width count fields, same EF cost model for `S_H` and the name index,
same `pb` rule — so the `vs. baseline` delta isolates exactly what differential
compression buys and costs: `C` shrinks from `m` to `|C|` positions, while `H`
grows by one `H_offset` (`pb + add + num` bytes) per compressed k-mer. `S_H` and
`names` are the same on both sides by construction.

The correction is large whenever the hash table is a large fraction of the
structure, i.e. for high-weight shapes with many distinct k-mers: the human
`#####################` frequent-k-mer run reads 126.7% against a bare SA and
**88.4%** against the baseline, and a single E. coli genome at the same shape
(where nearly every 21-mer is unique, so there is almost nothing to compress)
reads 371.1% against a bare SA and 99.8% against the baseline.

### Component-wise: what H is made of

Three further lines break the single `H=` figure down on both sides:

```
entry mix: rest-only=4815234  offset-only=11653  both=595  empty=0  (K=4827482)
H bytes  : marker=4827482  off(pos/add/num)=36744/12248/12248  rest(pos/num)=14447487/4815829   [baseline: marker=4827482  rest(pos/num)=14482446/4827482]
links    : 12248 offsets covering 50200 positions (avg coverage 4.10; |C| holds 4984635)
```

`entry mix` says how much of the table compression actually touched;
`links` gives the realized coverage distribution's mean, which is what
`--min-coverage` is trading against. The line to watch is `rest_pos` in
`H bytes`: SA intervals are contiguous **and in name order**, and so are the
per-name kept runs in `C`, so on both sides the i-th entry's position is
derivable rather than stored. EF-coding the K run boundaries gives
`pos = select(i)` and `num = select(i+1) - select(i)`, which removes the marker
bytes, `rest_pos`, `rest_num` *and* `S_H` (what remains of H is a fixed-width
array needing no entry index). `bench/baseline_from_log.py --project-implicit`
costs that out from a log; on E. coli at `-s 14` it takes both sides down 55%,
from 46.6/46.7 MB to 21.2/21.3 MB, leaving the ratio at 99.6% vs 99.7%.

That is worth internalizing: on low-repetition inputs the structural redundancy
in the *encoding* is far larger than anything the source-selection algorithms
are fighting over. The projection is deliberately not printed by `gcsa` itself,
so it cannot be mistaken for a measurement of something that exists.

The invariants behind these numbers are checked in the self-test path: the
breakdown sums to `bytes_H()` on both sides, `rest_positions == |C|`, and
`offset_positions == m - |C|` (every SA position is either kept in C, named by
exactly one rest run, or reconstructed by exactly one offset).

### The EF cost model

`S_H` and the name index are both priced as Elias-Fano (`ef_bits()` in
`serialize.hpp`), which is what makes them cheap enough to be worth having:
`names` maps a ~42-bit k-mer name to its rank in ~17 bits/name, where a plain
sorted array of 8-byte names would cost 892 MB on the human run, and `S_H`
locates an entry's bytes in H in ~4.6 bits/entry against 446 MB for a flat
4-byte pointer array.

EF splits each value of a monotone sequence at bit `ell`: the low `ell` bits go
into a fixed-width array (`n*ell` bits), and the high parts go into a bucket
bitvector with one 1 per value and one 0 per bucket (`n + ceil(u/2^ell)` bits).
That is what buys O(1) `select(i) = x_i`, via
`x_i = ((select1(high,i) - i) << ell) | low[i]`. Total space lands within about
half a bit per value of `log2(C(u,n))`, the information-theoretic floor.

Two caveats worth carrying into any write-up:

- **Priced, not implemented.** `SelectBitvector::starts` is a plain
  `std::vector<uint64_t>` and `name_rank()` is a `std::lower_bound` (O(log K)).
  The size report projects the EF structure; the code does not build it. The
  project's *constant-time* lookup claim rests on EF's O(1) `select` and its
  O(1)-**expected** predecessor search, not on that binary search.
- **Select support is not counted**, on either side: the o(n) rank/select
  structure over the bucket bitvector costs ~0.1-0.25 bits/value in practice.

`ef_bits()` was corrected on Sep 18 2026 — it previously assumed the bucket
array was exactly `2n` bits, which understated `S_H` by 14% on the human run.
**Absolute `S_H`/`names` byte counts from logs written before that date are not
comparable with ones printed after it**; ratios are, since both sides of the
baseline comparison moved together (88.45% → 88.51% on that run).

Implementation is in `serialize.hpp`: `uncompressed_baseline_sizes()` is
size-only (one pass over the hash table — a k-mer's `|I_c|` is recoverable from
its entry as `off_num + rest_num`) and never materializes the 2.2 GB baseline
position array, so it is free to print on every run.
`serialize_uncompressed_baseline()` builds the baseline for real and is checked
in the self-test path. To re-score a log written before this existed without
re-running the build, use `bench/baseline_from_log.py` — it brackets the
baseline from `m`, `K` and `pb` alone (the only unknown is the `|I_c|`
distribution, and `sum_c |I_c| = m` pins the count-field widths to within a few
parts in 10^4). It reads the baseline straight back out of any log that already
carries one, and falls back to the estimate — under the legacy EF cost model,
to stay consistent with that log's own `total` — only for older logs.

## Validation

`./gcsa` runs, on every build:
- brute-force check: `positions_of(c)` equals the true position set for every `c`;
- serialized round-trip: decoding straight from the packed bytes gives the same;
- baseline round-trip: the uncompressed baseline, built for real, answers the
  same queries, *and* the size-only accounting used for the report agrees with
  the encoder byte for byte (so the baseline can't quietly become a strawman);
- the marker-byte check against the note's example.

All pass for contiguous and gapped shapes on the bundled genomes. Example
compression on a 180 kb repetitive input: `####.####` → **40% of the full SA**.

## Limitations & research extensions

- **Source selection**: five heuristics — `greedy-size` (availability-aware,
  largest-coverage-first; formerly named `greedy`), `greedy-degree` (degree-aware
  greedy MWIS on a richer graph, below), `dep-order`, `pseudoforest-dp`
  (exact DP on the full preference pseudoforest, below, single-fire), and
  `pseudoforest-dp-iterate` (the same DP, iterated to a fixed point, below).
  Every one of these builds its own initial accepted set (its "Phase I"),
  then hands it to the same shared Phase II: the dirty-set unpin/retarget
  pass followed by the exact cluster LNS (see `run_phase2_and_lns_` in
  `compress.hpp`). Both run by default and each can be switched off on its
  own -- `GCSA_DISABLE_RETARGET=1` runs the LNS alone, `GCSA_DISABLE_LNS=1`
  runs the retarget pass alone, and setting both exposes any algorithm's
  Phase I / DP output as-is. Disabling a pass skips its setup too, so
  `GCSA_DISABLE_LNS=1` also avoids building the LNS dependency graph, which
  is the bulk of that pass's cost on large inputs. (`GCSA_LNS_ONLY` and
  `GCSA_DISABLE_PHASE2` are deprecated spellings of `GCSA_DISABLE_RETARGET`
  -- despite its name the latter never disabled the LNS.) Use
  `./gcsa --algo <name>` or `./compare_algos`.
  Candidate/preference enumeration in `greedy-degree`, `dep-order`, and
  `pseudoforest-dp`/`pseudoforest-dp-iterate` is parallelized via
  `std::thread` (`GCSA_THREADS=N`, default=`hardware_concurrency`), as is
  Phase II's dirty-set re-enumeration for every algorithm, and as is
  `pseudoforest-dp`'s leftover greedy sweep -- that sweep re-enumerates each
  still-unresolved word's best *available* candidate, which dominates its
  cost (~43-54us/word, and ~30% of a `pseudoforest-dp` run's wall clock on
  the pangenome / frequent-k-mer inputs) and is independent per word, so it
  is enumerated in parallel and then accepted sequentially in the same
  size-descending order as before. This is exact rather than approximate:
  within the sweep `accept_` only ever raises `removed_`/`pin_count_`, so
  availability shrinks monotonically and a precomputed candidate that is
  still available is still that word's best; one that has gone is simply
  re-enumerated, exactly as the old sequential loop did for every word.
  `GCSA_LEFTOVER_PARALLEL=0` restores the original one-word-at-a-time sweep
  (for A/B timing), and `GCSA_LEFTOVER_CHUNK=N` (default 1048576) sets how
  many words are enumerated per batch, bounding the extra memory. With
  `GCSA_TIMING=1` the sweep reports `words=`, `accepted=` and `rechecked=`
  so the fast-path hit rate is visible. Set
  `GCSA_TIMING=1` for per-phase ms (Phase I / accept / Phase II; Phase II
  also prints the generation it reached out of the budget and why it
  stopped, as `gen X/Y (<budget source>, stop=<reason>)` with `reason` one
  of `fixed-point|max-iters|adaptive-stall`).
  Phase II runs a fixed budget of 100 dirty generations
  (`kPhase2DefaultIters`), stopping earlier if it reaches a fixed point. A
  generation here is one sweep of the dirty set: retargeting a word frees the
  source ranks it had pinned, which can make a better candidate legal for some
  *other* word, and those get queued for the next generation. So a budget of 1
  does the initial sweep and discards the queue it just built -- which is what
  `auto-large-m` does on every input with `m >= 1e6`.
  Budget precedence, most specific first: `GCSA_RETARGET_ITERS` (this pass
  alone), else `--phase2-iters N`, else `GCSA_PHASE2_MAX_ITERS`, else
  `GCSA_PHASE2_FAST`/`auto-large-m`, else the default; `GCSA_TIMING=1` reports
  the effective value and its source. Everything from `--phase2-iters` down
  sets the LNS too, so use `GCSA_RETARGET_ITERS` / `GCSA_LNS_ITERS` to move one
  without the other.
  This pass is additionally capped by wall clock at roughly Phase I's duration
  (`GCSA_PHASE2_TIME_RATIO`, `GCSA_PHASE2_MIN_MS`), reported as
  `stop=phase1-time-budget`. That makes `|C|` a function of machine speed and
  load: with the cap landing mid-work, 10 identical runs of one config gave 10
  different `|C|` spanning 26188-37858, against 7000 every time with the cap
  off. `GCSA_DISABLE_RETARGET_TIMEOUT=1` removes elapsed time from the stopping
  rule entirely, leaving the generation budget and the fixed point -- use it
  for any number that has to be comparable across machines. The LNS has no
  wall-clock cap. The
  adaptive early-stop
  (`GCSA_PHASE2_MIN_GAIN`, `GCSA_PHASE2_STALL`) ends generations when kept-drop
  plateaus, but is disabled by default (`GCSA_PHASE2_STALL=0`).
- **Phase II cluster LNS**: since `|C| = m -` total coverage and the only
  constraints are one link per name plus "a chosen link's sources are
  not covered by another chosen link" (both *pairwise* — there is no acyclicity
  requirement), a small set of names can be re-optimized *exactly* with the rest
  of the assignment frozen. Names are dependent when one's candidate sources
  from the other's interval; clusters are bounded BFS components of that graph,
  solved by branch-and-bound over each member's candidates plus "no link".
  Sharing a source is deliberately *not* a dependency — sources are read-only,
  so two links may share them. This recovers the ILP optimum on the two known
  forest-restriction counterexamples (`ACACACACACAC`, `ACGTACGTACGTACGTACGT`).
  It runs after the retarget loop rather than instead of it, for every
  algorithm (see `run_phase2_and_lns_`): retargeting reaches composite-`add`
  links the static candidate cache does not hold. Knobs:
  `GCSA_LNS_CLUSTER` (max names per cluster, default 8), `GCSA_LNS_OPTS`
  (candidates considered per name, 12), `GCSA_LNS_DEGREE` (dependency-graph
  degree cap, 16), `GCSA_LNS_NODES` (enumeration budget per cluster, 20000;
  clusters that exceed it retry at size 4), `GCSA_DISABLE_RETARGET=1` (skip
  the retarget loop and run the LNS alone), `GCSA_DISABLE_LNS=1` (skip this
  pass entirely, graph build included), `GCSA_TRACE_LNS=1`. The payoff grows with
  `--max-add`; on a `--max-add 16` sweep the LNS beat the retarget loop alone
  on the large majority of configs and never lost.
  `GCSA_LNS_CLUSTER` and `GCSA_LNS_NODES` bind *jointly*, and raising them
  together is the single largest quality lever: a bigger `--max-add` densifies
  the dependency graph, so a fixed 8-name ball covers less of each name's real
  neighborhood, but a larger ball also overruns the enumeration budget and falls
  back to 4 names, which costs more than it gained. At cap 8 the node budget is
  irrelevant (0-1 aborts, 20x makes no difference); at cap 16 it is decisive
  (`--max-add 16`: 233826 at 20000 nodes vs 169388 at 400000). `GCSA_LNS_AUTO=1`
  sizes both from the measured mean degree. It is off by default because it
  costs 30-80x runtime — a dial, not a free win.
- **Exact pseudoforest DP (`pseudoforest-dp`)**: instead of a forest, builds
  every still-unresolved name's *preference* graph directly — its single
  best candidate, out-degree ≤ 1 (a name has at most one preferred source),
  with a real edge only when that candidate's source rank range actually
  overlaps the covered set of the source's own preferred candidate. This
  graph is a pseudoforest (every component is a tree, or a tree plus one
  extra edge closing a single cycle — see `doc/exact_pseudoforest_dp.pdf`,
  "Sparsifying the graph"), so no edge is ever dropped to force acyclicity
  (unlike a plain preference-forest build): tree components solve with a KEEP vs
  COMPRESS recurrence, and each unicyclic component's one cycle is solved
  exactly by fixing one cycle node's status and folding the ring into two
  forced scenarios (whichever is cheaper). A single greedy leftover sweep
  then mops up whatever the one-candidate-per-name sparsification couldn't
  see (every candidate for a name, not just its preferred one — including
  self-references), followed by Phase II. `GCSA_PFDP_RANK_AWARE=0` reverts
  to treating every candidate-with-a-preference as a real dependency edge
  (the pre-conflict-checked, more conservative graph). `GCSA_TRACE_PFDP=1`
  dumps each round's graph and cycle folds.
  `--algo pseudoforest-dp-iterate` (or the legacy `GCSA_PFDP_ITERATE=1`
  override on plain `pseudoforest-dp`) repeats the extract/solve step to a
  fixed point — each further round re-extracting the *currently available*
  best candidate for every still-unresolved name over the shrunk residual
  instance — before ever falling back to the leftover sweep (the doc's
  "Iterative DP" idea, `GCSA_PFDP_MAX_ROUNDS` caps the round count if ever
  needed, unbounded by default).
  Those later rounds pick from round 0's cached, availability-agnostic
  top-`kCandCacheDefaultCap` (64) list per word, so once accepts have consumed
  a word's whole cached list it leaves the DP for good even though the SA may
  still hold available lower-coverage candidates for it — which is exactly
  what the leftover sweep afterwards picks up, and why `pfdpi`'s leftover gain
  is small but never zero. `GCSA_PFDP_REENUM=1` (off by default) repairs
  exactly that case. Later rounds still read the cache first; a word whose
  cached list yields nothing available *and* was truncated by the cap then
  re-enumerates from the SA with the availability filter on, recovering the
  candidates the cap hid. Both conditions matter -- a word whose list was
  never capped already has its whole universe cached, so if none of it is
  available then none exists, and re-enumerating it would be pure waste.
  That targeting is what keeps this cheap: on `t_big`/`#####`/`--max-add
  1024` the repair fires for one word and adds +101ms / +134ms on rounds 1
  and 2 (1.08x the candidate-enumeration total), where blanket
  re-enumeration of every unresolved word cost +1494ms / +1450ms for the
  identical result (1.95x). Rounds enumerate over *intervals*, not over DP
  nodes, which is why the blanket form is so expensive: accepting a few
  hundred words barely shrinks the population walked next round, so round 1
  re-enumerates almost as many words as round 0 to discover that only a
  handful still have a usable candidate. The cache is never written with a
  filtered list: Phase II still reads round 0's unfiltered universe and
  filters it for itself. `GCSA_TIMING=1` reports how many words each round's
  repair recovered. Measured on 70 synthetic configurations it moved the
  leftover sweep's work into the exact DP (`n_leftover` dropping to 0
  wherever it had been non-zero) with final `|C|` unchanged in every one --
  i.e. it fixes the blindness, but on those inputs the greedy sweep was
  already reaching the same solution the DP does.
  The point of that is structural: if per-round re-enumeration means the
  leftover sweep can never accept anything, the pipeline collapses from four
  stages (DP / leftover / retarget / LNS) to three, which is materially easier
  to describe. That redundancy is *checked, not assumed*. It does not follow by
  construction -- a candidate whose source name is absent from the graph's
  `by_name` is dropped, and the round loop stops on "the DP chose nothing"
  rather than "no candidate remains" -- so an iterating, re-enumerating run
  that reaches its own fixed point and *then* sees the sweep accept a word
  prints a loud `[INVARIANT-VIOLATION]` line, and `GCSA_TIMING=1` records
  `invariant=held|VIOLATED|n/a` on every run (`n/a` when the premise does not
  apply: single-fire, re-enumeration off, or `GCSA_PFDP_MAX_ROUNDS` cutting
  the loop short). Across the 70 configurations the invariant held on all 70;
  the warning path itself was exercised by disabling the repair in a throwaway
  build, which correctly reported 37 surviving words. Note the synthetic set is
  a weak test -- 62 of those 70 already had `n_leftover == 0` without the
  change, so only 8 genuinely exercised it. The pangenome and frequent-k-mer
  inputs, where the sweep resolves thousands of words, are the real check. Worth re-measuring on the pangenome
  and frequent-k-mer inputs, where the leftover sweep resolves far more words
  (67k on `pangenome_ecoli_real_n10`, 10k on `kestrel_freq_kmers`) and so has
  more chance to be beaten by an exact solve. Kept as its own algorithm rather than a
  hidden env-var toggle so it can be swept and compared on equal footing
  with the rest. This is not a strict win despite every round being an exact
  solve: each round commits, in one batch snapshot, to one candidate per
  name and can't fall back to that name's second-best candidate within the
  round the way the live, one-at-a-time leftover sweep can. Measured on the
  `bench/` E. coli genomes across shapes and `--max-add`, the end-to-end
  effect is a coin flip — usually zero, otherwise a handful of `|C|`
  positions out of several million kept, in either direction — so it's off
  by default pending a wider sweep.
- **Degree-aware greedy MWIS (`greedy-degree`)**: `greedy-size` weighs a
  candidate only by its own coverage, ignoring how many *other* words'
  candidates it knocks out by consuming their shared source rows.
  `greedy-degree` builds a richer conflict graph -- every word's full
  `cand_cache` (up to 64 candidates each, the existing cap that keeps this
  from re-enumerating the full link universe and OOMing), not just each
  word's single preferred pick -- and scores each candidate as
  `coverage - sum(best still-conflicting candidate's coverage, one term per
  distinct conflicting word)`, popped in decreasing score order via a lazy
  priority queue (stale entries are recomputed on pop and re-pushed; a
  candidate's true score only rises as conflicting words resolve, so a
  popped entry matching its pushed score is provably the current max -- no
  separate leftover pass is needed). Same-word candidates are *not*
  materialized as graph edges (that would be `O(64^2)` per word and is
  redundant with `accept_()`'s own exclusivity bookkeeping); a word drops
  out of every remaining candidate's penalty the moment any of its own
  candidates is accepted, via a resolved-words set. The penalty term must be
  each conflicting word's *locally* best conflicting candidate, not that
  word's globally preferred one -- using the global preference would just
  reconstruct `pseudoforest-dp`'s own preference edges and add no
  information beyond what the exact DP already solves. Availability
  (`accept_()`/`cand_available_()`) is authoritative throughout, same as
  every other algorithm. `GCSA_TRACE_GREEDY_DEGREE=1` traces each accept.
  Empirically mixed so far (measured via `./compare_algos`, not yet swept as
  widely as the others): on shorter/lower-repetition synthetic inputs it can
  lose to plain `greedy-size` by a few percent `|C|`, since the richer graph
  sometimes talks itself out of a locally-large candidate over conflicts that
  never actually collide once resolution order is fixed; on more repetitive
  inputs (more reps of a fixed motif) it converges to within a fraction of a
  percent of `dep-order`/`pseudoforest-dp` and can beat
  `greedy-size` outright (e.g. ~3.4% fewer kept positions on a `motif-len 200`
  / `reps 40..100` sweep). Correctness (self-test + serialized round-trip) is
  clean in every configuration tried.
- **Link universe (what a differential link may look like)**: an `H_offset`
  entry `(pos, add, num)` decodes to `{C[pos+t] + add*span}`, i.e. it reads
  `num` consecutive *kept* entries of `C` and shifts them. A link is therefore
  decodable iff its source ranks are all kept, its covered ranks are all
  dropped, every covered rank is the `add*span` successor of the matching
  source rank and carries the target k-mer, coverage is `>= kMinCoverage`, and
  the name has at most one offset entry. Keeping the source and dropping the
  covered set already forces `src ∩ covered = ∅`, and `C` holds literal
  positions, so decoding never recurses — there is no acyclicity condition.
  In particular **intra-interval** links (source overlapping `I_c` itself) and
  **non-maximal / low-lcp source runs** are all legal; the note's
  `lcp >= add+1` maximal-run rule is a pruning heuristic, not a correctness
  requirement. `GCSA_INTRA_LINKS=0` restores the old "source entirely outside
  `I_c`" rule for the heuristics.
  `enumerate_candidates_` (the heuristics' search, as opposed to
  `enumerate_all_links_`/`collect_diff_problem`'s exact universe above) still
  applies that `lcp >= add+1` rule by default when grouping consecutive source
  ranks into one run, even though it's not required — every rank the grouping
  loop considers already has a verified-valid successor (`pred_lexpos_`/
  `succ_lexpos_` are exact inverses), so a low-LCP run between two otherwise
  fine, rank-adjacent sources can fragment one real link into pieces too small
  to individually clear `kMinCoverage`. `GCSA_CROSS_LCP=1` drops that clause
  (numeric adjacency alone decides grouping). Never changes correctness
  (self-test/round-trip pass either way — it only ever adds valid candidates
  to the search) and measured strictly better `|C|` on real genomic inputs
  across every algorithm, but is not a strict win in general: on a repeat-
  heavy synthetic input, Greedy/DepOrder got slightly *worse* (bigger merged
  runs make `emit_run_`'s all-or-nothing availability check more fragile —
  one already-pinned/removed rank anywhere in a larger window blocks the
  whole candidate, where a smaller LCP-bounded window would have left a
  neighboring piece usable) while the DP-based algorithms still improved.
  Off by default pending a sweep across `bench/`'s tunable-repetitiveness and
  pangenome categories, where this trade-off should actually get decided.
- **ILP baseline (exact |C| on small instances)**: `make ilp_baseline` builds
  `./ilp_baseline`, which enumerates the **full link universe** above
  (`kMinCoverage=3`, `--max-add` default 8), writes a CPLEX `.lp`, and solves
  with `cbc` / `glpsol` on `PATH` (else brute-force when tiny, else LP-only).
  Since that universe is a superset of what any heuristic can build, the
  reported optimum is a valid lower bound for all of them. Reports optimal
  `|C|`, heuristic `|C|`, optimality gap, a keep-set self-check, an end-to-end
  decode check (materializes the ILP solution and compares `positions_of`
  against brute force), and whether the optimum bounds every algorithm:
  ```
  ./ilp_baseline "ACGTCTTAAACCCTCGTCTTAAACCCAACGTCTTAAACCC" "#.#"
  ./ilp_baseline "GCCTTTAAAGGCCTTTAAAGGCCTTTAAAG" "#.#"
  ```
  `--universe` / `GCSA_LINK_UNIVERSE` picks the candidate set: `full`
  (default, exact), `maximal` (maximal source runs only) or `legacy` (the
  heuristics' `enumerate_candidates_` view). `full` costs `O(L^2)` links per
  source run of length `L`, so on repetitive inputs the LP grows quickly —
  e.g. `GCCTTTAAAG`×12 with `#.#` goes from 77 candidates / 0.07 s (`legacy`)
  to 3625 candidates / 8.4 s (`full`). `maximal` and `legacy` are faster but
  are **not** lower bounds.
- **Suffix array construction**: a linear-time integer-alphabet SA-IS
  (`src/sais.hpp`) is the default; libdivsufsort is no longer a build dependency.
  SA-IS and its indices are currently `int32_t`; for texts longer than 2³¹,
  switch the `Idx` alias in `sais.hpp` and `sais_int`'s return type to 64-bit (or
  drop in `divsufsort64`). The rest of the pipeline is unchanged.
- **Succinct structures**: `S_H` and the name index are counted with an
  Elias–Fano cost model but stored as plain arrays; wire in sdsl-lite for real
  EF/rank-select in a production build.
