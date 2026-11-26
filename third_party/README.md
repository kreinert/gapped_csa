# Vendored header-only libraries

Used only by `bench_lookup` (`src/lookup.hpp`). The rest of the project needs
nothing from this directory. Only the headers that `bench_lookup` includes are
copied, each with its upstream license.

| directory | upstream | commit | license | used for |
|---|---|---|---|---|
| `pthash/include` | https://github.com/jermp/pthash | aea5613 | MIT | PTHash minimal perfect hash (step 1 = mphf, default) |
| `pthash/external/bits/include` | https://github.com/jermp/bits | f5498a8 + local patch | MIT | `bits::elias_fano` for S_H and S_B |
| `pthash/external/bits/external/essentials/include` | https://github.com/jermp/essentials | 9da682f | MIT | support code for bits / PTHash |
| `pthash/external/xxHash` | https://github.com/Cyan4973/xxHash | d4ad85e | BSD-2 | hash function used by PTHash |
| `pthash/external/mm_file/include` | https://github.com/jermp/mm_file | 5b52913 | MIT | included by PTHash (memory-mapped files; not used at run time) |
| `BBHash` | https://github.com/rizkg/BBHash | be4220c | MIT | BBHash minimal perfect hash (`--mphf bbhash`; what RapMap uses) |
| `sparsepp` | https://github.com/greg7mdp/sparsepp | da6ab38 | BSD-3 | `spp::sparse_hash_map` (RapMap's default k-mer hash table) |

**Local patch** in `pthash/external/bits/include/elias_fano.hpp`, line 48:
`util::msb(universe / n)` → `util::msbll(universe / n)`. `msb` takes a 32-bit
argument, so when universe / n ≥ 2^32 the low-bit width came out wrong and the
high-bits array blew up (e.g. 1423 instead of ~42 bits per element for
weight-30 k-mer names). Results were still correct, only far too large. Keep
this patch when updating, unless upstream has fixed it.

To update one, copy the same files from a newer checkout and change the commit
column. The include paths are set in the `bench_lookup` target of the Makefile.
