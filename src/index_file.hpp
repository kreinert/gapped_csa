// index_file.hpp -- save / load a compression result ("compressed index"), so
// lookup experiments (bench_lookup) can reuse one compression run instead of
// recompressing every time.
//
// What is stored is the compression *decision*, not a query layout:
//   * which SA ranks were removed (a bitmap, m bits), and
//   * for each linked k-mer: its interval number, and the link (off_pos into C,
//     add, num).
// C, the hash table and rank_to_C all follow from those and the SA, exactly as
// CompressedIndex::finalize_ derives them; CompressedIndex::restore_compressed
// rebuilds them. So the file is small (m/8 bytes + 24 bytes per link), and it
// must be read together with the SA it was computed on -- the same .gsa blob,
// or the same FASTA rebuilt. The header records that SA's identity (text hash,
// SA cache key, m) and the loader refuses any other SA.
//
// The header also records everything that changes the compression result: the
// shape argument (-s, including k for a plain SA), --algo, --max-add,
// --phase2-iters, the resolved --min-coverage, and every GCSA_* environment
// variable except the ones that only affect logging or speed (gci_settings).
// --index-cache names files after a hash of all of it, so a run with different
// settings can never pick up another run's file. A checksum over the rebuilt
// hash table is checked on load.
//
// Not covered: a change to the compression code itself. A file written by an
// older build loads fine as long as the format version matches, and describes
// what that build computed.
//
// Layout (host byte order, same-machine cache like the .gsa blob):
//   magic        8   "GCSAGCI\0"
//   version      u32
//   endian       u32 0x01020304
//   sa_key       str (u32 length + bytes): the .gsa cache key ("plain" or the pattern)
//   shape        str: the -s argument ("21" for a plain SA with k=21, else the pattern)
//   algo         str
//   settings     str: "NAME=VALUE\n" lines, sorted (see gci_settings)
//   text_hash    u64, n u64, m u64
//   max_add      i32, phase2_iters i32, min_coverage i32, reserved i32
//   kmers        u64 (intervals), stored u64 (|C|), links u64
//   table_hash   u64 FNV-1a over the hash table in interval order
//   removed      ((m+63)/64) * u64
//   links        links * 24 bytes {u32 interval, u32 add, u32 num, u32 0, u64 off_pos}
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <unistd.h>

#include "compress.hpp"
#include "gapped_sa.hpp"

extern char** environ;

namespace gcsa {

static constexpr uint32_t kGciVersion = 1;
static constexpr uint32_t kGciEndian  = 0x01020304u;

struct GciHeader {
    std::string sa_key, shape, algo, settings;
    uint64_t text_hash = 0, n = 0, m = 0;
    int32_t max_add = 0, phase2_iters = 0, min_coverage = 0;
    uint64_t kmers = 0, stored = 0, links = 0, table_hash = 0;
};

// GCSA_* variables that only change logging, self-tests or thread count, not
// the compression result; everything else under GCSA_ is recorded.
inline bool gci_setting_ignored(const std::string& name) {
    static const char* const kIgnore[] = {"GCSA_TIMING", "GCSA_QUIET", "GCSA_SKIP_SELFTEST", "GCSA_THREADS"};
    for (const char* x : kIgnore) if (name == x) return true;
    return name.rfind("GCSA_TRACE_", 0) == 0;
}
inline std::string gci_settings() {
    std::vector<std::string> v;
    for (char** e = environ; e && *e; ++e) {
        const std::string kv = *e;
        const size_t eq = kv.find('=');
        if (eq == std::string::npos || kv.rfind("GCSA_", 0) != 0) continue;
        if (gci_setting_ignored(kv.substr(0, eq))) continue;
        v.push_back(kv);
    }
    std::sort(v.begin(), v.end());
    std::string s; for (const auto& x : v) { s += x; s += '\n'; }
    return s;
}

// FNV-1a over the table in interval order -- the check that a file, applied
// to its SA, reproduces the table it was saved from.
inline uint64_t gci_table_hash(const CompressedIndex& idx) {
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](uint64_t v) { for (int k = 0; k < 8; ++k) { h ^= (v >> (8 * k)) & 0xFF; h *= 1099511628211ull; } };
    for (const auto& iv : idx.sa_intervals()) {
        const HashEntry& e = idx.table().at(iv.name);
        mix(iv.name);
        mix(e.has_offset); mix(e.off_pos); mix(e.off_add); mix(e.off_num);
        mix(e.has_rest);   mix(e.rest_pos); mix(e.rest_num);
    }
    return h;
}

// File name under --index-cache: the SA's text hash, then a hash of the shape
// argument, algorithm, max-add, phase2 iterations, min-coverage and settings.
// An algorithm whose results changed under the same settings gets a revision
// here, so a cache never hands back an index the current code would not build.
inline const char* gci_algo_revision(const std::string& algo) {
    if (algo == "run-pfdp") return "r2";   // 2026-11-27: root sources priced (GCSA_RUNPFDP_ROOTPRICE)
    return "";
}
inline std::string gci_file_name(const GciHeader& h) {
    std::string key = h.shape + "|" + h.algo + "|" + std::to_string(h.max_add) + "|" +
                      std::to_string(h.phase2_iters) + "|" + std::to_string(h.min_coverage) + "|" + h.settings;
    if (*gci_algo_revision(h.algo)) key += std::string("|") + gci_algo_revision(h.algo);
    char buf[96];
    std::snprintf(buf, sizeof buf, "%016llx_%016llx.gci", (unsigned long long)h.text_hash,
                  (unsigned long long)gcsa_fnv1a(key.data(), key.size()));
    return std::string(buf);
}

// Header for an index built by this process (settings from the environment).
inline GciHeader gci_header_for(const CompressedIndex& idx, const std::string& sa_key, const std::string& shape_arg,
                                int max_add, int phase2_iters, int min_coverage) {
    GciHeader h;
    h.sa_key = sa_key; h.shape = shape_arg; h.algo = algo_name(idx.algo()); h.settings = gci_settings();
    h.text_hash = gcsa_text_hash(idx.gsa().text); h.n = idx.gsa().n; h.m = idx.gsa().m();
    h.max_add = max_add; h.phase2_iters = phase2_iters; h.min_coverage = min_coverage;
    return h;
}

inline bool gci_fail(std::string* err, const std::string& why) { if (err) *err = why; return false; }

namespace detail {
inline void gci_put_str(std::ostream& o, const std::string& s) {
    const uint32_t len = (uint32_t)s.size(); gsa_put(o, &len, 4); gsa_put(o, s.data(), s.size());
}
inline bool gci_get_str(std::istream& i, std::string& s) {
    uint32_t len = 0; if (!gsa_get(i, &len, 4) || len > (1u << 20)) return false;
    s.assign(len, '\0'); return !len || gsa_get(i, &s[0], len);
}
}  // namespace detail

// Write idx's compression result. `h` comes from gci_header_for; the counts and
// the table hash are filled in here. Written to a temp name and renamed, like
// gsa_save, so a file at `path` is always whole.
inline bool gci_save(const CompressedIndex& idx, GciHeader h, const std::string& path, std::string* err) {
    const size_t m = idx.gsa().m();
    std::vector<uint64_t> removed((m + 63) / 64, 0);
    for (size_t r = 0; r < m; ++r) if (!idx.rank_kept((int32_t)r)) removed[r >> 6] |= uint64_t(1) << (r & 63);
    std::vector<CompressedIndex::SavedLink> links;
    const auto ivs = idx.sa_intervals();
    for (size_t i = 0; i < ivs.size(); ++i) {
        const HashEntry& e = idx.table().at(ivs[i].name);
        if (!e.has_offset) continue;
        if (i > 0xFFFFFFFFull) return gci_fail(err, "more than 2^32 k-mers");
        links.push_back({(uint32_t)i, e.off_add, e.off_num, 0u, e.off_pos});
    }
    h.kmers = ivs.size(); h.stored = idx.stored_positions(); h.links = links.size(); h.table_hash = gci_table_hash(idx);
    const std::string tmp = path + "." + std::to_string((long)::getpid()) + ".part";
    {
        std::ofstream o(tmp, std::ios::binary);
        if (!o) { return gci_fail(err, "cannot open " + tmp + " for writing"); }
        const uint32_t ver = kGciVersion, endian = kGciEndian;
        const int32_t reserved = 0;
        detail::gsa_put(o, "GCSAGCI\0", 8);
        detail::gsa_put(o, &ver, 4); detail::gsa_put(o, &endian, 4);
        detail::gci_put_str(o, h.sa_key); detail::gci_put_str(o, h.shape);
        detail::gci_put_str(o, h.algo);   detail::gci_put_str(o, h.settings);
        detail::gsa_put(o, &h.text_hash, 8); detail::gsa_put(o, &h.n, 8); detail::gsa_put(o, &h.m, 8);
        detail::gsa_put(o, &h.max_add, 4); detail::gsa_put(o, &h.phase2_iters, 4);
        detail::gsa_put(o, &h.min_coverage, 4); detail::gsa_put(o, &reserved, 4);
        detail::gsa_put(o, &h.kmers, 8); detail::gsa_put(o, &h.stored, 8);
        detail::gsa_put(o, &h.links, 8); detail::gsa_put(o, &h.table_hash, 8);
        detail::gsa_put_vec(o, removed);
        detail::gsa_put_vec(o, links);
        o.flush();
        if (!o) { std::remove(tmp.c_str()); return gci_fail(err, "write failed (disk full?): " + tmp); }
    }
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {
        std::remove(tmp.c_str()); return gci_fail(err, "cannot rename " + tmp + " -> " + path);
    }
    return true;
}

// Read only the header (to check it against an SA before loading anything big).
inline bool gci_read_header(std::istream& i, GciHeader& h, const std::string& path, std::string* err) {
    char magic[8]; uint32_t ver = 0, endian = 0; int32_t reserved = 0;
    if (!detail::gsa_get(i, magic, 8) || std::memcmp(magic, "GCSAGCI\0", 8) != 0) { return gci_fail(err, path + ": not a compressed-index file"); }
    if (!detail::gsa_get(i, &ver, 4) || ver != kGciVersion) {
        if (err) *err = path + ": format version " + std::to_string(ver) + ", this build reads " + std::to_string(kGciVersion);
        return false;
    }
    if (!detail::gsa_get(i, &endian, 4) || endian != kGciEndian) { return gci_fail(err, path + ": written on a machine with a different byte order"); }
    if (!detail::gci_get_str(i, h.sa_key) || !detail::gci_get_str(i, h.shape) ||
        !detail::gci_get_str(i, h.algo) || !detail::gci_get_str(i, h.settings) ||
        !detail::gsa_get(i, &h.text_hash, 8) || !detail::gsa_get(i, &h.n, 8) || !detail::gsa_get(i, &h.m, 8) ||
        !detail::gsa_get(i, &h.max_add, 4) || !detail::gsa_get(i, &h.phase2_iters, 4) ||
        !detail::gsa_get(i, &h.min_coverage, 4) || !detail::gsa_get(i, &reserved, 4) ||
        !detail::gsa_get(i, &h.kmers, 8) || !detail::gsa_get(i, &h.stored, 8) ||
        !detail::gsa_get(i, &h.links, 8) || !detail::gsa_get(i, &h.table_hash, 8)) {
        return gci_fail(err, path + ": truncated header");
    }
    return true;
}
inline bool gci_peek_header(const std::string& path, GciHeader& h, std::string* err) {
    std::ifstream i(path, std::ios::binary);
    if (!i) { return gci_fail(err, "cannot open " + path); }
    return gci_read_header(i, h, path, err);
}

// Load `path` and apply it to the SA `G` (moved into idx). Refuses an SA other
// than the one the file was computed on, a truncated file, and a result whose
// rebuilt table does not hash to what was saved.
inline bool gci_load(CompressedIndex& idx, GappedSA&& G, const std::string& path, GciHeader& h, std::string* err) {
    std::ifstream i(path, std::ios::binary);
    if (!i) { return gci_fail(err, "cannot open " + path); }
    if (!gci_read_header(i, h, path, err)) return false;
    const uint64_t th = gcsa_text_hash(G.text);
    if (th != h.text_hash || G.n != h.n || G.m() != h.m) {
        return gci_fail(err, path + ": computed on a different text (text hash/length differ from this SA)");
    }
    const bool plain = gsa_key_is_plain(h.sa_key);
    if (!plain && G.shape.pattern != h.sa_key) {
        return gci_fail(err, path + ": computed on the SA for shape " + h.sa_key + ", not " + G.shape.pattern);
    }
    std::vector<uint64_t> removed; std::vector<CompressedIndex::SavedLink> links;
    if (!detail::gsa_get_vec(i, removed, (size_t)((h.m + 63) / 64)) || !detail::gsa_get_vec(i, links, (size_t)h.links)) {
        return gci_fail(err, path + ": truncated arrays");
    }
    if (i.peek() != std::char_traits<char>::eof()) { return gci_fail(err, path + ": trailing bytes -- corrupt"); }
    CompressAlgo algo = CompressAlgo::GreedySize;
    for (CompressAlgo a : {CompressAlgo::GreedySize, CompressAlgo::GreedyDegree, CompressAlgo::DepOrder,
                           CompressAlgo::PseudoforestDp, CompressAlgo::PseudoforestDpIterate, CompressAlgo::RunDp,
                           CompressAlgo::RunPfdp})
        if (h.algo == algo_name(a)) algo = a;
    const int k = plain ? std::stoi(h.shape) : 0;
    std::string why;
    if (!idx.restore_compressed(std::move(G), k, h.max_add, algo, removed, links, &why)) { return gci_fail(err, path + ": " + why); }
    if (idx.stored_positions() != h.stored || idx.num_kmers() != h.kmers || gci_table_hash(idx) != h.table_hash) {
        return gci_fail(err, path + ": rebuilt index does not match the one saved (|C|, k-mer count or table checksum)");
    }
    return true;
}

}  // namespace gcsa
