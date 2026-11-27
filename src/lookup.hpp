// lookup.hpp -- queryable, in-memory lookup structures for the differential
// k-mer index, plus the two RapMap designs as reference baselines.
//
// A lookup is two steps:
//   step 1  k-mer name -> slot number (and: is the k-mer in the index at all?)
//   step 2  slot number -> the entry (H_offset and/or H_rest), then C.
//
// Step 1 (KmerMap), two choices, shared by every layout of one index:
//   names   Elias-Fano over the sorted names; slot = rank of the name. Exact
//           membership; slot order = name order = SA order.
//   mphf    a minimal perfect hash (PTHash by default, or BBHash as RapMap
//           uses); slot order is arbitrary and the keys are not stored, so a
//           name that is not in the index still gets a slot. Each query then
//           decodes one position of the slot's k-mer and compares the k-mer
//           at that text position (TextChecker, 2 bits per base) with the
//           query, as RapMap's perfect-hash index does.
//
// Step 2 (Layout), four layouts of the hash table H:
//   middle     the format serialize.hpp sizes today: per entry a marker byte
//              (presence flags + 2-bit field widths), then H_offset =
//              (pos, add, num) and/or H_rest = (pos, num); pos fields are pb
//              bytes, add/num 1-4 bytes. S_H (Elias-Fano over entry starts)
//              gives where entry i starts.
//   compact    as middle, but rest_pos is not stored: entries go in blocks of
//              B consecutive k-mers, each block opens with the C index of its
//              first stored position, and a k-mer's rest_pos is that plus the
//              rest_num of the entries before it in the block. This works
//              because C is written in SA order and entries in name (= SA)
//              order, so it needs step 1 = names (not mphf).
//   fast       fixed 16-byte slots addressed directly by slot number (no
//              S_H): word0 = 2 flag bits | 30-bit count, then 32-bit fields.
//              The rare k-mer with both a link and stored positions keeps its
//              rest part in a small overflow array.
//   semifixed  the variant discussed with the advisor: a 32-bit header
//              (2 flag bits | 30-bit count of the first present part), then
//              32-bit fields; entry sizes still vary, so S_H is still needed.
//
// RapMap baselines (uncompressed only; C = the whole SA, packed like ours):
//   rapmap-hash  sparsepp sparse_hash_map: 64-bit name -> (begin, end) of the
//                SA interval (RapMap's default "dense" index).
//   rapmap-mphf  minimal perfect hash -> begin (pb bytes) + 8-bit length, with
//                lengths >= 255 in an overflow map; keys not stored, checked
//                against the text (RapMap's --perfectHash index, FrugalBooMap).
//
// Queries: count(name) = number of occurrences and locate(name, out) = the
// positions (order: link part, then stored part).
//
// Libraries (vendored under third_party/): bits::elias_fano (Pibiri) for S_H and
// S_B, PTHash and BBHash for the perfect hashes, sparsepp for RapMap's hash
// map. The names Elias-Fano is our own (SampledEliasFano), because its
// membership query is about 2x faster here than bits' next_geq.
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#if defined(__BMI2__)
#include <immintrin.h>
#endif

// BBHash's hashing triggers a spurious -Wmaybe-uninitialized under GCC when
// inlined here; nothing in this file relies on that warning.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
#include "elias_fano.hpp"          // bits (third_party/pthash/external/bits/include)
#include "pthash.hpp"              // third_party/pthash/include
#include "BooPHF.h"                // third_party/BBHash
#include <sparsepp/spp.h>          // third_party/sparsepp

namespace gcsa {
namespace lookup {

// ---------------------------------------------------------------------------
// Byte helpers
// ---------------------------------------------------------------------------
// Little-endian fixed-width field of w bytes (1..8). The buffers handed to it
// carry 8 bytes of tail padding, so the 8-byte load never runs off the end.
inline uint64_t read_le(const uint8_t* p, int w) {
    uint64_t v; std::memcpy(&v, p, 8);
    return w >= 8 ? v : v & ((uint64_t(1) << (8 * w)) - 1);
}
inline void put_le(std::vector<uint8_t>& out, uint64_t v, int w) {
    for (int k = 0; k < w; ++k) out.push_back((uint8_t)(v >> (8 * k)));
}
inline int width_of(uint64_t v) { int b = 1; while (b < 8 && v >= (uint64_t(1) << (8 * b))) ++b; return b; }

template <class T, size_t Align>
struct AlignedAlloc {
    using value_type = T;
    AlignedAlloc() = default;
    template <class U> AlignedAlloc(const AlignedAlloc<U, Align>&) {}
    template <class U> struct rebind { using other = AlignedAlloc<U, Align>; };
    T* allocate(size_t n) { return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(Align))); }
    void deallocate(T* p, size_t) { ::operator delete(p, std::align_val_t(Align)); }
    bool operator==(const AlignedAlloc&) const { return true; }
    bool operator!=(const AlignedAlloc&) const { return false; }
};

// Heap bytes in use (glibc), for sizing structures that do not report their
// own size (sparsepp). 0 where unavailable; callers then fall back to an estimate.
inline size_t heap_in_use() {
#if defined(__GLIBC__) && (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 33))
    const struct mallinfo2 mi = mallinfo2();
    return mi.uordblks + mi.hblkhd;
#elif defined(__GLIBC__)
    const struct mallinfo mi = mallinfo();          // int fields: fine for deltas below 2 GB
    return (size_t)(unsigned)mi.uordblks + (size_t)(unsigned)mi.hblkhd;
#else
    return 0;
#endif
}

// ---------------------------------------------------------------------------
// Elias-Fano over a non-decreasing sequence (bits::elias_fano), used for
// S_H / S_B:
//   get(i)  -- the i-th value (select1 via darray1),
//   find(x) -- index of x if present, else -1 (next_geq via darray0); only
//              when built with want_find. Not used for the names: see
//              SampledEliasFano below.
// ---------------------------------------------------------------------------
class EliasFano {
public:
    void build(const std::vector<uint64_t>& v, uint64_t universe, bool want_find) {
        n_ = v.size(); find_ = want_find;
        if (!n_) return;
        for (size_t i = 1; i < n_; ++i) if (v[i] < v[i - 1]) throw std::runtime_error("EliasFano: input not sorted");
        const uint64_t u = std::max<uint64_t>(universe, v.back() + 1);
        if (find_) f_.encode(v.begin(), n_, u); else g_.encode(v.begin(), n_, u);
    }
    template <class Get>
    void build(size_t n, uint64_t universe, Get get, bool want_find) {
        std::vector<uint64_t> v(n); for (size_t i = 0; i < n; ++i) v[i] = get(i);
        build(v, universe, want_find);
    }
    size_t size() const { return n_; }
    uint64_t get(size_t i) const { return find_ ? f_.access(i) : g_.access(i); }
    int64_t find(uint64_t x) const {
        if (!n_) return -1;
        const auto r = f_.next_geq(x);
        return r.val == x ? (int64_t)r.pos : -1;
    }
    size_t bytes() const { return !n_ ? 0 : find_ ? f_.num_bytes() : g_.num_bytes(); }
private:
    size_t n_ = 0; bool find_ = false;
    bits::elias_fano<false, false> g_;     // select1 only
    bits::elias_fano<true, false>  f_;     // + select0 for next_geq
};

// ---------------------------------------------------------------------------
// Elias-Fano with membership, for the sorted k-mer names: find(x) jumps to
// x's bucket with a select0 sampled every 256 zeros plus a popcount scan, then
// compares the bucket's low bits (buckets hold ~1 value). Measured inside
// bench_lookup on the pangenome test (1.48M names), this find takes ~45 ns
// where bits::elias_fano::next_geq takes ~105 ns: next_geq builds an iterator
// and goes through darray's inventory, i.e. more dependent memory reads per
// query. So names use this; S_H / S_B (get only) use bits::elias_fano, whose
// select1 is the faster of the two.
// ---------------------------------------------------------------------------
struct SelectTable {
    uint8_t t[256][8];
    SelectTable() {
        for (int b = 0; b < 256; ++b) {
            int k = 0;
            for (int i = 0; i < 8; ++i) t[b][i] = 0xFF;
            for (int i = 0; i < 8; ++i) if (b >> i & 1) t[b][k++] = (uint8_t)i;
        }
    }
};
inline const SelectTable& select_table() { static const SelectTable T; return T; }

// position of the k-th (0-based) set bit of w; w must have more than k set bits
inline int select_in_word(uint64_t w, int k) {
#if defined(__BMI2__)
    return __builtin_ctzll(_pdep_u64(uint64_t(1) << k, w));
#else
    // Broadword (no branches until the final table lookup): byte-wise
    // popcounts, prefix-summed by one multiply; the target byte is the number
    // of bytes whose running count is <= k (SWAR compare); then select inside it.
    const uint64_t L8 = 0x0101010101010101ULL, H8 = 0x8080808080808080ULL;
    uint64_t c = w - ((w >> 1) & 0x5555555555555555ULL);
    c = (c & 0x3333333333333333ULL) + ((c >> 2) & 0x3333333333333333ULL);
    c = (c + (c >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    const uint64_t ps = c * L8;                                  // byte j: count in bytes 0..j
    const uint64_t le = (((uint64_t)k * L8 | H8) - ps) & H8;     // high bit where ps_j <= k
    const int b = __builtin_popcountll(le);
    const int before = b ? (int)((ps >> (8 * (b - 1))) & 0xFF) : 0;
    return 8 * b + select_table().t[(w >> (8 * b)) & 0xFF][k - before];
#endif
}

class SampledEliasFano {
public:
    static constexpr size_t kSample = 256;

    void build(const std::vector<uint64_t>& v, uint64_t universe, bool want_get, bool want_find) {
        build(v.size(), universe, [&](size_t i) { return v[i]; }, want_get, want_find);
    }
    // values given by get(0..n-1), non-decreasing, all < universe
    template <class Get>
    void build(size_t n, uint64_t universe, Get get, bool want_get, bool want_find) {
        n_ = n;
        const uint64_t last = n ? get(n - 1) : 0;
        u_ = std::max<uint64_t>(universe, n ? last + 1 : 1);
        // low width: the best of floor(log2(u/n)) +-1, as serialize.hpp's ef_bits
        l_ = 0;
        if (n_) {
            const uint64_t q = std::max<uint64_t>(1, u_ / n_);
            int base = 0; while (base < 62 && (uint64_t(1) << (base + 1)) <= q) ++base;
            size_t best = SIZE_MAX;
            for (int ell = std::max(0, base - 1); ell <= base + 1; ++ell) {
                const uint64_t buckets = (u_ + ((uint64_t(1) << ell) - 1)) >> ell;
                const size_t bits = n_ * (size_t)ell + n_ + (size_t)buckets;
                if (bits < best) { best = bits; l_ = ell; }
            }
        }
        low_.assign((n_ * (size_t)l_ + 63) / 64 + 2, 0);
        const uint64_t max_high = n_ ? (last >> l_) : 0;
        high_bits_ = n_ + max_high + 1;
        high_.assign(high_bits_ / 64 + 2, 0);
        const uint64_t lmask = l_ == 64 ? ~uint64_t(0) : ((uint64_t(1) << l_) - 1);
        uint64_t prev = 0;
        for (size_t i = 0; i < n_; ++i) {
            const uint64_t x = get(i);
            if (i && x < prev) throw std::runtime_error("EliasFano: input not sorted");
            prev = x;
            const size_t hp = (size_t)(x >> l_) + i;
            high_[hp >> 6] |= uint64_t(1) << (hp & 63);
            if (l_) {
                const uint64_t lo = x & lmask; const size_t bp = i * (size_t)l_;
                low_[bp >> 6] |= lo << (bp & 63);
                if ((bp & 63) + (size_t)l_ > 64) low_[(bp >> 6) + 1] |= lo >> (64 - (bp & 63));
            }
        }
        s1_.clear(); s0_.clear();
        size_t ones = 0, zeros = 0;
        for (size_t p = 0; p < high_bits_; ++p) {
            const bool bit = high_[p >> 6] >> (p & 63) & 1;
            if (bit) { if (want_get && ones % kSample == 0) s1_.push_back(p); ++ones; }
            else     { if (want_find && zeros % kSample == 0) s0_.push_back(p); ++zeros; }
        }
        max_high_ = max_high;
    }

    size_t size() const { return n_; }

    uint64_t get(size_t i) const { return ((uint64_t)(select1(i) - i) << l_) | low(i); }

    int64_t find(uint64_t x) const {
        if (!n_) return -1;
        const uint64_t h = x >> l_;
        if (h > max_high_) return -1;
        // the bucket's ones start right after zero number h-1
        size_t p = h ? select0((size_t)h - 1) + 1 : 0;
        size_t i = p - (size_t)h;                 // ones before p
        const uint64_t xl = l_ ? (x & ((uint64_t(1) << l_) - 1)) : 0;
        for (;;) {
            if (!(high_[p >> 6] >> (p & 63) & 1)) return -1;   // end of bucket
            const uint64_t lv = low(i);
            if (lv == xl) return (int64_t)i;
            if (lv > xl) return -1;
            ++p; ++i;
        }
    }

    size_t bytes() const {
        return ((n_ * (size_t)l_ + 7) / 8) + (high_bits_ + 7) / 8 + (s1_.size() + s0_.size()) * sizeof(size_t);
    }

private:
    size_t n_ = 0; int l_ = 0; uint64_t u_ = 0, max_high_ = 0;
    std::vector<uint64_t> low_, high_;
    size_t high_bits_ = 0;
    std::vector<size_t> s1_, s0_;

    uint64_t low(size_t i) const {
        if (!l_) return 0;
        const size_t bp = i * (size_t)l_; const size_t w = bp >> 6; const unsigned o = bp & 63;
        uint64_t v = low_[w] >> o;
        if (o + (unsigned)l_ > 64) v |= low_[w + 1] << (64 - o);
        return l_ == 64 ? v : v & ((uint64_t(1) << l_) - 1);
    }
    size_t select1(size_t i) const {
        size_t p = s1_[i / kSample]; size_t r = i % kSample;
        size_t w = p >> 6; uint64_t word = high_[w] & (~uint64_t(0) << (p & 63));
        for (;;) {
            const size_t c = (size_t)__builtin_popcountll(word);
            if (r < c) return (w << 6) + (size_t)select_in_word(word, (int)r);
            r -= c; word = high_[++w];
        }
    }
    size_t select0(size_t i) const {
        size_t p = s0_[i / kSample]; size_t r = i % kSample;
        size_t w = p >> 6; uint64_t word = ~high_[w] & (~uint64_t(0) << (p & 63));
        for (;;) {
            const size_t c = (size_t)__builtin_popcountll(word);
            if (r < c) return (w << 6) + (size_t)select_in_word(word, (int)r);
            r -= c; word = ~high_[++w];
        }
    }
};


// ---------------------------------------------------------------------------
// The text, 2 bits per base, and the order-preserving name of the window at a
// position (same naming as shape.hpp: positions past the end read as '$',
// which contributes 0 and stops; non-ACGT reads as A).
// ---------------------------------------------------------------------------
class TextChecker {
public:
    // care = 0-based offsets of the '#' positions; g = Shape::g (size weight+1)
    void build(const std::string& text, const std::vector<int>& care, const std::vector<uint64_t>& g) {
        n_ = text.size(); care_.assign(care.begin(), care.end());
        gw_.assign(g.begin() + 1, g.end());
        if (gw_.size() != care_.size()) throw std::runtime_error("TextChecker: shape weights do not match");
        T_.assign((n_ + 31) / 32 + 1, 0);
        for (size_t i = 0; i < n_; ++i) {
            uint64_t v = 0;
            switch (text[i]) { case 'C': case 'c': v = 1; break; case 'G': case 'g': v = 2; break;
                               case 'T': case 't': v = 3; break; default: v = 0; }
            T_[i >> 5] |= v << ((i & 31) * 2);
        }
    }
    uint64_t name_at(uint64_t pos) const {
        uint64_t name = 0;
        for (size_t i = 0; i < care_.size(); ++i) {
            const uint64_t idx = pos + (uint64_t)care_[i];
            if (idx >= n_) break;
            const uint64_t v = (T_[idx >> 5] >> ((idx & 31) * 2)) & 3;
            name += 1 + v * gw_[i];
        }
        return name;
    }
    size_t bytes() const { return (n_ + 3) / 4; }
private:
    size_t n_ = 0;
    std::vector<uint64_t> T_;
    std::vector<uint32_t> care_;
    std::vector<uint64_t> gw_;            // gw_[i] = g[i+1]
};

// ---------------------------------------------------------------------------
// Step 1: k-mer name -> slot
// ---------------------------------------------------------------------------
class KmerMap {
public:
    virtual ~KmerMap() = default;
    virtual const char* kind() const = 0;
    // slot of `name`, or -1 if it is certainly absent. When exact() is false
    // a name that is not in the index can still get a slot, and the caller
    // must check one of the slot's positions against the text.
    virtual int64_t slot(uint64_t name) const = 0;
    virtual bool exact() const = 0;
    virtual size_t bytes() const = 0;
    size_t size() const { return K_; }
protected:
    size_t K_ = 0;
};

class NamesMap : public KmerMap {
public:
    // names strictly increasing
    void build(const std::vector<uint64_t>& names) {
        K_ = names.size();
        ef_.build(names, names.empty() ? 1 : names.back() + 1, /*get*/false, /*find*/true);
    }
    const char* kind() const override { return "names"; }
    int64_t slot(uint64_t name) const override { return ef_.find(name); }
    bool exact() const override { return true; }
    size_t bytes() const override { return ef_.bytes(); }
private:
    SampledEliasFano ef_;
};

class MphfMap : public KmerMap {
public:
    enum class Kind { PTHash, BBHash };
    // PTHash: single_phf, dictionary-dictionary encoding (fastest queries),
    // lambda 5, alpha 0.97 -- the configuration from the PTHash README.
    using PTHashT = pthash::single_phf<pthash::xxhash_128, pthash::skew_bucketer,
                                       pthash::dictionary_dictionary, /*minimal*/true>;
    using BBHashT = boomphf::mphf<uint64_t, boomphf::SingleHashFunctor<uint64_t>>;

    void build(const std::vector<uint64_t>& names, Kind kind, uint64_t seed = 1) {
        K_ = names.size(); kind_ = kind;
        if (!K_) return;
        if (kind_ == Kind::PTHash) {
            pthash::build_configuration c;
            c.lambda = 5; c.alpha = 0.97; c.minimal = true; c.verbose = false;
            c.num_threads = 1; c.seed = seed;
            pt_.build_in_internal_memory(names.begin(), K_, c);
        } else {
            auto data = boomphf::range(names.begin(), names.end());
            bb_.reset(new BBHashT(K_, data, /*threads*/1, /*gamma*/2.0, /*writeEach*/false, /*progress*/false));
        }
    }
    const char* kind() const override { return kind_ == Kind::PTHash ? "pthash" : "bbhash"; }
    int64_t slot(uint64_t name) const override {
        if (!K_) return -1;
        const uint64_t j = kind_ == Kind::PTHash ? pt_(name) : bb_->lookup(name);
        return j < K_ ? (int64_t)j : -1;
    }
    bool exact() const override { return false; }
    size_t bytes() const override {
        if (!K_) return 0;
        return kind_ == Kind::PTHash ? (size_t)((pt_.num_bits() + 7) / 8) : (size_t)((bb_->totalBitSize() + 7) / 8);
    }
private:
    Kind kind_ = Kind::PTHash;
    PTHashT pt_;
    std::unique_ptr<BBHashT> bb_;
};

// ---------------------------------------------------------------------------
// What the layouts are built from: entries in slot order plus C.
// ---------------------------------------------------------------------------
struct Entry {
    bool     has_offset = false, has_rest = false;
    uint64_t off_pos = 0, off_add = 0, off_num = 0;
    uint64_t rest_pos = 0, rest_num = 0;
};

// Read-only view of one index (compressed or baseline): K entries in slot
// order and the add stride. Entries are produced on demand, so nothing the
// size of K x sizeof(Entry) is ever materialised.
struct SourceView {
    size_t K = 0;
    int span = 1;                                  // positions = C[off_pos + t] + add * span
    std::function<uint64_t(size_t)> name;          // name of entry i
    std::function<Entry(size_t)>    entry;         // entry i
};

// C packed in pb bytes per position, shared by all layouts of one index.
struct PackedC {
    int pb = 1; size_t n = 0; std::vector<uint8_t> bytes;
    // n positions given by get(i); max_value bounds them (pb also covers n-1,
    // since pos fields index into C)
    template <class Get>
    void build(size_t n_, uint64_t max_value, Get get) {
        pb = width_of(std::max<uint64_t>(max_value, n_ ? n_ - 1 : 0)); n = n_;
        bytes.assign(n * (size_t)pb + 8, 0);
        for (size_t i = 0; i < n; ++i) {
            const uint64_t v = (uint64_t)get(i);
            if (pb < 8 && v >> (8 * pb)) throw std::runtime_error("PackedC: value above max_value");
            uint8_t* q = &bytes[i * (size_t)pb];
            for (int k = 0; k < pb; ++k) q[k] = (uint8_t)(v >> (8 * k));
        }
    }
    int64_t at(uint64_t i) const { return (int64_t)read_le(&bytes[i * pb], pb); }
    size_t size_bytes() const { return n * (size_t)pb; }
};

// Bytes per component. names = step 1; index = S_H / S_B; text = the 2-bit
// text, counted only for structures that need it to reject absent k-mers.
struct Sizes {
    size_t C = 0, H = 0, index = 0, names = 0, overflow = 0, text = 0;
    size_t total() const { return C + H + index + names + overflow + text; }
};

// Interface used by the benchmark.
class Layout {
public:
    virtual ~Layout() = default;
    virtual const char* name() const = 0;
    virtual uint64_t count(uint64_t kmer) const = 0;
    virtual size_t locate(uint64_t kmer, int64_t* out) const = 0;
    virtual Sizes sizes() const = 0;
protected:
    const KmerMap*     map_ = nullptr;
    const TextChecker* text_ = nullptr;     // set iff map_ is not exact
    const PackedC*     C_ = nullptr;
    int span_ = 1;
    void init(const KmerMap& map, const TextChecker* text, const PackedC& C, int span) {
        map_ = &map; C_ = &C; span_ = span;
        text_ = map.exact() ? nullptr : text;
        if (!map.exact() && !text) throw std::runtime_error("a perfect-hash step 1 needs the text");
    }
    int64_t rank(uint64_t kmer) const { return map_->slot(kmer); }
    // false if the slot's first position does not carry `kmer` (absent k-mer
    // landing on an occupied perfect-hash slot); always true for exact maps
    bool ok(uint64_t kmer, int64_t first_pos) const { return !text_ || text_->name_at((uint64_t)first_pos) == kmer; }
    int64_t link_first(uint64_t pos, uint64_t add) const { return C_->at(pos) + (int64_t)add * span_; }
    size_t emit_link(uint64_t pos, uint64_t add, uint64_t num, int64_t* out) const {
        const int64_t shift = (int64_t)add * span_;
        for (uint64_t t = 0; t < num; ++t) out[t] = C_->at(pos + t) + shift;
        return (size_t)num;
    }
    size_t emit_rest(uint64_t pos, uint64_t num, int64_t* out) const {
        for (uint64_t t = 0; t < num; ++t) out[t] = C_->at(pos + t);
        return (size_t)num;
    }
    Sizes base_sizes() const {
        Sizes z; z.C = C_->size_bytes(); z.names = map_ ? map_->bytes() : 0; z.text = text_ ? text_->bytes() : 0; return z;
    }
};

// ---------------------------------------------------------------------------
// middle: today's byte format (marker + pb-byte positions + 1-4 byte add/num)
// ---------------------------------------------------------------------------
class MiddleLayout : public Layout {
public:
    MiddleLayout(const SourceView& s, const KmerMap& map, const TextChecker* text, const PackedC& C) {
        init(map, text, C, s.span);
        const int pb = C.pb;
        std::vector<uint64_t> starts; starts.reserve(s.K);
        for (size_t i = 0; i < s.K; ++i) {
            const Entry e = s.entry(i);
            starts.push_back(H_.size());
            const int wa = e.has_offset ? width_of(e.off_add) : 1, wn = e.has_offset ? width_of(e.off_num) : 1;
            const int wr = e.has_rest ? width_of(e.rest_num) : 1;
            if (wa > 4 || wn > 4 || wr > 4) throw std::runtime_error("middle: add/num above 4 bytes");
            uint8_t m = 0;
            if (e.has_offset) m |= 0x80;
            m |= (uint8_t)((wn - 1) << 5); m |= (uint8_t)((wa - 1) << 3);
            if (e.has_rest) m |= 0x04;
            m |= (uint8_t)(wr - 1);
            H_.push_back(m);
            if (e.has_offset) { put_le(H_, e.off_pos, pb); put_le(H_, e.off_add, wa); put_le(H_, e.off_num, wn); }
            if (e.has_rest)   { put_le(H_, e.rest_pos, pb); put_le(H_, e.rest_num, wr); }
        }
        hbytes_ = H_.size();
        H_.resize(H_.size() + 8, 0);
        SH_.build(starts, hbytes_ + 1, /*find*/false);
        pb_ = pb;
    }
    const char* name() const override { return "middle"; }
    uint64_t count(uint64_t kmer) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const uint8_t* p = &H_[SH_.get((size_t)i)];
        const uint8_t m = *p++; uint64_t c = 0, lpos = 0, ladd = 0;
        if (m & 0x80) { const int wa = ((m >> 3) & 3) + 1, wn = ((m >> 5) & 3) + 1;
                        lpos = read_le(p, pb_); ladd = read_le(p + pb_, wa);
                        p += pb_ + wa; c += read_le(p, wn); p += wn; }
        // check against the link's first position, or the stored part's if
        // there is no link or it is empty (dep-order can emit num == 0)
        if (text_ && !ok(kmer, c ? link_first(lpos, ladd) : C_->at(read_le(p, pb_)))) return 0;
        if (m & 0x04) { p += pb_; c += read_le(p, (m & 3) + 1); }
        return c;
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const uint8_t* p = &H_[SH_.get((size_t)i)];
        const uint8_t m = *p++; size_t k = 0;
        if (m & 0x80) {
            const int wa = ((m >> 3) & 3) + 1, wn = ((m >> 5) & 3) + 1;
            const uint64_t pos = read_le(p, pb_); p += pb_;
            const uint64_t add = read_le(p, wa);  p += wa;
            const uint64_t num = read_le(p, wn);  p += wn;
            if (num && text_ && !ok(kmer, link_first(pos, add))) return 0;
            k += emit_link(pos, add, num, out);
        }
        if (m & 0x04) {
            const uint64_t pos = read_le(p, pb_); p += pb_;
            if (!k && text_ && !ok(kmer, C_->at(pos))) return 0;
            k += emit_rest(pos, read_le(p, (m & 3) + 1), out + k);
        }
        return k;
    }
    Sizes sizes() const override { Sizes z = base_sizes(); z.H = hbytes_; z.index = SH_.bytes(); return z; }
private:
    std::vector<uint8_t> H_; size_t hbytes_ = 0; EliasFano SH_; int pb_ = 1;
};

// ---------------------------------------------------------------------------
// compact: blocks of B entries; rest_pos implied by running sums (names only)
// ---------------------------------------------------------------------------
class CompactLayout : public Layout {
public:
    CompactLayout(const SourceView& s, const KmerMap& map, const PackedC& C, int block) {
        if (!map.exact()) throw std::runtime_error("compact needs step 1 = names (slots in SA order)");
        init(map, nullptr, C, s.span); B_ = std::max(1, block);
        const int pb = C.pb; pb_ = pb;
        std::vector<uint64_t> starts;
        uint64_t running = 0;
        for (size_t i = 0; i < s.K; ++i) {
            const Entry e = s.entry(i);
            if (i % (size_t)B_ == 0) { starts.push_back(H_.size()); put_le(H_, running, pb); }
            if (e.has_rest && e.rest_pos != running)
                throw std::runtime_error("compact: rest_pos is not the running sum of rest_num (C not in entry order)");
            const int wa = e.has_offset ? width_of(e.off_add) : 1, wn = e.has_offset ? width_of(e.off_num) : 1;
            const int wr = e.has_rest ? width_of(e.rest_num) : 1;
            if (wa > 4 || wn > 4 || wr > 4) throw std::runtime_error("compact: add/num above 4 bytes");
            uint8_t m = 0;
            if (e.has_offset) m |= 0x80;
            m |= (uint8_t)((wn - 1) << 5); m |= (uint8_t)((wa - 1) << 3);
            if (e.has_rest) m |= 0x04;
            m |= (uint8_t)(wr - 1);
            H_.push_back(m);
            if (e.has_offset) { put_le(H_, e.off_pos, pb); put_le(H_, e.off_add, wa); put_le(H_, e.off_num, wn); }
            if (e.has_rest)   { put_le(H_, e.rest_num, wr); running += e.rest_num; }
        }
        hbytes_ = H_.size();
        H_.resize(H_.size() + 8, 0);
        SB_.build(starts, hbytes_ + 1, /*find*/false);
    }
    const char* name() const override { return "compact"; }
    uint64_t count(uint64_t kmer) const override {
        uint64_t rp; const uint8_t* p = seek(kmer, rp); if (!p) return 0;
        const uint8_t m = *p++; uint64_t c = 0;
        if (m & 0x80) { const int wa = ((m >> 3) & 3) + 1, wn = ((m >> 5) & 3) + 1;
                        p += pb_ + wa; c += read_le(p, wn); p += wn; }
        if (m & 0x04) c += read_le(p, (m & 3) + 1);
        return c;
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        uint64_t rp; const uint8_t* p = seek(kmer, rp); if (!p) return 0;
        const uint8_t m = *p++; size_t k = 0;
        if (m & 0x80) {
            const int wa = ((m >> 3) & 3) + 1, wn = ((m >> 5) & 3) + 1;
            const uint64_t pos = read_le(p, pb_); p += pb_;
            const uint64_t add = read_le(p, wa);  p += wa;
            const uint64_t num = read_le(p, wn);  p += wn;
            k += emit_link(pos, add, num, out);
        }
        if (m & 0x04) k += emit_rest(rp, read_le(p, (m & 3) + 1), out + k);
        return k;
    }
    Sizes sizes() const override { Sizes z = base_sizes(); z.H = hbytes_; z.index = SB_.bytes(); return z; }
private:
    std::vector<uint8_t> H_; size_t hbytes_ = 0; EliasFano SB_; int pb_ = 1, B_ = 16;
    // pointer to entry `kmer`'s marker, with its rest_pos in rp; null if absent
    const uint8_t* seek(uint64_t kmer, uint64_t& rp) const {
        const int64_t i = rank(kmer); if (i < 0) return nullptr;
        const size_t blk = (size_t)i / (size_t)B_; size_t j = (size_t)i % (size_t)B_;
        const uint8_t* p = &H_[SB_.get(blk)];
        rp = read_le(p, pb_); p += pb_;
        while (j--) {                         // skip earlier entries of the block
            const uint8_t m = *p++;
            if (m & 0x80) p += pb_ + ((m >> 3) & 3) + 1 + ((m >> 5) & 3) + 1;
            if (m & 0x04) { const int wr = (m & 3) + 1; rp += read_le(p, wr); p += wr; }
        }
        return p;
    }
};

// ---------------------------------------------------------------------------
// fast: 16-byte slots, entry i at slots[i]; no S_H
// ---------------------------------------------------------------------------
class FastLayout : public Layout {
public:
    struct alignas(16) Slot { uint32_t w0, w1, w2, w3; };
    static constexpr uint32_t kRest = 1u << 30, kLink = 2u << 30, kBoth = 3u << 30, kNumMask = (1u << 30) - 1;

    FastLayout(const SourceView& s, const KmerMap& map, const TextChecker* text, const PackedC& C) {
        init(map, text, C, s.span);
        slots_.resize(s.K);
        auto u32 = [](uint64_t v, const char* what) {
            if (v > 0xFFFFFFFFull) throw std::runtime_error(std::string("fast: ") + what + " above 32 bits");
            return (uint32_t)v; };
        for (size_t i = 0; i < s.K; ++i) {
            const Entry e = s.entry(i); Slot z{0, 0, 0, 0};
            const uint64_t num = e.has_offset ? e.off_num : e.rest_num;
            if (num > kNumMask) throw std::runtime_error("fast: count above 30 bits");
            if (e.has_offset && e.has_rest) {
                z.w0 = kBoth | (uint32_t)num; z.w1 = u32(e.off_pos, "pos"); z.w2 = u32(e.off_add, "add");
                z.w3 = u32(overflow_.size(), "overflow index");
                overflow_.push_back({u32(e.rest_pos, "pos"), u32(e.rest_num, "count")});
            } else if (e.has_offset) {
                z.w0 = kLink | (uint32_t)num; z.w1 = u32(e.off_pos, "pos"); z.w2 = u32(e.off_add, "add");
            } else {
                z.w0 = kRest | (uint32_t)num; z.w1 = u32(e.rest_pos, "pos");
            }
            slots_[i] = z;
        }
    }
    const char* name() const override { return "fast"; }
    uint64_t count(uint64_t kmer) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const Slot& z = slots_[(size_t)i];
        if (text_ && !ok(kmer, first(z))) return 0;
        uint64_t c = z.w0 & kNumMask;
        if ((z.w0 & kBoth) == kBoth) c += overflow_[z.w3].second;
        return c;
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const Slot& z = slots_[(size_t)i];
        if (text_ && !ok(kmer, first(z))) return 0;
        const uint32_t f = z.w0 & kBoth; const uint64_t num = z.w0 & kNumMask;
        if (f == kRest) return emit_rest(z.w1, num, out);
        size_t k = emit_link(z.w1, z.w2, num, out);
        if (f == kBoth) { const auto& r = overflow_[z.w3]; k += emit_rest(r.first, r.second, out + k); }
        return k;
    }
    Sizes sizes() const override {
        Sizes z = base_sizes(); z.H = slots_.size() * sizeof(Slot);
        z.overflow = overflow_.size() * sizeof(overflow_[0]); return z;
    }
    size_t n_overflow() const { return overflow_.size(); }
private:
    std::vector<Slot, AlignedAlloc<Slot, 64>> slots_;
    std::vector<std::pair<uint32_t, uint32_t>> overflow_;
    // first position: the link's, unless there is none or it is empty
    int64_t first(const Slot& z) const {
        const uint32_t f = z.w0 & kBoth;
        if (f == kRest) return C_->at(z.w1);
        if ((z.w0 & kNumMask) || f == kLink) return link_first(z.w1, z.w2);
        return C_->at(overflow_[z.w3].first);
    }
};

// ---------------------------------------------------------------------------
// semifixed: 32-bit header (has_offset | has_rest | 30-bit count of the first
// present part) + 32-bit fields: [off_pos add] [rest_pos] [rest_num if both]
// ---------------------------------------------------------------------------
class SemifixedLayout : public Layout {
public:
    static constexpr uint32_t kOff = 1u << 31, kRest = 1u << 30, kNumMask = (1u << 30) - 1;
    SemifixedLayout(const SourceView& s, const KmerMap& map, const TextChecker* text, const PackedC& C) {
        init(map, text, C, s.span);
        auto u32 = [](uint64_t v, const char* what) {
            if (v > 0xFFFFFFFFull) throw std::runtime_error(std::string("semifixed: ") + what + " above 32 bits");
            return (uint32_t)v; };
        std::vector<uint64_t> starts; starts.reserve(s.K);
        for (size_t i = 0; i < s.K; ++i) {
            const Entry e = s.entry(i);
            starts.push_back(W_.size());
            const uint64_t num = e.has_offset ? e.off_num : e.rest_num;
            if (num > kNumMask) throw std::runtime_error("semifixed: count above 30 bits");
            W_.push_back((e.has_offset ? kOff : 0) | (e.has_rest ? kRest : 0) | (uint32_t)num);
            if (e.has_offset) { W_.push_back(u32(e.off_pos, "pos")); W_.push_back(u32(e.off_add, "add")); }
            if (e.has_rest) {
                W_.push_back(u32(e.rest_pos, "pos"));
                if (e.has_offset) W_.push_back(u32(e.rest_num, "count"));
            }
        }
        SH_.build(starts, W_.size() + 1, /*find*/false);   // in 32-bit words
    }
    const char* name() const override { return "semifixed"; }
    uint64_t count(uint64_t kmer) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const uint32_t* p = &W_[SH_.get((size_t)i)];
        const uint32_t h = p[0];
        if (text_ && !ok(kmer, first(p))) return 0;
        uint64_t c = h & kNumMask;
        if ((h & kOff) && (h & kRest)) c += p[4];
        return c;
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        const int64_t i = rank(kmer); if (i < 0) return 0;
        const uint32_t* p = &W_[SH_.get((size_t)i)];
        if (text_ && !ok(kmer, first(p))) return 0;
        const uint32_t h = *p++; const uint64_t num = h & kNumMask; size_t k = 0;
        if (h & kOff) { k += emit_link(p[0], p[1], num, out); p += 2;
                        if (h & kRest) k += emit_rest(p[0], p[1], out + k); }
        else if (h & kRest) k += emit_rest(p[0], num, out);
        return k;
    }
    Sizes sizes() const override { Sizes z = base_sizes(); z.H = W_.size() * 4; z.index = SH_.bytes(); return z; }
private:
    std::vector<uint32_t> W_; EliasFano SH_;
    // first position of the entry at p (header included): the link's, unless
    // there is none or it is empty, then the stored part's
    int64_t first(const uint32_t* p) const {
        const uint32_t h = p[0];
        if (!(h & kOff)) return C_->at(p[1]);
        if ((h & kNumMask) || !(h & kRest)) return link_first(p[1], p[2]);
        return C_->at(p[3]);
    }
};

// ---------------------------------------------------------------------------
// RapMap, default index: hash map name -> (begin, end) of the SA interval.
// Built from the baseline view (rest-only entries over the whole SA).
// ---------------------------------------------------------------------------
class RapMapHashLayout : public Layout {
public:
    struct Interval { uint32_t begin, end; };
    RapMapHashLayout(const SourceView& base, const PackedC& C) {
        C_ = &C; span_ = base.span;
        const size_t before = heap_in_use();
        for (size_t i = 0; i < base.K; ++i) {
            const Entry e = base.entry(i);
            if (!e.has_rest || e.has_offset) throw std::runtime_error("rapmap-hash: needs the uncompressed view");
            if (e.rest_pos + e.rest_num > 0xFFFFFFFFull) throw std::runtime_error("rapmap-hash: SA above 32 bits");
            hm_[base.name(i)] = Interval{(uint32_t)e.rest_pos, (uint32_t)(e.rest_pos + e.rest_num)};
        }
        const size_t after = heap_in_use();
        measured_ = after > before;
        // fallback when the heap cannot be measured: entries only (a lower bound)
        bytes_ = measured_ ? after - before : hm_.size() * (sizeof(uint64_t) + sizeof(Interval));
    }
    const char* name() const override { return "rapmap-hash"; }
    uint64_t count(uint64_t kmer) const override {
        const auto it = hm_.find(kmer); return it == hm_.end() ? 0 : it->second.end - it->second.begin;
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        const auto it = hm_.find(kmer); if (it == hm_.end()) return 0;
        return emit_rest(it->second.begin, it->second.end - it->second.begin, out);
    }
    Sizes sizes() const override { Sizes z; z.C = C_->size_bytes(); z.H = bytes_; return z; }
    bool measured() const { return measured_; }
private:
    spp::sparse_hash_map<uint64_t, Interval> hm_;
    size_t bytes_ = 0; bool measured_ = false;
};

// ---------------------------------------------------------------------------
// RapMap, --perfectHash index (FrugalBooMap): perfect hash -> begin (pb bytes)
// and an 8-bit length (255 = look in the overflow map); no keys stored, the
// k-mer at C[begin] is compared with the query.
// ---------------------------------------------------------------------------
class RapMapMphfLayout : public Layout {
public:
    RapMapMphfLayout(const SourceView& base, const KmerMap& mphf, const TextChecker& text, const PackedC& C) {
        if (mphf.exact()) throw std::runtime_error("rapmap-mphf: needs a perfect-hash step 1");
        init(mphf, &text, C, base.span);
        const size_t K = base.K; pb_ = C.pb;
        begin_.assign(K * (size_t)pb_ + 8, 0); len_.assign(K, 0);
        const size_t before = heap_in_use();
        for (size_t i = 0; i < K; ++i) {
            const Entry e = base.entry(i);
            if (!e.has_rest || e.has_offset) throw std::runtime_error("rapmap-mphf: needs the uncompressed view");
            const int64_t j = mphf.slot(base.name(i));
            if (j < 0) throw std::runtime_error("rapmap-mphf: perfect hash has no slot for a key");
            uint8_t* q = &begin_[(size_t)j * (size_t)pb_];
            for (int k = 0; k < pb_; ++k) q[k] = (uint8_t)(e.rest_pos >> (8 * k));
            if (e.rest_num >= 255) { len_[(size_t)j] = 255; overflow_[(uint32_t)j] = e.rest_num; }
            else len_[(size_t)j] = (uint8_t)e.rest_num;
        }
        const size_t after = heap_in_use();
        ov_bytes_ = after > before ? after - before : overflow_.size() * (sizeof(uint32_t) + sizeof(uint64_t));
    }
    const char* name() const override { return "rapmap-mphf"; }
    uint64_t count(uint64_t kmer) const override {
        const int64_t j = rank(kmer); if (j < 0) return 0;
        const uint64_t b = read_le(&begin_[(size_t)j * (size_t)pb_], pb_);
        if (!ok(kmer, C_->at(b))) return 0;
        return len((size_t)j);
    }
    size_t locate(uint64_t kmer, int64_t* out) const override {
        const int64_t j = rank(kmer); if (j < 0) return 0;
        const uint64_t b = read_le(&begin_[(size_t)j * (size_t)pb_], pb_);
        if (!ok(kmer, C_->at(b))) return 0;
        return emit_rest(b, len((size_t)j), out);
    }
    Sizes sizes() const override {
        Sizes z = base_sizes(); z.H = (begin_.size() - 8) + len_.size(); z.overflow = ov_bytes_; return z;
    }
private:
    std::vector<uint8_t> begin_, len_; int pb_ = 1;
    spp::sparse_hash_map<uint32_t, uint64_t> overflow_;
    size_t ov_bytes_ = 0;
    uint64_t len(size_t j) const { const uint8_t l = len_[j]; return l == 255 ? overflow_.at((uint32_t)j) : l; }
};

}  // namespace lookup
}  // namespace gcsa
