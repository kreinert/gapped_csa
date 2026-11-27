// bench_lookup.cpp -- lookup speed and size of the differential k-mer index,
// in every lookup structure of lookup.hpp, against the uncompressed
// suffix-array index and the two RapMap index designs.
//
// Takes the compressed index either from a file saved by gcsa --index-out /
// --index-cache (--index FILE; no compression is run), or by compressing here
// exactly as gcsa does (same GCSA_* environment variables). The SA comes from
// a prepared .gsa blob or is built from a FASTA. Every structure is built
// twice: from the compressed index, and uncompressed (all m positions in SA
// order, one stored range per k-mer). Every answer is checked against the
// suffix array, then
//   count  (number of occurrences) and
//   locate (all positions)
// are timed for three query sets: k-mers drawn uniformly from the distinct
// k-mers, k-mers drawn by occurrence (a random SA rank's k-mer; frequent
// k-mers come up more often), and names that do not occur. Queries are k-mer
// names, so turning a string into a name is left out (it is the same for every
// structure). Single-threaded; each figure is the median over --reps passes.
//
//   ./bench_lookup FASTA|BLOB.gsa SHAPE|K MAX_ADD ALGO [options]
//     ALGO      greedy-size|greedy-degree|dep-order|pseudoforest-dp|
//               pseudoforest-dp-iterate|run-dp|run-pfdp  (or gs gd dep pfdp pfdpi rundp runpfdp)
//     SHAPE|K   a #/. pattern (lextext/gapped) or a bare k (plain SA)
//   options
//     --index FILE     use this saved compressed index instead of compressing;
//                      SHAPE, MAX_ADD and ALGO must match the file (checked)
//     --layouts L,..   middle,compact,fast,semifixed,rapmap-hash,rapmap-mphf
//                      (default: all)
//     --step1 S        names|mphf|both: step 1 of our layouts (default both)
//     --mphf M         pthash|bbhash (default pthash)
//     --block B        compact block size (default 16)
//     --queries N      queries per query set (default 1000000)
//     --reps R         timed passes per measurement, median reported (default 5)
//     --verify N|all   k-mers whose full answer is checked (default: all when
//                      there are at most 2,000,000 k-mers, else 1,000,000 sampled)
//     --no-baseline    skip the uncompressed structures
//     --csv PATH       append one row per (structure, query set, op)
//     --tag TEXT       free text copied into the CSV (e.g. the dataset name)
//     --seed S         query/verification sampling seed (default 1)
#include "compress.hpp"
#include "index_file.hpp"
#include "lookup.hpp"
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>
using namespace gcsa;
using namespace gcsa::lookup;

static std::string load_dna(const std::string& path) {
    std::ifstream in(path); if (!in) throw std::runtime_error("cannot open " + path);
    std::string out, line;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] == '>') continue;
        for (char c : line) if (std::isalpha((unsigned char)c)) out.push_back(base_char(base_value(c)));
    }
    return out;
}

static CompressAlgo parse_algo(const std::string& a) {
    if (a == "greedy-size" || a == "gs") return CompressAlgo::GreedySize;
    if (a == "greedy-degree" || a == "gd") return CompressAlgo::GreedyDegree;
    if (a == "dep-order" || a == "dep") return CompressAlgo::DepOrder;
    if (a == "pseudoforest-dp" || a == "pfdp") return CompressAlgo::PseudoforestDp;
    if (a == "pseudoforest-dp-iterate" || a == "pfdpi") return CompressAlgo::PseudoforestDpIterate;
    if (a == "run-dp" || a == "rundp") return CompressAlgo::RunDp;
    if (a == "run-pfdp" || a == "runpfdp") return CompressAlgo::RunPfdp;
    throw std::runtime_error("unknown algorithm " + a);
}

struct Built {
    std::string layout, which, step1;   // which: "compressed" | "uncompressed"; step1: names | pthash | bbhash | hash
    std::unique_ptr<Layout> L;
};

static bool is_ours(const std::string& l) { return l == "middle" || l == "compact" || l == "fast" || l == "semifixed"; }

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "usage: bench_lookup FASTA|BLOB.gsa SHAPE|K MAX_ADD ALGO [--layouts L,..] [--step1 names|mphf|both]\n"
                     "       [--index FILE] [--mphf pthash|bbhash] [--block B] [--queries N] [--reps R] [--verify N|all] [--no-baseline]\n"
                     "       [--csv PATH] [--tag T] [--seed S]\n";
        return 1;
    }
    const std::string in = argv[1], shs = argv[2];
    const int A = std::stoi(argv[3]);
    const std::string algo_s = argv[4];
    std::vector<std::string> layouts = {"middle", "compact", "fast", "semifixed", "rapmap-hash", "rapmap-mphf"};
    std::string step1 = "both", mphf_kind = "pthash";
    int block = 16, reps = 5; size_t nq = 1000000; long long verify = -1; bool baseline = true;
    std::string csv, tag, index_file; uint64_t seed = 1;
    for (int i = 5; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string { if (i + 1 >= argc) throw std::runtime_error(a + " needs a value"); return argv[++i]; };
        if (a == "--layouts") { layouts.clear(); std::stringstream ss(next()); std::string t; while (std::getline(ss, t, ',')) layouts.push_back(t); }
        else if (a == "--step1") step1 = next();
        else if (a == "--index") index_file = next();
        else if (a == "--mphf") mphf_kind = next();
        else if (a == "--block") block = std::stoi(next());
        else if (a == "--queries") nq = std::stoull(next());
        else if (a == "--reps") reps = std::max(1, std::stoi(next()));
        else if (a == "--verify") { const std::string v = next(); verify = v == "all" ? -2 : std::stoll(v); }
        else if (a == "--no-baseline") baseline = false;
        else if (a == "--csv") csv = next();
        else if (a == "--tag") tag = next();
        else if (a == "--seed") seed = std::stoull(next());
        else throw std::runtime_error("unknown option " + a);
    }
    for (const auto& l : layouts)
        if (!is_ours(l) && l != "rapmap-hash" && l != "rapmap-mphf") throw std::runtime_error("unknown layout " + l);
    if (step1 != "names" && step1 != "mphf" && step1 != "both") throw std::runtime_error("--step1 must be names, mphf or both");
    if (mphf_kind != "pthash" && mphf_kind != "bbhash") throw std::runtime_error("--mphf must be pthash or bbhash");
    std::vector<std::string> steps;
    if (step1 != "mphf") steps.push_back("names");
    if (step1 != "names") steps.push_back("mphf");
    const bool any_ours = std::any_of(layouts.begin(), layouts.end(), is_ours);
    const bool want_rapmap_mphf = baseline && std::count(layouts.begin(), layouts.end(), "rapmap-mphf");
    const bool need_mphf = (any_ours && step1 != "names") || want_rapmap_mphf;

    // ---- build the index as gcsa does ------------------------------------
    const bool regular = shs.find_first_not_of("0123456789") == std::string::npos;
    Shape sh = Shape::parse(regular ? std::string((size_t)std::stoi(shs), '#') : shs);
    const bool is_blob = in.size() > 4 && in.compare(in.size() - 4, 4, ".gsa") == 0;
    const CompressAlgo algo = parse_algo(algo_s);
    gcsa_set_quiet(true);
    using Clock = std::chrono::steady_clock;
    auto secs = [](Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); };
    const auto t_build = Clock::now();
    CompressedIndex idx;
    GciHeader gh;
    {
        const std::string key = regular ? std::string(kGsaPlainKey) : sh.pattern;
        GappedSA G; std::string err;
        if (is_blob) {
            if (!gsa_load(G, in, &key, &err)) { std::cerr << "blob: " << err << "\n"; return 1; }
        } else {
            G = regular ? build_plain_sa(std::stoi(shs), load_dna(in)) : build_gapped_sa(sh, load_dna(in));
        }
        if (!index_file.empty()) {
            // the file must be the compression of this SA with these arguments
            if (!gci_peek_header(index_file, gh, &err)) { std::cerr << "index: " << err << "\n"; return 1; }
            const std::string want_shape = regular ? std::to_string(std::stoi(shs)) : sh.pattern;
            if (gh.shape != want_shape || gh.algo != algo_name(algo) || gh.max_add != A) {
                std::cerr << "index: " << index_file << " holds shape=" << gh.shape << " algo=" << gh.algo
                          << " max-add=" << gh.max_add << ", but the arguments say shape=" << want_shape
                          << " algo=" << algo_name(algo) << " max-add=" << A << "\n";
                return 1;
            }
            if (!gci_load(idx, std::move(G), index_file, gh, &err)) { std::cerr << "index: " << err << "\n"; return 1; }
        } else if (regular) idx.build_from_plain_sa(std::move(G), std::stoi(shs), A, algo);
        else                idx.build_from_gsa(std::move(G), A, algo);
    }
    const double build_s = secs(t_build, Clock::now());

    const GappedSA& G = idx.gsa();
    const auto iv = idx.sa_intervals();
    const size_t K = iv.size(), m = G.m();
    for (size_t i = 1; i < K; ++i)
        if (iv[i].name <= iv[i - 1].name) throw std::runtime_error("k-mer names are not increasing in SA order");
    const uint64_t max_name = K ? iv.back().name : 0;
    std::printf("index: %s  shape=%s  algo=%s  max-add=%d  m=%zu  k-mers=%zu  |C|=%zu (%.1f%% of m)  %s in %.1fs\n",
                in.c_str(), shs.c_str(), algo_s.c_str(), A, m, K, idx.stored_positions(),
                100.0 * idx.stored_positions() / std::max<size_t>(1, m),
                index_file.empty() ? "SA loaded/built and compressed" : "SA loaded/built and index restored", build_s);
    if (!index_file.empty()) {
        std::printf("index file: %s  (phase2-iters=%d min-coverage=%d", index_file.c_str(), gh.phase2_iters, gh.min_coverage);
        std::string st = gh.settings; for (char& c : st) if (c == '\n') c = ' ';
        std::printf("%s%s)\n", st.empty() ? "" : "; settings: ", st.c_str());
    }

    // ---- step 1: the sorted-name map (always: also the reference for absent
    // names) and, if needed, the perfect hash + the 2-bit text ----------------
    std::vector<uint64_t> namev(K); for (size_t i = 0; i < K; ++i) namev[i] = iv[i].name;
    NamesMap names; names.build(namev);
    MphfMap mphf; TextChecker text; std::vector<uint32_t> inv;     // inv[slot] = name-order index
    double mphf_build_s = 0;
    if (need_mphf) {
        if (K > 0xFFFFFFFFull) throw std::runtime_error("more than 2^32 k-mers");
        const auto t0 = Clock::now();
        mphf.build(namev, mphf_kind == "pthash" ? MphfMap::Kind::PTHash : MphfMap::Kind::BBHash, seed);
        mphf_build_s = secs(t0, Clock::now());
        inv.assign(K, UINT32_MAX);
        for (size_t i = 0; i < K; ++i) {
            const int64_t j = mphf.slot(namev[i]);
            if (j < 0 || inv[(size_t)j] != UINT32_MAX) throw std::runtime_error("perfect hash is not a bijection on the k-mers");
            inv[(size_t)j] = (uint32_t)i;
        }
        text.build(G.text, sh.care, sh.g);
        size_t bad_names = 0;           // the text's names must be the index's names
        for (size_t i = 0; i < K; ++i) if (text.name_at((uint64_t)G.orig_pos(iv[i].lo)) != iv[i].name) ++bad_names;
        if (bad_names) throw std::runtime_error("text names disagree with the index's names for " + std::to_string(bad_names) + " k-mers");
        std::printf("step 1: names %.2f bits/k-mer; %s %.2f bits/k-mer (built in %.1fs); text %.2f bits/k-mer\n",
                    8.0 * names.bytes() / std::max<size_t>(1, K), mphf.kind(), 8.0 * mphf.bytes() / std::max<size_t>(1, K),
                    mphf_build_s, 8.0 * text.bytes() / std::max<size_t>(1, K));
    } else {
        std::printf("step 1: names %.2f bits/k-mer\n", 8.0 * names.bytes() / std::max<size_t>(1, K));
    }

    // ---- C (compressed and baseline) and the entry views ---------------------
    const auto& T = idx.table();
    const std::vector<int64_t>& Cc = idx.compressed_positions();
    PackedC Pc; {
        int64_t mx = 0; for (int64_t v : Cc) mx = std::max(mx, v);
        Pc.build(Cc.size(), (uint64_t)mx, [&](size_t i) { return Cc[i]; });
    }
    PackedC Pb;
    if (baseline) {
        int64_t mx = 0; for (size_t r = 0; r < m; ++r) mx = std::max(mx, G.orig_pos((int32_t)r));
        Pb.build(m, (uint64_t)mx, [&](size_t r) { return G.orig_pos((int32_t)r); });
    }
    SourceView comp, base;
    comp.K = base.K = K; comp.span = base.span = idx.add_stride();
    comp.name = base.name = [&](size_t i) { return iv[i].name; };
    comp.entry = [&](size_t i) {
        const HashEntry& h = T.at(iv[i].name); Entry e;
        // an empty link (off_num == 0; dep-order can emit one) has an off_pos
        // from a removed rank that is never read: store it as 0 so it fits
        e.has_offset = h.has_offset; e.off_pos = h.off_num ? h.off_pos : 0; e.off_add = h.off_add; e.off_num = h.off_num;
        e.has_rest = h.has_rest; e.rest_pos = h.rest_pos; e.rest_num = h.rest_num;
        return e;
    };
    base.entry = [&](size_t i) {
        Entry e; e.has_rest = true; e.rest_pos = (uint64_t)iv[i].lo; e.rest_num = (uint64_t)(iv[i].hi - iv[i].lo);
        return e;
    };
    // the same views with entries in perfect-hash slot order
    SourceView comp_h = comp, base_h = base;
    comp_h.name = base_h.name = [&](size_t j) { return iv[inv[j]].name; };
    comp_h.entry = [&](size_t j) { return comp.entry(inv[j]); };
    base_h.entry = [&](size_t j) { return base.entry(inv[j]); };

    std::vector<Built> built;
    for (const auto& l : layouts) {
        if (l == "rapmap-hash") {
            if (!baseline) continue;
            Built x; x.layout = l; x.which = "uncompressed"; x.step1 = "hash";
            auto* R = new RapMapHashLayout(base, Pb); x.L.reset(R);
            if (!R->measured()) std::printf("note: heap size not measurable here; rapmap-hash H counts entries only\n");
            built.push_back(std::move(x)); continue;
        }
        if (l == "rapmap-mphf") {
            if (!baseline) continue;
            Built x; x.layout = l; x.which = "uncompressed"; x.step1 = mphf.kind();
            x.L.reset(new RapMapMphfLayout(base, mphf, text, Pb));
            built.push_back(std::move(x)); continue;
        }
        for (const auto& st : steps) {
            if (l == "compact" && st == "mphf") continue;        // needs slots in SA order
            const bool hm = st == "mphf";
            const KmerMap& map = hm ? (const KmerMap&)mphf : (const KmerMap&)names;
            for (int b = 0; b < (baseline ? 2 : 1); ++b) {
                const SourceView& s = b ? (hm ? base_h : base) : (hm ? comp_h : comp);
                const PackedC& P = b ? Pb : Pc;
                Built x; x.layout = l; x.which = b ? "uncompressed" : "compressed"; x.step1 = hm ? mphf.kind() : "names";
                if (l == "middle")         x.L.reset(new MiddleLayout(s, map, &text, P));
                else if (l == "compact")   x.L.reset(new CompactLayout(s, map, P, block));
                else if (l == "fast")      x.L.reset(new FastLayout(s, map, &text, P));
                else                       x.L.reset(new SemifixedLayout(s, map, &text, P));
                built.push_back(std::move(x));
            }
        }
    }

    // ---- verification against the suffix array ---------------------------
    std::mt19937_64 rng(seed);
    size_t max_occ = 1; for (const auto& v : iv) max_occ = std::max<size_t>(max_occ, (size_t)(v.hi - v.lo));
    std::vector<int64_t> buf(max_occ + 8), truth;
    std::vector<size_t> vset;
    const long long nverify = verify == -2 ? (long long)K : verify >= 0 ? verify : (K <= 2000000 ? (long long)K : 1000000);
    if ((size_t)nverify >= K) { vset.resize(K); for (size_t i = 0; i < K; ++i) vset[i] = i; }
    else { vset.resize((size_t)nverify); for (auto& x : vset) x = (size_t)(rng() % K); }
    // names that do not occur: random values below max_name (falls back to above it if the range is dense)
    std::vector<uint64_t> absent;
    {
        size_t tries = 0;
        while (absent.size() < nq && tries < nq * 50) {
            ++tries; const uint64_t x = max_name ? rng() % (max_name + 1) : 0;
            if (names.slot(x) < 0) absent.push_back(x);
        }
    }
    const bool absent_dense = absent.size() < nq;
    size_t bad = 0;
    for (auto& b : built) {
        size_t bad_here = 0;
        for (size_t i : vset) {
            const auto& v = iv[i]; const uint64_t want = (uint64_t)(v.hi - v.lo);
            if (b.L->count(v.name) != want) { ++bad_here; continue; }
            const size_t k = b.L->locate(v.name, buf.data());
            truth.clear(); for (int32_t r = v.lo; r < v.hi; ++r) truth.push_back(G.orig_pos(r));
            std::sort(truth.begin(), truth.end()); std::sort(buf.begin(), buf.begin() + (long)k);
            if (k != want || !std::equal(truth.begin(), truth.end(), buf.begin())) ++bad_here;
        }
        for (size_t q = 0; q < std::min<size_t>(absent.size(), 100000); ++q)
            if (b.L->count(absent[q]) != 0 || b.L->locate(absent[q], buf.data()) != 0) ++bad_here;
        if (bad_here) std::printf("VERIFY FAIL: %s/%s/%s: %zu wrong answers\n", b.layout.c_str(), b.step1.c_str(), b.which.c_str(), bad_here);
        bad += bad_here;
    }
    std::printf("verify: %zu k-mers x %zu structures, %zu absent names: %s\n",
                vset.size(), built.size(), std::min<size_t>(absent.size(), 100000), bad ? "FAIL" : "PASS");

    // ---- sizes ---------------------------------------------------------------
    std::printf("\n%-12s %-7s %-12s %11s %11s %11s %10s %10s %9s %9s %8s\n", "layout", "step1", "sa", "total B", "C", "H",
                "S_H/S_B", "step1 B", "overflow", "text", "vs unc.");
    for (const auto& b : built) {
        const Sizes z = b.L->sizes();
        double rel = 0;
        for (const auto& o : built)
            if (o.layout == b.layout && o.step1 == b.step1 && o.which == "uncompressed") rel = 100.0 * z.total() / o.L->sizes().total();
        char relbuf[16]; if (is_ours(b.layout)) std::snprintf(relbuf, sizeof relbuf, "%.1f%%", rel); else std::snprintf(relbuf, sizeof relbuf, "-");
        std::printf("%-12s %-7s %-12s %11zu %11zu %11zu %10zu %10zu %9zu %9zu %8s\n", b.layout.c_str(), b.step1.c_str(), b.which.c_str(),
                    z.total(), z.C, z.H, z.index, z.names, z.overflow, z.text, relbuf);
    }

    // ---- timing ----------------------------------------------------------------
    std::vector<uint64_t> q_kmer(nq), q_occ(nq);
    std::vector<int32_t> los(K); for (size_t i = 0; i < K; ++i) los[i] = iv[i].lo;
    for (size_t q = 0; q < nq; ++q) {
        q_kmer[q] = iv[rng() % K].name;
        const int32_t r = (int32_t)(rng() % m);
        const size_t i = (size_t)(std::upper_bound(los.begin(), los.end(), r) - los.begin()) - 1;
        q_occ[q] = iv[i].name;
    }
    struct QSet { const char* name; const std::vector<uint64_t>* q; };
    std::vector<QSet> qsets = {{"kmer", &q_kmer}, {"occurrence", &q_occ}};
    if (!absent.empty()) qsets.push_back({"absent", &absent});
    volatile uint64_t sink = 0;
    auto median = [](std::vector<double> v) { std::sort(v.begin(), v.end()); return v[v.size() / 2]; };
    auto time_it = [&](auto&& fn, const std::vector<uint64_t>& qs, double& per_q) {
        std::vector<double> t;
        uint64_t s = 0;
        for (int r = 0; r <= reps; ++r) {                 // pass 0 is a warm-up
            const auto t0 = Clock::now();
            for (uint64_t x : qs) s += fn(x);
            const double ns = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / (double)qs.size();
            if (r) t.push_back(ns);
        }
        sink = sink + s; per_q = median(t);
        return s;
    };

    std::FILE* cf = nullptr;
    if (!csv.empty()) {
        std::ifstream probe(csv); const bool fresh = !probe.good() || probe.peek() == std::ifstream::traits_type::eof();
        cf = std::fopen(csv.c_str(), "a");
        if (!cf) throw std::runtime_error("cannot open " + csv);
        if (fresh) std::fprintf(cf, "tag,input,shape,algo,max_add,m,kmers,stored,layout,sa,bytes_total,bytes_C,bytes_H,"
                                    "bytes_select,bytes_names,bytes_overflow,query_set,op,ns_per_query,positions_per_query,"
                                    "queries,reps,block,verify,step1,bytes_text,index_file\n");
    }
    std::printf("\nns per query (median of %d passes, %zu queries each)%s\n", reps, nq,
                absent_dense ? "  [few absent names below the largest name: absent set is smaller]" : "");
    std::printf("%-12s %-7s %-12s", "layout", "step1", "sa");
    for (const auto& qs : qsets) std::printf(" %10s %10s", (std::string(qs.name) + ":cnt").c_str(), (std::string(qs.name) + ":loc").c_str());
    std::printf("\n");
    // step 1 alone (no verification against the text)
    std::vector<const KmerMap*> maps = {&names};
    if (need_mphf) maps.push_back(&mphf);
    for (const KmerMap* mp : maps) {
        std::printf("%-12s %-7s %-12s", "(step 1)", mp->kind(), "shared");
        for (const auto& qs : qsets) {
            double ns; time_it([&](uint64_t x) { return (uint64_t)(mp->slot(x) + 1); }, *qs.q, ns);
            std::printf(" %10.1f %10s", ns, "");
            if (cf) std::fprintf(cf, "%s,%s,%s,%s,%d,%zu,%zu,%zu,step1,shared,%zu,0,0,0,%zu,0,%s,slot,%.2f,0,%zu,%d,%d,%s,%s,0,%s\n",
                                 tag.c_str(), in.c_str(), shs.c_str(), algo_s.c_str(), A, m, K, idx.stored_positions(),
                                 mp->bytes(), mp->bytes(), qs.name, ns, qs.q->size(), reps, block, bad ? "FAIL" : "PASS", mp->kind(),
                                 index_file.c_str());
        }
        std::printf("\n");
    }
    for (const auto& b : built) {
        std::printf("%-12s %-7s %-12s", b.layout.c_str(), b.step1.c_str(), b.which.c_str());
        const Sizes z = b.L->sizes();
        for (const auto& qs : qsets) {
            double ns_c, ns_l;
            time_it([&](uint64_t x) { return b.L->count(x); }, *qs.q, ns_c);
            const uint64_t tot = time_it([&](uint64_t x) {
                const size_t k = b.L->locate(x, buf.data()); return (uint64_t)k + (k ? (uint64_t)buf[0] : 0); }, *qs.q, ns_l);
            (void)tot;
            uint64_t npos = 0; for (uint64_t x : *qs.q) npos += b.L->count(x);
            std::printf(" %10.1f %10.1f", ns_c, ns_l);
            if (cf) for (int op = 0; op < 2; ++op)
                std::fprintf(cf, "%s,%s,%s,%s,%d,%zu,%zu,%zu,%s,%s,%zu,%zu,%zu,%zu,%zu,%zu,%s,%s,%.2f,%.3f,%zu,%d,%d,%s,%s,%zu,%s\n",
                             tag.c_str(), in.c_str(), shs.c_str(), algo_s.c_str(), A, m, K, idx.stored_positions(),
                             b.layout.c_str(), b.which.c_str(), z.total(), z.C, z.H, z.index, z.names, z.overflow,
                             qs.name, op ? "locate" : "count", op ? ns_l : ns_c, (double)npos / (double)qs.q->size(),
                             qs.q->size(), reps, block, bad ? "FAIL" : "PASS", b.step1.c_str(), z.text, index_file.c_str());
        }
        std::printf("\n");
    }
    if (cf) std::fclose(cf);
    return bad ? 2 : 0;
}
