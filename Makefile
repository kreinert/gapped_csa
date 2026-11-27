CXX      ?= clang++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -pthread
INCLUDES := -Isrc

BIN := validate gcsa bench_repetition simulate_repeats simulate_random simulate_pangenome compare_algos ilp_baseline lower_bound link_stats bench_lookup

all: $(BIN)

validate: src/validate.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/validate.cpp -o $@

gcsa: src/main.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp src/serialize.hpp src/index_file.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/main.cpp -o $@

bench_repetition: src/bench_repetition.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp src/serialize.hpp src/random_dna.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/bench_repetition.cpp -o $@

simulate_repeats: src/simulate_repeats.cpp src/random_dna.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/simulate_repeats.cpp -o $@

simulate_random: src/simulate_random.cpp src/random_dna.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/simulate_random.cpp -o $@

simulate_pangenome: src/simulate_pangenome.cpp src/random_dna.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/simulate_pangenome.cpp -o $@

compare_algos: src/compare_algos.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp src/serialize.hpp src/random_dna.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/compare_algos.cpp -o $@

ilp_baseline: src/ilp_baseline.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/ilp_baseline.cpp -o $@

clean:
	rm -f $(BIN)

lower_bound: src/lower_bound.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/lower_bound.cpp -o $@

link_stats: src/link_stats.cpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) src/link_stats.cpp -o $@

# Lookup speed of our hash-table layouts and the RapMap designs, against the
# uncompressed SA. Uses vendored header-only libraries under third_party/
# (PTHash + bits, BBHash, sparsepp; see third_party/README.md); -isystem keeps
# their warnings out of the build. Timing runs want the flags the cluster
# binary will use; -march=native also enables BMI2/popcount where the CPU has them.
NATIVE := $(shell $(CXX) -march=native -x c++ -E /dev/null >/dev/null 2>&1 && echo -march=native)
LOOKUP_INCLUDES := -isystem third_party/pthash/include -isystem third_party/pthash/external/bits/include \
                   -isystem third_party/pthash/external/bits/external/essentials/include \
                   -isystem third_party/pthash/external/xxHash -isystem third_party/pthash/external/mm_file/include \
                   -isystem third_party/sparsepp -isystem third_party/BBHash
bench_lookup: src/bench_lookup.cpp src/lookup.hpp src/index_file.hpp src/shape.hpp src/gapped_sa.hpp src/sais.hpp src/compress.hpp
	$(CXX) $(CXXFLAGS) $(NATIVE) $(INCLUDES) $(LOOKUP_INCLUDES) src/bench_lookup.cpp -o $@

.PHONY: all clean
