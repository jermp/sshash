/*
    Measure the machine parameters of the cost model: the memory latency T
    (one dependent pointer chase through a buffer much larger than the
    last-level cache), the maximum number F of concurrently outstanding
    cache-line fills (p independent chases, for growing p: the per-load
    time drops until the fill buffers are saturated, so the effective
    overlap T / ns-per-load plateaus at F), the cache-line size l (as
    reported by the OS), and the sequential read bandwidth. From these,
    the two prices of a byte: random overlapped c_r = T / (F * l), and
    sequential c_s = 1 / bandwidth.

    Portable: no SIMD, no x86 specifics; runs on Linux and macOS, x86-64
    and arm64 alike. Use --hugepages on Linux so that the latency measured
    is the DRAM latency and not a page-table walk.
*/

#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#elif defined(__APPLE__)
#include <sys/mman.h>
#include <sys/sysctl.h>
#endif

namespace sshash {

namespace machine_params {

static uint64_t splitmix64(uint64_t& state) {
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static uint64_t cache_line_size() {
#ifdef __linux__
    long l = sysconf(_SC_LEVEL1_DCACHE_LINESIZE);
    if (l > 0) return uint64_t(l);
#elif defined(__APPLE__)
    uint64_t l = 0;
    size_t size = sizeof(l);
    if (sysctlbyname("hw.cachelinesize", &l, &size, nullptr, 0) == 0 and l > 0) return l;
#endif
    return 64;
}

static uint64_t* alloc_buffer(const uint64_t num_bytes, const bool hugepages) {
    void* p = mmap(nullptr, num_bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (p == MAP_FAILED) throw std::runtime_error("mmap failed");
#ifdef __linux__
    if (hugepages) {
        madvise(p, num_bytes, MADV_HUGEPAGE);
#ifdef MADV_COLLAPSE
        madvise(p, num_bytes, MADV_COLLAPSE);
#endif
    }
#else
    (void)hugepages;
#endif
    return static_cast<uint64_t*>(p);
}

/* One random cycle through all slots (Sattolo's algorithm), so a chase
   visits every slot exactly once and every load is a random line. */
static void fill_single_cycle(uint64_t* buf, const uint64_t n) {
    std::vector<uint64_t> perm(n);
    for (uint64_t i = 0; i != n; ++i) perm[i] = i;
    uint64_t state = 0x5eed5eed5eed5eedULL;
    for (uint64_t i = n - 1; i > 0; --i) {
        uint64_t j = splitmix64(state) % i; /* j in [0, i-1]: Sattolo, a single cycle */
        std::swap(perm[i], perm[j]);
    }
    /* buf[x] = successor of x along the cycle */
    for (uint64_t i = 0; i != n; ++i) buf[perm[i]] = perm[(i + 1 == n) ? 0 : i + 1];
}

/* p independent chases, each advanced once per round; total loads fixed,
   so runs take comparable time for every p. Returns ns per load. */
static double chase(uint64_t const* buf, const uint64_t n, const uint64_t p,
                    const uint64_t total_loads) {
    std::vector<uint64_t> cursor(p);
    for (uint64_t j = 0; j != p; ++j) cursor[j] = (n / p) * j;
    /* move each cursor a few steps so that spacing along the cycle is random */
    for (uint64_t r = 0; r != 16; ++r) {
        for (uint64_t j = 0; j != p; ++j) cursor[j] = buf[cursor[j]];
    }
    const uint64_t rounds = total_loads / p;
    perf::timer_type t;
    t.start();
    for (uint64_t r = 0; r != rounds; ++r) {
        for (uint64_t j = 0; j != p; ++j) cursor[j] = buf[cursor[j]];
    }
    t.stop();
    uint64_t sink = 0;
    for (uint64_t j = 0; j != p; ++j) sink += cursor[j];
    essentials::do_not_optimize_away(sink);
    return double(t.elapsed()) / double(rounds * p);
}

/* Sequential read bandwidth: sum all words with independent accumulators. */
static double sequential_ns_per_byte(uint64_t const* buf, const uint64_t n) {
    perf::timer_type t;
    t.start();
    uint64_t s0 = 0, s1 = 0, s2 = 0, s3 = 0;
    for (uint64_t i = 0; i + 4 <= n; i += 4) {
        s0 += buf[i];
        s1 += buf[i + 1];
        s2 += buf[i + 2];
        s3 += buf[i + 3];
    }
    t.stop();
    essentials::do_not_optimize_away(s0 + s1 + s2 + s3);
    return double(t.elapsed()) / double(n * sizeof(uint64_t));
}

}  // namespace machine_params

int machine(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("mib", "Buffer size in MiB; use several times the last-level cache (default: 1024).",
               "--mib", false, false);
    parser.add("hugepages",
               "Back the buffer with huge pages (Linux only), so that the latency measured is the "
               "DRAM latency and not a page-table walk.",
               "--hugepages", false, true);
    if (!parser.parse()) return 0;

    const uint64_t mib = parser.parsed("mib") ? parser.get<uint64_t>("mib") : 1024;
    const uint64_t num_bytes = mib << 20;
    const uint64_t n = num_bytes / sizeof(uint64_t);
    const bool hugepages = parser.get<bool>("hugepages");
    const uint64_t line = machine_params::cache_line_size();
    const uint64_t total_loads = 1ULL << 24;

    std::cout << "buffer: " << mib << " MiB; cache line (OS): " << line << " B" << std::endl;
    uint64_t* buf = machine_params::alloc_buffer(num_bytes, hugepages);
    machine_params::fill_single_cycle(buf, n);

    essentials::json_lines stats;
    stats.add("buffer_mib", mib);
    stats.add("cache_line_bytes", line);

    /* T: one dependent chase */
    const double T = machine_params::chase(buf, n, 1, total_loads);
    std::cout << "memory latency T = " << T << " ns" << std::endl;
    stats.add("latency_T_nanosec", T);

    /* F: independent chases until the overlap plateaus */
    std::vector<uint64_t> ps = {1,  2,  3,  4,  5,  6,  7,  8,  10, 12, 14,
                                16, 20, 24, 28, 32, 40, 48, 56, 64};
    double best_mlp = 1.0;
    for (const uint64_t p : ps) {
        const double ns = machine_params::chase(buf, n, p, total_loads);
        const double mlp = T / ns;
        if (mlp > best_mlp) best_mlp = mlp;
        std::cout << "p = " << p << ": " << ns << " ns/load, effective overlap = " << mlp
                  << std::endl;
        stats.add(("ns_per_load_p" + std::to_string(p)).c_str(), ns);
    }
    std::cout << "max overlapped fills F = " << best_mlp << std::endl;
    stats.add("max_overlap_F", best_mlp);

    /* the two prices of a byte */
    const double c_r = T / (best_mlp * double(line));
    const double c_s = machine_params::sequential_ns_per_byte(buf, n);
    std::cout << "random overlapped price c_r = T/(F*l) = " << c_r << " ns/B" << std::endl;
    std::cout << "sequential price c_s = " << c_s << " ns/B ("
              << 1.0 / c_s << " GB/s)" << std::endl;
    stats.add("random_price_cr_ns_per_byte", c_r);
    stats.add("sequential_price_cs_ns_per_byte", c_s);

    stats.print();
    munmap(buf, num_bytes);
    return 0;
}

}  // namespace sshash
