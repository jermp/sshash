#include <iostream>

#include "common.hpp"
#include "perf.hpp"

#include "test/check.hpp"
#include "test/check_from_file.hpp"

#include "src/builder/build.cpp"
#include "src/dictionary.cpp"
#include "src/query.cpp"
#include "src/info.cpp"

#include "build.cpp"
#include "query.cpp"
#include "permute.cpp"
#include "machine.cpp"

using namespace sshash;

int check(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("index_filename", "Must be a file generated with the tool 'build'.", "-i", true);
    parser.add("mmap", "Memory-map from file on disk rather than loading in RAM.", "--mmap", false,
               true);
    parser.add("verbose", "Verbose output.", "--verbose", false, true);
    if (!parser.parse()) return 0;
    auto index_filename = parser.get<std::string>("index_filename");
    bool mmap = parser.get<bool>("mmap");
    bool verbose = parser.get<bool>("verbose");
    dictionary_type dict;
    open_dictionary(dict, index_filename, mmap, verbose);
    check_dictionary(dict);
    check_correctness_navigational_string_query(dict);
    check_correctness_kmer_iterator(dict);
    check_correctness_string_iterator(dict);
    return 0;
}

int bench(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("index_filename", "Must be a file generated with the tool 'build'.", "-i", true);
    parser.add("hugepages",
               "Advise the kernel to back the index with huge pages (Linux only), removing most "
               "TLB misses of large indexes.",
               "--hugepages", false, true);
    parser.add("mmap", "Memory-map from file on disk rather than loading in RAM.", "--mmap", false,
               true);
    parser.add("verbose", "Verbose output.", "--verbose", false, true);
    if (!parser.parse()) return 0;
    auto index_filename = parser.get<std::string>("index_filename");
    bool mmap = parser.get<bool>("mmap");
    bool verbose = parser.get<bool>("verbose");
    dictionary_type dict;
    open_dictionary(dict, index_filename, mmap, verbose);

    if (parser.get<bool>("hugepages")) {
        const auto advisor = advise_hugepages(dict);
        std::cout << "huge pages: " << advisor.collapsed_bytes()
                  << " bytes collapsed synchronously, " << advisor.lazy_bytes()
                  << " bytes advised for background collapse" << std::endl;
    }

    essentials::json_lines perf_stats;
    perf_stats.add("index_filename", index_filename.c_str());
    perf_stats.add("k", dict.k());
    perf_stats.add("m", dict.m());

    perf_test_lookup_access(dict, perf_stats);
    if (dict.weighted()) perf_test_lookup_weight(dict, perf_stats);
    perf_test_iterator(dict, perf_stats);

    perf_stats.print();

    return 0;
}

int help(char* arg0) {
    std::cout << "== SSHash: (S)parse and (S)kew (Hash)ing of k-mers ";
    std::cout << "(v"
              << essentials::version_number(constants::current_version_number::x,
                                            constants::current_version_number::y,
                                            constants::current_version_number::z)
                     .to_string()
              << ") ==" << std::endl
              << std::endl;
    std::cout << "Usage: " << arg0 << " <tool> ...\n\n"
              << "Available tools:\n"
              << "  build     build a dictionary \n"
              << "  query     query a dictionary \n"
              << "  check     check correctness of a dictionary \n"
              << "  bench     run performance tests for a dictionary \n"
              << "  permute   permute a weighted input file \n"
              << "  machine   measure the machine parameters (memory latency, overlapped "
                 "fills, cache line, bandwidth) \n"
              << std::endl;

    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) return help(argv[0]);
    print_cmd(argc, argv);
    auto tool = std::string(argv[1]);
    if (tool == "build") {
        return build(argc - 1, argv + 1);
    } else if (tool == "query") {
        return query(argc - 1, argv + 1);
    } else if (tool == "check") {
        return check(argc - 1, argv + 1);
    } else if (tool == "bench") {
        return bench(argc - 1, argv + 1);
    } else if (tool == "permute") {
        return permute(argc - 1, argv + 1);
    } else if (tool == "machine") {
        return machine(argc - 1, argv + 1);
    }
    std::cout << "Unsupported tool '" << tool << "'.\n" << std::endl;
    return help(argv[0]);
}
