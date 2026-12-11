#include "common.hpp"
#include "include/streaming_query.hpp"
#include "include/hugepages.hpp"

using namespace sshash;

int query(int argc, char** argv) {
    cmd_line_parser::parser parser(argc, argv);
    parser.add("index_filename", "Must be a file generated with the tool 'build'.", "-i", true);
    parser.add("query_filename",
               "Must be a FASTA/FASTQ file (.fa/fasta or .fq/fastq extension) compressed with gzip "
               "or not.",
               "-q", true);
    parser.add("multiline",
               "Use this option if more the one DNA line must be parsed after each header."
               " Only valid for FASTA files (not FASTQ).",
               "--multiline", false, true);
    parser.add("batched",
               "Resolve the kmers of each sequence in small batches of in-flight reads rather "
               "than one kmer at a time.",
               "--batched", false, true);
    parser.add("async_io",
               "Read and decompress the query file with a background thread, overlapping input "
               "with the queries.",
               "--async-io", false, true);
    parser.add("in_memory",
               "Load and decompress the whole query file in memory before the queries start, so "
               "that the reported time excludes all input and decompression overhead.",
               "--in-memory", false, true);
    parser.add("max_reads",
               "Query only the first X reads of the file (all of them if the file has fewer), "
               "bounding the space taken by 'in-memory' on large files. "
               "Only valid with 'in-memory' (default: all reads).",
               "--max-reads", false, false);
    parser.add("hugepages",
               "Advise the kernel to back the index with huge pages (Linux only), removing most "
               "TLB misses of large indexes.",
               "--hugepages", false, true);
    parser.add("mmap", "Memory-map from file on disk rather than loading in RAM.", "--mmap", false,
               true);
    parser.add("verbose", "Verbose output.", "--verbose", false, true);
    if (!parser.parse()) return 0;

    auto index_filename = parser.get<std::string>("index_filename");
    auto query_filename = parser.get<std::string>("query_filename");
    bool mmap = parser.get<bool>("mmap");
    bool verbose = parser.get<bool>("verbose");
    bool multiline = parser.get<bool>("multiline");
    bool async_io = parser.get<bool>("async_io");
    bool in_memory = parser.get<bool>("in_memory");
    bool batched = parser.get<bool>("batched");
    if (in_memory and async_io) {
        std::cout << "==> Warning: option 'async-io' has no effect with 'in-memory'." << std::endl;
        async_io = false;
    }
    uint64_t max_reads = std::numeric_limits<uint64_t>::max();
    if (parser.parsed("max_reads")) {
        max_reads = parser.get<uint64_t>("max_reads");
        if (!in_memory) {
            std::cout << "==> Warning: option 'max-reads' is only valid with 'in-memory'."
                      << std::endl;
        }
    }
    bool hugepages = parser.get<bool>("hugepages");

    dictionary_type dict;
    open_dictionary(dict, index_filename, mmap, verbose);

    if (hugepages) {
        const auto advisor = advise_hugepages(dict);
        std::cout << "huge pages: " << advisor.collapsed_bytes()
                  << " bytes collapsed synchronously, " << advisor.lazy_bytes()
                  << " bytes advised for background collapse" << std::endl;
    }

    essentials::timer<std::chrono::high_resolution_clock, std::chrono::milliseconds> t;
    streaming_query_report report;
    if (in_memory) {
        essentials::logger("loading query file '" + query_filename + "' in memory...");
        auto sequences = load_query_sequences(query_filename, multiline, max_reads);
        uint64_t num_chars = 0;
        for (auto const& seq : sequences) num_chars += seq.size();
        std::cout << "loaded " << sequences.size() << " sequences (" << num_chars
                  << " characters); timing the queries alone" << std::endl;
        essentials::logger("performing queries from memory...");
        t.start();
        report = dict.streaming_query_from_sequences(sequences, batched);
        t.stop();
    } else {
        essentials::logger("performing queries from file '" + query_filename + "'...");
        t.start();
        report = dict.streaming_query_from_file(query_filename, multiline, batched, async_io);
        t.stop();
    }
    essentials::logger("DONE");

    essentials::json_lines query_stats;
    query_stats.add("index_filename", index_filename.c_str());
    query_stats.add("query_filename", query_filename.c_str());
    query_stats.add("num_kmers", report.num_kmers);
    query_stats.add("num_positive_kmers", report.num_positive_kmers);
    query_stats.add("num_negative_kmers", report.num_negative_kmers);
    query_stats.add("num_invalid_kmers", report.num_invalid_kmers);
    query_stats.add("num_searches", report.num_searches);
    query_stats.add("num_extensions", report.num_extensions);
    query_stats.add("num_skipped_singleton_lookups", report.num_skipped_singleton_lookups);
    query_stats.add("num_bucket_cache_hits", report.num_bucket_cache_hits);
    query_stats.add("elapsed_millisec", uint64_t(t.elapsed()));

    std::cout << "==== query report:\n";
    std::cout << "num_kmers = " << report.num_kmers << std::endl;
    std::cout << "num_positive_kmers = " << report.num_positive_kmers << " ("
              << (report.num_positive_kmers * 100.0) / report.num_kmers << "%)" << std::endl;
    std::cout << "num_negative_kmers = " << report.num_negative_kmers << " ("
              << (report.num_negative_kmers * 100.0) / report.num_kmers << "%)" << std::endl;
    std::cout << "num_invalid_kmers = " << report.num_invalid_kmers << " ("
              << (report.num_invalid_kmers * 100.0) / report.num_kmers << "%)" << std::endl;
    std::cout << "num_searches = " << report.num_searches << "/" << report.num_positive_kmers
              << " (" << (report.num_searches * 100.0) / report.num_positive_kmers << "%)"
              << std::endl;
    std::cout << "num_extensions = " << report.num_extensions << "/" << report.num_positive_kmers
              << " (" << (report.num_extensions * 100.0) / report.num_positive_kmers << "%)"
              << std::endl;
    std::cout << "num_skipped_singleton_lookups = " << report.num_skipped_singleton_lookups
              << std::endl;
    std::cout << "num_bucket_cache_hits = " << report.num_bucket_cache_hits << std::endl;
    std::cout << "elapsed = " << t.elapsed() / 1000 << " sec / ";
    std::cout << t.elapsed() / 1000 / 60 << " min / ";
    std::cout << (t.elapsed() * 1e6) / report.num_kmers << " ns/kmer" << std::endl;

    query_stats.print();

    return 0;
}
