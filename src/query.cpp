#include "external/gz/zip_stream.hpp"

#include "include/dictionary.hpp"
#include "include/util.hpp"
#include "include/streaming_query.hpp"
#include "include/streaming_query_batched.hpp"
#include "include/async_istream.hpp"

namespace sshash {

template <typename Dict, typename Query>
streaming_query_report streaming_query_from_fasta_file_multiline(Dict const* dict,
                                                                 std::istream& is)  //
{
    streaming_query_report report;
    buffered_lines_iterator it(is);
    std::string buffer;
    const uint64_t k = dict->k();
    Query query(dict);
    query.reset();
    while (!it.eof()) {
        bool empty_line_was_read = it.fill_buffer(buffer);
        if (buffer.size() == 0) continue;
        const uint64_t num_kmers = buffer.size() - k + 1;
        report.num_kmers += num_kmers;
        if constexpr (Query::is_batched) {
            query.enqueue_sequence(buffer.data(), buffer.size());
        } else {
            for (uint64_t i = 0; i != num_kmers; ++i) {
                char const* kmer = buffer.data() + i;
                query.lookup(kmer);
            }
        }
        if (empty_line_was_read) { /* re-start the kmers' buffer */
            buffer.clear();
            query.reset();
        } else {
            if (buffer.size() > k - 1) {
                std::copy(buffer.data() + buffer.size() - k + 1, buffer.data() + buffer.size(),
                          buffer.data());
                buffer.resize(k - 1);
            }
        }
    }
    if constexpr (Query::is_batched) query.flush();
    report.num_searches = query.num_searches();
    report.num_extensions = query.num_extensions();
    report.num_skipped_singleton_lookups = query.num_skipped_singleton_lookups();
    report.num_bucket_cache_hits = query.num_bucket_cache_hits();
    report.num_positive_kmers = query.num_positive_lookups();
    report.num_negative_kmers = query.num_negative_lookups();
    report.num_invalid_kmers = query.num_invalid_lookups();
    assert(report.num_kmers ==
           report.num_positive_kmers + report.num_negative_kmers + report.num_invalid_kmers);
    return report;
}

template <typename Dict, typename Query>
streaming_query_report streaming_query_from_fasta_file(Dict const* dict, std::istream& is)  //
{
    streaming_query_report report;
    std::string line;
    const uint64_t k = dict->k();
    Query query(dict);
    while (!is.eof()) {
        query.reset();
        std::getline(is, line);  // skip first header line
        std::getline(is, line);
        if (line.size() < k) continue;
        const uint64_t num_kmers = line.size() - k + 1;
        report.num_kmers += num_kmers;
        if constexpr (Query::is_batched) {
            query.enqueue_sequence(line.data(), line.size());
        } else {
            for (uint64_t i = 0; i != num_kmers; ++i) {
                char const* kmer = line.data() + i;
                query.lookup(kmer);
            }
        }
    }
    if constexpr (Query::is_batched) query.flush();
    report.num_searches = query.num_searches();
    report.num_extensions = query.num_extensions();
    report.num_skipped_singleton_lookups = query.num_skipped_singleton_lookups();
    report.num_bucket_cache_hits = query.num_bucket_cache_hits();
    report.num_positive_kmers = query.num_positive_lookups();
    report.num_negative_kmers = query.num_negative_lookups();
    report.num_invalid_kmers = query.num_invalid_lookups();
    assert(report.num_kmers ==
           report.num_positive_kmers + report.num_negative_kmers + report.num_invalid_kmers);
    return report;
}

template <typename Dict, typename Query>
streaming_query_report streaming_query_from_fastq_file(Dict const* dict, std::istream& is) {
    streaming_query_report report;
    std::string line;
    const uint64_t k = dict->k();
    Query query(dict);
    while (!is.eof()) {
        query.reset();
        /* We assume the file is well-formed, i.e., there are exactly 4 lines per read. */
        std::getline(is, line);  // skip first header line
        std::getline(is, line);
        if (line.size() >= k) {
            const uint64_t num_kmers = line.size() - k + 1;
            report.num_kmers += num_kmers;
            if constexpr (Query::is_batched) {
                query.enqueue_sequence(line.data(), line.size());
            } else {
                for (uint64_t i = 0; i != num_kmers; ++i) {
                    char const* kmer = line.data() + i;
                    query.lookup(kmer);
                }
            }
        }
        std::getline(is, line);  // skip '+'
        std::getline(is, line);  // skip score
    }
    if constexpr (Query::is_batched) query.flush();
    report.num_searches = query.num_searches();
    report.num_extensions = query.num_extensions();
    report.num_skipped_singleton_lookups = query.num_skipped_singleton_lookups();
    report.num_bucket_cache_hits = query.num_bucket_cache_hits();
    report.num_positive_kmers = query.num_positive_lookups();
    report.num_negative_kmers = query.num_negative_lookups();
    report.num_invalid_kmers = query.num_invalid_lookups();
    assert(report.num_kmers ==
           report.num_positive_kmers + report.num_negative_kmers + report.num_invalid_kmers);
    return report;
}

template <typename Dict, typename Query>
streaming_query_report streaming_query_from_fasta_file(Dict const* dict, std::istream& is,
                                                       bool multiline)  //
{
    if (multiline) return streaming_query_from_fasta_file_multiline<Dict, Query>(dict, is);
    return streaming_query_from_fasta_file<Dict, Query>(dict, is);
}

/* Parses the query file in memory, one string per record: the sequence
   line of each FASTQ or single-line FASTA record, and, with `multiline`, the
   concatenation of the lines between empty lines -- exactly the character
   stream that streaming_query_from_file feeds to the queries. Used to time
   the queries alone, excluding input and decompression. At most the first
   `max_reads` records are loaded (all of them if the file has fewer),
   bounding the space taken by large files. */
inline std::vector<std::string> load_query_sequences(
    std::string const& filename, bool multiline,
    uint64_t max_reads = std::numeric_limits<uint64_t>::max())  //
{
    std::ifstream is(filename.c_str());
    if (!is.good()) throw std::runtime_error("error in opening the file '" + filename + "'");

    const bool fasta = util::ends_with(filename, ".fa.gz") or
                       util::ends_with(filename, ".fasta.gz") or
                       util::ends_with(filename, ".fa") or util::ends_with(filename, ".fasta");
    const bool fastq = util::ends_with(filename, ".fq.gz") or
                       util::ends_with(filename, ".fastq.gz") or
                       util::ends_with(filename, ".fq") or util::ends_with(filename, ".fastq");
    if (!fasta and !fastq) throw std::runtime_error("unsupported query file format");

    std::vector<std::string> sequences;
    auto parse = [&](std::istream& stream) {
        std::string line;
        uint64_t num_reads = 0;
        if (fastq) {
            /* We assume the file is well-formed, i.e., there are exactly 4 lines per read. */
            while (!stream.eof() and num_reads != max_reads) {
                std::getline(stream, line);  // skip first header line
                std::getline(stream, line);
                if (!line.empty()) sequences.push_back(line);
                std::getline(stream, line);  // skip '+'
                std::getline(stream, line);  // skip score
                ++num_reads;
            }
        } else if (multiline) {
            std::string seq;
            while (num_reads != max_reads and std::getline(stream, line)) {
                if (line.empty()) {
                    if (!seq.empty()) {
                        sequences.push_back(std::move(seq));
                        seq.clear();
                        ++num_reads;
                    }
                    continue;
                }
                seq += line;
            }
            if (!seq.empty() and num_reads != max_reads) sequences.push_back(std::move(seq));
        } else {
            while (!stream.eof() and num_reads != max_reads) {
                std::getline(stream, line);  // skip first header line
                std::getline(stream, line);
                if (!line.empty()) sequences.push_back(line);
                ++num_reads;
            }
        }
    };

    if (util::ends_with(filename, ".gz")) {
        zip_istream zis(is);
        parse(zis);
    } else {
        parse(is);
    }
    is.close();
    return sequences;
}

template <typename Dict, typename Query>
streaming_query_report streaming_query_from_sequences_impl(
    Dict const* dict, std::vector<std::string> const& sequences)  //
{
    streaming_query_report report;
    const uint64_t k = dict->k();
    Query query(dict);
    for (auto const& seq : sequences) {
        query.reset();
        if (seq.size() < k) continue;
        const uint64_t num_kmers = seq.size() - k + 1;
        report.num_kmers += num_kmers;
        if constexpr (Query::is_batched) {
            query.enqueue_sequence(seq.data(), seq.size());
        } else {
            for (uint64_t i = 0; i != num_kmers; ++i) {
                char const* kmer = seq.data() + i;
                query.lookup(kmer);
            }
        }
    }
    if constexpr (Query::is_batched) query.flush();
    report.num_searches = query.num_searches();
    report.num_extensions = query.num_extensions();
    report.num_skipped_singleton_lookups = query.num_skipped_singleton_lookups();
    report.num_bucket_cache_hits = query.num_bucket_cache_hits();
    report.num_positive_kmers = query.num_positive_lookups();
    report.num_negative_kmers = query.num_negative_lookups();
    report.num_invalid_kmers = query.num_invalid_lookups();
    assert(report.num_kmers ==
           report.num_positive_kmers + report.num_negative_kmers + report.num_invalid_kmers);
    return report;
}

template <typename dictionary_type, typename query_type>
streaming_query_report  //
streaming_query_from_file_impl(dictionary_type const* dict, std::string const& filename,
                               bool multiline, bool async_io)  //
{
    std::ifstream is(filename.c_str());
    if (!is.good()) throw std::runtime_error("error in opening the file '" + filename + "'");
    streaming_query_report report;

    const bool fasta = util::ends_with(filename, ".fa.gz") or
                       util::ends_with(filename, ".fasta.gz") or
                       util::ends_with(filename, ".fa") or util::ends_with(filename, ".fasta");
    const bool fastq = util::ends_with(filename, ".fq.gz") or
                       util::ends_with(filename, ".fastq.gz") or
                       util::ends_with(filename, ".fq") or util::ends_with(filename, ".fastq");
    if (!fasta and !fastq) {
        std::cerr << "unsupported query file format" << std::endl;
        return report;
    }
    if (fastq and multiline) {
        std::cout << "==> Warning: option 'multiline' is only valid for FASTA files, not FASTQ."
                  << std::endl;
    }

    /* `run` gets the stream to parse: the file itself, decompressed when the
       file is gzipped, and -- with `async_io` -- read (and so decompressed)
       ahead by a producer thread, overlapping input with the queries. */
    auto run = [&](std::istream& stream) {
        if (fasta) {
            return streaming_query_from_fasta_file<dictionary_type, query_type>(dict, stream,
                                                                                multiline);
        }
        return streaming_query_from_fastq_file<dictionary_type, query_type>(dict, stream);
    };
    auto run_maybe_async = [&](std::istream& stream) {
        if (async_io) {
            async_istream ais(stream);
            return run(ais);
        }
        return run(stream);
    };

    if (util::ends_with(filename, ".gz")) {
        zip_istream zis(is);
        report = run_maybe_async(zis);
    } else {
        report = run_maybe_async(is);
    }

    is.close();
    return report;
}

template <typename Kmer, typename Offsets>
streaming_query_report  //
dictionary<Kmer, Offsets>::streaming_query_from_file(std::string const& filename, bool multiline,
                                                     bool batched, bool async_io) const  //
{
    using dictionary_type = dictionary<Kmer, Offsets>;
    if (batched) {
        return streaming_query_from_file_impl<dictionary_type,
                                              streaming_query_batched<dictionary_type>>(
            this, filename, multiline, async_io);
    }
    return streaming_query_from_file_impl<dictionary_type, streaming_query<dictionary_type>>(
        this, filename, multiline, async_io);
}

template <typename Kmer, typename Offsets>
streaming_query_report  //
dictionary<Kmer, Offsets>::streaming_query_from_sequences(
    std::vector<std::string> const& sequences, bool batched) const  //
{
    using dictionary_type = dictionary<Kmer, Offsets>;
    if (batched) {
        return streaming_query_from_sequences_impl<dictionary_type,
                                                   streaming_query_batched<dictionary_type>>(
            this, sequences);
    }
    return streaming_query_from_sequences_impl<dictionary_type, streaming_query<dictionary_type>>(
        this, sequences);
}

}  // namespace sshash
