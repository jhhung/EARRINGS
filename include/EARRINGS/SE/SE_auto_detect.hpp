#pragma once
#include <future>
#include <streambuf>
#include <biovoltron/algo/align/tailor/tailor.hpp>
#include <biovoltron/algo/align/tailor/bidirectional_index.hpp>
#include <biovoltron/file_io/fasta.hpp>
#include <biovoltron/file_io/fastq.hpp>
#include <experimental/vector>
#include <EARRINGS/graph.hpp>
#include <EARRINGS/common.hpp>
#include <EARRINGS/assemble_adapters.hpp>
#include <EARRINGS/SE/variable_5end.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/algorithm/string.hpp>
#include <range/v3/all.hpp>
#include <omp.h>
#include <string>
#include <cmath>
#include <algorithm>
#include <limits>
#include <fstream>
#include <sstream>
#include <memory>
#include <mutex>
#include <optional>
#include <atomic>
#include <utility>
#include <vector>
#include <span>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>

using namespace EARRINGS;
namespace EARRINGS {

// Reads whose exact-match phase Tailor::search_batch interleaves at a time:
// while one read waits for index memory, the next one is extended. Results are
// the same as searching the reads one by one; only the speed depends on it.
inline constexpr auto search_window = size_t{16};

auto make_input_view(std::istream &ifs) -> ranges::any_view<biovoltron::FastqRecord<>> {
    if (is_fastq) {
        return ranges::istream_range<biovoltron::FastqRecord<>>(ifs);
    } else {
        return ranges::istream_range<biovoltron::FastaRecord<>>(ifs)
            | ranges::views::transform([](const auto &rec) {
                return biovoltron::FastqRecord<>{rec.name, rec.seq, {}};
            });
    }
}

struct Head {
    size_t pos;                // where the match starts on the read
    size_t tail_pos;           // where it ends, if the read has a tail
    std::string seq;           // the read, if it has a tail
};

// The most common head length among the reads with a tail (each distinct read once).
// Two kinds of match say nothing about the 5' end, and are common on a large reference:
// one that is as short as the seed allows, which is often a chance match, and one that runs
// past the start of the adapter, as in an adapter dimer. If no read is left, all reads count.
// Of these, only reads whose match ends where the insert ends say where it starts: the adapter
// follows the match at the most common offset (the 3' tag), or up to TAGS3_MAX_BORROW bases
// earlier where the match ran into it. A match of only part of the insert, common for other
// small RNAs on a genome, leaves bases before and after it that are not tags. The rule needs a
// clear adapter position: at least a third of the reads with the adapter have it there (on
// chimeric reads, where a target RNA follows the miRNA, 4-27%; on small RNA-seq 48-70%), and an
// adapter that is not a run of one base (poly(A): inserts ending in that base blur where it
// starts). Otherwise, or if no read has the adapter there, the reads above count.
inline size_t most_common_head_len(const std::vector<Head>& heads, const std::string& adapter) {
    const auto start = adapter.substr(0, init_kmer_size);
    const auto has_vote = [&](const Head& head) {
        if (head.seq.empty() || head.tail_pos - head.pos < seed_len + 2) return false;
        const auto adapter_pos = start.empty() ? std::string::npos : head.seq.find(start);
        return adapter_pos == std::string::npos || adapter_pos + start.size() > head.tail_pos;
    };
    const auto any_vote = ranges::any_of(heads, has_vote);
    // Adapter position after the match, shifted by TAGS3_MAX_BORROW so that it is not negative.
    const auto adapter_offset = [&](const Head& head) -> std::optional<size_t> {
        if (start.empty() || head.seq.empty()) return std::nullopt;
        const auto from = std::max(head.pos, head.tail_pos - std::min(head.tail_pos, TAGS3_MAX_BORROW));
        const auto adapter_pos = head.seq.find(start, from);
        if (adapter_pos == std::string::npos) return std::nullopt;
        return adapter_pos + TAGS3_MAX_BORROW - head.tail_pos;
    };
    std::unordered_map<size_t, size_t> offsets;
    for (const auto& head : heads) {
        if (!any_vote || has_vote(head)) {
            if (const auto off = adapter_offset(head)) ++offsets[*off];
        }
    }
    const auto offset = offsets.empty() ? size_t{}
        : ranges::max_element(offsets, {}, &std::pair<const size_t, size_t>::second)->first;
    const auto near_offset = [&](size_t off) { return off <= offset && off + TAGS3_MAX_BORROW >= offset; };
    const auto at_insert_end = [&](const Head& head) {
        const auto off = adapter_offset(head);
        return off && near_offset(*off);
    };
    size_t with_adapter = 0, there = 0;
    for (const auto& [off, n] : offsets) {
        with_adapter += n;
        if (near_offset(off)) there += n;
    }
    const auto homopolymer = !start.empty() && start.find_first_not_of(start[0]) == std::string::npos;
    const auto by_insert_end = with_adapter > 0 && 3 * there >= with_adapter && !homopolymer;
    std::unordered_map<size_t, size_t> head_lens;
    for (const auto& head : heads) {
        if ((!any_vote || has_vote(head)) && (!by_insert_end || at_insert_end(head))) ++head_lens[head.pos];
    }
    return head_lens.empty()
        ? size_t{}
        : ranges::max_element(head_lens, {}, &std::pair<const size_t, size_t>::second)->first;
}

// Align reads from the start of the input until 3000 tails from distinct
// reads are found (or the input ends), and return the heads and tails of the
// aligned reads. Duplicate reads (e.g. adapter dimers) add their tail once, so
// a few abundant sequences cannot dominate the assembly. Each thread takes the
// next chunk of reads from a shared reader, so no thread waits for the slowest
// read of a batch. Results are then cut back, in input order, to the shortest
// prefix of reads that holds 3000 such tails, so they do not depend on the
// thread count or timing. The third value is the length of that prefix (all
// reads read, if the input ended first): the detection sample.
template<class IFStream, class Tailor>
std::tuple<std::vector<Head>, std::vector<std::string>, size_t, std::vector<std::string>> tailor_pipeline(
    IFStream &&ifs, Tailor &&tailor
) {
    constexpr auto npos = std::numeric_limits<uint32_t>::max();
    constexpr auto chunk_size = size_t{128};
    constexpr auto target_tails = size_t{3000};

    struct Hit {
        size_t read_idx;
        size_t head_pos;
        std::optional<std::string> tail;
        size_t tail_pos = 0;
        std::string seq;  // aligned read sequence, kept only for reads with a tail
    };
    std::unordered_set<std::string> seen_reads;
    std::mutex seen_mutex;
    std::vector<std::vector<Hit>> thread_hits(thread_num);

    auto records_view = make_input_view(ifs);
    auto it = records_view.begin();
    auto next_read_idx = size_t{};
    std::mutex reader_mutex;
    std::atomic<size_t> num_tails{0};

    #pragma omp parallel num_threads(thread_num)
    {
        auto& hits = thread_hits[omp_get_thread_num()];
        std::vector<biovoltron::FastqRecord<>> chunk;
        chunk.reserve(chunk_size);

        while (num_tails.load(std::memory_order_relaxed) < target_tails) {
            chunk.clear();
            auto first_idx = size_t{};
            {
                std::lock_guard lock(reader_mutex);
                first_idx = next_read_idx;
                for (; chunk.size() < chunk_size && it != records_view.end();
                     ++it, ++next_read_idx) {
                    chunk.emplace_back(*it);
                }
            }
            if (chunk.empty()) break;

            // The whole chunk is searched either way (the stop condition is
            // checked between chunks), so searching it as a batch searches the
            // same reads and gives the same alignments as one search() each.
            const auto results = tailor.search_batch(chunk, search_window);
            for (auto i = size_t{}; i < chunk.size(); ++i) {
                const auto& [fwd_aln, rev_aln] = results[i];
                const auto& alignment = fwd_aln.hits.empty() ? rev_aln : fwd_aln;
                if (alignment.hits.empty()) continue;

                auto& hit = hits.emplace_back(Hit{first_idx + i, alignment.head_pos, std::nullopt});
                if (alignment.tail_pos != npos) {
                    hit.tail = alignment.seq.substr(alignment.tail_pos);
                    hit.tail_pos = alignment.tail_pos;
                    hit.seq = alignment.seq;
                    auto is_new = false;
                    {
                        std::lock_guard lock(seen_mutex);
                        is_new = seen_reads.insert(hit.seq).second;
                    }
                    if (is_new) num_tails.fetch_add(1, std::memory_order_relaxed);
                }
            }
        }
    }

    // Every chunk handed out was finished, so the hits cover a contiguous
    // prefix of the input; keep the part up to the read that completes
    // target_tails tails, taking each distinct read's tail once.
    std::vector<Hit> all_hits;
    for (auto& hits : thread_hits) std::ranges::move(hits, std::back_inserter(all_hits));
    std::ranges::sort(all_hits, {}, &Hit::read_idx);

    std::vector<Head> heads;
    std::vector<std::string> tails;
    tails.reserve(std::min(target_tails, num_tails.load()));
    std::vector<std::string> tail_pre;   // per tail: the last aligned bases before it (see estimate_tags3)
    std::unordered_set<std::string> taken_reads;
    auto sample_reads = next_read_idx;  // the input ended before target_tails
    for (auto& hit : all_hits) {
        if (tails.size() >= target_tails) break;
        if (hit.tail) {
            if (!taken_reads.insert(hit.seq).second) continue;
            const auto start = hit.head_pos == npos ? size_t{} : hit.head_pos;
            const auto pre_len = std::min(TAGS3_MAX_BORROW, hit.tail_pos > start ? hit.tail_pos - start : size_t{});
            tail_pre.push_back(hit.seq.substr(hit.tail_pos - pre_len, pre_len));
            tails.push_back(std::move(*hit.tail));
            if (tails.size() == target_tails) sample_reads = hit.read_idx + 1;
        }
        if (hit.head_pos != npos) heads.push_back({hit.head_pos, hit.tail_pos, std::move(hit.seq)});
    }

    return {std::move(heads), std::move(tails), sample_reads, std::move(tail_pre)};
}

// Open the SE reads (plain or gzip) as an istream.
inline std::unique_ptr<std::istream> open_se_reads(const std::string& reads_path) {
    if (is_gz_input) {
        auto ifs = std::make_unique<boost::iostreams::filtering_istream>();
        ifs->push(boost::iostreams::gzip_decompressor());
        ifs->push(boost::iostreams::file_source(reads_path, std::ios_base::binary));
        if (!ifs->good()) throw std::runtime_error("Can't open input gz file: " + reads_path);
        return ifs;
    }
    auto ifs = std::make_unique<std::ifstream>(reads_path);
    if (!ifs->good()) throw std::runtime_error("Can't open input file: " + reads_path);
    return ifs;
}

// Run one independent Tailor search per read and write a SAM file (<output>.sam).
// The reads are the input (untrimmed) reads: the detected 5' length (with 5' tags), or each read's
// own with --variable_5end, is a leading soft-clip, and the trailing soft-clip is the 3' tail plus any 3' tags and
// adapter (sides swapped on '-' strand records). One record per reported locus
// (NH tag = locus count), unmapped reads included. Records are in input order.
// Opt-in via --sam; cap is the mapped-read limit for this pass (0 = unlimited,
// i.e. the whole file), independent of adapter detection's own preview window.
//
// Known limitation (not a SAM-format violation, left as-is): MAPQ is a crude
// 255 - tail_len and is not lowered for multi-mappers.
template <class Tailor, class Index>
void write_alignment_sam(const std::string& reads_path, const Tailor& tailor, const Index& bidir_index, std::size_t cap,
                         const Variable5End* var = nullptr) {
    const auto sam_path = output_prefix() + ".sam";
    std::ofstream ofs(sam_path);
    if (!ofs) throw std::runtime_error("Cannot open " + sam_path + " for writing");

    ofs << "@HD\tVN:1.6\tSO:unsorted\n";
    // The index stores the sequence IDs (the FASTA header up to the first whitespace), which is
    // what @SQ SN and RNAME need.
    for (const auto& cb : bidir_index.chr_bounds)
        ofs << "@SQ\tSN:" << cb.chrom << "\tLN:" << bidir_index.get_chr_size(cb.chrom) << '\n';
    ofs << "@PG\tID:EARRINGS\tPN:EARRINGS\tVN:" << std::string(GET_EARRINGS_VERSION) << '\n';

    // The library's Record operator<< appends a trailing tab after every field;
    // strip it (and any stray newline) so the line is spec-clean.
    auto emit = [](std::ostringstream& oss, const auto& sam) {
        std::ostringstream tmp;
        tmp << sam;
        auto s = tmp.str();
        while (!s.empty() && (s.back() == '\t' || s.back() == '\n')) s.pop_back();
        oss << s << '\n';
    };
    // QNAME must not contain whitespace, but a read name can carry a comment after a space.
    auto first_token = [](std::string& s) {
        if (auto p = s.find_first_of(" \t"); p != std::string::npos) s.resize(p);
    };

    auto rfs = open_se_reads(reads_path);
    auto records_view = make_input_view(*rfs);
    auto it = records_view.begin();

    // one search per 5' length, otherwise set up as `tailor`
    std::vector<std::unique_ptr<Tailor>> tailor_at;
    if (var) {
        tailor_at.resize(var->hi + 1);
        for (auto len = var->lo; len <= var->hi; ++len) {
            auto& t = tailor_at[len] = std::make_unique<Tailor>(tailor.bi_index);
            t->allow_seed_mismatch = tailor.allow_seed_mismatch;
            t->strict_mode = tailor.strict_mode;
            t->editing = tailor.editing;
            t->seed_len = tailor.seed_len;
            t->max_multi = tailor.max_multi;
            t->fix_ext_len = tailor.fix_ext_len;
            t->skipped_5prime_len = len;
            t->min_head_pos = len;
        }
    }

    constexpr auto chunk_size = size_t{16};
    const auto batch_size = chunk_size * thread_num;
    size_t n_reads = 0, n_mapped = 0, n_unmapped = 0;

    while (it != records_view.end() && (cap == 0 || n_mapped < cap)) {
        std::vector<biovoltron::FastqRecord<>> records;
        records.reserve(batch_size);
        for (size_t i = 0; i < batch_size && it != records_view.end(); ++i, ++it)
            records.emplace_back(*it);

        std::vector<std::string> lines(records.size());
        std::vector<char> mapped(records.size(), 0);

        // Each thread takes chunk_size reads at a time (as the per-read
        // schedule(dynamic, chunk_size) did) and searches them as one batch;
        // lines stay in input order.
        const auto n_chunks = (records.size() + chunk_size - 1) / chunk_size;
        #pragma omp parallel for schedule(dynamic, 1) num_threads(thread_num)
        for (size_t c = 0; c < n_chunks; ++c) {
            const auto first = c * chunk_size;
            const auto count = std::min(chunk_size, records.size() - first);
            for (size_t i = first; i < first + count; ++i) {
                first_token(records[i].name);
                if (records[i].qual.empty()) records[i].qual.assign(records[i].seq.size(), 'I');
            }
            // Searched in runs of reads with the same 5' length, each from its own length.
            std::vector<std::pair<biovoltron::Alignment, biovoltron::Alignment>> results;
            results.reserve(count);
            for (size_t run = first; run < first + count;) {
                const auto len = var ? var->head_len(records[run].seq) : size_t{};
                auto end = run + 1;
                while (end < first + count && (var ? var->head_len(records[end].seq) : len) == len) ++end;
                const auto& part = var ? *tailor_at[len] : tailor;
                auto found = part.search_batch(
                    std::span<const biovoltron::FastqRecord<>>{records.data() + run, end - run}, search_window);
                for (auto& r : found) results.push_back(std::move(r));
                run = end;
            }

            for (size_t k = 0; k < count; ++k) {
                const auto i = first + k;
                const auto& rec = records[i];
                // Both strands together, so that NH counts the loci of both.
                const auto sams = biovoltron::aln_to_sam_list(results[k]);

                std::ostringstream oss;
                if (sams.empty()) {
                    oss << rec.name << "\t4\t*\t0\t0\t*\t*\t0\t0\t"
                        << rec.seq << '\t' << rec.qual << '\n';
                } else {
                    mapped[i] = 1;
                    for (const auto& sam : sams) emit(oss, sam);
                }
                lines[i] = oss.str();
            }
        }

        for (size_t i = 0; i < lines.size(); ++i) {
            ofs << lines[i];
            ++n_reads;
            if (mapped[i]) ++n_mapped; else ++n_unmapped;
        }
    }

    std::cout << "SAM written to " << sam_path << " (" << n_reads << " reads, "
              << n_mapped << " mapped, " << n_unmapped << " unmapped";
    if (cap != 0) std::cout << "; capped at " << cap << " mapped";
    std::cout << ")\n";
}

// Counts the reads of `src` by their first v.key_len bases. Reads large chunks (the next one while
// the current one is counted) and counts on several threads; false if a record is not in the
// usual layout (4-line FASTQ, 2-line FASTA), and then the caller counts with the general parser.
inline bool count_read_starts_fast(std::streambuf* src, const Variable5End& v,
                                   std::unordered_map<uint64_t, uint32_t>& count_of, size_t& num_reads) {
    const char start_symbol = is_fastq ? '@' : '>';
    const size_t lines_per_record = is_fastq ? 4 : 2;
    constexpr size_t chunk_bytes = size_t{8} << 20;
    const auto num_threads = std::max<size_t>(thread_num, 1);
    std::vector<std::unordered_map<uint64_t, uint32_t>> counts(num_threads);
    auto fill = [src](std::string& buf, size_t keep) {
        buf.resize(keep + chunk_bytes);
        auto total = keep;
        while (total < buf.size()) {
            if (src->sgetc() == std::char_traits<char>::eof()) break;
            const auto avail = std::max<std::streamsize>(1, src->in_avail());
            const auto n = src->sgetn(buf.data() + total, std::min<std::streamsize>(avail, buf.size() - total));
            if (n <= 0) break;
            total += static_cast<size_t>(n);
        }
        const bool eof = total < buf.size();
        buf.resize(total);
        return eof;
    };
    std::string cur, next;
    bool eof = fill(cur, 0);
    std::vector<std::string_view> seqs;
    num_reads = 0;
    for (;;) {
        // split the complete records of `cur`
        seqs.clear();
        size_t used = 0;
        const char* base = cur.data();
        const auto total = cur.size();
        while (used < total) {
            size_t p = used, seq_start = 0, seq_len = 0;
            bool complete = true;
            for (size_t l = 0; l < lines_per_record; ++l) {
                const auto* nl = p < total ? static_cast<const char*>(memchr(base + p, '\n', total - p)) : nullptr;
                if (!nl) {
                    if (eof && l == lines_per_record - 1 && p < total) nl = base + total;  // last line without '\n'
                    else { complete = false; break; }
                }
                if (l == 1) { seq_start = p; seq_len = static_cast<size_t>(nl - (base + p)); }
                p = std::min(total, static_cast<size_t>(nl - base) + 1);
            }
            if (!complete) break;
            if (base[used] != start_symbol || (is_fastq && base[seq_start + seq_len + 1] != '+'))
                return false;
            if (seq_len && base[seq_start + seq_len - 1] == '\r') --seq_len;
            seqs.emplace_back(base + seq_start, seq_len);
            used = p;
        }
        if (eof && used < total) {
            // only blank lines may be left
            for (auto i = used; i < total; ++i) if (base[i] != '\n' && base[i] != '\r') return false;
            used = total;
        }
        num_reads += seqs.size();
        // read the next chunk while this one is counted
        next.assign(cur, used, std::string::npos);
        auto reading = eof ? std::future<bool>{} : std::async(std::launch::async, [&] { return fill(next, next.size()); });
        #pragma omp parallel num_threads(num_threads)
        {
            auto& c = counts[omp_get_thread_num()];
            const auto n = seqs.size(), t = static_cast<size_t>(omp_get_thread_num()), nt = static_cast<size_t>(omp_get_num_threads());
            for (auto i = n * t / nt; i < n * (t + 1) / nt; ++i) {
                uint64_t k;
                if (v.key(seqs[i], k)) ++c[k];
            }
        }
        if (eof) break;
        eof = reading.get();
        std::swap(cur, next);
        if (cur.empty() && eof) break;
    }
    // merge into the largest
    auto biggest = std::ranges::max_element(counts, {}, [](const auto& c) { return c.size(); });
    count_of = std::move(*biggest);
    for (auto& c : counts)
        if (&c != &*biggest) for (const auto& [k, n] : c) count_of[k] += n;
    return true;
}

// With --variable_5end, the per-read 5' lengths learnt by the detection (before --sam, which uses them).
inline std::optional<Variable5End> learnt_variable_5end;

inline Variable5End learn_variable_5end_from(const std::string& reads_path, size_t head_len) {
    auto v = variable_5end_for(head_len);
    if (v.key_len == 0) return v;
    std::unordered_map<uint64_t, uint32_t> count_of;
    size_t num_reads = 0;
    {
        auto ifs = open_se_reads(reads_path);
        if (!count_read_starts_fast(ifs->rdbuf(), v, count_of, num_reads)) {
            count_of.clear();
            num_reads = 0;
            auto again = open_se_reads(reads_path);
            for (auto&& rec : make_input_view(*again)) {
                ++num_reads;
                uint64_t k;
                if (v.key(rec.seq, k)) ++count_of[k];
            }
        }
    }
    return learn_variable_5end(std::move(v), std::move(count_of), num_reads);
}

// An assembled sequence that few reads carry is more likely a piece of an RNA
// (e.g. the second half of a ligated pair) than the adapter. Counts it in the
// detection sample (the first sample_reads reads); stops as soon as enough
// reads carry it, so a real adapter costs little.
inline bool adapter_is_rare(const std::string& reads_path, const std::string& adapter, size_t sample_reads) {
    constexpr auto min_share = 0.005;
    const auto max_reads = sample_reads;
    const auto start = adapter.substr(0, init_kmer_size);
    auto ifs = open_se_reads(reads_path);
    auto num_reads = size_t{}, num_with = size_t{};
    for (auto&& rec : make_input_view(*ifs)) {
        ++num_reads;
        // past the seed, where a tail can start: an RNA that contains it is not a read with an adapter
        if (rec.seq.size() > seed_len && rec.seq.find(start, seed_len) != std::string::npos) ++num_with;
        if (num_with >= min_share * max_reads || num_reads >= max_reads) break;
    }
    return num_with < min_share * num_reads;
}

template <class IndexType>
std::pair<size_t, std::pair<std::string, bool>>
seat_adapter_auto_detect_impl(std::string &reads_path, IndexType &bidir_index) {
    // Hard ceiling on multi-mapping candidates, applied even for -M 0
    // (deliberately unlimited), to avoid exhausting memory on a degenerate read.
    // Tighter than Biovoltron's own 1,000,000-position last-resort ceiling in
    // Tailor::raws2alignment, so that one should never trigger for EARRINGS.
    constexpr size_t HARD_MAX_MULTI_CEILING = 100000;

    biovoltron::Tailor tailor{bidir_index};
    tailor.seed_len = seed_len;
    tailor.allow_seed_mismatch = !no_mismatch;
    tailor.max_multi = std::min(
        min_multi == 0 ? std::numeric_limits<size_t>::max() : min_multi,
        HARD_MAX_MULTI_CEILING
    );
    tailor.skipped_5prime_len = skipped_5prime_len;
    tailor.fix_ext_len = fix_ext_len;
    tailor.min_head_pos = tags5_total_len;

    std::vector<Head> heads;
    std::vector<std::string> tails;
    std::vector<std::string> tail_pre;
    auto sample_reads = size_t{};
    if (is_gz_input) {
        boost::iostreams::filtering_istream ifs;

        ifs.push(boost::iostreams::gzip_decompressor());
        auto src = std::make_shared<boost::iostreams::file_source>(reads_path, std::ios_base::binary);
        if (!src->is_open()) throw std::runtime_error("Can't open input gz file normally\n");

        ifs.push(*src);
        if (!ifs.good()) throw std::runtime_error("Can't open input gz stream normally\n");

        std::tie(heads, tails, sample_reads, tail_pre) = tailor_pipeline(ifs, tailor);
    } else {
        std::ifstream ifs(reads_path);
        if (!ifs.is_open() || !ifs.good()) throw std::runtime_error("Can't open input file normally\n");

        std::tie(heads, tails, sample_reads, tail_pre) = tailor_pipeline(ifs, tailor);
    }

    // The assembly drops short tails, so each tail is paired here with the aligned bases before it.
    std::vector<std::pair<std::string, std::string>> pre_tails;
    pre_tails.reserve(tails.size());
    for (size_t i = 0; i < tails.size(); ++i) pre_tails.emplace_back(tail_pre[i], tails[i]);

    std::string adapter3;
    std::pair<std::string, bool> adapter3_info;
    if (user_adapter3) {
        adapter3_info = {*user_adapter3, !user_adapter3->empty() && detect_low_complexity(*user_adapter3, init_kmer_size)};
    } else {
        adapter3_info = is_sensitive
            ? assemble_adapters<true>(tails, init_kmer_size, 5, &tail_pre)
            : assemble_adapters<false>(tails, init_kmer_size, 3, &tail_pre);
    }

    adapter3 = std::get<0>(adapter3_info);
    // The end is not refined for a low complexity adapter: its k-mers repeat, so they do not mark a position.
    if (!user_adapter3 && !adapter3.empty()) {
        adapter3 = std::get<1>(adapter3_info)
            ? homopolymer_adapter(adapter3, init_kmer_size)
            : refine_adapter_end(adapter3, tails, init_kmer_size);
        // A poly(A) between the insert and this adapter is the adapter (see homopolymer_before_adapter).
        if (!std::get<1>(adapter3_info)) {
            if (const auto base = homopolymer_before_adapter(tails, adapter3, init_kmer_size)) {
                std::cout << "a run of " << base << " precedes '" << adapter3 << "' in most tails: "
                          << "the run is taken as the 3' adapter\n";
                adapter3 = std::string(12, base);
                std::get<1>(adapter3_info) = true;
            }
        }
    }

    // Only where "no adapter" means no trimming; --sensitive says there is one.
    if (!user_adapter3 && !trim_default_adapter3 && !is_sensitive && !adapter3.empty()
            && adapter_is_rare(reads_path, adapter3, sample_reads)) {
        std::cout << "[WARN] ignoring '" << adapter3 << "': found in fewer than 0.5% of the reads "
                  << "(use -a or --sensitive if it is the adapter)\n";
        adapter3.clear();
        std::get<1>(adapter3_info) = false;
    }

    const auto head_len = most_common_head_len(heads, adapter3);

    // Optional full per-read alignment output, reusing the loaded index / Tailor. Now that the
    // 5' length is known the match starts there: from further in, a chance match past the
    // insert's 3' end can take the read to another locus. With --variable_5end, from each read's own.
    learnt_variable_5end.reset();
    if (variable_5end) learnt_variable_5end = learn_variable_5end_from(reads_path, head_len);
    if (sam_cap) {
        tailor.skipped_5prime_len = head_len;
        tailor.min_head_pos = head_len;
        write_alignment_sam(reads_path, tailor, bidir_index, *sam_cap,
                            learnt_variable_5end ? &*learnt_variable_5end : nullptr);
    }

    // head_len is either 0 (no 5' extension found in any read) or, thanks to
    // tailor.min_head_pos == tags5_total_len, at least tags5_total_len. Guard
    // the subtraction so the "not found" case reports 0 instead of underflowing.
    const auto adapter5_len = head_len > tags5_total_len ? head_len - tags5_total_len : size_t{};
    std::cout << "5' adapter length: " << adapter5_len << '\n';
    if (head_len == 0 && tags5_total_len > 0) {
        std::cout << "[WARN] declared 5' tag structure but no 5' region was detected; "
                  << "5' tags will not be extracted\n";
    }

    // Default: assume the whole declared 3' tag region survives on the read
    // after skewer (peeled per-read by trim_tags3). Overridden below when the
    // tails show that some tag bases were absorbed into adapter3.
    tags3_kept_on_read = tags3_total_len;
    tags3_absorbed_prefix.clear();
    auto_tags3_len = 0;

    if (user_adapter3) {
        // Taken as given, like the declared tags: nothing is estimated from the tails.
        if (adapter3.empty()) std::cout << "no 3' adapter (-a \"\"), 3' adapter trimming is off\n";
        else std::cout << "3' adapter given: " << adapter3 << '\n';
    } else if (adapter3 == "" && trim_default_adapter3) {
        std::cout << "unable to detect adapter, use default adapter\n";
        adapter3 = DEFAULT_ADAPTER1;
    } else if (adapter3 == "") {
        std::cout << "[WARN] unable to detect adapter, 3' adapter trimming is off (use -a to give the adapter)\n";
        // The tags lie before an adapter that was not found, so their position is unknown.
        if (!tag_structure3.empty()) {
            std::cout << "[WARN] 3' tags will not be extracted\n";
            tags3_kept_on_read = 0;
        }
    } else {
        // is low complexity
        adapter3 = std::get<1>(adapter3_info)
            ? adapter3.substr(0, 16)
            : adapter3.substr(0, 32);

        std::cout << "3' adapter found: " << adapter3 << '\n';

        // A homopolymer adapter holds no tag.
        const auto is_homopolymer = std::get<1>(adapter3_info)
            && adapter3.find_first_not_of(adapter3[0]) == std::string::npos;

        // Without -3, a clear offset between the insert end and the adapter is cut off as
        // bases of an undeclared 3' tag (todo E22): the data place the bases, only their use
        // (a UMI to keep, random bases) needs -3. They are removed, not recorded. Not for
        // a short or tail-like offset, which reads whose own tails agree can also give.
        if (tag_structure3.empty()) {
            const auto est = estimate_tags3(tails, adapter3, &pre_tails);
            std::cout << "3' adapter offset after the aligned part: " << est.summary << '\n';
            if (est.reliable && est.len >= MIN_AUTO_TAGS3_LEN && !est.tail_like && !is_homopolymer
                    && auto_tags3) {
                tags3_kept_on_read = est.len;
                auto_tags3_len = est.len;
                std::cout << "in most reads the 3' adapter starts " << est.len << " nt after the aligned "
                          << "part: these bases are removed as an undeclared 3' tag (declare them with "
                          << "-3 to keep a UMI, or use --no_auto_tag3 to leave them on the reads)\n";
            } else if (est.reliable && est.len > 0) {
                std::cout << "[WARN] in most reads the 3' adapter starts " << est.len << " nt after the "
                          << "aligned part; not removed ("
                          << (!auto_tags3 ? "--no_auto_tag3"
                              : est.len < MIN_AUTO_TAGS3_LEN ? "shorter than " + std::to_string(MIN_AUTO_TAGS3_LEN) + " nt"
                              : is_homopolymer ? "homopolymer adapter" : "the bases look like a tail")
                          << "); if these are tag bases (e.g. a UMI or random bases), declare them with -3\n";
            }
        }

        // The estimate below is only meaningful when adapter3 was actually
        // assembled from this data; a given or default adapter (above) has
        // no relationship to these reads' tails.
        if (!tag_structure3.empty()) {
            const auto est = estimate_tags3(tails, adapter3);
            const auto est_len = est.len;
            const auto reliable = est.reliable;
            std::cout << "3' adapter offset after the aligned part: " << est.summary << '\n';
            estimated_tags3_len = est_len;
            std::cout << "estimated tags3 length: " << estimated_tags3_len << '\n';
            if (reliable && est_len > tags3_total_len) {
                std::cout << "[WARN] the 3' tags look longer than declared (estimate " << est_len
                          << " nt, declared " << tags3_total_len << " nt)\n";
            }

            // estimated_tags3_len = how many tag bases sit OUTSIDE adapter3
            // (still on the read after skewer). The remaining innermost bases
            // were folded into adapter3 by the de Bruijn assembly because they
            // are ~constant across reads (a variable tag like a UMI never
            // assembles in).
            constexpr size_t MIN_REMAINING_ADAPTER_LEN = 10;
            // A match that runs one base into the tag also lowers the estimate by one, so
            // without a clear peak one base less than declared is not read as a base
            // absorbed by adapter3.
            // The 45% peak rule is not enough here: with a fixed linker an abundant RNA can put most
            // reads one base short (a match into the linker), which is that same peak.
            if (is_homopolymer || (!est.majority && estimated_tags3_len + 1 >= tags3_total_len)) {
                // Signal too weak/flat to locate the insert/tag boundary
                // (e.g. reads whose own 3' tails spread the offsets). The user
                // declared the structure, so take it as given: all declared
                // tag bases sit on the read between the insert and adapter3.
                // Dropping the tags instead would leave them on every insert,
                // where they read as a tail.
                if (!est.majority) {
                    std::cout << "[WARN] 3' tag position could not be estimated reliably "
                              << "(estimate " << estimated_tags3_len << " nt); using the declared "
                              << tags3_total_len << " nt\n";
                }
                tags3_kept_on_read = tags3_total_len;
                tags3_absorbed_prefix.clear();
            } else if (estimated_tags3_len >= tags3_total_len) {
                // Nothing absorbed: the whole tag region is on the read.
                tags3_kept_on_read = tags3_total_len;
                tags3_absorbed_prefix.clear();
            } else {
                const auto swallowed_len = tags3_total_len - estimated_tags3_len;

                // Strip the swallowed bases off adapter3 - so skewer removes only
                // the genuine adapter and leaves the whole tag region on the read
                // for per-read extraction - ONLY when there is a variable portion
                // that must come from the read AND enough real adapter remains for
                // skewer to anchor on. Otherwise keep adapter3 fused: skewer then
                // anchors on the longer sequence (a more precise insert cut) and
                // the absorbed bases, being ~constant by definition, are rebuilt
                // from adapter3's prefix.
                if (estimated_tags3_len > 0 && adapter3.size() >= swallowed_len + MIN_REMAINING_ADAPTER_LEN) {
                    std::cout << "3' tags partially absorbed into the assembled adapter; "
                              << "stripping " << swallowed_len << " leading base(s) from it\n";
                    adapter3 = adapter3.substr(swallowed_len);
                    tags3_kept_on_read = tags3_total_len;
                    tags3_absorbed_prefix.clear();
                } else {
                    tags3_kept_on_read = estimated_tags3_len;
                    tags3_absorbed_prefix = adapter3.substr(0, std::min(swallowed_len, adapter3.size()));
                    std::cout << "3' tags absorbed into the assembled adapter; "
                              << "reconstructing " << tags3_absorbed_prefix.size()
                              << " constant base(s) ('" << tags3_absorbed_prefix
                              << "') from it\n";
                }
            }
        }
    }

    // One line in every case, so the 3' tag cut can be read from the log.
    if (!tag_structure3.empty())
        std::cout << "3' tag length: " << tags3_total_len << " (declared, " << tags3_kept_on_read << " nt cut from the reads)\n";
    else if (auto_tags3_len > 0)
        std::cout << "3' tag length: " << auto_tags3_len << " (auto)\n";
    else
        std::cout << "3' tag length: 0\n";

    std::get<0>(adapter3_info) = adapter3;

    return {head_len, adapter3_info};
}

// Frees the index of the last detection. Returning gigabytes to the OS takes
// about a second for a genome index; on this thread it overlaps the trimming
// instead of delaying it. Joined at exit.
inline std::jthread index_release;

template <class IndexType>
std::pair<size_t, std::pair<std::string, bool>>
seat_adapter_auto_detect_with(std::string &reads_path, std::ifstream &fm_ifs, const std::string &fm_path) {
    auto bidir_index = std::make_unique<IndexType>(INDEX_LOOKUP_LEN);
    // With the path, the index's large arrays are read by several threads.
    // The lookup table is skipped (2 GB in an index built with length 14):
    // only get_range(seed) uses it, and detection searches through a
    // BidirectionalSearcher. Without it the file's lookup length need not
    // match INDEX_LOOKUP_LEN.
    bidir_index->load(fm_ifs, fm_path, /*with_lookup=*/false);
    auto result = seat_adapter_auto_detect_impl(reads_path, *bidir_index);
    index_release = std::jthread([index = std::move(bidir_index)]() mutable { index.reset(); });
    return result;
}

// .table files start with a 1-byte flag (written by `build` in EARRINGS.cpp)
// saying whether the index is Dense (SA_INTV bucket <= 100Kbp) or Sampled,
// then a size_flag byte saying whether it's the 32-bit or 64-bit
// instantiation -- together they determine which compile-time
// BidirectionalIndex instantiation load() must be called on.
std::pair<size_t, std::pair<std::string, bool>> seat_adapter_auto_detect(std::string &reads_path) {
    try {
        const auto fm_path = index_prefix + ".table";
        std::ifstream fm_ifs{fm_path};

        char dense_flag = 0;
        char size_flag = 0;
        fm_ifs.read(&dense_flag, 1);
        fm_ifs.read(&size_flag, 1);
        if (size_flag) {
            if (dense_flag) return seat_adapter_auto_detect_with<DenseIndex64>(reads_path, fm_ifs, fm_path);
            return seat_adapter_auto_detect_with<SampledIndex64>(reads_path, fm_ifs, fm_path);
        }
        if (dense_flag) return seat_adapter_auto_detect_with<DenseIndex32>(reads_path, fm_ifs, fm_path);
        return seat_adapter_auto_detect_with<SampledIndex32>(reads_path, fm_ifs, fm_path);
    } catch (const std::exception& e) {
        // e.g. an index built by an older version, or an unreadable input
        std::cerr << "Error: " << e.what() << "\n";
        std::exit(EXIT_FAILURE);
    }
}

// Appends what `oss << rec << '\n'` would write, without a stream: the record in FASTA or
// FASTQ format and a newline. One of these per read is hot when the reads go through a pipe.
template <class Record>
void append_record(std::string& out, const Record& rec) {
    out += Record::START_SYMBOL;
    out += rec.name;
    out += '\n';
    out += rec.seq;
    if constexpr (std::is_same_v<Record, biovoltron::FastqRecord<>>) {
        out += '\n';
        out += Record::DELIM;
        out += '\n';
        out += rec.qual;
    }
    out += '\n';
}

// With --variable_5end the declared 5' tags are the tags5_total_len bases before a read's own
// 5' length. When that length is shorter than the tags, the missing bases are taken to be the
// first ones and are filled with N, so every tag keeps its declared length.
inline std::ptrdiff_t tags_start(size_t len) {
    return static_cast<std::ptrdiff_t>(len) - static_cast<std::ptrdiff_t>(tags5_total_len);
}
inline std::string tag_part(std::string_view seq, std::ptrdiff_t pos, size_t tag_len, size_t end) {
    const auto stop = static_cast<std::ptrdiff_t>(std::min(end, seq.size()));
    std::string tag(tag_len, 'N');
    for (size_t j = 0; j < tag_len; ++j)
        if (const auto p = pos + static_cast<std::ptrdiff_t>(j); p >= 0 && p < stop) tag[j] = seq[p];
    return tag;
}

// Learns the per-read 5' lengths from all reads of the input (--variable_5end).
inline Variable5End learn_variable_5end_from(const std::string& reads_path, size_t head_len);

// Reads `head`, then whatever is left in `src`.
class ChainedStreambuf : public std::streambuf {
  public:
    ChainedStreambuf(std::string head, std::streambuf* src) : head_(std::move(head)), src_(src), buf_(1 << 16) {
        setg(head_.data(), head_.data(), head_.data() + head_.size());
    }

  protected:
    int_type underflow() override {
        if (gptr() < egptr()) return traits_type::to_int_type(*gptr());
        if (traits_type::eq_int_type(src_->sgetc(), traits_type::eof())) return traits_type::eof();
        const auto avail = std::max<std::streamsize>(1, src_->in_avail());
        const auto n = src_->sgetn(buf_.data(), std::min<std::streamsize>(avail, buf_.size()));
        if (n <= 0) return traits_type::eof();
        setg(buf_.data(), buf_.data(), buf_.data() + n);
        return traits_type::to_int_type(*gptr());
    }

  private:
    std::string head_;
    std::streambuf* src_;
    std::vector<char> buf_;
};

// Fast path of trim_heads_to_stream for records in the usual layout: 4-line FASTQ
// ("@id\nseq\n+...\nqual\n", qual as long as seq) or 2-line FASTA. Reads large chunks, splits
// them into records, cuts the 5' ends on several threads and writes them in order, while the next
// chunk is prepared. Stops at the
// first record of another layout (or the unterminated last one) and returns the unread bytes
// from there on, for the general parser to continue with what is left in `src`.
inline std::string trim_heads_fast(std::streambuf* src, size_t head_len, size_t start_pos, bool keep_tags,
                                   std::vector<std::vector<std::string>>& tags5, std::vector<std::string>& names5,
                                   FILE* wfp, const Variable5End* var, size_t chunk_bytes = size_t{4} << 20) {
    const bool fastq = is_fastq;
    const char start_symbol = fastq ? '@' : '>';
    const size_t lines_per_record = fastq ? 4 : 2;
    const auto num_tags5 = tag_structure5.size();
    const auto umi_idx = umi_index(tag_structure5);
    const bool add_umi = record_tags && num_tags5 > 0 && umi_idx != num_tags5;
    // Beyond this length every tag's start is inside the read (an empty or shortened tag at the
    // very end included), as std::string::substr requires; the general parser reports the rest.
    size_t min_len = 0;
    if (keep_tags && num_tags5 > 0 && !var) {
        min_len = start_pos;
        for (size_t i = 0; i + 1 < num_tags5; ++i) min_len += tag_structure5[i].second;
    }
    size_t umi_off = start_pos;
    for (size_t i = 0; i < umi_idx && i < num_tags5; ++i) umi_off += tag_structure5[i].second;

    struct Rec { const char *name, *seq, *qual; uint32_t name_len, seq_len; };
    // skewer runs its own threads next to this; a few are enough to keep up with it.
    const size_t num_threads = std::clamp<size_t>(thread_num, 1, 4);
    std::string buf;
    std::vector<Rec> recs;
    std::vector<std::string> outs(num_threads);
    size_t carry = 0;
    bool eof = false;

    // One chunk is sent while the next is prepared; get() waits for it and reports its failure.
    std::vector<std::string> sending(num_threads);
    std::future<void> sent;
    auto send = [&] {
        for (const auto& o : sending) {
            // Fails (EPIPE) once skewer has stopped reading, e.g. when it
            // could not open its output.
            if (!o.empty() && fwrite(o.data(), 1, o.size(), wfp) != o.size())
                throw std::runtime_error("Cannot pass reads to skewer");
        }
    };

    for (;;) {
        // Fill the chunk, keeping what was read if the source fails (a corrupt gzip file).
        buf.resize(carry + chunk_bytes);
        size_t total = carry;
        try {
            while (total < buf.size()) {
                if (src->sgetc() == std::char_traits<char>::eof()) { eof = true; break; }
                const auto avail = std::max<std::streamsize>(1, src->in_avail());
                const auto n = src->sgetn(buf.data() + total, std::min<std::streamsize>(avail, buf.size() - total));
                if (n <= 0) { eof = true; break; }
                total += static_cast<size_t>(n);
            }
        } catch (...) {
            eof = true;   // the general parser meets the same error
        }
        buf.resize(total);

        // Split the complete records; what follows one must start the next (or be the end).
        recs.clear();
        size_t used = 0;
        bool regular = true;
        while (used < total) {
            const char* base = buf.data();
            size_t line_start[4], line_len[4];
            auto p = used;
            bool complete = true;
            for (size_t l = 0; l < lines_per_record; ++l) {
                const auto* nl = p < total ? static_cast<const char*>(memchr(base + p, '\n', total - p)) : nullptr;
                if (!nl) { complete = false; break; }
                line_start[l] = p;
                line_len[l] = static_cast<size_t>(nl - (base + p));
                p = static_cast<size_t>(nl - base) + 1;
            }
            if (!complete || (p == total && !eof)) break;
            if (base[used] != start_symbol || (p < total && base[p] != start_symbol) || line_len[1] < min_len ||
                (fastq && (base[line_start[2]] != '+' || line_len[3] != line_len[1]))) {
                regular = false;
                break;
            }
            recs.push_back({base + line_start[0] + 1, base + line_start[1], fastq ? base + line_start[3] : nullptr,
                            static_cast<uint32_t>(line_len[0] - 1), static_cast<uint32_t>(line_len[1])});
            used = p;
        }

        const auto n = recs.size();
        const auto first = names5.size();
        if (keep_tags) {
            names5.resize(first + n);
            tags5.resize(first + n);
        }
        for (auto& o : outs) o.clear();
        #pragma omp parallel num_threads(num_threads)
        {
            const auto tid = static_cast<size_t>(omp_get_thread_num());
            const auto nt = static_cast<size_t>(omp_get_num_threads());
            auto& o = outs[tid];
            for (auto idx = n * tid / nt; idx < n * (tid + 1) / nt; ++idx) {
                const auto& r = recs[idx];
                const std::string_view name(r.name, r.name_len), seq(r.seq, r.seq_len);
                const auto id_end = std::min(name.find(' '), name.size());
                // with --variable_5end the tags are the bases just before this read's own length
                const auto len = var ? var->head_len(seq) : head_len;
                const auto tags_at = var ? tags_start(len) : static_cast<std::ptrdiff_t>(start_pos);
                if (keep_tags) {
                    names5[first + idx].assign(name.substr(0, id_end));
                    auto& rec_tags = tags5[first + idx];
                    rec_tags.resize(num_tags5);
                    for (std::ptrdiff_t i = 0, pos = tags_at; i < static_cast<std::ptrdiff_t>(num_tags5); ++i) {
                        rec_tags[i] = var ? tag_part(seq, pos, tag_structure5[i].second, len)
                                          : std::string(seq.substr(pos, tag_structure5[i].second));
                        pos += tag_structure5[i].second;
                    }
                }
                o += start_symbol;
                o.append(name.substr(0, id_end));
                if (add_umi) {
                    o += ':';
                    if (var) o.append(tag_part(seq, tags_at + static_cast<std::ptrdiff_t>(umi_off - start_pos), tag_structure5[umi_idx].second, len));
                    else o.append(seq.substr(umi_off, tag_structure5[umi_idx].second));
                }
                o.append(name.substr(id_end));
                o += '\n';
                const auto cut = std::min<size_t>(len, seq.size());
                o.append(seq.substr(cut));
                if (fastq) {
                    o += "\n+\n";
                    o.append(r.qual + cut, seq.size() - cut);
                }
                o += '\n';
            }
        }
        if (sent.valid()) sent.get();
        std::swap(outs, sending);
        sent = std::async(std::launch::async, send);

        buf.erase(0, used);
        if (!regular || eof) {
            sent.get();
            return buf;
        }
        carry = buf.size();
    }
}

void trim_heads_to_stream(std::string& reads_path, size_t head_len, std::vector<std::vector<std::string>>& tags5, std::vector<std::string>& names5, FILE* wfp,
                          const Variable5End* var = nullptr) {
    std::unique_ptr<std::istream> ifs;
    if (is_gz_input) {
        auto gz_ifs = std::make_unique<boost::iostreams::filtering_istream>();
        auto src = std::make_shared<boost::iostreams::file_source>(reads_path, std::ios_base::binary);
        if (!src->is_open()) throw std::runtime_error("Can't open input gz file");
        gz_ifs->push(boost::iostreams::gzip_decompressor());
        gz_ifs->push(*src);
        ifs = std::move(gz_ifs);
    } else {
        auto* fs = new std::ifstream(reads_path);
        if (!fs->is_open() || !fs->good()) throw std::runtime_error("Can't open input file");
        ifs.reset(fs);
    }

    const auto num_tags5 = tag_structure5.size();
    // names5 and tags5 only feed the tags table (see export_tags_tsv in main), which is
    // written only with --record_tags and a declared tag structure; otherwise keeping a name
    // and a vector for every read is wasted time and memory (the 5' tags are still cut off).
    const bool keep_tags = record_tags && (!tag_structure5.empty() || !tag_structure3.empty());
    const auto start_pos = head_len > tags5_total_len ? head_len - tags5_total_len : size_t{};
    const auto umi_idx = umi_index(tag_structure5);
    if (record_tags && num_tags5 > 0 && umi_idx != num_tags5) umi5_in_read_id = true;

    // Whatever the fast path did not take, with any layout the Biovoltron parser accepts.
    ChainedStreambuf rest_buf(trim_heads_fast(ifs->rdbuf(), head_len, start_pos, keep_tags, tags5, names5, wfp, var), ifs->rdbuf());
    std::istream rest(&rest_buf);

    auto extract_tags5 = [&]<typename Record>() {
        Record rec;
        std::string out;
        while (rest >> rec) {
            std::vector<std::string> rec_tags;
            const auto len = var ? var->head_len(rec.seq) : head_len;
            if ((keep_tags || (record_tags && umi_idx != num_tags5)) && num_tags5 > 0) {
                rec_tags.resize(num_tags5);
                auto pos = var ? tags_start(len) : static_cast<std::ptrdiff_t>(start_pos);
                for (auto i = size_t{}; i < num_tags5; ++i) {
                    rec_tags[i] = var ? tag_part(rec.seq, pos, tag_structure5[i].second, len)
                                      : rec.seq.substr(pos, tag_structure5[i].second);
                    pos += tag_structure5[i].second;
                }
            }
            // The original read ID keys the tag table; export_tags_tsv adds
            // the UMI back to match the names trim_tags3 reads from skewer.
            if (keep_tags) names5.push_back(read_qname(rec.name));
            if (record_tags && num_tags5 > 0 && umi_idx != num_tags5) add_umi_to_read_id(rec.name, rec_tags[umi_idx], true);
            if (keep_tags) tags5.push_back(std::move(rec_tags));

            rec.seq.erase(0, len);
            if constexpr (std::is_same_v<Record, biovoltron::FastqRecord<>>) {
                rec.qual.erase(0, len);
            }

            out.clear();
            append_record(out, rec);
            // Fails (EPIPE) once skewer has stopped reading, e.g. when it
            // could not open its output.
            if (fwrite(out.data(), 1, out.size(), wfp) != out.size())
                throw std::runtime_error("Cannot pass reads to skewer");
        }
    };
    if (is_fastq) {
        extract_tags5.template operator()<biovoltron::FastqRecord<>>();
    } else {
        extract_tags5.template operator()<biovoltron::FastaRecord<>>();
    }
}

}
