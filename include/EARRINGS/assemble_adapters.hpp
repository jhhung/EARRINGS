#pragma once
#include <EARRINGS/graph.hpp>
#include <EARRINGS/common.hpp>
#include <string>
#include <vector>
#include <experimental/vector>
#include <algorithm>
#include <array>
#include <string_view>
#include <iostream>
#include <string>
#include <unordered_map>
#include <map>
#include <optional>
#include <functional>
#include <range/v3/all.hpp>

namespace EARRINGS {

static constexpr std::array<char, 4> bases = {'A', 'T', 'C', 'G'};
static constexpr size_t MAX_KMER = 35;
bool detect_low_complexity(
    const std::string& adapter,
    const size_t kmer_size, 
    const float threshold = 0.7
) {
    size_t same_char(0);

    for (const auto& base : bases) {
        same_char = 0;
        for (const char c : adapter.substr(0, kmer_size)) {
            if (base == c) ++same_char;
        }

        if ((float) same_char / kmer_size >= threshold) return true; 
    }

    return false;
}

// Where adapter3 starts in the tails (the soft-clipped part after the aligned
// insert), i.e. how many bases sit between the insert and the assembled adapter.
struct Tags3Estimate {
    size_t len = 0;          // the most common offset
    bool reliable = false;   // it holds at least half of the tails that contain the adapter
    bool majority = false;   // it holds half of them itself, not only by the 45% peak rule below
    // The bases before the adapter at that offset share one base at every
    // position, each in at least half of those tails: the look of a tail (AA,
    // UU) rather than of a tag (random bases or a linker of mixed bases).
    bool tail_like = false;
    std::string summary;     // the three most common offsets and their shares, for the log
    std::string summary_note;   // when the offset was moved by the fixed first bases (below)
};

// At most this many tag bases are looked for at the end of the aligned part (see estimate_tags3).
static constexpr size_t TAGS3_MAX_BORROW = 3;
// A tag position is fixed (a linker base) when one base is on this share of the tails.
static constexpr double TAGS3_FIXED_SHARE = 0.9;

// pre_tails (optional): each tail with the last TAGS3_MAX_BORROW aligned bases before it.
// A 3' tag that starts with fixed bases (a linker) runs into the alignment wherever the reference
// after the insert starts with the same bases, and for an abundant RNA that moves most reads by
// the same 1-3 nt; a tail moves them the other way. So when no offset holds half of the tails,
// an offset L also counts the reads at L - m whose last m aligned bases are the fixed first m
// bases of the tails at L, and (with all 3 first bases fixed) the reads at L + t whose tail has
// those bases after t bases. Random tag bases are not fixed, so nothing is moved.
Tags3Estimate estimate_tags3(
    const std::vector<std::string>& tails,
    const std::string& adapter_seq,
    const std::vector<std::pair<std::string, std::string>>* pre_tails = nullptr
) {
    constexpr size_t CHECK_LEN = 10;
    auto est = Tags3Estimate{};
    if (adapter_seq.size() < CHECK_LEN) return est;

    const std::string_view adapter_prefix(adapter_seq.data(), CHECK_LEN);
    std::map<size_t, size_t> tags3_len_counts;   // ordered: a tie goes to the smaller offset
    for (const auto& tail : tails) {
        if (const auto pos = tail.find(adapter_prefix); pos != std::string::npos) {
            ++tags3_len_counts[pos];
        }
    }

    if (tags3_len_counts.empty()) return est;

    size_t matched = 0;
    for (const auto& [pos, cnt] : tags3_len_counts) matched += cnt;

    const auto best = ranges::max_element(tags3_len_counts, {}, &std::pair<const size_t, size_t>::second);
    est.len = best->first;

    // The estimate is meaningful only when one offset clearly dominates: a sharp
    // peak means a fixed insert/tag boundary, a flat spread means we are guessing.
    est.reliable = best->second * 2 >= matched;   // top offset holds >= half the hits
    est.majority = est.reliable;

    if (!est.reliable && pre_tails) {
        // Offsets and their fixed leading bases, from the paired tails.
        std::map<size_t, std::vector<const std::pair<std::string, std::string>*>> at;
        for (const auto& pt : *pre_tails)
            if (const auto pos = pt.second.find(adapter_prefix); pos != std::string::npos) at[pos].push_back(&pt);
        auto best_len = est.len;
        auto best_support = best->second;
        for (const auto& [len, group] : at) {
            if (len == 0) continue;
            std::string fixed;   // the leading bases of the tails at len that are fixed
            for (size_t i = 0; i < std::min(TAGS3_MAX_BORROW, len); ++i) {
                std::array<size_t, 4> c{};
                for (const auto* pt : group) switch (pt->second[i]) {
                    case 'A': ++c[0]; break; case 'C': ++c[1]; break;
                    case 'G': ++c[2]; break; case 'T': ++c[3]; break; default: break;
                }
                const auto top = static_cast<size_t>(ranges::max_element(c) - c.begin());
                if (c[top] < TAGS3_FIXED_SHARE * group.size()) break;
                fixed += "ACGT"[top];
            }
            auto support = tags3_len_counts.contains(len) ? tags3_len_counts.at(len) : size_t{};
            for (size_t m = 1; m <= fixed.size() && m <= len; ++m) {
                const auto it = at.find(len - m);
                if (it == at.end()) continue;
                for (const auto* pt : it->second)
                    if (pt->first.size() >= m && pt->first.compare(pt->first.size() - m, m, fixed, 0, m) == 0) ++support;
            }
            // A read with a t nt tail has the fixed bases t bases into its tail.
            if (fixed.size() >= TAGS3_MAX_BORROW) {
                for (size_t t = 1; t <= TAGS3_MAX_BORROW; ++t) {
                    const auto it = at.find(len + t);
                    if (it == at.end()) continue;
                    for (const auto* pt : it->second)
                        if (pt->second.compare(t, fixed.size(), fixed) == 0) ++support;
                }
            }
            // Fixed bases can be read either way (a linker base taken as a tail, or as run into by
            // the alignment), so the longest offset that explains half of the tails is taken.
            if (support * 2 >= matched) { best_support = support; best_len = len; }
        }
        if (best_support * 2 >= matched) {
            est.len = best_len;
            est.reliable = true;
            est.summary_note = "; " + std::to_string(best_len) + " nt with the reads moved by its fixed first bases: "
                + std::to_string(best_support * 1000 / matched / 10) + "." + std::to_string(best_support * 1000 / matched % 10) + "%";
        }
    }

    // A tag base that happens to follow the insert in the reference makes the match longer and the
    // offset shorter (on a genome, with many loci to choose from, on about a third of the reads), while
    // a tail makes it longer. So a peak that falls short of half but has little on its longer side is
    // taken too: the spread is reads that ran into the tag.
    if (!est.reliable) {
        const auto next = tags3_len_counts.find(est.len + 1);
        const auto longer = next == tags3_len_counts.end() ? size_t{} : next->second;
        est.reliable = best->second * 20 >= matched * 9 && longer * 4 < best->second;
    }

    if (est.len > 0) {
        const auto at_len = tags3_len_counts.contains(est.len) ? tags3_len_counts.at(est.len) : size_t{};
        std::vector<std::array<size_t, 4>> comp(est.len);
        for (const auto& tail : tails) {
            if (tail.find(adapter_prefix) != est.len) continue;
            for (size_t i = 0; i < est.len; ++i) {
                switch (tail[i]) {
                    case 'A': ++comp[i][0]; break; case 'C': ++comp[i][1]; break;
                    case 'G': ++comp[i][2]; break; case 'T': ++comp[i][3]; break;
                    default: break;
                }
            }
        }
        auto top_base = std::optional<size_t>{};
        est.tail_like = at_len > 0;
        for (const auto& c : comp) {
            if (!est.tail_like) break;
            const auto top = static_cast<size_t>(ranges::max_element(c) - c.begin());
            if (c[top] * 2 < at_len || (top_base && *top_base != top)) { est.tail_like = false; break; }
            top_base = top;
        }
    }

    auto by_count = std::vector<std::pair<size_t, size_t>>(tags3_len_counts.begin(), tags3_len_counts.end());
    ranges::stable_sort(by_count, std::greater<>{}, &std::pair<size_t, size_t>::second);
    for (size_t i = 0; i < std::min<size_t>(3, by_count.size()); ++i) {
        if (i) est.summary += ", ";
        est.summary += std::to_string(by_count[i].first) + " nt "
            + std::to_string(by_count[i].second * 1000 / matched / 10) + "."
            + std::to_string(by_count[i].second * 1000 / matched % 10) + "%";
    }
    est.summary += " of " + std::to_string(matched) + " tails with the adapter";
    est.summary += est.summary_note;
    return est;
}

// A base next to the adapter's 5' end belongs to the adapter only if it is on
// at least this share of the tails at that point, i.e. of the tails that
// contain the k-mer right after it. The graph's PRUNE_FACTOR is a share of ALL
// tails, so a base that merely precedes the adapter on many reads (an insert
// end, a tail, a random tag base) is joined to it, and an adapter start that
// most tails carry is dropped when its count is below PRUNE_FACTOR.
static constexpr double ADAPTER_START_SHARE = 0.5;
// The base the adapter starts with (kept or added) needs this share of the tails that have a base
// before the k-mer after it.
static constexpr double ADAPTER_FIRST_BASE_SHARE = 0.9;
// The 5' extension also needs this share of all tails behind the base.
static constexpr double ADAPTER_START_MIN_SUPPORT = 0.01;

// Among the tails containing `kmer`, count those in which its first occurrence
// is preceded by each base (index 0-3: A C G T, 4: other) and those starting
// with it. Returns {per-base counts, total containing}.
// tail_pre (optional, one per tail, in the order of tails): the aligned bases before each tail.
// A tail that starts with the k-mer is then counted in ran_into by its last aligned base: where
// the reference after the insert has the adapter's first base, the alignment runs into it.
inline std::pair<std::array<size_t, 5>, size_t> preceding_bases(
    const std::vector<std::string>& tails, std::string_view kmer,
    const std::vector<std::string>* tail_pre = nullptr, std::array<size_t, 4>* ran_into = nullptr
) {
    std::array<size_t, 5> pre{};
    size_t total = 0;
    for (size_t ti = 0; ti < tails.size(); ++ti) {
        const auto& t = tails[ti];
        const auto pos = t.find(kmer);
        if (pos == std::string::npos) continue;
        ++total;
        if (pos == 0) {
            if (tail_pre && ran_into && ti < tail_pre->size() && !(*tail_pre)[ti].empty()) {
                switch ((*tail_pre)[ti].back()) {
                    case 'A': ++(*ran_into)[0]; break; case 'C': ++(*ran_into)[1]; break;
                    case 'G': ++(*ran_into)[2]; break; case 'T': ++(*ran_into)[3]; break;
                    default: break;
                }
            }
            continue;
        }
        switch (t[pos - 1]) {
            case 'A': ++pre[0]; break;
            case 'C': ++pre[1]; break;
            case 'G': ++pre[2]; break;
            case 'T': ++pre[3]; break;
            default: ++pre[4];
        }
    }
    return {pre, total};
}

// Place the 5' end of an assembled adapter by ADAPTER_START_SHARE:
//  - within the first k bases, drop everything up to the last base that is on
//    less than that share of the tails containing the k-mer after it;
//  - if nothing was dropped, extend 5' while one base precedes the first k-mer
//    on at least that share of the tails containing it (and on at least
//    ADAPTER_START_MIN_SUPPORT of all tails).
// tail_pre (optional): see preceding_bases. A base is then also on the tails whose alignment ran
// into it (the tail starts with the k-mer after it and the last aligned base is that base): the
// RealSeq adapter starts with T, which follows miR-16, miR-21 and let-7a in their hairpins, so on
// plasma reads aligned to the hairpins most tails start with the k-mer after the T.
inline std::string refine_adapter_start(
    const std::string& adapter,
    const std::vector<std::string>& tails,
    const size_t k,
    const std::vector<std::string>* tail_pre = nullptr,
    size_t* ran_kept = nullptr   // out: how many leading bases were kept or added only by those reads
) {
    static constexpr std::array<char, 4> acgt = {'A', 'C', 'G', 'T'};
    if (ran_kept) *ran_kept = 0;
    if (adapter.size() < k + 1 || tails.empty()) return adapter;

    size_t first = 0, first_without_ran = 0;
    std::vector<double> share;
    for (size_t i = 0; i < k && i + 1 + k <= adapter.size(); ++i) {
        std::array<size_t, 4> ran{};
        const auto [pre, total] = preceding_bases(tails, std::string_view(adapter).substr(i + 1, k), tail_pre, &ran);
        size_t on_base = 0, ran_on_base = 0;
        for (size_t b = 0; b < 4; ++b) if (acgt[b] == adapter[i]) { on_base = pre[b]; ran_on_base = ran[b]; }
        if (total == 0 || on_base < ADAPTER_START_SHARE * total) first_without_ran = i + 1;
        // Among the tails with a base before the k-mer: where the alignment ran into the adapter
        // (its first bases happen to follow the insert in the reference) the tail starts with the k-mer.
        const auto with_base = pre[0] + pre[1] + pre[2] + pre[3] + pre[4];
        share.push_back(with_base ? double(on_base) / with_base : 0.0);
        if (total == 0 || on_base + ran_on_base < ADAPTER_START_SHARE * total) first = i + 1;
    }
    // A base kept only by the reads that ran into it must still pass the share below.
    while (first < first_without_ran && share[first] < ADAPTER_FIRST_BASE_SHARE) ++first;
    if (first < first_without_ran && ran_kept) *ran_kept = first_without_ran - first;
    if (first < first_without_ran)
        std::cout << "adapter start: " << adapter.substr(first, first_without_ran - first)
                  << " kept with the reads whose alignment ran into it\n";
    if (first == 0 && first_without_ran > 0) return adapter;
    // The first base kept must be on ADAPTER_FIRST_BASE_SHARE of the tails with a base there: a
    // biased random base next to the adapter (NEXTflex 4N: C on 50-75% of the reads) passes the
    // share above, while an adapter base is on nearly all of them.
    if (first > 0) {
        while (first < share.size() && share[first] < ADAPTER_FIRST_BASE_SHARE) ++first;
        return adapter.substr(first);
    }

    std::string seq = adapter;
    const auto min_support = ADAPTER_START_MIN_SUPPORT * tails.size();
    bool ran_added = false;
    for (size_t step = 0; step < 32; ++step) {
        std::array<size_t, 4> ran{};
        const auto [pre, total] = preceding_bases(tails, std::string_view(seq).substr(0, k), tail_pre, &ran);
        const auto best = static_cast<size_t>(std::max_element(pre.begin(), pre.begin() + 4) - pre.begin());
        const auto with_base = pre[0] + pre[1] + pre[2] + pre[3] + pre[4];
        if (pre[best] == 0 || pre[best] < min_support || pre[best] + ran[best] < ADAPTER_START_SHARE * total
                || pre[best] < ADAPTER_FIRST_BASE_SHARE * with_base) break;
        if (pre[best] < ADAPTER_START_SHARE * total) {
            std::cout << "adapter start: " << acgt[best] << " added with the reads whose alignment ran into it\n";
            ran_added = true;
        }
        if (ran_added && ran_kept) ++*ran_kept;
        seq.insert(seq.begin(), acgt[best]);
    }
    return seq;
}

// The 3' end by the same share: cut the adapter before the first base that is on less than it
// of the tails at that point (what follows the adapter, e.g. a UMI or random bases).
inline std::string refine_adapter_end(
    const std::string& adapter,
    const std::vector<std::string>& tails,
    const size_t k
) {
    for (size_t i = k; i < adapter.size(); ++i) {
        const auto kmer = std::string_view(adapter).substr(i - k, k);
        size_t total = 0, on_base = 0;
        for (const auto& t : tails) {
            const auto pos = t.find(kmer);
            if (pos == std::string::npos || pos + k >= t.size()) continue;
            ++total;
            if (t[pos + k] == adapter[i]) ++on_base;
        }
        if (on_base < ADAPTER_START_SHARE * total) return adapter.substr(0, i);
    }
    return adapter;
}

// A low complexity adapter that holds a run of one base (e.g. poly(A)): the run is the adapter.
// What was assembled around it is the end of an RNA, or whatever follows the run; its length
// varies between reads, so at most 12 bases are matched. Other adapters are returned unchanged.
inline std::string homopolymer_adapter(const std::string& adapter, const size_t min_run) {
    static constexpr size_t MAX_RUN = 12;
    size_t best = 0, best_len = 0;
    for (size_t i = 0, len = 0; i < adapter.size(); ++i) {
        len = i > 0 && adapter[i] == adapter[i - 1] ? len + 1 : 1;
        if (len > best_len) { best_len = len; best = i; }
    }
    return best_len >= min_run ? std::string(std::min(best_len, MAX_RUN), adapter[best]) : adapter;
}

// The 3' adapter is the first fixed sequence after the insert, so a run of one base (poly(A)) that
// most tails carry between the insert and the assembled adapter is the adapter: SMARTer adds
// poly(A) to the RNA and primes from it, and its Illumina adapter follows the run. With few miRNA
// reads the graph can rank the adapter after the run first. Returns the base of the run, or 0.
// The run must start within the first LEAD_MAX_START bases of the tail (a tail or a base the
// alignment did not take can come first) and be at least LEAD_MIN_RUN long, in at least half of
// the tails that hold the adapter's first k-mer.
inline char homopolymer_before_adapter(
    const std::vector<std::string>& tails,
    const std::string& adapter,
    const size_t k
) {
    static constexpr size_t LEAD_MIN_RUN = 10, LEAD_MAX_START = 3;
    if (adapter.size() < k) return 0;
    const std::string_view kmer(adapter.data(), k);
    std::array<size_t, 4> runs{};
    size_t total = 0;
    for (const auto& t : tails) {
        const auto pos = t.find(kmer);
        if (pos == std::string::npos) continue;
        ++total;
        for (size_t s = 0; s <= LEAD_MAX_START && s + LEAD_MIN_RUN <= pos; ++s) {
            const auto c = t[s];
            if (t.find_first_not_of(c, s) < s + LEAD_MIN_RUN) continue;
            const auto b = std::string_view("ACGT").find(c);
            if (b != std::string_view::npos) ++runs[b];
            break;
        }
    }
    const auto top = static_cast<size_t>(ranges::max_element(runs) - runs.begin());
    return total > 0 && runs[top] * 2 >= total ? "ACGT"[top] : 0;
}

// The 3' adapter is the first fixed sequence after the insert. The graph ranks its paths by the
// count of their source k-mer, which can put a second fixed sequence first when random bases
// (e.g. a UMI) sit between the two: its source is clean, while the first adapter's source can be
// the end of a highly expressed RNA joined to the adapter start, counted on that RNA's reads only.
// So each candidate is placed with refine_adapter_start, and among those whose first k-mer is on
// at least ADAPTER_START_SHARE of the tails the best one is on, the one that starts nearest the
// insert (smallest median offset in the tails) is taken; ties and variants of one adapter keep
// the graph's order.
inline std::string nearest_adapter(
    const std::vector<std::string>& candidates,
    const std::vector<std::string>& tails,
    const size_t k,
    const std::vector<std::string>* tail_pre = nullptr
) {
    struct Placed { std::string seq; size_t support; size_t median_pos; };
    std::vector<Placed> placed;
    size_t max_support = 0;
    for (size_t c = 0; c < candidates.size(); ++c) {
        size_t ran_kept = 0;
        auto seq = refine_adapter_start(candidates[c], tails, k, tail_pre, &ran_kept);
        if (seq.size() < ran_kept + k) continue;
        // Tails whose alignment ran into the first bases do not hold them: placed after them.
        const std::string_view kmer = std::string_view(seq).substr(ran_kept, k);
        std::vector<size_t> pos;
        for (const auto& t : tails) {
            if (const auto p = t.find(kmer); p != std::string::npos) pos.push_back(p);
        }
        if (pos.empty()) continue;
        std::nth_element(pos.begin(), pos.begin() + pos.size() / 2, pos.end());
        placed.push_back({std::move(seq), pos.size(), pos[pos.size() / 2]});
        max_support = std::max(max_support, pos.size());
    }
    if (placed.empty()) return refine_adapter_start(candidates[0], tails, k, tail_pre);
    const Placed* best = nullptr;
    for (const auto& p : placed) {
        if (p.support < ADAPTER_START_SHARE * max_support) continue;
        if (!best) { best = &p; continue; }
        // Variants of one adapter (they share a k-mer, e.g. one more base at the 5' end) keep the
        // graph's order; only a different fixed sequence nearer the insert replaces it.
        const bool same_adapter = best->seq.find(p.seq.substr(0, k)) != std::string::npos
                               || p.seq.find(best->seq.substr(0, k)) != std::string::npos;
        if (!same_adapter && p.median_pos < best->median_pos) best = &p;
    }
    return best->seq;
}

// max_try is set to 5 in sensitive mode
template<bool IS_SENSITIVE>
std::pair<std::string, bool> assemble_adapters(
    std::vector<std::string>& tails, 
    const size_t kmer_size = init_kmer_size,
    const size_t max_try = 3,
    const std::vector<std::string>* tail_pre = nullptr   // see preceding_bases; in the order of tails
) {
	std::vector<std::string> adapters;
    auto original_tails = tails;
    size_t tail_size = tails.size();
    kyutora::GraphWrapper g(kmer_size);
    
    for (size_t i(0); i < max_try; ++i) {
        // removing tails smaller than kmer size
        std::experimental::erase_if(tails, [&g](const auto& s){return s.size() < g.get_kmer_size();});
        
        // min_percentage of the adapter: prune_factor / max_try 
        float percentage = (prune_factor / (i + 1));

        // lowering PRUNE_FACTOR if adapters not found
        kyutora::PRUNE_FACTOR = size_t(std::ceil(tail_size * percentage));
        
        // prune factor too low, abort
        if constexpr (!IS_SENSITIVE) {
            if (kyutora::PRUNE_FACTOR < 10) {
                return std::make_pair("", false);
            }
        }
        
        g.build(tails);
        // g.print();
        g.find_sources_and_sinks();
        g.find_paths();
        adapters = g.get_adapters();

        if (!adapters.empty()) break; 
    }


    if (adapters.empty()) {
        if (kmer_size >= MAX_KMER) {
            return std::make_pair("", false);
        }
        return assemble_adapters<IS_SENSITIVE>(original_tails, kmer_size + kmer_step, max_try, tail_pre);
    }
    
    adapters[0] = nearest_adapter(adapters, original_tails, kmer_size, tail_pre);

    // increase k-mer when low complexity adapters are assembled
    if (detect_low_complexity(adapters[0], kmer_size)) {
        if (kmer_size >= MAX_KMER) {
            return std::make_pair(adapters[0], true);
        } else {
            auto tmp_adapter = std::get<0>(assemble_adapters<IS_SENSITIVE>(original_tails, kmer_size + kmer_step, max_try, tail_pre));
            if (tmp_adapter.empty()) {
                return std::make_pair(adapters[0], true);
            }
            return std::make_pair(tmp_adapter, true);
        }
    } 
    
    return std::make_pair(adapters[0], false); 
}

}