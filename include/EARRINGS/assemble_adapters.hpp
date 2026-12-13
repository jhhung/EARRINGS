#pragma once
#include <EARRINGS/graph.hpp>
#include <EARRINGS/common.hpp>
#include <string>
#include <vector>
#include <experimental/vector>
#include <algorithm>
#include <array>
#include <string_view>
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
inline std::pair<std::array<size_t, 5>, size_t> preceding_bases(
    const std::vector<std::string>& tails, std::string_view kmer
) {
    std::array<size_t, 5> pre{};
    size_t total = 0;
    for (const auto& t : tails) {
        const auto pos = t.find(kmer);
        if (pos == std::string::npos) continue;
        ++total;
        if (pos == 0) continue;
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
inline std::string refine_adapter_start(
    const std::string& adapter,
    const std::vector<std::string>& tails,
    const size_t k
) {
    static constexpr std::array<char, 4> acgt = {'A', 'C', 'G', 'T'};
    if (adapter.size() < k + 1 || tails.empty()) return adapter;

    size_t first = 0;
    std::vector<double> share;
    for (size_t i = 0; i < k && i + 1 + k <= adapter.size(); ++i) {
        const auto [pre, total] = preceding_bases(tails, std::string_view(adapter).substr(i + 1, k));
        size_t on_base = 0;
        for (size_t b = 0; b < 4; ++b) if (acgt[b] == adapter[i]) on_base = pre[b];
        // Among the tails with a base before the k-mer: where the alignment ran into the adapter
        // (its first bases happen to follow the insert in the reference) the tail starts with the k-mer.
        const auto with_base = pre[0] + pre[1] + pre[2] + pre[3] + pre[4];
        share.push_back(with_base ? double(on_base) / with_base : 0.0);
        if (total == 0 || on_base < ADAPTER_START_SHARE * total) first = i + 1;
    }
    // The first base kept must be on ADAPTER_FIRST_BASE_SHARE of the tails with a base there: a
    // biased random base next to the adapter (NEXTflex 4N: C on 50-75% of the reads) passes the
    // share above, while an adapter base is on nearly all of them.
    if (first > 0) {
        while (first < share.size() && share[first] < ADAPTER_FIRST_BASE_SHARE) ++first;
        return adapter.substr(first);
    }

    std::string seq = adapter;
    const auto min_support = ADAPTER_START_MIN_SUPPORT * tails.size();
    for (size_t step = 0; step < 32; ++step) {
        const auto [pre, total] = preceding_bases(tails, std::string_view(seq).substr(0, k));
        const auto best = static_cast<size_t>(std::max_element(pre.begin(), pre.begin() + 4) - pre.begin());
        const auto with_base = pre[0] + pre[1] + pre[2] + pre[3] + pre[4];
        if (pre[best] == 0 || pre[best] < min_support || pre[best] < ADAPTER_START_SHARE * total
                || pre[best] < ADAPTER_FIRST_BASE_SHARE * with_base) break;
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
    const size_t k
) {
    struct Placed { std::string seq; size_t support; size_t median_pos; };
    std::vector<Placed> placed;
    size_t max_support = 0;
    for (size_t c = 0; c < candidates.size(); ++c) {
        auto seq = refine_adapter_start(candidates[c], tails, k);
        if (seq.size() < k) continue;
        const std::string_view kmer = std::string_view(seq).substr(0, k);
        std::vector<size_t> pos;
        for (const auto& t : tails) {
            if (const auto p = t.find(kmer); p != std::string::npos) pos.push_back(p);
        }
        if (pos.empty()) continue;
        std::nth_element(pos.begin(), pos.begin() + pos.size() / 2, pos.end());
        placed.push_back({std::move(seq), pos.size(), pos[pos.size() / 2]});
        max_support = std::max(max_support, pos.size());
    }
    if (placed.empty()) return refine_adapter_start(candidates[0], tails, k);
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
    const size_t max_try = 3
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
        return assemble_adapters<IS_SENSITIVE>(original_tails, kmer_size + kmer_step, max_try);
    }
    
    adapters[0] = nearest_adapter(adapters, original_tails, kmer_size);

    // increase k-mer when low complexity adapters are assembled
    if (detect_low_complexity(adapters[0], kmer_size)) {
        if (kmer_size >= MAX_KMER) {
            return std::make_pair(adapters[0], true);
        } else {
            auto tmp_adapter = std::get<0>(assemble_adapters<IS_SENSITIVE>(original_tails, kmer_size + kmer_step, max_try));
            if (tmp_adapter.empty()) {
                return std::make_pair(adapters[0], true);
            }
            return std::make_pair(tmp_adapter, true);
        }
    } 
    
    return std::make_pair(adapters[0], false); 
}

}