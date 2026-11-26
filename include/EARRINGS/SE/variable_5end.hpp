#pragma once
// --variable_5end: a 5' length per read, for libraries whose 5' part (adapter remnant, tags,
// template-switching bases) is not the same length in every read.
//
// The model: read = head of length L + insert. Most reads of one RNA start at the same base, so
// the first K bases after the right L are common; a wrong L moves them by a few bases. For each
// candidate L (detected length - 3 .. + 3) a read scores
//   share of reads with head length L  x  frequency of its K bases after L as an insert start
//   x  how well its first L bases fit the heads of length L (base shares per position).
// The three are learnt from all reads:
//   1. cut every read at the detected length; the most frequent insert starts that are not a
//      shift of a more frequent one are anchors;
//   2. head length shares: for each anchor with >= 300 reads, the share of its reads that hold it at
//      each offset; the median over anchors (one RNA's own 5' isomiRs do not move a median);
//   3. head base shares: the bases before the anchors;
//   4. insert start frequencies: start from the counts of step 1 and re-estimate them 10 times
//      from the scores (EM), so reads cut 1 base too far no longer support a false start.
// With fewer than 5 such anchors every read keeps the detected length.
// Measured offline in thesis experiments/variable-5end.
#include <EARRINGS/common.hpp>
#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace EARRINGS {

struct Variable5End {
    size_t lo = 0, hi = 0;        // candidate head lengths
    size_t mode = 0;              // the detected length, for reads without a call
    size_t key_len = 0;           // hi + K: bases of a read that decide its length
    std::unordered_map<uint64_t, uint8_t> head_of;  // 2-bit packed first key_len bases -> head length

    static constexpr size_t K = 16;
    static constexpr size_t max_below = 3, max_above = 3;

    // first key_len bases packed, or false if the read is shorter or has a base other than ACGT
    bool key(std::string_view seq, uint64_t& out) const {
        if (seq.size() < key_len) return false;
        uint64_t x = 0;
        for (size_t i = 0; i < key_len; ++i) {
            uint64_t c;
            switch (seq[i]) {
                case 'A': c = 0; break;
                case 'C': c = 1; break;
                case 'G': c = 2; break;
                case 'T': c = 3; break;
                default: return false;
            }
            x = x << 2 | c;
        }
        out = x;
        return true;
    }

    size_t head_len(std::string_view seq) const {
        uint64_t k;
        if (!key(seq, k)) return mode;
        const auto it = head_of.find(k);
        return it == head_of.end() ? mode : it->second;
    }
};

// The candidate lengths around the detected one; key_len 0 if they do not fit the packed key.
inline Variable5End variable_5end_for(size_t mode) {
    Variable5End v;
    v.mode = mode;
    v.lo = mode > Variable5End::max_below ? mode - Variable5End::max_below : 0;
    v.hi = mode + Variable5End::max_above;
    v.key_len = v.hi + Variable5End::K;
    if (v.key_len > 32) {  // the packed key holds 32 bases
        std::cout << "[WARN] --variable_5end: detected 5' length " << mode
                  << " is too long for per-read lengths; every read keeps it\n";
        v.key_len = 0;
    }
    return v;
}

// Learns the per-read 5' lengths from all reads, given as counts of their first key_len bases.
inline Variable5End learn_variable_5end(Variable5End v, std::unordered_map<uint64_t, uint32_t> count_of, size_t num_reads) {
    constexpr size_t K = Variable5End::K, J = 12, D = std::min<size_t>(K - J, 4);
    if (v.key_len == 0) return v;
    const size_t mode = v.mode;
    const size_t W = v.hi - v.lo + 1, key_len = v.key_len;
    auto base = [&](uint64_t key, size_t pos) { return static_cast<int>(key >> (2 * (key_len - 1 - pos)) & 3); };
    auto sub = [&](uint64_t key, size_t pos, size_t len) {
        return (key >> (2 * (key_len - pos - len))) & ((uint64_t{1} << (2 * len)) - 1);
    };

    std::vector<uint64_t> keys;
    std::vector<double> cnt;
    keys.reserve(count_of.size());
    cnt.reserve(count_of.size());
    double total = 0;
    // in key order, so that the result does not depend on how the counts were gathered
    std::vector<std::pair<uint64_t, uint32_t>> sorted(count_of.begin(), count_of.end());
    count_of = {};
    std::ranges::sort(sorted);
    for (const auto& [k, c] : sorted) { keys.push_back(k); cnt.push_back(c); total += c; }
    sorted = {};
    const size_t m = keys.size();
    if (m == 0) return v;

    // the K bases after each candidate length, as ids
    std::unordered_map<uint64_t, uint32_t> kmer_id;
    std::vector<uint64_t> kmer_seq;
    std::vector<uint32_t> ks(m * W);
    for (size_t i = 0; i < m; ++i)
        for (size_t w = 0; w < W; ++w) {
            const auto s = sub(keys[i], v.lo + w, K);
            const auto [it, is_new] = kmer_id.try_emplace(s, static_cast<uint32_t>(kmer_seq.size()));
            if (is_new) kmer_seq.push_back(s);
            ks[i * W + w] = it->second;
        }
    kmer_id = {};
    const size_t nk = kmer_seq.size(), at_mode = mode - v.lo;

    // 1. anchors: frequent starts after the detected length that are no shift of a more frequent one
    std::vector<double> slice(nk, 0);
    for (size_t i = 0; i < m; ++i) slice[ks[i * W + at_mode]] += cnt[i];
    std::vector<uint32_t> order;
    for (uint32_t k = 0; k < nk; ++k) if (slice[k] > 0) order.push_back(k);
    std::ranges::sort(order, [&](uint32_t a, uint32_t b) { return slice[a] != slice[b] ? slice[a] > slice[b] : kmer_seq[a] < kmer_seq[b]; });
    auto jmer = [&](uint64_t kmer, size_t pos) { return (kmer >> (2 * (K - pos - J))) & ((uint64_t{1} << (2 * J)) - 1); };
    std::unordered_map<uint64_t, uint32_t> anchor_start, anchor_inside;
    std::vector<int> anchor(nk, -1);
    int num_anchors = 0;
    for (const auto k : order) {
        const auto s = kmer_seq[k];
        bool shifted = false;
        for (size_t d = 1; d <= D && !shifted; ++d) shifted = anchor_start.contains(jmer(s, d));
        if (!shifted) shifted = anchor_inside.contains(jmer(s, 0));
        if (shifted && (!anchor_start.contains(jmer(s, 0)) || slice[k] < 20)) continue;
        if (slice[k] < 2) continue;
        anchor[k] = num_anchors++;
        anchor_start.try_emplace(jmer(s, 0), k);
        for (size_t d = 1; d <= D; ++d) anchor_inside.try_emplace(jmer(s, d), k);
    }
    std::vector<std::vector<double>> occ(num_anchors, std::vector<double>(W, 0));
    for (size_t i = 0; i < m; ++i)
        for (size_t w = 0; w < W; ++w)
            if (const auto a = anchor[ks[i * W + w]]; a >= 0) occ[a][w] += cnt[i];

    // 2. head length shares: median over anchors with enough reads
    std::vector<std::vector<double>> shares(W);
    size_t used = 0;
    for (const auto& o : occ) {
        double t = 0;
        for (const auto x : o) t += x;
        if (t < 300) continue;
        ++used;
        for (size_t w = 0; w < W; ++w) shares[w].push_back(o[w] / t);
    }
    if (used < 5) {
        std::cout << "[WARN] --variable_5end: only " << used << " frequent insert starts; every read keeps the detected 5' length\n";
        return v;
    }
    std::vector<double> pi(W, 0);
    double pi_sum = 0;
    for (size_t w = 0; w < W; ++w) {
        auto& s = shares[w];
        std::ranges::nth_element(s, s.begin() + s.size() / 2);
        pi[w] = s[s.size() / 2];
        pi_sum += pi[w];
    }
    for (auto& p : pi) p = std::max(p / pi_sum, 1e-5);

    // 3. head base shares per length and position, from reads that hold a well-supported anchor
    std::vector<std::vector<std::array<double, 4>>> pwm(W);
    {
        std::vector<std::vector<std::array<double, 4>>> c(W);
        for (size_t w = 0; w < W; ++w) c[w].assign(v.lo + w, {0, 0, 0, 0});
        for (size_t i = 0; i < m; ++i)
            for (size_t w = 0; w < W; ++w)
                if (const auto a = anchor[ks[i * W + w]]; a >= 0 && occ[a][at_mode] >= 50)
                    for (size_t j = 0; j < v.lo + w; ++j) c[w][j][base(keys[i], j)] += cnt[i];
        for (size_t w = 0; w < W; ++w) {
            pwm[w].resize(v.lo + w);
            for (size_t j = 0; j < v.lo + w; ++j) {
                double s = 0;
                for (const auto x : c[w][j]) s += x;
                for (int b = 0; b < 4; ++b) pwm[w][j][b] = (c[w][j][b] + 0.005 * s + 1) / (1.02 * s + 4);
            }
        }
    }

    // 4. insert start frequencies by EM, head length and base shares fixed
    std::vector<double> f(nk, 0);
    for (size_t i = 0; i < m; ++i) f[ks[i * W + at_mode]] += cnt[i] / total;
    std::vector<double> g(W);
    auto posterior = [&](size_t i) {
        double s = 0;
        for (size_t w = 0; w < W; ++w) {
            double p = pi[w] * (f[ks[i * W + w]] + 1e-9);
            for (size_t j = 0; j < v.lo + w; ++j) p *= pwm[w][j][base(keys[i], j)];
            g[w] = p;
            s += p;
        }
        for (auto& x : g) x /= s;
    };
    for (int iter = 0; iter < 10; ++iter) {
        std::vector<double> f2(nk, 0);
        for (size_t i = 0; i < m; ++i) {
            posterior(i);
            for (size_t w = 0; w < W; ++w) f2[ks[i * W + w]] += g[w] * cnt[i] / total;
        }
        f.swap(f2);
    }

    // per-read length: the best score; only reads whose call differs from the detected length are stored
    std::vector<double> called(W, 0);
    for (size_t i = 0; i < m; ++i) {
        posterior(i);
        const auto w = static_cast<size_t>(std::ranges::max_element(g) - g.begin());
        called[w] += cnt[i];
        if (w != at_mode) v.head_of.emplace(keys[i], static_cast<uint8_t>(v.lo + w));
    }
    std::cout << "Variable 5' length: " << num_reads << " reads, " << used << " frequent insert starts; length shares";
    for (size_t w = 0; w < W; ++w) std::cout << ' ' << v.lo + w << ':' << std::fixed << std::setprecision(2) << 100 * pi[w] << '%';
    std::cout << "; reads cut at";
    for (size_t w = 0; w < W; ++w) std::cout << ' ' << v.lo + w << ':' << static_cast<size_t>(called[w]);
    std::cout << std::defaultfloat << '\n';
    return v;
}

}  // namespace EARRINGS
