/******************************************************************************
 *  Columba: Approximate Pattern Matching using Search Schemes                *
 *  Copyright (C) 2020-2024 - Luca Renders <luca.renders@ugent.be> and        *
 *                            Lore Depuydt <lore.depuydt@ugent.be> and        *
 *                            Jan Fostier <jan.fostier@ugent.be>              *
 *                                                                            *
 *  This program is free software: you can redistribute it and/or modify      *
 *  it under the terms of the GNU Affero General Public License as            *
 *  published by the Free Software Foundation, either version 3 of the        *
 *  License, or (at your option) any later version.                           *
 *                                                                            *
 *  This program is distributed in the hope that it will be useful,           *
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the             *
 *  GNU Affero General Public License for more details.                       *
 *                                                                            *
 * You should have received a copy of the GNU Affero General Public License   *
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.     *
 ******************************************************************************/

#ifndef COLUMBA_ALL_MATCHES_H
#define COLUMBA_ALL_MATCHES_H

#include "indexhelpers.h"
#include "reads.h"

#include <algorithm>
#include <vector>
#include <numeric>
#include <tuple>

namespace all_matches {

// A local minimum may extend across a sequence join. If extending
// a valid span by one base improved its score, undoing that step costs
// exactly one. Keep the corresponding clipped spans before comparing
// starts. A cheaper alignment of the same span takes precedence below.
inline void clipAtJoins(std::vector<TextOcc>& hits, Occurrences& occ,
                        const std::vector<length_t>& starts, length_t k) {
    for (size_t i = 0; i < hits.size();) {
        const auto first = hits[i].getBegin(), last = hits[i].getEnd();
        auto bound = std::upper_bound(starts.begin(), starts.end(), first);
        if (!occ.allLocalMinima && !occ.retryWithLocalMinima) {
            const auto slack = k * k + k;
            if ((bound > starts.begin() + 1 && first - *(bound - 1) <= slack) ||
                (bound < starts.end() - 1 &&
                 (*bound <= last || *bound - last <= slack))) {
#ifdef RUN_LENGTH_COMPRESSION
                // The RLC index cannot read an arbitrary reference window.
                occ.retryWithLocalMinima = true;
#else
                occ.joinWindows.emplace_back(hits[i].getStrand(), first, last);
#endif
            }
        }
        if (bound != starts.end() && first < last && last <= *bound) {
            ++i;
            continue;
        }

        // Remove the original before appending. The vector can reallocate.
        TextOcc hit = std::move(hits[i]);
        if (i + 1 < hits.size())
            hits[i] = std::move(hits.back());
        hits.pop_back();
        for (auto p = first; p < last && bound != starts.end(); ++bound) {
            const auto end = std::min(last, *bound);
            const auto score = hit.getDistance() + (p - first) + (last - end);
            if (score <= k && p < end) {
                TextOcc clipped(Range(p, end), score, hit.getStrand(),
                                hit.getPairStatus());
#ifdef RUN_LENGTH_COMPRESSION
                const auto& str = hit.getMatchedStr();
                assert(str.size() == hit.width());
                clipped.setMatchedStr(std::vector<char>(
                    str.begin() + (p - first), str.begin() + (end - first)));
#endif
                hits.push_back(std::move(clipped));
            }
            p = end;
        }
    }
}

// At either endpoint the minimum score is 1-Lipschitz. Following cheaper
// adjacent spans reaches a local minimum with a unit cost drop per step.
// Two sweeps therefore recover the endpoint minima even for omitted rows.
template <typename Coordinate>
inline void markOptima(const std::vector<TextOcc>& hits,
                       const std::vector<size_t>& order, Coordinate coord,
                       bool startSide, std::vector<length_t>& scores,
                       std::vector<unsigned char>& eligible) {
    std::vector<size_t> other(order.size());
    const auto secondary = [&](size_t i) {
        return startSide ? hits[i].getEnd() : ~hits[i].getBegin();
    };
    size_t base = *std::min_element(order.begin(), order.end());
    for (size_t i : order) {
        scores[i] = hits[i].getDistance();
        other[i - base] = secondary(i);
    }

    auto relax = [&](size_t i, size_t j) {
        const auto x = coord(i), y = coord(j);
        const auto gap = x > y ? x - y : y - x;
        if (gap <= scores[i] && (scores[j] + gap < scores[i] ||
                                 (scores[j] + gap == scores[i] &&
                                  other[j - base] < other[i - base]))) {
            scores[i] = scores[j] + gap;
            other[i - base] = other[j - base];
        }
    };
    for (size_t j = 1; j < order.size(); ++j)
        relax(order[j], order[j - 1]);
    for (size_t j = order.size() - 1; j > 0; --j)
        relax(order[j - 1], order[j]);

    // The shortest optimum at a coordinate represents all its longer ties.
    // Order within each coordinate is by score, then width.
    for (size_t j = 0; j < order.size(); ++j) {
        const auto i = order[j];
        if ((j == 0 || coord(i) != coord(order[j - 1])) &&
            hits[i].getDistance() == scores[i] &&
            secondary(i) == other[i - base])
            ++eligible[i];
    }
}

// Rightward improvement = shorter at fixed end OR longer at fixed start.
// Mirror the inputs for the corresponding leftward test.
inline bool mayImprove(const TextOcc& hit, const TextOcc& witness,
                       const ReadBundle& bundle, const std::string* text) {
    const auto& q = bundle.getSequence(hit.getStrand());
    const int m = q.size(), w = hit.width(), b = hit.getDistance();
    const bool right = witness.getEnd() > hit.getEnd();
    std::string t;
#ifdef RUN_LENGTH_COMPRESSION
    const auto& h = hit.getMatchedStr();
    const auto& a = witness.getMatchedStr();
    if (h.size() != hit.width() || a.size() != witness.width())
        return true;
    t.assign(h.begin(), h.end());
    if (right && witness.getBegin() <= hit.getEnd())
        t.append(a.begin() + (hit.getEnd() - witness.getBegin()), a.end());
    if (!right && witness.getEnd() >= hit.getBegin())
        t.insert(t.begin(), a.begin(),
                 a.begin() + (hit.getBegin() - witness.getBegin()));
#else
    const auto s = std::min(hit.getBegin(), witness.getBegin());
    t = text->substr(s, std::max(hit.getEnd(), witness.getEnd()) - s);
#endif
    // Independent banded global DP. A smaller score at width w also
    // invalidates any provisional hit carrying only an upper bound.
    std::vector<int> row(m + 1);
    for (int pass = 0; pass < 2; ++pass) {
        const bool shorter = pass == 0;
        const int stop =
            shorter ? w : std::max(w, std::min(int(t.size()), m + b - 1));
        std::iota(row.begin(), row.end(), 0);
        for (int i = 1; i <= stop; ++i) {
            const int l = std::max(1, i - b), r = std::min(m, i + b);
            int diag = row[l - 1];
            row[l - 1] = l == 1 ? i : b + 1;
            const int p = shorter ? w - i : i - 1;
            const char base = t[right ? p : int(t.size()) - 1 - p];
            for (int j = l; j <= r; ++j) {
                const int old = row[j];
                row[j] = std::min(
                    {old + 1, row[j - 1] + 1,
                     diag + (base != q[(shorter == right) ? m - j : j - 1])});
                diag = old;
            }
            if (r < m)
                row[r + 1] = b + 1;
            if (r == m && (row[m] < b || (shorter && i < w && row[m] == b)))
                return true;
        }
        // Unseen bases could match the entire rest of the query for free.
        if (!shorter && stop < m + b - 1 &&
            *std::min_element(row.begin() + std::max(0, stop - b), row.end()) <
                b)
            return true;
    }
    return false;
}
#ifndef RUN_LENGTH_COMPRESSION
// A legal reciprocal hit B can disappear if improving an endpoint takes it
// across a join. Following improvements in the concatenation to an optimum
// M moves either endpoint by at most k*k+k. M either reached clipAtJoins
// or was covered by a split verification window. Search only these regions.
inline void recoverAtJoins(std::vector<TextOcc>& hits,
                           Occurrences::JoinWindows& windows,
                           const std::vector<length_t>& starts, length_t k,
                           const ReadBundle& bundle, const std::string& text) {
    if (windows.empty())
        return;
    const auto slack = k * k + k;
    for (auto& w : windows) {
        auto& lo = std::get<1>(w);
        auto& hi = std::get<2>(w);
        lo -= std::min(lo, slack);
        hi += std::min(starts.back() - hi, slack);
    }
    std::sort(windows.begin(), windows.end());
    // Semi-global edit distance. Free reference prefix, then minimize
    // (cost, reference width) at each end. Every reciprocal hit is among
    // these optima. The usual selection still checks both endpoints.
    using Cell = std::pair<length_t, length_t>;
    std::vector<Cell> row(bundle.getRead().size() + 1);
    for (size_t i = 0; i < windows.size();) {
        Strand strand;
        length_t lo, hi;
        std::tie(strand, lo, hi) = windows[i++];
        while (i < windows.size() && std::get<0>(windows[i]) == strand &&
               std::get<1>(windows[i]) <= hi)
            hi = std::max(hi, std::get<2>(windows[i++]));
        const auto& query = bundle.getSequence(strand);
        auto bound = std::upper_bound(starts.begin(), starts.end(), lo);
        while (lo < hi) {
            const auto stop = std::min(hi, *bound++);
            for (size_t j = 0; j < row.size(); ++j)
                row[j] = {j, 0};
            for (; lo < stop; ++lo) {
                Cell diag = row[0];
                for (size_t j = 1; j < row.size(); ++j) {
                    const auto above = row[j], left = row[j - 1];
                    row[j] =
                        std::min({Cell{diag.first + (query[j - 1] != text[lo]),
                                       diag.second + 1},
                                  Cell{above.first + 1, above.second + 1},
                                  Cell{left.first + 1, left.second}});
                    diag = above;
                }
                const auto cost = row.back().first, width = row.back().second;
                if (cost <= k && width)
                    hits.emplace_back(Range(lo + 1 - width, lo + 1), cost,
                                      strand, FIRST_IN_PAIR);
            }
        }
    }
}
#endif

inline std::vector<TextOcc> select(Occurrences& occ,
                                   const std::vector<length_t>& starts,
                                   length_t k, const ReadBundle& bundle,
                                   const std::string* text) {
    auto hits = occ.getTextOccurrencesMove();
    clipAtJoins(hits, occ, starts, k);
#ifndef RUN_LENGTH_COMPRESSION
    recoverAtJoins(hits, occ.joinWindows, starts, k, bundle, *text);
#endif
    std::sort(hits.begin(), hits.end(), [](const TextOcc& a, const TextOcc& b) {
        if (a.getStrand() != b.getStrand())
            return a.getStrand() < b.getStrand();
        return a < b;
    });
    const auto start = [&](size_t i) { return hits[i].getBegin(); };
    const auto end = [&](size_t i) { return hits[i].getEnd(); };
    std::vector<size_t> order;
    std::vector<length_t> scores(hits.size());
    std::vector<unsigned char> eligible(hits.size());
    size_t kept = 0;
    for (size_t first = 0; first < hits.size();) {
        auto bound =
            std::upper_bound(starts.begin(), starts.end(), start(first));
        const auto lo = *(bound - 1), hi = *bound;
        // A span of score d differs from the read length by at most d.
        // Across a start gap > 4k neither coverage nor endpoint scores
        // interact.
        size_t last = first + 1;
        while (last < hits.size() &&
               hits[last].getStrand() == hits[first].getStrand() &&
               start(last) < hi && start(last) - start(last - 1) <= 4 * k)
            ++last;
        if (last == first + 1) {
            eligible[first] = true;
        } else {
            order.resize(last - first);
            std::iota(order.begin(), order.end(), first);
            markOptima(hits, order, start, true, scores, eligible);
            std::sort(order.begin(), order.end(), [&](size_t i, size_t j) {
                if (end(i) != end(j))
                    return end(i) < end(j);
                if (hits[i].getDistance() != hits[j].getDistance())
                    return hits[i].getDistance() < hits[j].getDistance();
                if (start(i) != start(j))
                    return start(i) > start(j);
                return i < j;
            });
            markOptima(hits, order, end, false, scores, eligible);

            // Compare only distinct endpoint optima in this group.
            order.clear();
            for (size_t i = first; i < last; ++i)
                if (eligible[i] == 2)
                    order.push_back(i);
                else
                    eligible[i] = 0;
            const auto priority = [&](size_t i) {
                return std::make_tuple(hits[i].getDistance(), hits[i].width(),
                                       std::min(start(i) - lo, hi - end(i)));
            };
            std::sort(order.begin(), order.end(), [&](size_t i, size_t j) {
                return priority(i) < priority(j);
            });
            for (size_t i : order) {
                if (!eligible[i])
                    continue;
                // Directed Hausdorff coverage. Mirror ties cannot suppress
                // one another. Use differences to avoid unsigned overflow.
                auto suppress = [&](size_t j) {
                    if (!eligible[j] || !(priority(i) < priority(j)))
                        return;
                    const auto radius =
                        hits[i].getDistance() + hits[j].getDistance();
                    if ((start(j) <= start(i) ||
                         start(j) - start(i) <= radius) &&
                        (end(i) <= end(j) || end(i) - end(j) <= radius))
                        eligible[j] = false;
                };
                for (size_t j = i;
                     j > first && start(i) - start(j - 1) <= 4 * k;)
                    suppress(--j);
                for (size_t j = i + 1; j < last && start(j) - start(i) <= 2 * k;
                     ++j)
                    suppress(j);
            }
        }
        for (size_t i = first; i < last; ++i) {
            if (eligible[i]) {
                if (kept != i)
                    hits[kept] = std::move(hits[i]);
                ++kept;
            }
        }
        first = last;
    }
    hits.erase(hits.begin() + kept, hits.end());
    if (!occ.allLocalMinima && !occ.retryWithLocalMinima) {
        // An omitted endpoint improvement must lead to a cheaper
        // reciprocal hit or a winner covering it. See the bound in
        // further_info/single_end_all.md. This check never removes hits.
        for (size_t i = 0; i < kept && !occ.retryWithLocalMinima; ++i) {
            for (size_t j = i + 1;
                 j < kept && hits[j].getStrand() == hits[i].getStrand() &&
                 start(j) - start(i) <= k * k + 3 * k;
                 ++j) {
                if (hits[i].getDistance() == hits[j].getDistance())
                    continue;
                size_t x =
                    hits[i].getDistance() < hits[j].getDistance() ? i : j;
                size_t y = i + j - x;
                auto a = hits[x].getDistance(), b = hits[y].getDistance();
                const auto radius = b * b - a * a + 2 * a;
                if ((start(y) > start(x) && start(y) - start(x) > radius) ||
                    (end(x) > end(y) && end(x) - end(y) > radius))
                    continue;
                if (mayImprove(hits[y], hits[x], bundle, text)) {
                    occ.retryWithLocalMinima = true;
                    break;
                }
            }
        }
    }
    // Preserve coordinate order for the existing primary and MAPQ logic.
    auto reverse =
        std::partition_point(hits.begin(), hits.end(), [](const TextOcc& hit) {
            return hit.getStrand() == FORWARD_STRAND;
        });
    if (reverse != hits.begin() && reverse != hits.end())
        std::inplace_merge(hits.begin(), reverse, hits.end(),
                           [](const TextOcc& a, const TextOcc& b) {
                               return a.getBegin() < b.getBegin();
                           });
    return hits;
}

} // namespace all_matches
#endif
