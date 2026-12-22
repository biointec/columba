#pragma once

// Output-sensitive concordant pairing for the complete Vanilla interval set.
// Input spans are nonempty, deduplicated and carry their minimum edit cost.
// Coordinates are absolute and half-open, in one fixed strand/mate assignment.
#include "definitions.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <numeric>
#include <vector>

namespace interval_pairing {
using std::size_t;
using std::vector;

// Stable radix sort of indices, for fixed-width unsigned coordinates.
template <class Key> void orderBy(vector<size_t>& ids, Key key) {
    auto less = [&](size_t i, size_t j) { return key(i) < key(j); };
    if (std::is_sorted(ids.begin(), ids.end(), less))
        return;
    if (ids.size() < 64) {
        std::stable_sort(ids.begin(), ids.end(), less);
        return;
    }
    vector<size_t> temp(ids.size());
    for (unsigned shift = 0; shift < 8 * sizeof(length_t); shift += 8) {
        auto digit = [&](size_t i) { return (key(i) >> shift) & 255; };
        size_t count[256] = {};
        for (auto i : ids)
            ++count[digit(i)];
        size_t next = 0;
        for (auto& n : count) {
            const size_t width = n;
            n = next;
            next += width;
        }
        for (auto i : ids)
            temp[count[digit(i)]++] = i;
        ids.swap(temp);
    }
}

enum Move : unsigned { Left = 1, Right = 2, Shorten = 4, Extend = 8 };

// A step that drops the cost by one. Two nonempty neighbors sharing
// an endpoint necessarily lie in the same reference sequence.
template <class Hit>
vector<unsigned char> improvements(const vector<Hit>& hits,
                                   const vector<Hit>* lower) {
    // When BEST+x visits one score at a time, look for neighbors in the
    // preceding stratum. No older stratum can be one unit away.
    const size_t count = hits.size();
    auto hit = [&](size_t i) -> const Hit& {
        return i < count ? hits[i] : (*lower)[i - count];
    };
    auto x = [&](size_t i) { return hit(i).getIndexBegin(); };
    auto y = [&](size_t i) { return hit(i).getIndexEnd(); };
    const size_t n = count + (lower ? lower->size() : 0);
    vector<unsigned char> flags(n);
    // Tiny BEST+x strata are frequent. With a bounded smaller side, a
    // direct neighbor check is linear and avoids sorting an extra list.
    if (lower && (count <= 8 || lower->size() <= 8)) {
        for (size_t i = 0; i < count; ++i) {
            for (size_t j = count; j < n; ++j) {
                if (y(i) == y(j)) {
                    if (x(j) + 1 == x(i))
                        flags[i] |= Left;
                    if (x(i) + 1 == x(j))
                        flags[i] |= Right;
                } else if (x(i) == x(j)) {
                    if (y(j) + 1 == y(i))
                        flags[i] |= Shorten;
                    if (y(i) + 1 == y(j))
                        flags[i] |= Extend;
                }
            }
        }
        flags.resize(count);
        return flags;
    }
    if (n <= 1)
        return flags;
    vector<size_t> ids(n);
    std::iota(ids.begin(), ids.end(), size_t(0));
    // Inference replay can reorder intervals with equal starts.
    if (!std::is_sorted(ids.begin(), ids.end(), [&](size_t i, size_t j) {
            return x(i) < x(j) || (x(i) == x(j) && y(i) < y(j));
        })) {
        orderBy(ids, y);
        orderBy(ids, x);
    }
    auto link = [&](size_t i, size_t j, Move back, Move ahead) {
        if (hit(i).getDistance() < hit(j).getDistance())
            flags[j] |= back;
        if (hit(j).getDistance() < hit(i).getDistance())
            flags[i] |= ahead;
    };
    // Merge the sorted list with its translation by one start position.
    size_t p = 0;
    for (size_t t = 0; t < n; ++t) {
        size_t j = ids[t];
        if (t && x(ids[t - 1]) == x(j) && y(ids[t - 1]) + 1 == y(j))
            link(ids[t - 1], j, Shorten, Extend);
        while (p < t && (x(ids[p]) + 1 < x(j) ||
                         (x(ids[p]) + 1 == x(j) && y(ids[p]) < y(j))))
            ++p;
        if (p < t && x(ids[p]) + 1 == x(j) && y(ids[p]) == y(j))
            link(ids[p], j, Left, Right);
    }
    flags.resize(count);
    return flags;
}

// For upstream [x,y), downstream [z,w), the PR requires x <= z and
// min <= w-x <= max. A cheaper y move or z+1 always wins. The remaining
// moves are blocked only on the following faces. Also test simultaneous
// moves when min == max (translation of both outside endpoints).
inline bool restrictRange(unsigned a, unsigned b, length_t z, length_t w,
                          length_t min, length_t max, length_t& lo,
                          length_t& hi) {
    if ((a & Left) || (b & Extend)) { // require w-x == max
        if (w < max)
            return false;
        hi = std::min(hi, w - max);
    }
    if (b & Shorten) // require w-x == min
        lo = std::max(lo, w - min);
    if (b & Left) // require x == z
        lo = std::max(lo, z);
    if (a & Right) // require x == z or w-x == min
        lo = std::max(lo, std::min(z, w - min));
    if (min == max) {
        if ((a & Left) && (b & Shorten))
            return false;
        if ((a & Right) && (b & Extend))
            lo = std::max(lo, z);
    }
    return lo <= hi;
}

// Rows preserve the PR's upstream-major, downstream-minor discovery order.
// Positions in each input are sorted by start. refStarts includes a sentinel.
template <class Hit>
vector<vector<size_t>> join(const vector<Hit>& up, const vector<Hit>& down,
                            const vector<length_t>& refStarts, length_t min,
                            length_t max, const vector<Hit>* upLower = nullptr,
                            const vector<Hit>* downLower = nullptr) {
    vector<vector<size_t>> rows(up.size());
    if (up.empty() || down.empty() || min > max)
        return rows;
    const auto first = up.front().getIndexBegin();
    if (first > down.back().getIndexBegin() &&
        std::all_of(up.begin(), up.end(), [&](const Hit& h) {
            return h.getIndexBegin() > down.back().getIndexBegin();
        }))
        return rows;
    auto u = improvements(up, upLower), d = improvements(down, downLower);
    const bool tiny = up.size() <= 8;
    std::array<vector<size_t>, 4> classes;
    for (size_t i = 0; !tiny && i < u.size(); ++i)
        if (!(u[i] & (Shorten | Extend)))
            classes[u[i]].push_back(i);

    // A cached first-file hit may have been swapped to the front.
    for (auto& ids : classes)
        orderBy(ids, [&](size_t i) { return up[i].getIndexBegin(); });

    struct Query {
        length_t lo, hi;
        size_t j, first, last;
    };
    std::array<vector<Query>, 4> queries;
    auto refEnd = refStarts.begin();
    for (size_t j = 0; j < d.size(); ++j) {
        const auto z = down[j].getIndexBegin(), w = down[j].getIndexEnd();
        if ((d[j] & Right) || w < min)
            continue;
        if (*refEnd <= z)
            refEnd = std::upper_bound(refEnd, refStarts.end(), z);
        assert(refEnd != refStarts.end());
        const auto left = std::max(*(refEnd - 1), w - std::min(w, max));
        const auto right = std::min(z, w - min);
        if (left > right)
            continue;
        // Avoid allocating rank arrays for at most eight upstream hits.
        if (tiny) {
            for (size_t i = 0; i < u.size(); ++i) {
                auto x = up[i].getIndexBegin();
                if (x < left || x > right || (u[i] & (Shorten | Extend)))
                    continue;
                auto lo = x, hi = x;
                if (restrictRange(u[i], d[j], z, w, min, max, lo, hi))
                    rows[i].push_back(j);
            }
            continue;
        }
        for (unsigned a = 0; a < 4; ++a) {
            auto lo = left, hi = right;
            if (!classes[a].empty() &&
                restrictRange(a, d[j], z, w, min, max, lo, hi))
                queries[a].push_back({lo, hi, j, 0, 0});
        }
    }

    if (tiny)
        return rows;

    // Batch the lower/upper bounds. Two monotone scans per class, then
    // enumerate only survivors. No scan across the Cartesian product.
    for (unsigned a = 0; a < 4; ++a) {
        auto& q = queries[a];
        const auto& ids = classes[a];
        vector<size_t> order(q.size());
        std::iota(order.begin(), order.end(), size_t(0));
        orderBy(order, [&](size_t i) { return q[i].lo; });
        size_t pos = 0;
        for (auto i : order) {
            while (pos < ids.size() && up[ids[pos]].getIndexBegin() < q[i].lo)
                ++pos;
            q[i].first = pos;
        }
        orderBy(order, [&](size_t i) { return q[i].hi; });
        pos = 0;
        for (auto i : order) {
            while (pos < ids.size() && up[ids[pos]].getIndexBegin() <= q[i].hi)
                ++pos;
            q[i].last = pos;
        }
        for (const auto& range : q)
            for (size_t i = range.first; i < range.last; ++i)
                rows[ids[i]].push_back(range.j);
    }
    return rows;
}
} // namespace interval_pairing
