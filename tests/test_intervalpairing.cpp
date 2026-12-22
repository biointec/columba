#include "../src/intervalpairing.h"
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

using namespace std;
struct Hit {
    length_t x, y, d, ref;
    length_t getIndexBegin() const { return x; }
    length_t getIndexEnd() const { return y; }
    length_t getDistance() const { return d; }
};

vector<Hit> intervals(const vector<string>& refs, const string& read,
                      length_t cap) {
    vector<Hit> hits;
    length_t offset = 0;
    for (length_t r = 0; r < refs.size(); ++r) {
        const auto& text = refs[r];
        for (size_t i = 0; i < text.size(); ++i) {
            vector<length_t> dp(read.size() + 1);
            iota(dp.begin(), dp.end(), 0);
            for (size_t j = i; j < text.size(); ++j) {
                length_t prev = dp[0]++;
                for (size_t p = 1; p <= read.size(); ++p) {
                    const length_t old = dp[p];
                    dp[p] = min({dp[p] + 1, dp[p - 1] + 1,
                                 prev + (read[p - 1] != text[j])});
                    prev = old;
                }
                if (dp.back() <= cap)
                    hits.push_back({length_t(offset + i),
                                    length_t(offset + j + 1), dp.back(), r});
            }
        }
        offset += text.size();
    }
    return hits;
}

length_t delta(length_t a, length_t b) { return max(a, b) - min(a, b); }
size_t cases = 0, outputs = 0, candidates = 0;

// Independent quadratic oracle for compact() on all eligible pairs.
void check(const vector<Hit>& a, const vector<Hit>& b,
           const vector<length_t>& starts, length_t lo, length_t hi) {
    vector<pair<size_t, size_t>> pairs;
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            if (a[i].ref == b[j].ref && a[i].x <= b[j].x &&
                lo <= b[j].y - a[i].x && b[j].y - a[i].x <= hi)
                pairs.emplace_back(i, j);
    vector<vector<size_t>> expected(a.size());
    for (auto p : pairs) {
        auto u = a[p.first], v = b[p.second];
        bool keep = true;
        for (auto q : pairs) {
            auto g = a[q.first], h = b[q.second];
            if (g.ref != u.ref || g.d + h.d >= u.d + v.d)
                continue;
            if (delta(u.x, g.x) + delta(u.y, g.y) + delta(v.x, h.x) +
                    delta(v.y, h.y) ==
                u.d + v.d - g.d - h.d) {
                keep = false;
                break;
            }
        }
        if (keep) {
            expected[p.first].push_back(p.second);
            ++outputs;
        }
    }
    auto actual = interval_pairing::join(a, b, starts, lo, hi);
    if (expected != actual)
        throw runtime_error("Wrong pairs at case " + to_string(cases) +
                            ", bounds " + to_string(lo) + ".." + to_string(hi));
    // Also supply only the current score and its predecessor, as BEST+x
    // does. The union of these results must equal the complete join.
    if (cases % 7 == 0) {
        vector<vector<size_t>> strata(a.size());
        for (length_t e = 0; e <= 6; ++e) {
            vector<Hit> u, prevU;
            vector<size_t> ui;
            for (size_t i = 0; i < a.size(); ++i) {
                if (a[i].d == e) {
                    u.push_back(a[i]);
                    ui.push_back(i);
                }
                if (a[i].d + 1 == e)
                    prevU.push_back(a[i]);
            }
            if (u.empty())
                continue;
            for (length_t f = 0; f <= 6; ++f) {
                vector<Hit> v, prevV;
                vector<size_t> vi;
                for (size_t j = 0; j < b.size(); ++j) {
                    if (b[j].d == f) {
                        v.push_back(b[j]);
                        vi.push_back(j);
                    }
                    if (b[j].d + 1 == f)
                        prevV.push_back(b[j]);
                }
                if (v.empty())
                    continue;
                auto rows = interval_pairing::join(u, v, starts, lo, hi, &prevU,
                                                   &prevV);
                for (size_t i = 0; i < rows.size(); ++i)
                    for (size_t j : rows[i])
                        strata[ui[i]].push_back(vi[j]);
            }
        }
        for (auto& row : strata)
            sort(row.begin(), row.end());
        if (strata != expected)
            throw runtime_error("Wrong stratified join");
    }
    candidates += pairs.size();
    ++cases;
}

string bits(unsigned v) {
    string s;
    while (v > 1) {
        s += "AC"[v & 1];
        v >>= 1;
    }
    return s;
}

int main() {
    // All binary references of length 3, all nonempty reads through length
    // 3, both mates, every legal bound incl. min == max. All nonempty spans.
    for (unsigned r = 8; r < 16; ++r) {
        for (unsigned i = 2; i < 16; ++i) {
            auto a = intervals({bits(r)}, bits(i), 3);
            for (unsigned j = 2; j < 16; ++j) {
                auto b = intervals({bits(r)}, bits(j), 3);
                for (unsigned lo = 0; lo <= 3; ++lo)
                    for (unsigned hi = lo; hi <= 3; ++hi)
                        check(a, b, {0, 3}, lo, hi);
            }
        }
    }
    mt19937 gen(3399);
    auto seq = [&](size_t n) {
        string s;
        while (n--)
            s += "ACGT"[gen() % 4];
        return s;
    };
    for (size_t trial = 0; trial < 5000; ++trial) {
        vector<string> refs = {seq(1 + gen() % 7), seq(1 + gen() % 7)};
        auto a = intervals(refs, seq(1 + gen() % 7), gen() % 7);
        auto b = intervals(refs, seq(1 + gen() % 7), gen() % 7);
        auto byScore = [](Hit u, Hit v) {
            return u.x < v.x || (u.x == v.x && u.d < v.d);
        };
        if (trial % 2) {
            stable_sort(a.begin(), a.end(), byScore);
            stable_sort(b.begin(), b.end(), byScore);
        }
        length_t lo = gen() % 8, hi = lo + gen() % 6;
        length_t mid = refs[0].size();
        check(a, b, {0, mid, length_t(mid + refs[1].size())}, lo, hi);
    }
    // Many consecutive contigs and shuffled ends exercise radix ranks.
    vector<string> refs(50, "ACACACA");
    vector<length_t> starts;
    for (length_t i = 0; i <= refs.size(); ++i)
        starts.push_back(i * 7);
    auto a = intervals(refs, "ACAC", 2), b = intervals(refs, "CACA", 2);
    check(a, b, starts, 4, 4);
    check(a, b, starts, 0, 500);
    cout << cases << " comparisons, " << candidates << " candidates, "
         << outputs << " reported pairs\n";
}
