#include "../src/weightedsearches.h"

#include <iostream>
#include <stdexcept>

namespace {
SARangePair interval(length_t width) {
    return SARangePair(SARange(0, width), SARange(0, width));
}

// Enumerate nonnegative error counts with sum at most k, including the
// smaller distances that BEST must still find when it skips a budget.
void checkCoverage(const std::vector<Search>& searches, std::vector<int>& errors,
                   size_t part, int remaining) {
    if (part == errors.size()) {
        for (const Search& search : searches)
            if (search.coversDistribution(errors))
                return;
        std::cerr << "Uncovered distribution";
        for (int count : errors)
            std::cerr << ' ' << count;
        std::cerr << '\n';
        throw std::runtime_error("Incomplete weighted search scheme");
    }
    for (int count = 0; count <= remaining; ++count) {
        errors[part] = count;
        checkCoverage(searches, errors, part + 1, remaining - count);
    }
}

void checkTable(unsigned int k, const MultipleSchemes& schemes) {
    std::vector<SARangePair> ranges(k + 1, interval(5));
    const auto& forward = schemes.createSearches(k, ranges);
    if (forward.size() != k + 1 || schemes.calculateNumParts(k) != k + 1)
        throw std::runtime_error("Unexpected weighted scheme dimensions");

    std::vector<int> errors(k + 1);
    checkCoverage(forward, errors, 0, k);

    // Reversal is a bijection on the distributions checked above. Force
    // the other orientation and verify that it is exactly the reflection.
    const auto critical = std::min_element(forward.begin(), forward.end());
    ranges[critical->getPart(0)] = interval(10);
    const auto& mirror = schemes.createSearches(k, ranges);
    if (mirror.size() != forward.size())
        throw std::runtime_error("Unexpected mirror dimensions");
    for (size_t i = 0; i < forward.size(); ++i) {
        for (size_t j = 0; j <= k; ++j) {
            if (mirror[i].getPart(j) != k - forward[i].getPart(j) ||
                mirror[i].getLowerBound(j) != forward[i].getLowerBound(j) ||
                mirror[i].getUpperBound(j) != forward[i].getUpperBound(j))
                throw std::runtime_error("Incorrect weighted scheme reflection");
        }
    }
}
} // namespace

int main() {
    checkTable(10, weighted::all10());
    checkTable(11, weighted::all11());
    checkTable(12, weighted::all12());
    checkTable(13, weighted::all13());
    checkTable(12, weighted::best12());
    checkTable(13, weighted::best13());

    std::vector<SARangePair> ranges(13, interval(5));
    ranges.front() = interval(7);
    if (weighted::preferInterior(ranges))
        return 1; // One end ties the interior mean.
    ranges.back() = interval(6);
    if (!weighted::preferInterior(ranges))
        return 1;
    ranges[1] = interval(16);
    if (weighted::preferInterior(ranges))
        return 1; // Interior mean is now exactly six.
}
