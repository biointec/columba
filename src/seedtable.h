/******************************************************************************
 *  Columba: Approximate Pattern Matching using Search Schemes                *
 *  Copyright (C) 2020-2026 - Luca Renders <luca.renders@ugent.be> and        *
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

#ifndef SEEDTABLE_H
#define SEEDTABLE_H

#include "alphabet.h"     // for Alphabet
#include "definitions.h"  // for length_t
#include "indexhelpers.h" // for SARangePair
#include "substring.h"    // for Substring

#include <assert.h>                 // for assert
#include <parallel_hashmap/phmap.h> // phmap::flat_hash_map
#include <stddef.h>                 // for size_t
#include <stdexcept>                // for invalid_argument
#include <stdint.h>                 // for uint32_t
#include <string>                   // for string
#include <vector>                   // for vector

// The key packing below uses 2 bits per symbol, which only works for an
// alphabet of A, C, G, T and the sentinel '$'.
static_assert(ALPHABET == 5,
              "SeedTable packs each symbol in 2 bits: ALPHABET must be 5");

// ============================================================================
// CLASS SEED TABLE
// ============================================================================

/**
 * Table that maps every k-mer (the "word") that occurs in the reference text
 * to the ranges (over the suffix array and over the suffix array of the
 * reversed text) of its exact matches. The mapper uses it to start the search
 * for an exact seed of length k in a single look-up instead of k steps in the
 * FM index.
 *
 * Key encoding: a k-mer is read from left to right, as it occurs in the
 * reference text, and every symbol is shifted in at the low end of the key
 * with 2 bits (symbol index - 1, so A, C, G, T become 0, 1, 2, 3). The first
 * character of the k-mer therefore ends up in the highest bits. The table is
 * filled with exactly this order (see extendKey()) and queried with exactly
 * this order (see find()), regardless of the direction of the search that asks
 * for the seed.
 *
 * Storage: there are 4^k possible keys but at most textLength different
 * k-mers in the text. Two layouts are therefore used:
 *   - dense:  one slot per possible key (a plain array), if 4^k <= textLength.
 *             Look-ups are a single array access and absent k-mers are slots
 *             that still hold empty ranges.
 *   - sparse: a hash map that only holds the k-mers that were inserted, if
 *             4^k > textLength. This avoids allocating 4^k slots for a short
 *             reference or a large value of k.
 * The layout is chosen once, in the constructor. Exactly one of the two is
 * used.
 */
class SeedTable {
  public:
    /// Number of bits that are used to store one symbol of a k-mer in a key
    static constexpr size_t BITS_PER_SYMBOL = 2;

    /// Largest supported word size: 15 symbols take 30 bits, which fit in the
    /// 32-bit key. This is also the limit (MAXKMERLENGTH) of the k-mer hash
    /// table that this class replaces.
    static constexpr size_t MAX_WORD_SIZE = 15;

  private:
    size_t wordSize;  // the length k of the stored k-mers
    bool dense;       // true if the dense layout is used, false for sparse
    std::vector<SARangePair> denseRanges; // dense layout: indexed by key
    phmap::flat_hash_map<uint32_t, SARangePair>
        sparseRanges; // sparse layout: only the k-mers that were inserted

  public:
    /**
     * Constructor. Creates an empty table: it chooses the storage layout and
     * reserves the memory for it, the k-mers are added with insert(). The
     * layout is dense if all 4^k keys fit in the text length
     * (4^k <= textLength), sparse otherwise. For k = 0 there is a single key
     * (0), which is stored in a dense table with one slot.
     * @param wordSize The length k of the k-mers to store. Zero is allowed and
     * disables the seed table: the only "seed" is then the empty string.
     * @param textLength The length of the reference text (an upper bound on
     * the number of different k-mers in it). It is only used to choose the
     * layout: it is not the size of the table.
     * @throws std::invalid_argument if wordSize is larger than MAX_WORD_SIZE
     */
    explicit SeedTable(size_t wordSize = 0, size_t textLength = 0)
        : wordSize(wordSize), dense(false) {
        if (wordSize > MAX_WORD_SIZE) {
            throw std::invalid_argument("k-mer size must be at most " +
                                        std::to_string(MAX_WORD_SIZE));
        }

        const size_t slots = size_t(1) << (BITS_PER_SYMBOL * wordSize);
        dense = (slots <= textLength);
        if (dense) {
            denseRanges.assign(slots, SARangePair());
        }
    }

    /**
     * @returns the length k of the k-mers that are stored in this table
     */
    size_t getWordSize() const {
        return wordSize;
    }

    /**
     * @returns true if the dense layout (one slot per possible key) is used,
     * false if the sparse layout (hash map) is used
     */
    bool isDense() const {
        return dense;
    }

    /**
     * @returns the number of slots of the dense layout (4^k), or 0 if the
     * sparse layout is used
     */
    size_t getNumSlots() const {
        return denseRanges.size();
    }

    /**
     * Append one symbol to the key of a k-mer prefix: shift the prefix by
     * BITS_PER_SYMBOL bits and add the symbol at the low end. The key of the
     * empty prefix is 0.
     * @param prefix The key of the first d symbols of a k-mer
     * @param symbol The index of the next symbol in the alphabet, which must
     * be that of A, C, G or T (1 to 4; 0 is the sentinel '$')
     * @returns the key of the first d + 1 symbols of the k-mer
     */
    static uint32_t extendKey(uint32_t prefix, int symbol) {
        assert(symbol >= 1 && symbol <= 4);
        return (prefix << BITS_PER_SYMBOL) | uint32_t(symbol - 1);
    }

    /**
     * Store the ranges of a k-mer. If the k-mer was already inserted, the
     * stored ranges are kept (in the sparse layout) or overwritten (in the
     * dense layout); this does not happen when each k-mer is visited once.
     * @param key The key of the k-mer, built with extendKey()
     * @param ranges The ranges of the exact matches of the k-mer
     */
    void insert(uint32_t key, const SARangePair& ranges) {
        if (dense) {
            assert(key < denseRanges.size());
            denseRanges[key] = ranges;
        } else {
            sparseRanges.emplace(key, ranges);
        }
    }

    /**
     * Look up the exact ranges of a seed. The seed is read from left to right
     * as it occurs in the text, matching the order in which the keys were
     * built, independently of the direction in which the search is extending.
     * @param p The seed. Its size must be equal to the word size.
     * @param sigma The alphabet of the index, to convert characters to symbol
     * indices
     * @returns the ranges of the exact matches of p, or empty ranges if p does
     * not occur in the text or if it contains a character that is not in the
     * alphabet (such as N)
     */
    SARangePair find(const Substring& p,
                     const Alphabet<ALPHABET>& sigma) const {
        assert(p.size() == wordSize);

        const char* seed = p.getText().data() + p.begin();
        uint32_t key = 0;
        for (size_t i = 0; i < wordSize; ++i) {
            const int symbol = sigma.c2i(seed[i]);
            if (symbol <= 0) {
                // the character is not in the alphabet (for example N), or it
                // is the sentinel: this seed cannot occur in the text
                return SARangePair();
            }
            key = extendKey(key, symbol);
        }

        if (dense) {
            return denseRanges[key];
        }

        const auto it = sparseRanges.find(key);
        if (it == sparseRanges.end()) {
            return SARangePair();
        }
        return it->second;
    }
};

#endif
