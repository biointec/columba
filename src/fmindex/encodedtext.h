/******************************************************************************
 *  Columba: Approximate Pattern Matching using Search Schemes                *
 *  Copyright (C) 2020-2024 - Luca Renders <luca.renders@ugent.be> and        *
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

#ifndef ENCODEDTEXT_H
#define ENCODEDTEXT_H

#include "../indexio.h"
#include "../alphabet.h"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>

/**
 * ENCODEDTEXT CLASS
 *
 * Encodes a string where each character takes up B = ceil(log2(S)) bits
 */
template <size_t S> // S is the size of the alphabet (including '$')
class EncodedText {

  private:
    static constexpr uint64_t bitWidth(size_t value) {
        return value == 0 ? 0 : 1 + bitWidth(value >> 1);
    }
    static constexpr uint64_t B = bitWidth(S - 1);

    static size_t wordCount(size_t length) {
        return (length * B) / 64 + 1;
    }

    // the encoded text, where each symbol takes up B bits
    std::vector<uint64_t> encodedText;
    // Size (in symbols) of the text
    size_t tSize;

    /**
     * Encode the letter with charIndex at place index in the text into the
     * bitvector
     * @param charIndex the index of the character in the alphabet
     * @param index the index of this character in the text
     */
    void encodeLetter(const uint64_t charIndex, const uint64_t index) {

        const uint64_t w = (index * B) / 64;
        const uint64_t b = (index * B) % 64;
        if (b + B <= 64) {
            encodedText[w] |= charIndex << (64 - b - B);
        } else {
            // Only a symbol spanning two words needs a second access.
            const uint64_t spill = b + B - 64;
            encodedText[w] |= charIndex >> spill;
            encodedText[w + 1] |= charIndex << (64 - spill);
        }
    }

  public:
    /**
     * Constructor: encodes the text given the alphabet
     * @param sigma the alphabet to use
     * @param text the text to encode
     */
    EncodedText(const Alphabet<S>& sigma, const std::string& text)
        : tSize(text.size()) {
        encodedText.resize(wordCount(text.size()));

        for (uint64_t i = 0; i < text.size(); i++) {
            encodeLetter(sigma.c2i(text[i]), i);
        }
    }

    /**
     * Decode the entire text
     * @param sigma the alphabet
     * @returns the decoded text
     */
    std::string decodeText(const Alphabet<S>& sigma) const {
        std::string text;
        text.resize(tSize);

        for (uint64_t i = 0; i < tSize; i++) {
            text[i] = sigma.i2c((*this)[i]);
        }

        return text;
    }

    /**
     * Operator overloading, gets the characterIndex (according to the used
     * alphabet) of the character that was present at index index in the
     * original text
     * @param index the index to find the character of in the original text
     */
    uint64_t operator[](const uint64_t index) const {
        const uint64_t w = (index * B) / 64;
        const uint64_t b = (index * B) % 64;
        uint64_t bits = encodedText[w] << b;
        if (b + B > 64) {
            bits |= encodedText[w + 1] >> (64 - b);
        }
        return bits >> (64 - B);
    }

    // ----------------------------------------------------------------------------
    // I/O operations
    // ----------------------------------------------------------------------------

    /**
     * Write encoded text to disk
     * @param filename File name
     */
    void write(const std::string& filename) {
        std::ofstream ofs(filename, std::ios::binary);
        if (!ofs)
            throw std::runtime_error("Cannot open file: " + filename);

        ofs.write((char*)&tSize, sizeof(size_t));
        size_t vectorSize = encodedText.size();
        ofs.write((char*)&vectorSize, sizeof(size_t));
        ofs.write((char*)encodedText.data(),
                  encodedText.size() * sizeof(uint64_t));
        closeIndexFile(ofs, filename);
    }

    // The mapper derives LF symbols from the rank data. Check both header
    // fields and the exact size of the legacy file without loading its payload.
    static bool hasExpectedLayout(const std::string& filename, size_t length) {
        std::ifstream in(filename, std::ios::binary);
        size_t symbols, words;
        if (!in.read(reinterpret_cast<char*>(&symbols), sizeof(symbols)) ||
            symbols != length ||
            !in.read(reinterpret_cast<char*>(&words), sizeof(words)) ||
            words != wordCount(length)) {
            return false;
        }
        const std::streamoff bytes =
            2 * sizeof(size_t) + words * sizeof(uint64_t);
        return in.seekg(0, std::ios::end) && in.tellg() == bytes;
    }
};

#endif
