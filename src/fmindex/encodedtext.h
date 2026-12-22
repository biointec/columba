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
    // the number of bits per character
#if !defined(__clang__)
    static // clang complains about static const based on S
#endif
        const uint64_t B = ceil(log2(S));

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
     * Default constructor
     */
    EncodedText() {
    }

    /**
     * Constructor: encodes the text given the alphabet
     * @param sigma the alphabet to use
     * @param text the text to encode
     */
    EncodedText(const Alphabet<S>& sigma, const std::string& text)
        : tSize(text.size()) {
        encodedText.resize(((text.size() * B) / 64) + 1);

        for (uint64_t i = 0; i < text.size(); i++) {
            encodeLetter(sigma.c2i(text[i]), i);
        }
    }

    /**
     * Constructor for a text filled with first character of alphabet (= symbol
     * with only 0 bits)
     * @param size the size of the text
     */
    EncodedText(const uint64_t size) : tSize(size) {
        encodedText.resize(((size * B) / 64) + 1);
    }

    // ----------------------------------------------------------------------------
    // DECODING: convert symbol index to character
    // ----------------------------------------------------------------------------

    /**
     * Gets the letter at index in the text
     * @param sigma the alphabet
     * @param index the index in the text
     * @returns a char which contains the character at index index in the
     * original text according to the passed alphabet
     */
    char decodeLetter(const Alphabet<S>& sigma, const uint64_t index) const {
        return sigma.i2c(getEncodedLetter(index));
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
            text[i] = decodeLetter(sigma, i);
        }

        return text;
    }

    std::string getDecodedSubstring(const Alphabet<S>& sigma, size_t start,
                                    size_t length) const {
        // Ensure that the start and length are within the bounds of the text
        assert(start < tSize);
        assert(start + length <= tSize);

        // Create a string of the appropriate size
        std::string substring(length, '\0');

        // Use a pointer to directly access the string's data and avoid boundary
        // checks
        char* data = &substring[0];

        // Use a single loop to decode the substring
        for (size_t i = 0; i < length; ++i) {
            data[i] = decodeLetter(sigma, start + i);
        }

        return substring;
    }

    // ----------------------------------------------------------------------------
    // ACCESS OPERATIONS
    // ----------------------------------------------------------------------------

    /**
     * @returns the size (in characters) of the original text
     */
    size_t size() const {
        return tSize;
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

    void set(const uint64_t index, const uint64_t charIndex) {
        encodeLetter(charIndex, index);
    }

    /**
     * Gets the characterIndex (according to the used
     * alphabet) of the character that was present at index index in the
     * original text
     * @param index the index to find the character of in the original text
     */
    uint64_t getEncodedLetter(const uint64_t index) const {
        return operator[](index);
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

    /**
     * Load encoded text from disk
     * @param filename File name
     */
    bool read(const std::string& filename) {
        std::ifstream ifs(filename, std::ios::binary);
        if (!ifs)
            return false;
        try {
            ifs.read((char*)&tSize, sizeof(size_t));
            size_t vectorSize;
            ifs.read((char*)&vectorSize, sizeof(size_t));
            encodedText.resize(vectorSize);
            ifs.read((char*)&encodedText[0],
                     encodedText.size() * sizeof(uint64_t));
        } catch (...) {
            throw std::runtime_error("Problem reading encoded file: " +
                                     filename + "\nIs it correctly encoded?");
        }
        return true;
    }

    void clear() {
        encodedText.clear();
        tSize = 0;
    }

    void resize(const size_t size) {
        tSize = size;
        encodedText.resize(((size * B) / 64) + 1);
    }
};

#endif
