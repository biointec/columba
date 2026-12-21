#include "../src/fmindex/encodedtext.h"

int main() {
    const std::string symbols = "$ACGT";
    const Alphabet<5> alphabet(symbols);
    // Three-bit symbols start at every bit offset in a 64-symbol cycle.
    // Vary the length to exercise every possible final word boundary.
    std::string text;
    for (size_t i = 0; i < 128; ++i) {
        text += symbols[i % symbols.size()];
        const EncodedText<5> packed(alphabet, text);
        if (packed.decodeText(alphabet) != text)
            return 1;
    }
}
