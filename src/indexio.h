#ifndef COLUMBA_INDEX_IO_H
#define COLUMBA_INDEX_IO_H

#include <fstream>
#include <stdexcept>
#include <string>

// A buffered write can fail for the first time during close. Check both
// earlier stream errors and the final flush before reporting success.
inline void closeIndexFile(std::ofstream& stream, const std::string& path) {
    stream.close();
    if (!stream)
        throw std::runtime_error("Failed to write index file " + path);
}

// EOF is expected only after every required byte was read successfully.
inline bool completeIndexFile(std::ifstream& stream) {
    return stream.good() && stream.peek() == std::ifstream::traits_type::eof() &&
           stream.eof() && !stream.bad();
}

#endif
