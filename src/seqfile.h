/******************************************************************************
 *   Copyright (C) 2014 - 2021 Jan Fostier (jan.fostier@ugent.be)             *
 *   This file is part of Detox                                               *
 *                                                                            *
 *   This program is free software; you can redistribute it and/or modify     *
 *   it under the terms of the GNU Affero General Public License as published *
 *   by the Free Software Foundation; either version 3 of the License, or     *
 *   (at your option) any later version.                                      *
 *                                                                            *
 *   This program is distributed in the hope that it will be useful,          *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of           *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            *
 *   GNU General Public License for more details.                             *
 *                                                                            *
 *   You should have received a copy of the GNU Affero General Public License *
 *   along with this program; if not, see <https://www.gnu.org/licenses/>.    *
 ******************************************************************************/

#ifndef READFILE_H
#define READFILE_H

#include <cctype>  // for tolower
#include <cstdio>  // for fgetc, feof, fgets, fputc, fputs, ungetc, NULL, FILE
#include <cstdlib> // for free, malloc
#include <fstream> // for ostream
#include <stdexcept> // for runtime_error
#include <string>  // for string

#ifdef HAVE_ZLIB
#include "zlib.h" // for gzeof, gzgets, gzputc, gzungetc, gzwrite, gzgetc
#ifdef _WIN32
#include <io.h>
#include <sys/stat.h>
#include <sys/types.h>
#define stat _stat64 // Use _stat64 for large files on Windows
#else
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#endif // _WIN32

#endif // HAVE_ZLIB

// ============================================================================
// ENUM TYPES
// ============================================================================

typedef enum { READ, WRITE } ReadFileMode;
typedef enum {
    FASTQ,
    FASTQ_GZ,
    FASTA,
    FASTA_GZ,
    SAM,
    SAM_GZ,
    RHS, // read hit summary
    RHS_GZ,
    UNKNOWN_FT
} FileType;

std::ostream& operator<<(std::ostream& out, const FileType& fileType);

std::pair<FileType, std::string> getFileType(const std::string& fn);

inline FileType getOutputFileType(std::string path) {
    for (char& c : path)
        c = std::tolower(static_cast<unsigned char>(c));

    const bool gzip = path.size() >= 3 && path.substr(path.size() - 3) == ".gz";
    if (gzip)
        path.resize(path.size() - 3);
    if (path.size() < 4)
        return UNKNOWN_FT;

    const auto ext = path.substr(path.size() - 4);
    if (ext == ".sam")
        return gzip ? SAM_GZ : SAM;
    if (ext == ".rhs")
        return gzip ? RHS_GZ : RHS;
    return UNKNOWN_FT;
}

// ============================================================================
// READFILE HANDLER
// ============================================================================

/**
 * Abstract class for reading files
 */
class ReadFileHandler {

  protected:
    ReadFileMode mode;

  public:
    /**
     * Virtual destructor for your convenience
     */
    virtual ~ReadFileHandler(){};

    /**
     * Open a file with a given filename
     * @param filename File to open
     * @param mode Read (default) or write
     */
    virtual void open(const std::string& filename,
                      ReadFileMode mode = READ) = 0;

    // Take ownership of an exclusively created output descriptor on success.
    virtual bool openOutput(int fd) = 0;

    /**
     * Check if the input is still valid
     * @return True of false
     */
    virtual bool good() = 0;

    /**
     * Read a line from file
     * @return Pointer to an internal buffer containing the line
     */
    virtual void getLine(std::string& line) = 0;

    /**
     * Write a line to file
     * @param line String to write
     */
    virtual void writeLine(const std::string& line) = 0;

    /**
     * Write a character to file
     * @param c Character to write
     */
    virtual void writeChar(char c) = 0;

    /**
     * Peek at the next character in the stream
     * @return The character
     */
    virtual int peekCharacter() = 0;

    /**
     * Get one character from the stream
     * @return The character
     */
    virtual int getCharacter() = 0;

    /**
     * Close the file
     */
    virtual void close() = 0;

    /**
     * Reset the input file
     */
    virtual void reset() = 0;

    /**
     * Estimate the size of an ASCII file
     * @param filename File to estimate
     * @return Estimated size
     */
    virtual size_t estimateASCIISize(const std::string& filename) const = 0;
};

// ============================================================================
// REGULAR READFILE HANDLER
// ============================================================================

/**
 * Read file handler for regular files
 */
class RegularReadFileHandler : public ReadFileHandler {

  protected:
    std::string filename;
    void checkReadError() const {
        if (ferror(fh))
            throw std::runtime_error("Failed to read input " + filename);
    }

    FILE* fh = nullptr;       // file handler
    const int bufSize = 1024; // buffer size
    char* buffer;             // buffer

  public:
    RegularReadFileHandler() {
        buffer = (char*)malloc(bufSize * sizeof(char));
    }

    /**
     * Virtual destructor for you convenience
     */
    ~RegularReadFileHandler() {
        if (fh)
            fclose(fh);
        free(buffer);
    }

    /**
     * Open a file with a given filename
     * @param filename File to open
     * @param mode Read (default) or write
     */
    void open(const std::string& filename, ReadFileMode mode = READ) override;
    bool openOutput(int fd) override;

    /**
     * Check if the input is still valid
     * @return True of false
     */
    bool good() override {
        return !feof(fh);
    }

    /**
     * Read a line from file
     */
    void getLine(std::string& line) override {
        line.clear();

        while (fgets(buffer, bufSize, fh) != NULL) {
            if (!buffer[0])
                throw std::runtime_error("Invalid input data in " + filename);
            line.append(buffer);
            if (line.back() == '\n')
                break;
        }
        checkReadError();
    }

    /**
     * Write a line to file
     * @param line String to write
     */
    void writeLine(const std::string& line) override {
        if (fputs(line.c_str(), fh) == EOF)
            throw std::runtime_error("Failed to write output");
    }

    /**
     * Write a character to file
     * @param c Character to write
     */
    void writeChar(char c) override {
        if (fputc(c, fh) == EOF)
            throw std::runtime_error("Failed to write output");
    }

    /**
     * Peek at the next character in the stream
     * @return The character
     */
    int peekCharacter() override {
        const int c = getCharacter();
        if (c != EOF && ungetc(c, fh) == EOF)
            throw std::runtime_error("Cannot peek at input " + filename);
        return c;
    }

    /**
     * Get one character from the stream
     * @return The character
     */
    int getCharacter() override {
        const int c = fgetc(fh);
        if (c == EOF)
            checkReadError();
        return c;
    }

    /**
     * Close the file
     */
    void close() override;

    /**
     * Reset the input file
     */
    void reset() override;

    /**
     * Estimate the size of an ASCII file
     * @param filename File to estimate
     * @return Estimated size
     */
    size_t estimateASCIISize(const std::string& filename) const override {
        std::ifstream file(
            filename,
            std::ios::binary |
                std::ios::ate); // Open in binary mode, move to the end
        if (!file.is_open()) {
            throw std::runtime_error("Error: Could not open file " +
                                     filename); // Throw an error if
                                                // the file couldn't be
                                                // opened
        }

        std::streampos fileSize = file.tellg(); // Get file size

        if (fileSize == -1) {
            throw std::runtime_error("Error: Could not open file " +
                                     filename); // Throw an error if
                                                // the file couldn't be
                                                // opened
        }

        return static_cast<size_t>(
            fileSize); // Cast to size_t and return the result
    }
};

// ============================================================================
// GZIPPED READFILE HANDLER
// ============================================================================

#ifdef HAVE_ZLIB

/**
 * Read file handler for gzipped files
 */
class GZipReadFileHandler : public ReadFileHandler {

  protected:
    gzFile ifs = Z_NULL;      // gzipped input file stream
    std::string filename;
    void checkReadError() const;
    const int bufSize = 1024; // buffer size
    char* buffer;             // buffer

  public:
    /**
     * Default constructor
     */
    GZipReadFileHandler() {
        buffer = (char*)malloc(bufSize * sizeof(char));
    }

    /**
     * Destructor
     */
    ~GZipReadFileHandler() {
        if (ifs)
            gzclose(ifs);
        free(buffer);
    }

    /**
     * Open a file with a given filename
     * @param filename File to open
     * @param mode Read (default) of write
     * @return True upon success, false otherwise
     */
    void open(const std::string& filename, ReadFileMode mode) override;
    bool openOutput(int fd) override;

    /**
     * Check if the input is still valid
     * @return True of false
     */
    bool good() override {
        return !gzeof(ifs);
    }

    void getLine(std::string& line) override {
        line.clear();

        while (gzgets(ifs, buffer, bufSize) != NULL) {
            if (!buffer[0])
                throw std::runtime_error("Invalid input data in " + filename);
            line.append(buffer);
            if (line.back() == '\n')
                return;
        }
        checkReadError();
    }

    /**
     * Write a line to file
     * @param line String to write
     */
    void writeLine(const std::string& line) override {
        const int written = gzwrite(ifs, line.data(), line.size());
        if (written < 0 || static_cast<size_t>(written) != line.size())
            throw std::runtime_error("Failed to write gzip output");
    }

    /**
     * Write a character to file
     * @param c Character to write
     */
    void writeChar(char c) override {
        if (gzputc(ifs, c) == -1)
            throw std::runtime_error("Failed to write gzip output");
    }

    /**
     * Peek at the next character in the stream
     * @return The character
     */
    int peekCharacter() override {
        const int c = gzgetc(ifs);
        if (c == -1)
            checkReadError();
        else
            gzungetc(c, ifs);
        return c;
    }

    /**
     * Get one character from the stream
     * @return The character
     */
    int getCharacter() override {
        const int c = gzgetc(ifs);
        if (c == -1)
            checkReadError();
        return c;
    }

    /**
     * Close the file
     */
    void close() override;

    /**
     * Reset the input file
     */
    void reset() override;

    /**
     * Estimate the size of an ASCII file
     * @param filename File to estimate
     * @return Estimated size
     */
    size_t estimateASCIISize(const std::string& filename) const override {
        struct stat st;
        if (stat(filename.c_str(), &st) != 0) {
            // If we can't get the file size, return 0 as an error
            return 0;
        }

        // Get compressed file size (in bytes)
        size_t compressedSize = st.st_size;

        // Optimistic compression ratio for safety
        double compressionRatio = 5.0;

        // Estimate uncompressed size (in bytes, each byte corresponds to an
        // ASCII character)
        size_t estimatedUncompressedSize =
            static_cast<size_t>(compressedSize * compressionRatio);

        return estimatedUncompressedSize;
    }
};

#endif

// ============================================================================
// SEQUENCE FILE
// ============================================================================

/**
 * Class that represents a sequence file
 */
class SeqFile {

  protected:
    ReadFileHandler* rfHandler; // read file handler
    std::string filename;       // filename

  public:
    /**
     * Default constructor
     * @param gzipped True if the file is gzipped
     */
    SeqFile(bool gzipped);

    /**
     * Destructor
     */
    virtual ~SeqFile() {
        delete rfHandler;
    }

    /**
     * Open a file
     * @param filename File to open
     * @param mode READ or WRITE
     */
    void open(const std::string& filename, ReadFileMode mode = READ) {
        rfHandler->open(filename, mode);
        this->filename = filename;
    }

    bool openOutput(int fd) {
        return rfHandler->openOutput(fd);
    }

    /**
     * Read a line without its LF or CRLF terminator.
     * @param line Line that was read (empty if failed)
     */
    void getLine(std::string& line) {
        rfHandler->getLine(line);
        if (!line.empty() && line.back() == '\n') {
            line.pop_back();
            if (!line.empty() && line.back() == '\r')
                line.pop_back();
        }
    }

    /**
     * Write a line to file
     * @param line String to write
     */
    void writeLine(const std::string& line) {
        rfHandler->writeLine(line);
    }

    /**
     * Write a character to file
     * @param c Character to write
     */
    void writeChar(char c) {
        rfHandler->writeChar(c);
    }

    /**
     * Peek at the next character in the stream
     * @return The character
     */
    int peekCharacter() {
        return rfHandler->peekCharacter();
    }

    /**
     * Get one character from the stream
     * @return The character
     */
    int getCharacter() {
        return rfHandler->getCharacter();
    }

    /**
     * Check if the input is still valid
     * @return True of false
     */
    bool good() {
        return rfHandler->good();
    }

    /**
     * Reset file to starting position
     */
    void reset() {
        rfHandler->reset();
    }

    /**
     * Close a read file
     */
    void close() {
        rfHandler->close();
    }

    std::string getFileName() const {
        return filename;
    }

    size_t estimateASCIISize() {
        return rfHandler->estimateASCIISize(filename);
    }
};

// Compare file identities so a symlink or hard link cannot disguise an input.
bool sameFile(const std::string& a, const std::string& b);

// Publish regular files only after both input and output have closed cleanly.
class OutputDestination {
    std::string destination;
    std::string temporary;

  public:
    explicit OutputDestination(const std::string& path) : destination(path) {}
    OutputDestination(const OutputDestination&) = delete;
    OutputDestination& operator=(const OutputDestination&) = delete;
    ~OutputDestination();

    void open(SeqFile& stream);
    void commit();
};

#endif
