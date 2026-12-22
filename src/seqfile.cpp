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

#include "seqfile.h"
#include <algorithm>
#include <cerrno>
#include <fcntl.h>
#include <random>
#include <sys/stat.h>
#include <unordered_map>
#ifdef _WIN32
#include <io.h>
#include <windows.h>
#else
#include <unistd.h>
#endif

#ifdef HAVE_ZLIB
#include "zlib.h" // for gzeof, gzgets, gzputc, gzungetc, gzwrite, gzgetc
#endif

using namespace std;

// ============================================================================
// FILETYPE FUNCTIONS
// ============================================================================

pair<FileType, string> getFileType(const string& fn) {
    // Map of extensions to file types
    static const unordered_map<string, FileType> extensionMap = {
        {".fa", FileType::FASTA},          {".fna", FileType::FASTA},
        {".fasta", FileType::FASTA},       {".fa.gz", FileType::FASTA_GZ},
        {".fna.gz", FileType::FASTA_GZ},   {".fasta.gz", FileType::FASTA_GZ},
        {".fq", FileType::FASTQ},          {".fastq", FileType::FASTQ},
        {".fnq", FileType::FASTQ},         {".fq.gz", FileType::FASTQ_GZ},
        {".fastq.gz", FileType::FASTQ_GZ}, {".fnq.gz", FileType::FASTQ_GZ}};

    // Convert the filename to lowercase
    string lowerFn = fn;
    transform(lowerFn.begin(), lowerFn.end(), lowerFn.begin(), ::tolower);

    for (unordered_map<string, FileType>::const_iterator it =
             extensionMap.begin();
         it != extensionMap.end(); ++it) {
        const auto& extension = it->first;
        const auto& type = it->second;

        // Check if the filename ends with the current extension
        if (lowerFn.size() >= extension.size() &&
            lowerFn.compare(lowerFn.size() - extension.size(), extension.size(),
                            extension) == 0) {
            // Extract the basename by removing the extension
            string basename = fn.substr(0, fn.size() - extension.size());
            return make_pair(type, basename);
        }
    }

    // If no matching extension is found, return UNKNOWN file type with the
    // original filename
    return make_pair(FileType::UNKNOWN_FT, fn);
}

std::ostream& operator<<(std::ostream& out, const FileType& fileType) {
    switch (fileType) {
    case FASTQ:
        out << "fastq";
        break;
    case FASTQ_GZ:
        out << "fastq.gz";
        break;
    case SAM:
        out << "sam";
        break;
    case SAM_GZ:
        out << "sam.gz";
        break;
    case FASTA:
        out << "fasta";
        break;
    case FASTA_GZ:
        out << "fasta.gz";
        break;
    case RHS:
        out << "rhs";
        break;
    case RHS_GZ:
        out << "rhs.gz";
        break;
    case UNKNOWN_FT:
        out << "unknown";
        break;
    }

    return out;
}

// ============================================================================
// REGULAR READFILE HANDLER
// ============================================================================

void RegularReadFileHandler::open(const string& filename, ReadFileMode mode) {
    this->mode = mode;
    this->filename = filename;
    if (mode == READ)
        fh = fopen(filename.c_str(), "r");
    else
        fh = fopen(filename.c_str(), "w");
    if (!fh)
        throw runtime_error("Cannot open file " + filename);
}

bool RegularReadFileHandler::openOutput(int fd) {
    mode = WRITE;
    fh = fdopen(fd, "w");
    return fh != nullptr;
}

void RegularReadFileHandler::reset() {
    if (mode == READ)
        fseek(fh, 0, SEEK_SET);
}

void RegularReadFileHandler::close() {
    const int result = fclose(fh);
    fh = nullptr;
    if (result != 0)
        throw runtime_error(mode == WRITE ? "Failed to close output"
                                          : "Failed to close input " + filename);
}

// ============================================================================
// GZIPPED READFILE HANDLER
// ============================================================================

#ifdef HAVE_ZLIB

void GZipReadFileHandler::open(const std::string& filename, ReadFileMode mode) {
    this->mode = mode;
    this->filename = filename;
    const char* m = (mode == READ) ? "r" : "w";
    ifs = gzopen(filename.c_str(), m);
    if (!ifs)
        throw runtime_error("Cannot open gzip file " + filename);
}

bool GZipReadFileHandler::openOutput(int fd) {
    mode = WRITE;
    ifs = gzdopen(fd, "wb");
    return ifs != Z_NULL;
}

void GZipReadFileHandler::checkReadError() const {
    int status;
    const char* message = gzerror(ifs, &status);
    if (status != Z_OK)
        throw runtime_error("Failed to read gzip input " + filename + ": " +
                            (message ? message : "unknown gzip error"));
}

void GZipReadFileHandler::reset() {
    gzrewind(ifs);
}

void GZipReadFileHandler::close() {
    const int result = gzclose(ifs);
    ifs = Z_NULL;
    // zlib can defer an incomplete stream error until close.
    if (result != Z_OK)
        throw runtime_error(mode == WRITE ? "Failed to close gzip output"
                                          : "Incomplete gzip input " + filename);
}

#endif

// ============================================================================
// SEQUENCE FILE
// ============================================================================

SeqFile::SeqFile(bool gzipped) : rfHandler(NULL) {
#ifndef HAVE_ZLIB
    if (gzipped)
        throw ios_base::failure("Software was compiled without "
                                "zlib support");
    rfHandler = new RegularReadFileHandler();
#else
    if (gzipped)
        rfHandler = new GZipReadFileHandler();
    else
        rfHandler = new RegularReadFileHandler();
#endif
}

bool sameFile(const string& a, const string& b) {
    if (a.empty() || b.empty())
        return false;
    if (a == b)
        return true;
#ifdef _WIN32
    auto identify = [](const string& path, BY_HANDLE_FILE_INFORMATION& info) {
        HANDLE file = CreateFileA(path.c_str(), 0, FILE_SHARE_READ | FILE_SHARE_WRITE |
                                  FILE_SHARE_DELETE, nullptr, OPEN_EXISTING, 0, nullptr);
        if (file == INVALID_HANDLE_VALUE)
            return false;
        const bool ok = GetFileInformationByHandle(file, &info);
        CloseHandle(file);
        return ok;
    };
    BY_HANDLE_FILE_INFORMATION x, y;
    return identify(a, x) && identify(b, y) &&
           x.dwVolumeSerialNumber == y.dwVolumeSerialNumber &&
           x.nFileIndexHigh == y.nFileIndexHigh && x.nFileIndexLow == y.nFileIndexLow;
#else
    struct stat x, y;
    return stat(a.c_str(), &x) == 0 && stat(b.c_str(), &y) == 0 &&
           x.st_dev == y.st_dev && x.st_ino == y.st_ino;
#endif
}

OutputDestination::~OutputDestination() {
    if (!temporary.empty())
        std::remove(temporary.c_str());
}

void OutputDestination::open(SeqFile& stream) {
    // Keep streams such as named pipes and devices connected to their readers.
    // For ordinary files, create the temporary sibling on the same filesystem.
    int permissions = 0666;
#ifdef _WIN32
    const auto slash = destination.find_last_of("/\\");
    const DWORD attributes = GetFileAttributesA(destination.c_str());
    if (attributes != INVALID_FILE_ATTRIBUTES &&
        (attributes & (FILE_ATTRIBUTE_DIRECTORY | FILE_ATTRIBUTE_READONLY |
                       FILE_ATTRIBUTE_REPARSE_POINT)))
        throw runtime_error("Cannot replace output " + destination);
#else
    struct stat info;
    if (stat(destination.c_str(), &info) == 0) {
        if (!S_ISREG(info.st_mode)) {
            stream.open(destination, WRITE);
            return;
        }
        if (access(destination.c_str(), W_OK) != 0)
            throw runtime_error("Cannot write output " + destination);
        permissions = info.st_mode & 0777;
        // Follow an existing symlink instead of replacing the link itself.
        char* target = realpath(destination.c_str(), nullptr);
        if (!target)
            throw runtime_error("Cannot resolve output " + destination);
        destination = target;
        free(target);
    } else if (errno != ENOENT || lstat(destination.c_str(), &info) == 0) {
        // This includes dangling symlinks.
        throw runtime_error("Cannot inspect output " + destination);
    }
    const auto slash = destination.rfind('/');
#endif

    string candidate = destination.substr(0, slash + 1) + ".columba.tmp." +
                       to_string(random_device{}());
    int flags = O_CREAT | O_EXCL | O_WRONLY;
#ifdef _WIN32
    flags |= O_BINARY;
#endif
    const int fd = ::open(candidate.c_str(), flags, permissions);
    if (fd < 0)
        throw runtime_error("Cannot create temporary output for " + destination);
    temporary.swap(candidate);
    if (!stream.openOutput(fd)) {
        ::close(fd);
        throw runtime_error("Cannot open output " + destination);
    }
}

void OutputDestination::commit() {
    if (temporary.empty())
        return;
#ifdef _WIN32
    if (!MoveFileExA(temporary.c_str(), destination.c_str(),
                     MOVEFILE_REPLACE_EXISTING))
#else
    if (std::rename(temporary.c_str(), destination.c_str()) != 0)
#endif
        throw runtime_error("Cannot replace output " + destination);
    temporary.clear();
}
