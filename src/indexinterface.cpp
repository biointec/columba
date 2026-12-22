/******************************************************************************
 *  Columba: Approximate Pattern Matching using Search Schemes                *
 *  Copyright (C) 2020-2022 - Luca Renders <luca.renders@ugent.be> and        *
 *                            Lore Depuydt <lore.depuydt@ugent.be> and        *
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
#include "indexinterface.h"
#include "definitions.h"
#include "indexhelpers.h"
#include "indexio.h"
#include "logger.h"

#include "search.h" // for Search

#include <algorithm>
#include <assert.h>                 // for assert
#include <cstdlib>
#include <cstring>
#include <cstdint>                  // for uint16_t
#include <fmt/format.h>             // for fmt::to_string
#include <fstream>                  // for operator<<, ifstream, basic_ostream
#include <iterator>                 // for distance
#include <limits>                   // for numeric_limits
#include <memory>                   // for allocator_traits<>::value_type
#include <parallel_hashmap/phmap.h> // phmap::parallel_flat_hash_map
#include <stdexcept>                // for runtime_error
#include <type_traits>              // for __strip_reference_wrapper<>::__type

#ifndef RUN_LENGTH_COMPRESSION
#include <fmt/core.h> // for fmt::format
#endif                // not RUN_LENGTH_COMPRESSION

#ifdef _WIN32 // Windows specific headers
#include <windows.h>
#else // Unix-like system headers
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

using namespace std;

// ============================================================================
// CLASS IndexInterface
// ============================================================================

thread_local Direction IndexInterface::dir = BACKWARD;
thread_local ExtraCharPtr IndexInterface::extraChar;

thread_local vector<vector<FMPosExt>> IndexInterface::stacks;
thread_local vector<BitParallelED64> IndexInterface::matrices;
thread_local vector<BitParallelED128> IndexInterface::matrices128;

thread_local Strand IndexInterface::strand = FORWARD_STRAND;
thread_local PairStatus IndexInterface::pairStatus = FIRST_IN_PAIR;

thread_local vector<BitParallelED128> IndexInterface::fullReadMatrices128(4);
thread_local BitParallelED128* IndexInterface::fullReadMatrix128;

thread_local vector<BitParallelED64> IndexInterface::fullReadMatrices(4);
thread_local BitParallelED64* IndexInterface::fullReadMatrix;

// ----------------------------------------------------------------------------
// PREPROCESSING ROUTINES
// ----------------------------------------------------------------------------

void IndexInterface::readMetaAndCounts(const string& baseFile, bool verbose) {
    logger.logDeveloper("Reading meta and counts");
    // Open the meta file
    ifstream ifs(baseFile + ".meta");
    if (ifs) {
        // Read the build tag
        length_t tag;
        if (!(ifs >> tag))
            throw runtime_error("Invalid build tag in " + baseFile + ".meta");
        if (tag < COLUMBA_BUILD_INDEX_TAG) {
            logger.logWarning(
                "The index was built with an older version of columba_build. "
                "Proceed with caution or re-build the index.");
        } else if (tag > COLUMBA_BUILD_INDEX_TAG) {
            logger.logDeveloper(
                "The index was built with a newer version of columba_build. "
                "Proceed with caution or re-build the index.");
        }
        // read the compiled info
        size_t build_length_t_size;
        if (!(ifs >> build_length_t_size))
            throw runtime_error("Invalid position size in " + baseFile + ".meta");
        if (build_length_t_size != sizeof(length_t)) {
            size_t thisSize = sizeof(length_t) * 8;
            build_length_t_size *= 8;
            throw runtime_error(
                "The index was built with a compiled version that uses " +
                to_string(build_length_t_size) +
                "-bit numbers, while the current programme was compiled "
                "using " +
                to_string(thisSize) +
                "-bit numbers. Recompile the programme with the correct "
                "THIRTY_TWO flag set or rebuild the index.");
        }

        // read the flavor
        string flavour;
        if (!(ifs >> flavour))
            throw runtime_error("Invalid flavour in " + baseFile + ".meta");
        if (flavour != COLUMBA_FLAVOUR) {
            throw runtime_error(
                "The index was built with a different flavor of Columba. "
                "\n\tCurrent flavor: " +
                fmt::to_string(COLUMBA_FLAVOUR) +
                "\n\tIndex flavor: " + fmt::to_string(flavour) +
                "\n\tRecompile the programme with the correct flavor or "
                "re-build the index.");
        }

    } else {
        logger.logWarning(
            "The index was built with an older version of columba_build or "
            "the meta data is missing! "
            "Proceed with caution or re-build the index.");
    }

    stringstream ss;
    if (verbose) {
        ss << "Reading " << baseFile << ".cct"
           << "...";
        logger.logInfo(ss);
    }

    // Read the counts table
    vector<length_t> charCounts(256, 0);
    if (!readArray(baseFile + ".cct", charCounts)) {
        throw runtime_error("Cannot open file: " + baseFile + ".cct");
    }

    if (charCounts.size() != 256 || charCounts['$'] != 1)
        throw runtime_error("Invalid character counts in " + baseFile + ".cct");

    length_t cumCount = 0; // Cumulative character counts
    for (size_t i = 0; i < charCounts.size(); i++) {
        if (charCounts[i] == 0)
            continue;
        if (counts.size() >= ALPHABET ||
            charCounts[i] > numeric_limits<length_t>::max() - cumCount)
            throw runtime_error("Invalid character counts in " + baseFile + ".cct");
        counts.push_back(cumCount);
        cumCount += charCounts[i];
    }
    textLength = cumCount;
    sigma = Alphabet<ALPHABET>(charCounts);
}

void IndexInterface::readSequenceNamesAndPositions(const string& baseFN,
                                                   bool verbose) {
    stringstream ss;
    if (verbose) {
        ss << "Reading " << baseFile << ".pos...";
        logger.logInfo(ss);
    }
    // read the start positions
    if (!readArray(baseFile + ".pos", startPos)) {
        throw runtime_error("Cannot open file: " + baseFile +
                            ".pos\nIs the "
                            "reference index outdated?");
    }

    if (startPos.size() < 2 || startPos.front() != 0 ||
        startPos.back() != textLength - 1 ||
        adjacent_find(startPos.begin(), startPos.end(),
                      greater_equal<length_t>()) != startPos.end())
        throw runtime_error("Invalid sequence positions in " + baseFile + ".pos");

    if (verbose) {
        ss << "Reading " << baseFile << ".sna...";
        logger.logInfo(ss);
    }
    {
        seqNames.reserve(startPos.size());
        ifstream ifs(baseFile + ".sna", ios::binary | ios::ate);
        if (!ifs) {
            throw runtime_error("Cannot open file: " + baseFile +
                                ".sna\nIs the reference index outdated?");
        }

        // The last position marks the end of the final sequence.
        size_t remaining = ifs.tellg();
        ifs.seekg(0);
        for (size_t i = 1; i < startPos.size(); ++i) {
            size_t len;
            if (!ifs.read(reinterpret_cast<char*>(&len), sizeof(len)) ||
                !len || len > remaining - sizeof(len)) {
                throw runtime_error("Invalid name length in " + baseFile + ".sna");
            }
            seqNames.emplace_back(len, ' ');
            if (!ifs.read(&seqNames.back()[0], len)) {
                throw runtime_error("Incomplete name in " + baseFile + ".sna");
            }
            remaining -= sizeof(len) + len;
        }
        if (remaining) {
            throw runtime_error("Unexpected extra data in " + baseFile + ".sna");
        }
    }

    // read the first seqID per file (.fsid)
    if (verbose) {
        ss << "Reading " << baseFile << ".fsid...";
        logger.logInfo(ss);
    }
    {
        if (!readArray(baseFile + ".fsid", firstSeqIDPerFile)) {
            throw runtime_error("Cannot open file: " + baseFile +
                                ".fsid\nIs the reference index outdated?");
        }
        if (firstSeqIDPerFile.empty() || firstSeqIDPerFile.front() != 0 ||
            firstSeqIDPerFile.back() >= seqNames.size() ||
            adjacent_find(firstSeqIDPerFile.begin(), firstSeqIDPerFile.end(),
                          greater_equal<length_t>()) != firstSeqIDPerFile.end())
            throw runtime_error("Invalid file boundaries in " + baseFile + ".fsid");
    }
}

string IndexInterface::readSamHeader() const {
    const string path = baseFile + ".headerSN.bin";
    ifstream input(path, ios::binary);
    if (!input)
        throw runtime_error("Unable to open the header file " + path);

    string header, line;
    for (size_t i = 0; i < seqNames.size(); ++i) {
        const auto length = startPos[i + 1] - startPos[i];
        if (!getline(input, line) || input.eof() ||
            line != "@SQ\tSN:" + seqNames[i] + "\tLN:" + to_string(length))
            throw runtime_error("Incomplete or inconsistent SAM header in " + path);
        header += line;
        header += '\n';
    }
    if (!completeIndexFile(input))
        throw runtime_error("Unexpected data in " + path);
    return header;
}

bool IndexInterface::readArray(const string& filename,
                               vector<length_t>& array) {
    // Platform-specific file handling and memory mapping
#ifdef _WIN32
    HANDLE hFile =
        CreateFileA(filename.c_str(), GENERIC_READ, FILE_SHARE_READ, NULL,
                    OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, NULL);
    if (hFile == INVALID_HANDLE_VALUE) {
        // Handle error
        return false;
    }

    LARGE_INTEGER fileSize;
    if (!GetFileSizeEx(hFile, &fileSize)) {
        CloseHandle(hFile);
        return false;
    }

    if (fileSize.QuadPart % sizeof(length_t) != 0) {
        CloseHandle(hFile);
        return false;
    }

    size_t numElements = fileSize.QuadPart / sizeof(length_t);

    HANDLE hMapFile = CreateFileMapping(hFile, NULL, PAGE_READONLY, 0, 0, NULL);
    if (hMapFile == NULL) {
        CloseHandle(hFile);
        return false;
    }

    length_t* data = static_cast<length_t*>(
        MapViewOfFile(hMapFile, FILE_MAP_READ, 0, 0, fileSize.LowPart));
    if (data == NULL) {
        CloseHandle(hMapFile);
        CloseHandle(hFile);
        return false;
    }

    array.assign(data, data + numElements);

    UnmapViewOfFile(data);
    CloseHandle(hMapFile);
    CloseHandle(hFile);

    return true;
#else // Unix-like systems
    int fd = open(filename.c_str(), O_RDONLY);
    if (fd == -1) {
        // Handle error
        return false;
    }

    struct stat sb;
    if (fstat(fd, &sb) == -1) {
        close(fd);
        return false;
    }

    size_t fileSize = sb.st_size;
    if (fileSize % sizeof(length_t) != 0) {
        close(fd);
        return false;
    }

    size_t numElements = fileSize / sizeof(length_t);

    void* mapped = mmap(NULL, fileSize, PROT_READ, MAP_PRIVATE, fd, 0);
    if (mapped == MAP_FAILED) {
        close(fd);
        return false;
    }

    length_t* data = static_cast<length_t*>(mapped);
    try {
        array.assign(data, data + numElements);
    } catch (...) {
        munmap(mapped, fileSize);
        throw;
    }

    munmap(mapped, fileSize);
    close(fd);

    return true;
#endif
}

void IndexInterface::populateTable(bool verbose) {
    if (wordSize == 0) {
        // table only needs to store full range for empty string
        Kmer::setWordSize(0);
        Kmer kmer("");
        table.insert(make_pair(kmer, getCompleteRange()));
        return;
    }
    if (verbose) {
        stringstream ss;
        ss << "Populating FM-range table with " << wordSize << "-mers...";
        logger.logInfo(ss);
    }

    Kmer::setWordSize(wordSize);

    table.reserve(1 << (2 * wordSize)); // 2 << wordSize is 4^wordSize (DNA)
    setDirection(FORWARD, false);       // table must have bidirectional ranges

    string word;
    vector<FMPosExt> stack;
    Counters counters;

    extendFMPos(getEmptyStringFMPos(), stack, counters);
    while (!stack.empty()) {
        auto curr = stack.back();
        stack.pop_back();

        word.resize(curr.getRow());
        word[curr.getRow() - 1] = curr.getCharacter();

        if (curr.getRow() == wordSize) { // max depth reached
            Kmer k(word);
#ifdef RUN_LENGTH_COMPRESSION
            updateRangeSARuns(curr.getRangesMutable());
#endif
            table.insert(make_pair(k, std::move(curr.getRanges())));

        } else // add extra characters
            extendFMPos(curr, stack, counters);
    }
}

// ----------------------------------------------------------------------------
// ROUTINES FOR APPROXIMATE PATTERN MATCHING
// ----------------------------------------------------------------------------
void IndexInterface::goToInTextVerificationEdit(
    const FMPosExt& node, const Search& s, const vector<Substring>& parts,
    Occurrences& occ, Counters& counters, const Substring& pattern,
    length_t idx, IBitParallelED* bpED, const FMOcc& sMatch,
    const vector<FMPosExt>& dOther, const vector<uint16_t>& iOther) {
#ifdef RUN_LENGTH_COMPRESSION
    // function does nothing in case of run-length compression
    return;
#else

    // we need to find the earliest possible position in the text
    // where the pattern could occur. To do this we need to find the highest
    // startDifference with the position in the current node
    length_t st = parts[s.getLowestPartProcessedBefore(idx)].begin();
    length_t startDiff = st + s.getMaxED();

    if (st == 0) {
        startDiff = 0;
    } else if (dir == BACKWARD) {
        length_t row = node.getRow();
        length_t col = bpED->getFirstColumn(row);
        startDiff -= col + bpED->at(row, col);

    } else if (!dOther.empty()) {
        // FORWARD DIRECTION
        // descOther are thus in backwards direction
        startDiff -= dOther.size() - iOther.size() + iOther.back();
    }

    const auto& pos = getBeginPositions(node.getRanges().getRangeSA(),
                                        startDiff, sMatch.getShift());

    inTextVerification(pos, s.getMaxED(), s.getMinED(), occ, counters, pattern,
                       st == 0);
#endif // RUN_LENGTH_COMPRESSION
}

void IndexInterface::recApproxMatchEdit(
    const Search& s, const FMOcc& startMatch, Occurrences& occ,
    const vector<Substring>& parts, Counters& counters, const int& idx,
    const vector<FMPosExt>& descPrevDir, const vector<uint16_t>& initPrevDir,
    const vector<FMPosExt>& descNotPrevDir,
    const vector<uint16_t>& initNotPrevDir) {
    // shortcut Variables
    const Substring& p = parts[s.getPart(idx)];      // this part
    const length_t& maxED = s.getUpperBound(idx);    // maxED for this part
    const Direction& dir = s.getDirection(idx);      // direction
    const bool& dSwitch = s.getDirectionSwitch(idx); // has direction switched?
    auto& stack = stacks[idx];                       // stack for this partition
    size_t matrixIdx = s.getPart(idx) + (dir == BACKWARD) * s.getNumParts();

    // select the correct bit parallel matrix
    IBitParallelED* bpED;
    if (maxED <= BitParallelED64::getMatrixMaxED()) {
        bpED = &matrices[matrixIdx]; // Assuming matrices is of a type
                                     // compatible with IBitParallelED
    } else {
        bpED = &matrices128[matrixIdx]; // Assuming matrices128 is of a type
                                        // compatible with IBitParallelED
    }

    // get the correct initED and descendants based on switch
    const vector<uint16_t>& initEds = dSwitch ? initNotPrevDir : initPrevDir;
    const vector<FMPosExt>& descendants =
        dSwitch ? descNotPrevDir : descPrevDir;
    const vector<uint16_t>& initOther = dSwitch ? initPrevDir : initNotPrevDir;
    const vector<FMPosExt>& descOther = dSwitch ? descPrevDir : descNotPrevDir;

    // set the direction
    setDirection(dir, s.isUnidirectionalBackwards(idx));

    // calculate necessary increase for first column of bandMatrix
    vector<uint32_t> initED;
    if (initEds.empty()) {
        initED = vector<uint32_t>(1, startMatch.getDistance());
    } else {
        uint16_t prevED =
            (dSwitch ? *min_element(initEds.begin(), initEds.end())
                     : initEds[0]);
        uint32_t increase = startMatch.getDistance() - prevED;
        initED = vector<uint32_t>(initEds.size());
        for (size_t i = 0; i < initED.size(); i++) {
            initED[i] = initEds[i] + increase;
        }
    }

    // encode the sequence of this partition in the matrix if this has not been
    // done before
    if (!bpED->sequenceSet())
        bpED->setSequence(p);

    // initialize bit-parallel matrix
    bpED->initializeMatrix(maxED, initED);

#ifdef RUN_LENGTH_COMPRESSION
    // TODO regardless of direction keep a vector that dynamically grows, only
    // when we report do we append the matched of the startMatch and the
    // extensions here..

    std::vector<char> matchStr = startMatch.getMatchedStr();
    // currently we make a copy here, but maybe can be optimized?
    // initialize  cluster
    MatrixMetaInfo cluster(bpED->getSizeOfFinalColumn(), maxED,
                           startMatch.getDepth(), startMatch.getShift(),
                           matchStr);
#else
    // initialize  cluster
    MatrixMetaInfo cluster(bpED->getSizeOfFinalColumn(), maxED,
                           startMatch.getDepth(), startMatch.getShift());

#endif // RUN_LENGTH_COMPRESSION

    if (bpED->inFinalColumn(0)) {
        // the first row is part of the final column of the banded matrix
        // Update the first cell of the cluster with the startMatch and the
        // value found at the pSize'th column of the initialization row the
        // character does not matter as the first cell of a cluster is never
        // a descendant of any of the other cells in the cluster, so this
        // cell will not be reused for the next part of the pattern
        cluster.setValue(0, FMPosExt((char)0, startMatch.getRanges(), 0),
                         bpED->at(0, p.size()));
    }

    // At a reference boundary there may be no DNA extension to finish
    // the cluster. Process the final column before leaving this branch.
    auto extend = [&](const FMPos& pos) {
        const auto pending = stack.size();
        extendFMPos(pos, stack, counters);
        if (stack.size() == pending && bpED->inFinalColumn(pos.getDepth())) {
            goDeeper(cluster, idx + 1, s, parts, occ, counters, descOther,
                     initOther, {});
        }
    };

    if (!descendants.empty()) {
        // fill in the matrix for the descendants

        length_t maxRow = bpED->getNumberOfRows() - 1;

        for (length_t i = 0;
             i < descendants.size() && descendants[i].getDepth() <= maxRow;
             i++) {

            if (branchAndBound(
                    bpED, cluster, descendants[i], s, idx, parts, occ, counters,
                    initOther, descOther,
                    {descendants.begin() + i + 1, descendants.end()})) {
                return;
            }
        }
        if (descendants.back().getDepth() == maxRow) {
            //  no more rows to possibly check
            return;
        }

        // after a switch the ranges of final descendant should be
        // updated
        SARangePair pair =
            dSwitch ? startMatch.getRanges() : descendants.back().getRanges();

        FMPos descPos(pair, descendants.back().getDepth());

        // push children of final descendant
        extend(descPos);

    } else { // get the initial nodes to check
        FMPos startPos(startMatch.getRanges(), 0);
        extend(startPos);
    }

#ifndef RUN_LENGTH_COMPRESSION
    // Variables for in-text verification
    bool idxZero = idx == 0;
    Substring pattern(parts.back(), 0, parts.back().end(), FORWARD);
    length_t inTextSwitchPoint = getSwitchPoint();
#endif // not RUN_LENGTH_COMPRESSION

    while (!stack.empty()) {
        const FMPosExt currentNode = stack.back();
        stack.pop_back();

        if (branchAndBound(bpED, cluster, currentNode, s, idx, parts, occ,
                           counters, initOther, descOther)) {

            continue;
        }

#ifndef RUN_LENGTH_COMPRESSION
        if (currentNode.getRanges().width() <= inTextSwitchPoint && !idxZero) {
            // crossing-over
            goToInTextVerificationEdit(currentNode, s, parts, occ, counters,
                                       pattern, idx, bpED, startMatch,
                                       descOther, initOther);
            continue; // continue with next node
        }
#endif // not  RUN_LENGTH_COMPRESSION
        extend(currentNode);
    }
}

bool IndexInterface::branchAndBound(
    IBitParallelED* bpED, MatrixMetaInfo& cluster, const FMPosExt& currentNode,
    const Search& s, const length_t& idx, const vector<Substring>& parts,
    Occurrences& occ, Counters& counters, const vector<uint16_t>& initOther,
    const vector<FMPosExt>& descOther, const vector<FMPosExt>& remainingDesc) {
    // compute, in a bit-parallel manner, a single row of the ED matrix
    const length_t row = currentNode.getDepth();
    bool validED = bpED->computeRow(row, currentNode.getCharacter());

#ifdef RUN_LENGTH_COMPRESSION
    updateMatchStr(cluster.getMatchedStr(), currentNode.getCharacter(), row,
                   cluster.getStartDepth());

#endif
    // check if we have reached the final column of the matrix
    if (bpED->inFinalColumn(row)) {
        // update the cluster
        length_t clusterIdx = cluster.size() + row - bpED->getNumberOfRows();
        cluster.setValue(clusterIdx, currentNode,
                         bpED->at(row, bpED->getNumberOfCols() - 1));

        if (!validED || bpED->onlyVerticalGapsLeft(row)) {
            // no need to further explore this branch for this part -> go to
            // next part

            goDeeper(cluster, idx + 1, s, parts, occ, counters, descOther,
                     initOther, remainingDesc);
            return true;
        }
    }

    return !validED;
}

void IndexInterface::goDeeper(MatrixMetaInfo& cluster, const length_t& nIdx,
                              const Search& s, const vector<Substring>& parts,
                              Occurrences& occ, Counters& counters,
                              const vector<FMPosExt>& descOtherD,
                              const vector<uint16_t>& initOtherD,
                              const vector<FMPosExt>& remDesc) {
    bool isEdge = s.isEdge(nIdx - 1);
    const auto& lowerBound = s.getLowerBound(nIdx - 1);

    if (isEdge) {
        // if this is final piece report highest minimum (to get shortest
        // match)
        if (nIdx == parts.size()) {
            auto matches = cluster.reportCentersAtEnd();
#ifdef RUN_LENGTH_COMPRESSION
            bool reverse = dir == BACKWARD;
#endif
            for (auto& match : matches) {
                if (match.isValid() && match.getDistance() >= lowerBound) {
                    match.setStrand(strand);
                    match.setPairStatus(pairStatus);
#ifdef RUN_LENGTH_COMPRESSION
                    if (reverse) {
                        match.reverseMatchedStr();
                    }
#endif // RUN_LENGTH_COMPRESSION
                    occ.addFMOcc(
                        match); // matched string added via call to cluster
                }
            }
        } else {
            FMOcc match = cluster.reportDeepestMinimum(this->dir);
            if (match.isValid() && match.getDistance() >= lowerBound) {

                // go deeper in search
                Direction originalDir = this->dir;
#ifdef RUN_LENGTH_COMPRESSION
                match.reverseMatchedStr();
#endif // RUN_LENGTH_COMPRESSION
                recApproxMatchEdit(s, match, occ, parts, counters, nIdx, {}, {},
                                   descOtherD, initOtherD);
                // set direction back again
                setDirection(originalDir,
                             s.isUnidirectionalBackwards(nIdx - 1));
            }
        }

        return;
    }

    // one of the later stages will return to this point, so keep track of
    // the descendants and eds at this branch
    vector<FMPosExt> descendants;
    vector<uint16_t> initEds;

    FMOcc newMatch = cluster.getClusterCentra(lowerBound, descendants, initEds);
    if (!newMatch.isValid()) {
        // no centre above lower bound found
        return;
    }

    // add the remaining descendants (copy)
    descendants.insert(descendants.end(), remDesc.begin(), remDesc.end());

    // reset the depth of all the descendants
    for (length_t i = 0; i < descendants.size(); i++) {
        descendants[i].setDepth(i + 1);
    }
    length_t maxEDNext = s.getUpperBound(nIdx);

    // remove trailing initEds that are higher than maxEDNext
    while (initEds.back() > maxEDNext) {
        initEds.pop_back();
    }

    // is the next direction equal to this direction?
    bool switchAfter = s.getDirectionSwitch(nIdx);

    if (switchAfter) {
        // switching direction as this is not the end of a search direction,
        // this means we'll get back here, thus range of newMatch should be
        // deepest point in branch
        if (!descendants.empty()) {
            newMatch.setRanges(descendants.back().getRanges());

            //  edit distance for search in other direction should be lowest
            //  value possible
            newMatch.setDistance(*min_element(initEds.begin(), initEds.end()));
        }

        Direction originalDir = this->dir;
#ifdef RUN_LENGTH_COMPRESSION
        newMatch.reverseMatchedStr();
#endif // RUN_LENGTH_COMPRESSION

        recApproxMatchEdit(s, newMatch, occ, parts, counters, nIdx, descendants,
                           initEds, descOtherD, initOtherD);

        // set direction back again
        // s.isUnidirectionalBackwards() is always false here
        setDirection(originalDir, s.isUnidirectionalBackwards(nIdx - 1));
    } else {
        // go deeper on next piece
        recApproxMatchEdit(s, newMatch, occ, parts, counters, nIdx, descendants,
                           initEds, descOtherD, initOtherD);
    }
}

// ----------------------------------------------------------------------------
// EXTEND ROUTINES
// ----------------------------------------------------------------------------

void IndexInterface::extendFMPos(const SARangePair& parentRanges,
                                 vector<FMPosExt>& stack, Counters& counters,
                                 length_t row) const {
    // iterate over the entire alphabet
    for (length_t i = 1; i < sigma.size(); ++i) {

        SARangePair pairForNewChar;

        // check if this character occurs in the specified range
        if ((this->*extraChar)(i, parentRanges, pairForNewChar)) {
            // push this range and character for the next iteration
            stack.emplace_back(sigma.i2c(i), pairForNewChar, row + 1);

            counters.inc(Counters::NODE_COUNTER);
        }
    }
}

void IndexInterface::extendFMPos(const FMPos& pos, vector<FMPosExt>& stack,
                                 Counters& counters) const {

    extendFMPos(pos.getRanges(), stack, counters, pos.getDepth());
}

// ----------------------------------------------------------------------------
// ROUTINES FOR ACCESSING THE DATA STRUCTURE
// ----------------------------------------------------------------------------

#ifdef RUN_LENGTH_COMPRESSION

/**
 * @brief Checks if the trimmed match of the TextOcc t is still a valid mathch
 *
 * @param t The TextOcc object containing the match information (can be updated
 * if the trimmed version is still a match)
 * @param original_begin The original beginning position of the match in the
 * text (before trimming)
 * @param maxED The maximum allowed edit distance for the match
 * @param matrix A BitParallelED matrix used for calculating the edit distance.
 * @param noCIGAR If true, the CIGAR string will not be calculated, only the
 * match is checked.
 * @param pattern The pattern that was aligned. Used to initialize the matrix.
 * @return true if the trimmed match is still a valid match within the allowed
 * edit distance. In that case t will updated to contain match information for
 * the trimmed match.
 * @return false if occurrence is not a match if trimmed
 */
bool checkTrimmedMatch(TextOcc& t, length_t original_begin, length_t maxED,
                       IBitParallelED* matrix, bool noCIGAR,
                       const std::string& pattern) {

    // initialize the matrix with the pattern and max score
    if (!matrix->sequenceSet()) {
        matrix->setSequence(pattern);
    }
    matrix->initializeMatrix(maxED, {0});

    // if the match was with ED = 0, the matched string is not kept during
    // alignment however we know it equals the pattern
    auto& matchedStrVector =
        (t.getDistance() == 0)
            ? std::vector<char>(pattern.begin(), pattern.end())
            : t.getMatchedStr();

    length_t startPosInMatchedStr = t.getBegin() - original_begin;
    length_t endPosInMatchedStr = startPosInMatchedStr + t.getRange().width();

    const auto size = t.getRange().width();
    if (!matrix->inFinalColumn(size)) {
        // the trimmed matched string is not long enough to match the pattern
        return false;
    }

    // create the trimeed matched string
    std::string trimmedMatchedStr(
        matchedStrVector.begin() + startPosInMatchedStr,
        matchedStrVector.begin() + endPosInMatchedStr);
    Substring ref(trimmedMatchedStr);

    length_t i;
    for (i = 0; i < size; ++i) {
        if (!matrix->computeRow(i + 1, ref.forwardAccessor(i))) {
            // we can break calculation here, as we are above the maximum
            if (i <= size - matrix->getSizeOfFinalColumn()) {
                return false; // we did not reach full pattern
            }
            break; // we need to check the final column
        }
    }

    vector<length_t> refEnds;
    matrix->findClusterCenters(i, refEnds, maxED, 0);

    if (refEnds.empty()) {
        // no match found with clipping
        return false;
    }

    std::vector<TextOcc> occ;

    // for each valid end -> calculate CIGAR string and report
    for (const auto& refEnd : refEnds) {
        length_t bestScore, bestBegin;

        // we need to track back to find out from where (what position in
        // the text) this occurrence starts
        std::string cigar;
        matrix->traceBack(ref, refEnd, bestBegin, bestScore, cigar);

        if (noCIGAR) {
            cigar = "";
        }
        Range range = Range(t.getBegin() + bestBegin, t.getBegin() + refEnd);

        occ.emplace_back(range, bestScore, cigar, t.getStrand(),
                         t.getPairStatus());
    }

    // find the best o in occ using the < operator
    t = std::move(*std::min_element(occ.begin(), occ.end()));
    return true; // we found a match
}
#endif

SeqNameFound IndexInterface::findSeqName(TextOcc& t, length_t& seqID,
                                         Counters& counters,
                                         length_t largestStratum,
                                         const DistanceMetric& metric,
                                         const string& pattern) const {
    // returns FOUND if successful without trimming
    // returns FOUND_WITH_TRIMMING if trimming was needed
    // return NOT_FOUND if no name could be found

    auto& range = t.getRange();
    const auto begin = range.getBegin();
    const auto end = range.getEnd();

    // find first start position greater than begin
    auto it = upper_bound(startPos.begin(), startPos.end(), begin);
    // as startPositions[0] == 0 we know that "it" points to at least the
    // second element we need to move one back to find the start position of
    // the sequence in which begin lies
    length_t index = distance(startPos.begin(), --it);

    // now we check if the end position lies in the same sequence
    if (end <= startPos[index + 1]) {
        // adapt the range to be relative to the start of the sequence
        t.setIndexBegin(begin);
        range = Range(begin - startPos[index], end - startPos[index]);
        seqID = index;
        return FOUND;
    }

    // begin and end of occurrence do not lie in the same sequence
    if (metric == HAMMING) {
        // do not allow trimming in case of hamming distance
        return NOT_FOUND;
    }

    // option 1: begin is just before the end of the sequence
    if ((startPos[index + 1] - begin) <= largestStratum) {
        // try the next sequence
        index++;
        // update the beginning of the range and clip end to end of
        // reference
        range = Range(startPos[index], min(end, startPos[index + 1]));
    }
    // option 2: end is just over the start of the next sequence
    else if ((end - startPos[index + 1]) <= largestStratum) {
        // try clipping end
        // update the end of the range
        range = Range(begin, startPos[index + 1]);
    } else {
        return NOT_FOUND;
    }

#ifndef RUN_LENGTH_COMPRESSION
    // do in-text verification with the changed range
    // This guarantees that the CIGAR string (if needed) and edit distance
    // are calculated correctly
    Occurrences occ;

    inTextVerificationOneString(range.getBegin(), range.getEnd(),
                                largestStratum, 0, occ, counters, pattern);

    // TODO update cigar for soft clipping
    if (occ.textOccSize() > 0) {
        // get minimal element using operator<
        auto& textOccs = occ.getTextOccurrencesMutable();
        t = std::move(*std::min_element(textOccs.begin(), textOccs.end()));
    } else {
        // no match found with clipping
        return NOT_FOUND;
    }

#else

    // We need to check the trimmed matched string to see if it is still valid
    // start by initializing a matrix to check the trimmed match
    bool matrix64 = BitParallelED64::getMaxFirstColRows() > largestStratum &&
                    BitParallelED64::getMatrixMaxED() >= largestStratum;

    IBitParallelED* matrix;
    if (matrix64)
        matrix = fullReadMatrix;
    else
        matrix = fullReadMatrix128;

    if (!checkTrimmedMatch(t, begin, largestStratum, matrix, noCIGAR,
                           pattern)) {
        // no match found with clipping
        return NOT_FOUND;
    }

#endif

    seqID = index;
    length_t seqPosition = startPos[index];
    // adapt the range to be relative to the start of the sequence
    t.setIndexBegin(range.getBegin());
    range = Range(range.getBegin() - seqPosition, range.getEnd() - seqPosition);
    return FOUND_WITH_TRIMMING;
}

// ----------------------------------------------------------------------------
// ROUTINES FOR EXACT PATTERN MATCHING
// ----------------------------------------------------------------------------

#ifndef RUN_LENGTH_COMPRESSION

/**
 * @brief Verify the exact match in the text. Helper function for exact
 * matching in the FM Index
 * @param s the string to be matched
 * @param p the positions in the FM Index where the end of the string occurs
 * @param counters the performance counters to be updated
 * @param tOcc the occurrences to be updated
 * @param charsMatched the number of characters matched until now in-index
 * @param CIGAR the CIGAR string to be used
 * @param strand the strand of the read
 * @param pairStatus the pair status of the read
 * @param text the text to be searched
 */
void verifyInTextExact(const std::string& s, const std::vector<length_t>& p,
                       Counters& counters, std::vector<TextOcc>& tOcc,
                       length_t charsMatched, const std::string& CIGAR,
                       const Strand& strand, const PairStatus& pairStatus,
                       const std::string& text) {
    // for each of the positions check if the substring in the text
    // equals the string
    length_t remaining = s.size() - charsMatched; // the remaining characters
                                                  // to be matched
    const std::string prefix =
        s.substr(0, remaining); // the prefix that still needs to be matched

    for (const auto& pos : p) {
        // we need to match the remaining characters BEFORE the position to
        // the prefix as we are matching backwards
        length_t posInText = pos - remaining;

        if (pos >= remaining &&
            Substring(text, posInText, posInText + remaining).equals(prefix)) {
            tOcc.emplace_back(Range(posInText, posInText + s.size()), 0, CIGAR,
                              strand, pairStatus);
        }
    }
    counters.inc(Counters::IN_TEXT_STARTED, p.size());
    counters.inc(Counters::ABORTED_IN_TEXT_VERIF, p.size() - tOcc.size());
}

#endif // end non RLC

void IndexInterface::exactMatchesOutput(const string& s, Counters& counters,
                                        vector<TextOcc>& tOcc) const {
    if (s.size() == 0) {
        return;
    }

    SARangePair completeRanges = getCompleteRange();

#ifndef RUN_LENGTH_COMPRESSION
    SARangeBackwards range = completeRanges.getRangeSA();
#else
    SARangeBackwards range = SARangeBackwards(
        completeRanges.getRangeSA(), completeRanges.getToehold(),
        completeRanges.getToeholdRepresentsEnd(),
        completeRanges.getOriginalDepth());
#endif // end non RLC

    length_t i = s.size();

    for (; i-- > 0;) {
        const auto& c = s[i];
        auto pos = sigma.c2i(c);
        if (pos == -1 || !findRangeWithExtraCharBackward(pos, range, range)) {
            // c is not in alphabet or no updated range is empty, exact
            // match impossible
            return;
        }
        counters.inc(Counters::NODE_COUNTER);

#ifndef RUN_LENGTH_COMPRESSION
        // check for in-text verification
        if (range.width() <= getSwitchPoint()) {
            break;
        }
#endif // end non RLC
    }

    // get all positions from the range
    const auto& p = getBeginPositions(range, 0);

    // exact match, so all M characters
    std::string CIGAR = getNoCIGAR() ? "*" : fmt::format("{}M", s.size());
#ifndef RUN_LENGTH_COMPRESSION

    if (i != (length_t)-1) {
        verifyInTextExact(s, p, counters, tOcc, s.size() - i, CIGAR, strand,
                          pairStatus, getText());
    } else {
        // No verification needed, we can just add each occurrence
        tOcc.reserve(tOcc.size() + p.size());
        std::transform(p.begin(), p.end(), std::back_inserter(tOcc),
                       [&](const length_t& pos) {
                           return TextOcc(Range(pos, pos + s.size()), 0, CIGAR,
                                          strand, pairStatus);
                       });
    }
#else
    // directly add occurrences
    tOcc.reserve(tOcc.size() + p.size());
    std::transform(p.begin(), p.end(), std::back_inserter(tOcc),
                   [&](const length_t& pos) {
                       return TextOcc(Range(pos, pos + s.size()), 0, CIGAR,
                                      strand, pairStatus);
                   });
#endif // end RLC

    counters.inc(Counters::TOTAL_REPORTED_POSITIONS, tOcc.size());
}

SARangePair
IndexInterface::matchStringBidirectionally(const Substring& pattern,
                                           SARangePair rangesOfPrev,
                                           Counters& counters) const {
    assert(pattern.getDirection() == dir);

    for (length_t i = 0; i < pattern.size(); i++) {

        char c = pattern[i];
        if (!addChar(c, rangesOfPrev, counters)) {
            // rangesOfPrev was made empty
            break;
        }
    }

    return rangesOfPrev;
}

bool IndexInterface::addChar(const char& c, SARangePair& startRange,
                             Counters& counters) const {

    int posInAlphabet = sigma.c2i((unsigned char)c);
    if (posInAlphabet > -1) {

        if ((this->*extraChar)(posInAlphabet, startRange, startRange)) {
            // each character that we look at is a new node that is visited
            counters.inc(Counters::NODE_COUNTER);
            return true;
        }
    }
    // the range is now empty or c does not exist in alphabet
    startRange = SARangePair();
    return false;
}

// ----------------------------------------------------------------------------
// ROUTINES FOR APPROXIMATE MATCHING
// ----------------------------------------------------------------------------

void IndexInterface::approxMatchesNaive(const std::string& pattern,
                                        length_t maxED, Counters& counters,
                                        vector<TextOcc>& matches) {

    Occurrences occurrences;

    resetMatrices(1); // reset one matrix (both 64 and 128 bit)
    IBitParallelED* matrix;
    if (maxED > BitParallelED64::getMatrixMaxED()) {
        matrix = &matrices128.front();
    } else {
        matrix = &matrices.front();
    }

    // match unidirectionally backward
    setDirection(BACKWARD, true);
    Substring p(pattern, BACKWARD);

    matrix->setSequence(p);
    matrix->initializeMatrix(maxED);

    vector<FMPosExt> stack;
    stack.reserve((pattern.size() + maxED + 1) * (sigma.size() - 1));

    extendFMPos(getEmptyStringFMPos(), stack, counters);

    length_t lastCol = pattern.size();

#ifdef RUN_LENGTH_COMPRESSION
    // initialize the matched string with the empty string
    std::vector<char> matchStr;
#endif

    while (!stack.empty()) {
        const FMPosExt currentNode = stack.back();
        stack.pop_back();
        length_t row = currentNode.getDepth();

        if (row >= matrix->getNumberOfRows()) {
            continue;
        }

        bool valid = matrix->computeRow(row, currentNode.getCharacter());

        if (!valid) {
            continue; // backtrack
        }

#ifdef RUN_LENGTH_COMPRESSION
        updateMatchStr(matchStr, currentNode.getCharacter(), row, 0);
#endif // RUN_LENGTH_COMPRESSION

        if (matrix->inFinalColumn(row)) {
            // full pattern was matched
            if (matrix->at(row, lastCol) <= maxED) {
                occurrences.addFMOcc(currentNode, matrix->at(row, lastCol),
                                     strand, pairStatus);
#ifdef RUN_LENGTH_COMPRESSION
                std::vector<char> forwardMatchStr(matchStr.rbegin(),
                                                  matchStr.rend());
                occurrences.setMatchedStrForFinalFMOcc(forwardMatchStr);
#endif // RUN_LENGTH_COMPRESSION
            }
        }

#ifndef RUN_LENGTH_COMPRESSION // check for in-text verification
        if (currentNode.getRanges().width() <= getSwitchPoint()) {
            // Backward search located a suffix ending at pos + row.
            // A full match can span pattern.size() +/- maxED characters.
            const length_t startDiff = pattern.size() + maxED - row;
            const auto& startPos = getBeginPositions(
                currentNode.getRanges().getRangeSA(), startDiff);
            inTextVerification(startPos, maxED, 0, occurrences, counters,
                               {pattern, FORWARD}, false);
            continue;
        }
#endif // end non RLC
        extendFMPos(currentNode, stack, counters);
    }

    const auto& bundle = ReadBundle::createBundle(pattern, strand);
    matches = getUniqueTextOccurrences(occurrences, maxED, counters, bundle);

    generateCIGARS(matches, counters, bundle);
}

void IndexInterface::approxMatchesNaiveHamming(const std::string& pattern,
                                               length_t maxED,
                                               Counters& counters,
                                               vector<TextOcc>& matches) {

    Occurrences occ;

    setDirection(BACKWARD, true);

    // create vector for the scores
    vector<length_t> vec(pattern.size() + 1, 0);

    vector<FMPosExt> stack;
    stack.reserve((pattern.size() + maxED + 1) * (sigma.size() - 1));

    extendFMPos(getCompleteRange(), stack, counters, 0);

#ifdef RUN_LENGTH_COMPRESSION
    // initialize the matched string with the empty string
    std::vector<char> matchStr;

#endif // RUN_LENGTH_COMPRESSION

    while (!stack.empty()) {
        const FMPosExt node = stack.back();
        stack.pop_back();

#ifndef RUN_LENGTH_COMPRESSION // in-text verification
        if (node.getRanges().width() <= getSwitchPoint()) {
            // The unvisited prefix precedes the located suffix.
            inTextVerificationHamming(node.getRanges().getRangeSA(), pattern,
                                      maxED, 0, pattern.size() - node.getRow(),
                                      occ, counters);
            continue;
        }
#else
        updateMatchStr(matchStr, node.getCharacter(), node.getRow(), 0);
#endif

        length_t row = node.getRow();
        vec[row] = vec[row - 1] +
                   (node.getCharacter() != pattern[pattern.size() - row]);

        if (vec[row] > maxED) {
            // backtrack
            continue;
        }

        if (row == pattern.size()) {
            // end of pattern and within edit distance (check above)
            occ.addFMOcc(node, vec[row], strand, pairStatus);
#ifdef RUN_LENGTH_COMPRESSION
            std::vector<char> forwardMatchStr(matchStr.rbegin(),
                                              matchStr.rend());
            occ.setMatchedStrForFinalFMOcc(forwardMatchStr);

#endif // RUN_LENGTH_COMPRESSION
       // continue with next node
            continue;
        }

        extendFMPos(node, stack, counters);
    }

    const auto& bundle = ReadBundle::createBundle(pattern, strand);
    matches = getTextOccHamming(occ, counters);

    generateCIGARS(matches, counters, bundle);
}

void IndexInterface::recApproxMatchHamming(const Search& s,
                                           const FMOcc& startMatch,
                                           Occurrences& occ,
                                           const vector<Substring>& parts,
                                           Counters& counters, const int& idx) {
    // shortcut variables
    const Substring& p = parts[s.getPart(idx)]; // the current part
    const length_t& pSize = p.size();           // the size of the current part
    const Direction& d = s.getDirection(idx);   // direction of current part
    const length_t& maxED = s.getUpperBound(idx); // upper bound of current part
    const length_t& minED = s.getLowerBound(idx); // lower bound of current part
    setDirection(d, s.isUnidirectionalBackwards(idx));

    // create vector for the scores
    vector<length_t> vec(p.size() + 1, 0);
    // set root element of vector to the distance of the start match
    vec[0] = startMatch.getDistance();
    // get stack for current part
    auto& stack = stacks[idx];

    FMPos startPos(startMatch.getRanges(), 0);

#ifdef RUN_LENGTH_COMPRESSION
    // initialize the matched string with the start match
    std::vector<char> matchStr = startMatch.getMatchedStr();
    length_t startDepth = matchStr.size();
#endif // RUN_LENGTH_COMPRESSION

    extendFMPos(startMatch.getRanges(), stack, counters);

    while (!stack.empty()) {
        const FMPosExt node = stack.back();
        stack.pop_back();

#ifndef RUN_LENGTH_COMPRESSION // in-text verification
        if (node.getRanges().width() <= getSwitchPoint()) {
            inTextVerificationHamming(node, s, parts, idx, occ, counters);
            continue;
        }
#else
        updateMatchStr(matchStr, node.getCharacter(), node.getRow(),
                       startDepth);
#endif

        // update the vector
        length_t row = node.getRow();
        vec[row] = vec[row - 1] + (node.getCharacter() != p[row - 1]);

        if (vec[row] > maxED) {
            // backtrack
            continue;
        }

        if (row == pSize) {
            // end of part
            if (vec[row] >= minED) {
                // valid occurrence
                FMOcc match =
                    FMOcc(node.getRanges(), vec[row],
                          startMatch.getDepth() + pSize, strand, pairStatus);

#ifdef RUN_LENGTH_COMPRESSION
                match.setMatchedStr(matchStr);
#endif

                if (s.isEnd(idx)) {
                    // end of search
#ifdef RUN_LENGTH_COMPRESSION
                    // reverse the matched string if the direction is backward
                    if (dir == BACKWARD) {
                        match.reverseMatchedStr();
                    }
#endif // RUN_LENGTH_COMPRESSION

                    occ.addFMOcc(match);
                } else {
#ifdef RUN_LENGTH_COMPRESSION
                    // reverse matched string if direction switch in next part
                    if (s.getDirectionSwitch(idx + 1)) {
                        match.reverseMatchedStr();
                    }
#endif
                    // continue search
                    recApproxMatchHamming(s, match, occ, parts, counters,
                                          idx + 1);
                    setDirection(s.getDirection(idx),
                                 s.isUnidirectionalBackwards(idx));
                }
            }
            continue;
        }
        extendFMPos(node, stack, counters);
    }
}

void IndexInterface::recApproxMatchEditEntry(
    const Search& search, const FMOcc& startMatch, Occurrences& occ,
    const vector<Substring>& parts, Counters& counters, const int& idx) {

#ifndef RUN_LENGTH_COMPRESSION
    if (startMatch.getRanges().width() > getSwitchPoint()) {
        counters.inc(Counters::SEARCH_STARTED);
        recApproxMatchEdit(search, startMatch, occ, parts, counters, idx);
        return;
    }
    // verify the partial match in text
    verifyExactPartialMatchInText(
        startMatch, parts[search.getLowestPartProcessedBefore(idx)].begin(),
        search.getMaxED(), occ, counters, search.getMinED(),
        {parts.back(), 0, parts.back().end(), FORWARD});
#else
    counters.inc(Counters::SEARCH_STARTED);
    recApproxMatchEdit(search, startMatch, occ, parts, counters, idx);
#endif
}

// ----------------------------------------------------------------------------
// POST-PROCESSING ROUTINES FOR APPROXIMATE PATTERN MATCHING
// ----------------------------------------------------------------------------

vector<TextOcc> IndexInterface::getTextOccHamming(Occurrences& occ,
                                                  Counters& counters) const {
    counters.inc(Counters::TOTAL_REPORTED_POSITIONS, occ.textOccSize());

    // erase in-index doubles
    occ.eraseDoublesFM();

    // Get the in-index occurrences
    const auto& fmOccs = occ.getFMOccurrences();

    // The size of the match
    length_t size = (fmOccs.empty()) ? 0 : fmOccs[0].getDepth();

    std::string CIGAR = "*"; // default CIGAR string

    // Calculate the CIGAR string for hamming distance
    CIGAR = (getNoCIGAR()) ? "*" : fmt::format("{}M", size);

    for (const auto& fmOcc : fmOccs) {
        // Get the range
        const SARange& saRange = fmOcc.getRanges().getRangeSA();
        counters.inc(Counters::TOTAL_REPORTED_POSITIONS, saRange.width());

        auto fmStrand = fmOcc.getStrand();
        auto fmPairStatus = fmOcc.getPairStatus();

        // find the positions in the text for this index-occurrence
        std::vector<length_t> textPositions;
        getTextPositionsFromSARange(fmOcc.getRanges(), textPositions);

        // add the text occurrences
        for (length_t p : textPositions) {
            occ.addTextOcc(Range(p, p + size), fmOcc.getDistance(), CIGAR,
                           fmStrand, fmPairStatus);
        }
    }
    // remove doubles (side-effect: sorting)
    occ.eraseDoublesAndSortText();
    // Named RVO: move elision at best, move construction at worst
    return occ.getTextOccurrencesMove();
}

vector<TextOcc> IndexInterface::getUniqueTextOccurrences(
    Occurrences& occ, const length_t& maxED, Counters& counters,
    const ReadBundle& bundle) const {

    // increment report position counter
    counters.inc(Counters::TOTAL_REPORTED_POSITIONS, occ.textOccSize());

    // erase equal occurrences from the in-index occurrences
    occ.eraseDoublesFM();

    // convert the in-index occurrences to in-text occurrences
    const auto& fmOccs = occ.getFMOccurrences();
    for (const auto& f : fmOccs) {

        const SARange& saRange = f.getRanges().getRangeSA();

        // increment reported positions counter
        counters.inc(Counters::TOTAL_REPORTED_POSITIONS, saRange.width());

        // whether to calculate the CIGAR string. If the CIGAR_THRESHOLD is
        // lower than or equal to the in-text switch point, the CIGAR string
        // is calculated for all in-index occurrences. Otherwise, the CIGAR
        // string is calculated only for those in-index occurrences that
        // occur more than CIGAR_THRESHOLD times in the text.
        const bool calculateCIGAR =
            (!getNoCIGAR()) && (saRange.width() > CIGAR_THRESHOLD);

        std::string CIGARstring;
        auto depth = f.getDepth(), distance = f.getDistance();
        length_t shift = f.getShift();

        // find the positions in the text for this index-occurrence
        std::vector<length_t> textPositions;
        getTextPositionsFromSARange(f.getRanges(), textPositions);

        bool first = true;
        // add the text occurrences
        for (length_t p : textPositions) {
            length_t startPos = p + shift;
            assert(startPos < textLength);

            // convert to a text occurrence
            TextOcc tOcc = TextOcc(Range(startPos, startPos + depth), distance,
                                   f.getStrand(), f.getPairStatus());
#ifdef RUN_LENGTH_COMPRESSION
            // only set if CIGAR compile option TODO
            tOcc.setMatchedStr(f.getMatchedStr());
#endif // RUN_LENGTH_COMPRESSION
       // if the CIGAR string is to be calculated, do it for the first
            if (calculateCIGAR) {
                if (first) {
                    // calculate the CIGAR string for the first encountered
                    // in-text occurrence of this FM occurrence. The CIGAR
                    // string is equal for all text occurrences within this
                    // FM occurrence
                    const auto& seq = bundle.getSequence(tOcc.getStrand());

                    generateCIGAR(tOcc, counters, seq);

                    CIGARstring = tOcc.getCigar();
                    first = false;
                } else {
                    tOcc.setCigar(CIGARstring);
                }
            }
            occ.addTextOcc(std::move(tOcc));
        }
    }

    // erase equal occurrences from the in-text occurrences, note
    // that an in-text occurrence with calculated CIGAR string takes
    // preference over an equal one without CIGAR string
    occ.eraseDoublesAndSortText();

    // find the non-redundant occurrences
    vector<TextOcc> nonRedundantOcc;
    nonRedundantOcc.reserve(occ.textOccSize());

    length_t maxDiff = 2 * maxED;
    length_t prevBegin = numeric_limits<length_t>::max();
    length_t prevDepth = numeric_limits<length_t>::max();
    length_t prevED = maxED + 1;

    auto& textOcc = occ.getTextOccurrencesMutable();
    for (auto& o : textOcc) {
        // find the difference between this and the previous
        // occurrence
        auto diff = abs_diff<length_t>(o.getRange().getBegin(), prevBegin);

        if (diff == 0) {
            // same location -> skip
            continue;
        }

        if (diff <= maxDiff) {
            // check if this later occurrence is better than the
            // previous one
            if (o.getDistance() > prevED ||
                (o.getDistance() == prevED &&
                 o.getRange().width() >= prevDepth)) {
                continue;
            }

            // prev was worse so pop_back
            nonRedundantOcc.pop_back();
        }

        prevBegin = o.getRange().getBegin();
        prevED = o.getDistance();
        prevDepth = o.getRange().width();

        nonRedundantOcc.emplace_back(std::move(o));
    }

    // assert that nonRedundantOcc is sorted
    assert(is_sorted(nonRedundantOcc.begin(), nonRedundantOcc.end()));

    return nonRedundantOcc;
}

#ifndef RUN_LENGTH_COMPRESSION
namespace {
// Global edit cost from the read flank to every text prefix. On diagonal
// q = text length - read length, track the furthest reachable read row.
// The first score that reaches the final row is exact for that endpoint.
template <int step>
int flank(const char* pattern, int m, const char* text, int n, int k,
          int* costs) {
    if (m > n + k)
        return k + 1;
    int rows[2][2 * MAX_K_EDIT + 3];
    int* prev = rows[0] + MAX_K_EDIT + 1;
    int* next = rows[1] + MAX_K_EDIT + 1;
    int minimum = k + 1;
    std::fill(costs - k, costs + k + 1, k + 1);
    for (int d = 0; d <= k; ++d) {
        for (int q = -d; q <= d; ++q) {
            int i = 0;
            if (d) {
                if (q >= 2 - d)
                    i = prev[q - 1]; // consume text
                if (q <= d - 2)
                    i = std::max(i, prev[q + 1] + 1); // consume read
                if (q > -d && q < d)
                    i = std::max(i, prev[q] + 1);
            }
            // Ignore matches beyond either boundary. Reach can overshoot
            // the target because prefix distance never drops on a diagonal.
            while (i < m && i + q < n &&
                   pattern[step * i] == text[step * (i + q)])
                ++i;
            next[q] = i;
            if (i >= m && m + q >= 0 && m + q <= n && costs[q] > d) {
                costs[q] = d;
                minimum = std::min(minimum, d);
            }
        }
        std::swap(prev, next);
    }
    return minimum;
}

// Bit i records whether the first i symbols of the neighboring block
// match the text consumed so far with at most zero or one edit. Stop
// at the first qualifying prefix. Descendants can only rediscover
// positions of this exact seed, whose full flanks are verified later.
template <class Add, class Push>
void extendNeighbor(const SARangePair& range, int depth, uint64_t exact,
                    uint64_t one, const uint64_t* eq, uint64_t done,
                    const Add& add, const Push& push) {
    if (range.width() == 1 || (one & done)) {
        add(range, depth);
        return;
    }
    for (int c = 1; c < ALPHABET; ++c) {
        const auto match = (exact << 1) & eq[c];
        // Match, skip a text symbol, substitute, or skip a read symbol.
        const auto next = ((one << 1) & eq[c]) | exact | ((exact | match) << 1);
        SARangePair child;
        if (next && push(c, range, child))
            extendNeighbor(child, depth + 1, match, next, eq, done, add, push);
    }
}

// Hash four consecutive bytes. A collision can only retain extra work.
inline unsigned quad(const char* x) {
    uint32_t v;
    std::memcpy(&v, x, 4);
    return (((v >> 1) & 0x03030303u) * 0x01041040u) >> 24;
}

struct IntervalHit {
    length_t begin, end, score;
    bool operator<(const IntervalHit& b) const {
        if (begin != b.begin)
            return begin < b.begin;
        if (end != b.end)
            return end < b.end;
        return score < b.score;
    }
};
} // namespace

length_t IndexInterface::absentPieceBound(const string& read,
                                            length_t stop) const {
    length_t bound = 0;
    size_t end = read.size();
    while (end && bound < stop) {
        auto range = getCompleteRange().getRangeSA();
        // An existing k-mer certifies all its suffixes. On a miss go back
        // to single-base extensions, so cuts remain greedy.
        if (wordSize && end >= wordSize) {
            auto seed = lookUpInKmerTable(
                Substring(read, end - wordSize, end)).getRangeSA();
            if (!seed.empty()) {
                range = seed;
                end -= wordSize;
            }
        }
        while (end) {
            const auto c = sigma.c2i(read[--end]);
            if (c == -1 || !findRangeWithExtraCharBackward(c, range, range)) {
                ++bound;
                break;
            }
        }
    }
    return bound;
}

vector<TextOcc> IndexInterface::intervalMatches(const string& read, int k,
                                                int minD,
                                                Counters& counters) const {
    if (k > MAX_K_EDIT)
        throw std::invalid_argument("Interval budget exceeds MAX_K_EDIT");
    const auto& text = getText();
    const int m = read.size();
    if (std::count(read.begin(), read.end(), 'N') > k)
        return {};
    vector<IntervalHit> hits;

    int l[2 * MAX_K_EDIT + 1], r[2 * MAX_K_EDIT + 1];
    auto L = l + MAX_K_EDIT, R = r + MAX_K_EDIT;
    // No nonempty block is guaranteed when all read symbols may be
    // edited. This rare ALL case needs a direct scan of possible starts.
    if (m <= k) {
        vector<TextOcc> result;
        for (size_t j = 1; j < startPos.size(); ++j) {
            for (auto p = startPos[j - 1]; p < startPos[j]; ++p) {
                int n = std::min<length_t>(startPos[j] - p, m + k);
                flank<1>(read.data(), m, text.data() + p, n, k, R);
                for (int w = 1; w <= n; ++w)
                    if (R[w - m] >= minD && R[w - m] <= k)
                        result.emplace_back(Range(p, p + w), R[w - m], strand,
                                            pairStatus);
            }
        }
        return result;
    }
    // Greedily grow disjoint exact blocks until each has a small suffix
    // array range. On repetitive inputs relax the limit and retry. The
    // final balanced split is unconditional, so no hits are truncated.
    struct Seed {
        int begin, end;
        SARangeBackwards range;
    };
    Seed seeds[MAX_K_EDIT + 1];
    static const bool uniform =
        std::getenv("COLUMBA_UNIFORM_BLOCKS") != nullptr;
    bool balanced = false;
    for (int attempt = uniform ? 2 : 0;; ++attempt) {
        balanced = attempt == 2;
        const length_t target = length_t(1) << (attempt * 4 + 1);
        int end = m, n = 0;
        for (; n <= k && end > 0; ++n) {
            auto range = getCompleteRange().getRangeSA();
            const int lower = attempt == 2 ? (k - n) * m / (k + 1) : 0;
            int begin = end;
            if (end - lower >= int(wordSize)) {
                begin -= wordSize;
                range =
                    lookUpInKmerTable(Substring(read, begin, end)).getRangeSA();
            }
            while (begin > lower && !range.empty() &&
                   (attempt == 2 || range.width() > target)) {
                const auto c = sigma.c2i(read[--begin]);
                if (c == -1 ||
                    !findRangeWithExtraCharBackward(c, range, range)) {
                    range = SARangeBackwards();
                    break;
                }
            }
            if (attempt < 2 && range.width() > target)
                break;
            seeds[n] = {balanced ? lower : begin, end, range};
            end = attempt == 2 ? lower : begin;
        }
        if (n == k + 1)
            break;
    }
    // If there is a singleton, choose the cheapest possible one. Every
    // other block can then be paired with its neighbor on the same side.
    int single = k + 1;
    if (k % 2 == 0) {
        single = 0;
        for (int j = 2; j <= k; j += 2)
            if (seeds[j].range.width() < seeds[single].range.width())
                single = j;
    }
    uint32_t mask[256];
    int chunks = 0;
    for (int block = 0; block <= k; ++block) {
        const auto& seed = seeds[block];
        if (seed.range.empty())
            continue;
        int a = seed.begin, b = seed.end;
        vector<length_t> positions;
        // Pair adjacent blocks. Some group of weight w must have fewer
        // than w edits. For w=2 one block is exact and the other costs
        // at most one. Narrow large SA ranges before locating them.
        const int neighbor =
            (block + (block > single)) % 2 ? block - 1 : block + 1;
        if (balanced && !uniform && block != single &&
            seed.range.width() > 32) {
            const bool forward = neighbor < block;
            // The first 63 symbols suffice for a necessary test.
            const int len = std::min(63, forward ? seeds[neighbor].end - b
                                                 : a - seeds[neighbor].begin);
            auto current = getCompleteRange();
            for (int i = b - 1; i >= a; --i)
                findRangesWithExtraCharBackward(sigma.c2i(read[i]), current,
                                                current);
            auto add = [&](const SARangePair& range, int depth) {
                for (auto pos : getBeginPositions(range.getRangeSA(), 0))
                    positions.push_back(pos + (forward ? 0 : depth));
            };
            auto push = [&](int c, const SARangePair& from, SARangePair& to) {
                if (c < 1 || !sigma.i2c(c))
                    return false;
                return forward ? findRangesWithExtraCharForward(c, from, to)
                               : findRangesWithExtraCharBackward(c, from, to);
            };
            auto symbol = [&](int i) {
                return sigma.c2i(read[forward ? b + i : a - 1 - i]);
            };
            uint64_t eq[ALPHABET] = {};
            for (int i = 0; i < len; ++i) {
                int c = symbol(i);
                if (c > 0)
                    eq[c] |= uint64_t(2) << i;
            }
            const uint64_t done = uint64_t(1) << len;
            extendNeighbor(current, 0, 1, 3, eq, done, add, push);
        } else {
            positions = getBeginPositions(seed.range, 0);
        }
        counters.inc(Counters::TOTAL_REPORTED_POSITIONS, positions.size());
        // Amortize the table only on common seeds. For each disjoint
        // text 4-mer, record which hashes occur within k of its expected
        // read offset. A useful table needs more than k chunks.
        if (!uniform && !chunks && positions.size() >= 32 && m >= 6 * k + 4) {
            chunks = std::min(32, (m - 2 * k) / 4);
            std::fill(mask, mask + 256, 0);
            for (int i = 0; i < chunks; ++i) {
                for (int j = 0; j <= 2 * k; ++j)
                    mask[quad(read.data() + 4 * i + j)] |= 1u << i;
            }
        }
        for (auto p : positions) {
            // Relative to an exact seed, both endpoints can move by at
            // most k. These inner chunks therefore occur in every valid
            // interval. Each absent 4-mer requires an edit of its own.
            if (chunks) {
                const int64_t start = int64_t(p) - a + k;
                if (start < 0 || start + 4 * chunks > int64_t(text.size()))
                    continue;
                auto t = text.data() + start;
                int missing = 0;
                for (int i = 0; i < chunks; ++i)
                    missing += !(mask[quad(t + 4 * i)] & (1u << i));
                if (missing > k)
                    continue;
            }
            length_t e = p + (b - a);
            auto limit = std::upper_bound(startPos.begin(), startPos.end(), p);
            if (limit == startPos.end() || *limit < e)
                continue;
            int left = std::min<length_t>(p - *(limit - 1), a + k);
            int right = std::min<length_t>(*limit - e, m - b + k);
            // Empty flanks use a valid pointer even at the first base.
            int lo = flank<-1>(read.data() + (a ? a - 1 : 0), a,
                               text.data() + (p ? p - 1 : 0), left, k, L);
            if (lo > k)
                continue;
            int hi = flank<1>(read.data() + b, m - b, text.data() + e, right,
                              k - lo, R);
            if (lo + hi > k)
                continue;
            for (int i = hi - k; i <= k - hi; ++i) {
                int budget = k - L[i];
                for (int j = -budget; j <= budget; ++j) {
                    if (R[j] <= budget)
                        hits.push_back({p - (a + i), e + (m - b + j),
                                        length_t(L[i] + R[j])});
                }
            }
        }
    }
    // Merge every discovery path BEFORE excluding previously visited scores.
    std::sort(hits.begin(), hits.end());
    vector<TextOcc> result;
    for (size_t i = 0; i < hits.size(); ++i) {
        const auto& h = hits[i];
        if (i && hits[i - 1].begin == h.begin && hits[i - 1].end == h.end)
            continue;
        if (h.score >= length_t(minD))
            result.emplace_back(Range(h.begin, h.end), h.score, strand,
                                pairStatus);
    }
    return result;
}
#endif
