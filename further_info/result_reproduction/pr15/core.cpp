// Reuse the production single-end worker with preloaded, fixed-size batches.
#define main original_main
#include "parallel.cpp"
#undef main
#include <atomic>
int main(int argc, char **argv) {
    Parameters params;
    if (!processArguments(argc, argv, params))
        return 1;
    auto reader = createReader(params);
#ifdef RUN_LENGTH_COMPRESSION
    auto idx = createBMove(params);
#else
    auto idx = createFMIndex(params);
#endif
    auto strategy = createSearchStrategy(params, *idx);
    length_t mx = params.getMaxOrIdentity();
    reader->startReaderThread(64, params.nThreads);
    size_t id;
    vector<vector<ReadBundle>> batches;
    vector<ReadBundle> chunk;
    while (reader->getNextChunk(chunk, id)) {
        for (auto &x : chunk) {
            if (batches.empty() || batches.back().size() == 64) {
                batches.emplace_back();
                batches.back().reserve(64);
            }
            batches.back().emplace_back(move(x));
        }
    }
    reader->joinReaderThread();
    atomic<size_t> next(0), reads(0), occ(0);
    vector<thread> threads;
    auto t = chrono::steady_clock::now();
    for (size_t i = 0; i < params.nThreads; i++)
        threads.emplace_back([&] {
            OutputChunk out;
            size_t r = 0, n = 0;
            for (;;) {
                size_t j = next++;
                if (j >= batches.size())
                    break;
                processChunk(batches[j], out, strategy, mx);
                r += out.getRecords().size();
                for (auto &x : out.getRecords())
                    n += x.outputOcc->size();
            }
            reads += r;
            occ += n;
        });
    for (auto &th : threads)
        th.join();
    chrono::duration<double> elapsed = chrono::steady_clock::now() - t;
    cerr << "CORE " << reads << " " << occ << " " << elapsed.count() << endl;
}
