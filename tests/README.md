# Vanilla correctness tests

Every pull request runs two Linux builds through GitHub Actions. The default
32-bit position build requires zlib. The 64-bit position build disables zlib
and skips the compression-specific checks.

To run the tests locally from the repository root, use Python 3.8 or newer
and enable the tests when configuring Vanilla.

```sh
cmake -S . -B build-tests -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build-tests --parallel 2
(cd build-tests && ctest --output-on-failure)
```

To test 64-bit positions without zlib, use a separate build directory and add
`-DTHIRTY_TWO=OFF -DCMAKE_DISABLE_FIND_PACKAGE_ZLIB=ON` to the configure command.

The C++ tests check packed text at word boundaries and enumerate all error
distributions for the weighted search schemes. They also check reflection and
the BEST selection threshold. The Python suite builds
small synthetic indexes in a temporary directory and tests the mapper and
index builder. Use `ctest -V` in the build directory to see individual test
names and skips. The tests use no external datasets or timing thresholds.

## Optional chromosome 19 checks

Download and extract the [example dataset](../example/README.md) locally.
Pass the directory containing both `reference_files` and `read_files` as the
second argument.

```sh
python3 tests/check_example.py build-tests /path/to/extracted/example
```

This builds a temporary index of both haplotypes, compares exact hits with
and without an extra stratum on the first 10,000 R1 reads, and checks two
specific pairs for missed alignments and incorrect SAM flags. It uses only
the Python standard library. CTest runs independently of the download.
