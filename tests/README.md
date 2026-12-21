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

The C++ test checks packed text at word boundaries. The Python suite builds
small synthetic indexes in a temporary directory and tests the mapper and
index builder. Use `ctest -V` in the build directory to see individual test
names and skips. The tests use no external datasets or timing thresholds.
