# pairwise_aligner

`pairwise_aligner` is a header-only C++20 library for pairwise sequence alignment.
It supports individual alignments and SIMD batches of one-to-one or one-to-many alignments.

## Build and test

Use a C++20 compiler and CMake 3.14 or newer; the commands below need CMake 3.20
or newer (`ctest --test-dir`). The existing Linux CI uses GCC and CMake 3.30.
The first configure needs network access: CPM fetches the pinned SeqAn3 revision.
No submodule initialization is needed. Optionally set `CPM_SOURCE_CACHE` to an
absolute path to share downloads across build directories.

```sh
git clone https://github.com/rrahn/pairwise_aligner.git
cd pairwise_aligner
cmake -S . -B build/library
cmake -S test/unit -B build/unit -DCMAKE_BUILD_TYPE=Release
cmake --build build/unit --parallel 4
ctest --test-dir build/unit --output-on-failure --no-tests=error
```

The root project exposes the `seqan::pairwise_aligner` CMake target for consumers.
To build the benchmarks without running them:

```sh
cmake -S test/benchmark -B build/benchmark -DCMAKE_BUILD_TYPE=Release
cmake --build build/benchmark --parallel 4
```

See the [project roadmap](https://github.com/rrahn/pairwise_aligner/issues/32)
for the planned move to seqan-simd and broader platform support.
