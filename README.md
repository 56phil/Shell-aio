# Shell-aio

Shell-aio is a C++ project that provides a testing environment for evaluating
various intervals in a shell sort. It includes a variety of functions for
sorting, calculating averages and medians, and formatting time.

## Features

- **ShellSort**: A function that sorts a vector using Shell's method with a provided gap sequence.
- **Average**: A template function that calculates and returns the average of a vector.
- **Median**: A template function that calculates and returns the median of a vector.
- **LogError**: A function that logs error messages.
- **GetGreatestLength**: A function that returns the length of the longest string in a vector.
- **Trim**: A function that trims leading and trailing spaces from a string.
- **ZeroOrMany**: A function that returns an "s" if the input number is not 1, and an empty string otherwise. It's used for proper grammar in output messages.
- **FormatMicroSeconds**: A function that formats microseconds into a more readable format. It can output in verbose or compressed format.

## How it works

Every run has two halves:

1. **Gap sequences.** Each named generator in `src/core.cpp` fills a gap list
   for a given sample size (`shell`, `frank`, `hibbard`, `papernov`, `pratt`,
   `knuth`, `sedgewick82`, `sedgewick86`, `gonnet`, `tokuda`, `ciura`, `phil`).
   `inspectGaps` normalizes the list: descending, ending in `1`, every gap
   smaller than the sample. `make_gMap` registers the sequences used by the
   current sweep.
2. **Samples.** `randomFill` draws one sample per distribution for each size,
   and `doSort` sorts a fresh copy of that sample `MEDIAN_TrialSize` times per
   sequence, keeping the median of the measured microseconds.

The fastest sequence per distribution and size is reported, slower sequences
collect warnings and are skipped once they pass `MAX_Warnings`.

## Requirements

| Tool | Version | Notes |
| --- | --- | --- |
| C++ compiler | C++17 | `clang++` or `g++` |
| CMake | 3.20+ | `brew install cmake` |
| Ninja | any | used by the presets; `brew install ninja` |
| [Catch2](https://github.com/catchorg/Catch2) | 3.x | optional: fetched automatically when not installed |
| `clang-format`, `clang-tidy` | any | optional: enable the format/tidy targets |

There are no runtime dependencies: the program uses the C++ standard library
only.

## Build and run

```sh
cmake --preset release
cmake --build --preset release
./build/release/shell-aio --help
./build/release/shell-aio --size 100000 --passes 1
```

`--size` (repeatable) selects the sample sizes and `--passes` the number of
measurement passes over every sequence:

| Option | Effect |
| --- | --- |
| `-h`, `--help` | print usage and exit |
| `-s N`, `--size N` | benchmark sample size `N` (at least 2, repeatable) |
| `-p N`, `--passes N` | measurement passes, default 3 |
| `-o DIR`, `--output-dir DIR` | directory for the CSV reports, default `results/` |

Without `--size` the built-in sweep `1000000 10000000 100000000 1000000000`
runs; it allocates one sample per distribution per size, so it is meant for a
machine with plenty of memory and time. For a quick look use one small size
and one pass as shown above.

Presets are defined in `CMakePresets.json`:

| Preset | Purpose |
| --- | --- |
| `debug` | `-g`, no optimisation |
| `release` | `-O3` (CMake default release flags) |
| `asan` | debug with AddressSanitizer and UBSan |
| `ci` | release with warnings as errors |

Without Ninja, configure a single directory by hand:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/shell-aio --size 100000 --passes 1
```

## Output

Progress goes to stderr and the per-sequence timings to stdout. Three CSV
reports are written into the results directory (`--output-dir`):

| File | Content |
| --- | --- |
| `<stamp>-Gaps.csv` | every gap sequence used, per name and size |
| `<stamp>-distros.csv` | the first fifteen values of each generated sample |
| `<stamp>-Times.csv` | the measured times of the last pass |

The directory is created when it does not exist. `results/` is git-ignored.

## Tests

[`Catch2`](https://github.com/catchorg/Catch2) v3 drives the unit tests. CMake
uses an installed copy when available and otherwise fetches v3.8.1. The suite
covers shell sort correctness against `std::sort`, the gap sequence
recurrences, `inspectGaps` normalization, median/average edge cases, and the
time formatting helpers; the command line is tested through CTest.

```sh
cmake --preset debug
cmake --build --preset debug
ctest --preset debug
```

The sanitizer preset runs the same suite under ASan/UBSan:

```sh
cmake --preset asan
cmake --build --preset asan
ctest --preset asan
```

The `asan` preset sets `SHELL_AIO_FETCH_CATCH2=ON`, so Catch2 is built from
source with the sanitizers enabled. An installed Catch2 that was compiled
without them trips libc++'s container annotations and fails inside Catch2's
own startup code on macOS.

## Tooling

| Command | Effect |
| --- | --- |
| `cmake --build --preset debug --target format` | rewrite sources with `.clang-format` |
| `cmake --build --preset debug --target format-check` | fail on unformatted sources |
| `cmake --build --preset debug --target tidy` | run `.clang-tidy` over `src/` |

The format and tidy targets are only created when `clang-format` and
`clang-tidy` are found. Homebrew's LLVM is keg-only, so its tools live in
`/opt/homebrew/opt/llvm/bin`; CMake looks there as well.

`.editorconfig`, `.clang-format` and `.clang-tidy` keep editors and CI
consistent.

## Editor support

CMake writes `compile_commands.json` into each preset build directory
(`build/release/compile_commands.json`, ...). Point clangd at it, for example
with a symlink at the repository root:

```sh
ln -sf build/release/compile_commands.json compile_commands.json
```

The symlink is git-ignored.

## Continuous integration

`.github/workflows/ci.yml` runs on every push and pull request on
`ubuntu-latest`: configure the `ci` preset with `clang++`, build, run `ctest`,
check formatting with a pinned clang-format, and run clang-tidy.

## Project layout

```text
CMakeLists.txt          targets, dependencies, tooling targets
CMakePresets.json       debug / release / asan / ci presets
src/
  core.hpp              data types, constants, helper and gap declarations
  core.cpp              gap generators, samples, benchmark driver
  main.cpp              command line and output
tests/
  test_core.cpp
.github/workflows/ci.yml
```

## Contributing

Contributions are welcome! Please feel free to submit a pull request.

## License

This project is licensed under the MIT License. See the LICENSE file for details.

## Disclaimer

This is a high-level summary of the project. For a detailed understanding, you should review the code and comments in the repository.
