/*
 main.cpp
 Shell-aio

 Created by Phil Huffman on 12/21/21.
 Copyright © 2021 Phil Huffman. All rights reserved.
*/

#include "core.hpp"

#include <charconv>
#include <filesystem>
#include <iostream>
#include <locale>
#include <string>
#include <system_error>
#include <vector>

namespace {

void printUsage(std::ostream& out, const char* program) {
  out << "Usage: " << program << " [options]\n"
      << "\n"
      << "Benchmark shell sort gap sequences on generated sample vectors and\n"
      << "report the fastest sequence for each distribution and size.\n"
      << "\n"
      << "Options:\n"
      << "  -h, --help            Show this message and exit.\n"
      << "  -s, --size N          Sample size to benchmark (repeatable,\n"
      << "                        N >= 2). Defaults to 1000000 10000000\n"
      << "                        100000000 1000000000.\n"
      << "  -p, --passes N        Measurement passes over every sequence\n"
      << "                        (default " << MAX_Passes << ").\n"
      << "  -o, --output-dir DIR  Directory for the CSV reports (default "
      << DEFAULT_RESULTS_DIR << ").\n";
}

int usageError(const std::string& message, const char* program) {
  std::cerr << program << ": " << message << '\n';
  printUsage(std::cerr, program);
  return VALUE_ERROR;
}

bool parseCount(const std::string& text, ul& value) {
  const char* first(text.data());
  const char* last(first + text.size());
  const auto result(std::from_chars(first, last, value));
  return result.ec == std::errc() && result.ptr == last;
}

} // namespace

int main(int argc, char* argv[]) {
  std::locale loc(std::cout.getloc(), new my_numpunct);
  std::cout.imbue(loc);

  vul sizes;
  int passes(MAX_Passes);
  std::string outputDir(DEFAULT_RESULTS_DIR);

  for (int i = 1; i < argc; ++i) {
    const std::string arg(argv[i]);
    if (arg == "-h" || arg == "--help") {
      printUsage(std::cout, argv[0]);
      return OK;
    }
    if (arg != "-s" && arg != "--size" && arg != "-p" && arg != "--passes" &&
        arg != "-o" && arg != "--output-dir")
      return usageError("Unknown argument '" + arg + "'.", argv[0]);
    if (i + 1 >= argc)
      return usageError("Missing value for " + arg + ".", argv[0]);

    const std::string value(argv[++i]);
    if (arg == "-s" || arg == "--size") {
      ul size(0);
      if (!parseCount(value, size))
        return usageError("Invalid --size value '" + value + "'.", argv[0]);
      if (size < 2)
        return usageError("--size requires at least 2 elements.", argv[0]);
      sizes.push_back(size);
    } else if (arg == "-p" || arg == "--passes") {
      ul count(0);
      if (!parseCount(value, count) || count == 0 ||
          count > static_cast<ul>(iMax))
        return usageError("Invalid --passes value '" + value + "'.", argv[0]);
      passes = static_cast<int>(count);
    } else {
      if (value.empty())
        return usageError("Invalid --output-dir value.", argv[0]);
      outputDir = value;
    }
  }

  if (sizes.empty())
    sizes = defaultSampleSizes();

  FN_Base = outputDir;
  if (FN_Base.back() != '/')
    FN_Base.push_back('/');

  std::error_code ec;
  std::filesystem::create_directories(FN_Base, ec);
  if (ec) {
    logError("Cannot create results directory " + FN_Base + ": " +
             ec.message() + ".");
    return VALUE_ERROR;
  }

  init(sizes, passes);
  return OK;
}
