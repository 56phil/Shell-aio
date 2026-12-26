#include "core.hpp"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cctype>
#include <cstddef>
#include <functional>
#include <random>
#include <string>
#include <vector>

namespace {

vi pseudoRandomSample(std::size_t n) {
  // Fixed seed: the values need not match across standard libraries, only
  // across runs of one build, because every expectation is derived from them.
  std::mt19937 gen(20240210U);
  std::uniform_int_distribution<int> dist(-1000, 1000);
  vi sample(n);
  for (auto& value : sample) {
    value = dist(gen);
  }
  return sample;
}

vi sortedCopy(vi sample) {
  std::sort(sample.begin(), sample.end());
  return sample;
}

bool allDigits(const std::string& text, const std::string& pattern) {
  if (text.size() != pattern.size())
    return false;
  for (std::size_t i = 0; i < pattern.size(); ++i) {
    const auto c = static_cast<unsigned char>(text[i]);
    if (pattern[i] == 'd' ? std::isdigit(c) == 0 : text[i] != pattern[i])
      return false;
  }
  return true;
}

} // namespace

TEST_CASE("shellSort matches std::sort for every gap sequence", "[sort]") {
  const vi sample(pseudoRandomSample(257));
  const vi expected(sortedCopy(sample));

  const std::vector<vul> sequences = {
      {1}, {2, 1}, {4, 1}, {7, 3, 1}, {8, 4, 2, 1}, {64, 16, 4, 1},
  };

  for (const auto& gaps : sequences) {
    vi work(sample);
    shellSort(work, gaps);
    CHECK(work == expected);
  }
}

TEST_CASE("shellSort sorts vectors with duplicate keys", "[sort]") {
  vi sample;
  for (int i = 0; i < 200; ++i)
    sample.push_back((i * 37) % 23 - 11);

  vi work(sample);
  shellSort(work, vul({5, 2, 1}));
  CHECK(work == sortedCopy(sample));
}

TEST_CASE("shellSort sorts doubles and already ordered input", "[sort]") {
  vd reals({3.5, -1.25, 0.0, 9.75, -4.5, 2.0});
  shellSort(reals, vul({3, 1}));
  CHECK(reals == vd({-4.5, -1.25, 0.0, 2.0, 3.5, 9.75}));

  vi ascending;
  for (int i = 0; i < 64; ++i)
    ascending.push_back(i);
  vi descending(ascending.rbegin(), ascending.rend());

  shellSort(ascending, vul({4, 1}));
  shellSort(descending, vul({4, 1}));
  CHECK(ascending.front() == 0);
  CHECK(ascending.back() == 63);
  CHECK(ascending == descending);
}

TEST_CASE("shellSort leaves empty and single-element vectors alone", "[sort]") {
  vi empty;
  shellSort(empty, vul());
  CHECK(empty.empty());

  vi one({42});
  shellSort(one, vul({1}));
  REQUIRE(one.size() == 1);
  CHECK(one.front() == 42);
}

TEST_CASE("shell gaps halve until one", "[gaps]") {
  vul gaps;
  shell(gaps, 16);
  CHECK(gaps == vul({8, 4, 2, 1}));

  gaps.clear();
  shell(gaps, 1);
  CHECK(gaps.empty());
}

TEST_CASE("classic gap sequences follow their recurrences", "[gaps]") {
  vul gaps;

  frank(gaps, 10);
  CHECK(gaps == vul({5, 3, 1}));

  gaps.clear();
  hibbard(gaps, 16);
  CHECK(gaps == vul({1, 3, 7, 15}));

  gaps.clear();
  knuth(gaps, 100);
  CHECK(gaps == vul({1, 4, 13}));

  gaps.clear();
  papernov(gaps, 10);
  CHECK(gaps == vul({1, 5, 9}));

  gaps.clear();
  gonnet(gaps, 10);
  CHECK(gaps == vul({4, 1}));

  gaps.clear();
  tokuda(gaps, 10);
  CHECK(gaps == vul({1, 3, 9, 19}));

  gaps.clear();
  sedgewick82(gaps, 10);
  CHECK(gaps == vul({1, 8, 15}));

  gaps.clear();
  pratt(gaps, 10);
  CHECK(gaps == vul({1, 2, 3, 4, 6, 8, 9}));
}

TEST_CASE("ciura gaps extend by a factor of eight", "[gaps]") {
  vul gaps;
  ciura(gaps, 10);
  CHECK(gaps == vul({1, 4, 10, 23, 57, 132, 301, 701, 1750}));

  gaps.clear();
  ciura(gaps, 100000);
  REQUIRE(gaps.size() == 11);
  CHECK(gaps.back() == 112000);
  CHECK(gaps.front() == 1);
}

TEST_CASE("minFillGaps halves until one", "[gaps]") {
  vul gaps;
  minFillGaps(gaps, 10);
  CHECK(gaps == vul({9, 5, 3, 1}));

  gaps = {7};
  minFillGaps(gaps, 5);
  CHECK(gaps == vul({5, 3, 1}));
}

TEST_CASE("inspectGaps normalizes every generator", "[gaps]") {
  const std::vector<std::function<void(vul&, ul)>> generators = {
      ciura, frank, gonnet, hibbard,     knuth,       papernov,
      phil,  pratt, shell,  sedgewick82, sedgewick86, tokuda};

  for (ul size : {1000UL, 4096UL, 100000UL}) {
    for (const auto& generator : generators) {
      vul gaps;
      generator(gaps, size);
      REQUIRE(!gaps.empty());

      inspectGaps(gaps, size);
      REQUIRE(!gaps.empty());
      CHECK(gaps.back() == 1);
      CHECK(gaps.front() < size);
      for (std::size_t i = 1; i < gaps.size(); ++i)
        CHECK(gaps[i - 1] > gaps[i]);
    }
  }
}

TEST_CASE("gaps2string prefixes every gap with the delimiter", "[gaps]") {
  std::string text;
  gaps2string(text, vul({10, 4, 1}), " ");
  CHECK(text == " 10 4 1");

  gaps2string(text, vul(), ",");
  CHECK(text.empty());
}

TEST_CASE("median handles odd and even counts", "[stats]") {
  CHECK(median(vi({3})) == 3);
  CHECK(median(vi({5, 1, 3})) == 3);
  CHECK(median(vi({-4, -1, -9})) == -4);

  // Even counts average the middle pair in the element type, so integers
  // truncate.
  CHECK(median(vi({4, 1, 3, 2})) == 2);
  CHECK(median(vi({1, 2})) == 1);

  CHECK(median(vd({1.5, 2.5, 0.5})) == 1.5);
  CHECK(median(vd({1.0, 3.0})) == 2.0);
}

TEST_CASE("median leaves its argument untouched", "[stats]") {
  vi input({4, 1, 3, 2});
  CHECK(median(input) == 2);
  CHECK(input == vi({4, 1, 3, 2}));
}

TEST_CASE("average truncates for integer vectors", "[stats]") {
  CHECK(average(vi({7})) == 7);
  CHECK(average(vi({1, 2, 3, 4})) == 2);
  CHECK(average(vi({2, 2, 2})) == 2);
  CHECK(average(vi({0})) == 0);
}

TEST_CASE("average keeps fractional means for real vectors", "[stats]") {
  CHECK(average(vd({1.0, 2.0})) == 1.5);
  CHECK(average(vd({2.0, 2.0})) == 2.0);
  CHECK(average(vd({0.5, 1.5, 3.0})) == 5.0 / 3.0);
}

TEST_CASE("zeroOrMany pluralizes counts", "[format]") {
  CHECK(zeroOrMany(0) == "s");
  CHECK(zeroOrMany(1) == "");
  CHECK(zeroOrMany(2) == "s");
  CHECK(zeroOrMany(1000) == "s");
}

TEST_CASE("formatMicroSeconds renders seconds with three decimals",
          "[format]") {
  std::string text;

  formatMicroSeconds(text, 0, 3, false, false);
  CHECK(text == "    0.000");

  formatMicroSeconds(text, 250000, 3, false, false);
  CHECK(text == "    0.250");

  formatMicroSeconds(text, 1000000, 3, false, false);
  CHECK(text == "    1.000");
}

TEST_CASE("formatMicroSeconds adds minutes and hours", "[format]") {
  std::string text;

  formatMicroSeconds(text, 60000000, 3, false, false);
  CHECK(text == "       1:00.000");

  formatMicroSeconds(text, 61000000, 3, false, false);
  CHECK(text == "       1:01.000");

  formatMicroSeconds(text, 3661000000, 3, false, false);
  CHECK(text == "    1:01:      01.000");
}

TEST_CASE("formatMicroSeconds honours the requested precision", "[format]") {
  std::string text;

  formatMicroSeconds(text, 1500000, 1, false, false);
  CHECK(text == "    1.5");

  formatMicroSeconds(text, 1500000, 6, false, false);
  CHECK(text == "    1.500000");
}

TEST_CASE("formatTime renders date and time stamps", "[format]") {
  std::string text;

  formatTime(text, false, true);
  CHECK(allDigits(text, "dd:dd:dd"));

  formatTime(text, true, false);
  CHECK(allDigits(text, "dddd-dd-dd"));

  formatTime(text, true, true);
  CHECK(allDigits(text, "dddd-dd-ddTdd:dd:dd"));
}
