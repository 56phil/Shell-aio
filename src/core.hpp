//
//  core.hpp
//  Shell-aio
//
//  Created by Phil Huffman on 12/21/21.
//

#ifndef SHELL_AIO_CORE_HPP
#define SHELL_AIO_CORE_HPP

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <list>
#include <locale>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

constexpr int NAN_ERROR = 16;
constexpr int VALUE_ERROR = 8;
constexpr int VECTOR_EMPTY = 4;
constexpr int DMAP_EMPTY = 2;
constexpr int GMAP_EMPTY = 1;
constexpr int OK = 0;

typedef unsigned long ul;
typedef unsigned long long ull;
typedef std::vector<int> vi;
typedef std::vector<double> vd;
typedef std::vector<ul> vul;
typedef std::vector<long> vl;
typedef std::map<std::string, vi> msvi;
typedef std::vector<std::string> vs;

using namespace std::chrono;

const bool FULL_Run(true);
const bool WARN_Lagards(true);
const int FORMATTED_MicroSecondLength(10);
const int GAPPER_Length(29);
const int MAX_DistroLines(15);
const int MAX_ERROR_LINES(15);
const int MAX_Passes(3);
const int MAX_Warnings(4);
const int MEDIAN_TrialSize(5);
const int MICROSECOND_Length(13);
const int iMax(std::numeric_limits<int>::max());
const int iMin(std::numeric_limits<int>::min());
const char* const DEFAULT_RESULTS_DIR("results/");
const ul MAX_SAMPLE_SIZE(1000000000);
const ul MIN_SAMPLE_SIZE(100000);
const vs DISTRO_NAMES({
    "Bernoulli",
    "Binomial",
    "Gamma",
    "Geometric",
    "Normal",
    "Poisson",
    "Uniform",
    "Uniform - Sorted",
    "Uniform - Sorted & Reversed",
});
const vul SIZES({
    1000000,
    10000000,
    100000000,
    1000000000,
});

// CSV destination. main overrides this from --output-dir; every writer below
// appends its own file name, so the value must end with a separator.
extern std::string FN_Base;

struct my_numpunct : std::numpunct<char> {
  std::string do_grouping() const {
    return "\03";
  }
};

struct distroData {
  ul time;
};
typedef std::map<std::string, distroData> m_s_dd;

struct runData {
  vul gaps;
};
typedef std::map<ul, runData> m_ul_rd;

struct gs {
  int warnings;
  enum errorState {
    ok = 0,
    outOfOrder = 1,
    unknown = 1 << 31,
  } status;
  std::function<void(vul&, ul)> gapFn;
  m_ul_rd results;
};
typedef std::map<std::string, gs> m_s_gs;

struct topGapper {
  std::string gapper;
  ul time;
  topGapper(ul time, std::string gapper) {
    this->time = time;
    this->gapper = gapper;
  }
};
typedef topGapper tg;
typedef std::vector<tg> vtg;

struct originalSample {
  vi sample;
  vtg results;
};
typedef std::map<ul, originalSample> m_ul_os;

struct distroStruct {
  m_ul_os originals;
};
typedef std::map<std::string, distroStruct> m_s_ds;

// ===== gap sequence generators that go into gMap ===========================
void ciura(vul&, ul);
void frank(vul&, ul);
void gonnet(vul&, ul);
void hibbard(vul&, ul);
void knuth(vul&, ul);
void papernov(vul&, ul);
void phil(vul&, ul);
void pratt(vul&, ul);
void sedgewick82(vul&, ul);
void sedgewick86(vul&, ul);
void shell(vul&, ul);
void tokuda(vul&, ul);

// ===== helpers ============================================================
void formatMicroSeconds(std::string&, const ul, const int,
                        const bool verbose = false,
                        const bool compresed = true);
void formatTime(std::string&, bool doDate = true, bool doTime = true);
void gaps2string(std::string&, const vul&, const std::string&);
void getGreatestLength(const vs&, int&);
void init(const vul& sizes, int passes);
void inspectGaps(vul&, ul);
void logError(std::string);
void minFillGaps(vul&, ul);
void randomFill(ul, vi&, std::string);
void trim(std::string&);
std::string zeroOrMany(ul);

// The built-in sweep clamped into [MIN_SAMPLE_SIZE, MAX_SAMPLE_SIZE].
vul defaultSampleSizes();

// ===== templated helpers ==================================================

template <typename T> T median(std::vector<T> a) {
  // returns median of a vector
  if (a.empty()) {
    logError("Median error. Empty.");
    exit(VECTOR_EMPTY);
  }

  if (!std::is_arithmetic_v<T>) {
    logError("Median error. Vector type not arithmetic.");
    exit(NAN_ERROR);
  }

  std::sort(a.begin(), a.end());
  auto mp = a.size() / 2;
  auto it(a.begin() + mp);

  if (a.size() & 1)
    return *it;

  return ((*it + *(it - 1)) / 2);
}

template <typename T> T average(const std::vector<T>& a) {
  // returns mean of a vector

  if (a.empty()) {
    logError("Median error. empty vector");
    exit(VECTOR_EMPTY);
  }

  if (!std::is_arithmetic_v<T>) {
    logError("Median error. Vector type not numeric.");
    exit(NAN_ERROR);
  }

  return std::accumulate(a.begin(), a.end(), T(0)) / a.size();
}

template <typename T> void shellSort(std::vector<T>& v, const vul& gaps) {
  // sorts a vector using Shell's method with provided gap sequence
  for (auto gap : gaps) {
    for (auto iti(v.begin() + gap); iti != v.end(); iti++) {
      auto tmp(*iti);
      auto itj(iti);
      for (itj = iti; itj >= v.begin() + gap && *(itj - gap) > tmp; itj -= gap)
        *itj = *(itj - gap);
      *itj = tmp;
    }
  }
}

#endif /* SHELL_AIO_CORE_HPP */
