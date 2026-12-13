#ifndef EXASIM_NEWTON_GMRES_CAP_HPP
#define EXASIM_NEWTON_GMRES_CAP_HPP
// Opt-in GMRES iteration schedule across the Newton iterations of one nonlinear solve.
//
//   NewtonGMRESfirst  = B   cap Newton iteration 0 at B GMRES iterations (0: off)
//   NewtonGMRESgrowth = G   cap iteration k>0 at B*G^k, G in (1,1000] (0: only iteration 0 is capped)
//
// Both are solver configuration keys (pdeapp.txt and the MATLAB/Python/Julia pde
// struct). The cap never exceeds the configured linearSolverMaxIter (GMRESiter), which
// is restored when the nonlinear solve returns. Linear and nonlinear tolerances are
// unchanged. Early Newton directions rarely need a tight linear solve, so the first
// solves can stop sooner. Only the native HDG Newton solver honors the schedule;
// setup rejects it for LDG (PTC) and for the coupled HDG/LDG solver.
//
// app.bin layout. app.solversparam is
//   [NewtonTol, GMREStol, matvectol, NLparam, user extras..., (first, growth, marker)]
// where the trailing triple is written only when a schedule is configured and the
// marker is kNewtonGmresMarker. Files written before the schedule existed carry user
// extras directly after the four fixed values, so a schedule is recognised only by
// the trailing marker, never by length. Files without a schedule are unchanged.
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace exasim {

// Exactly representable in float and double (so USE_FLOAT builds decode it too).
constexpr double kNewtonGmresMarker = -9876543.0;
constexpr int kNewtonGmresFirstMax = 100000;

struct NewtonGmresCap {
  int first = 0;       // 0: disabled
  double growth = 0;   // 0: only iteration 0 is capped

  bool enabled() const { return first > 0; }

  // GMRES iteration limit for Newton iteration k, given the configured limit.
  template <class I> I limit(I nominal, int k) const {
    if (!enabled() || nominal < 1 || k < 0) return nominal;
    double cap = double(nominal);
    if (k == 0) cap = first;
    else if (growth > 0) cap = first * std::pow(growth, k);
    return cap < double(nominal) ? I(std::ceil(cap)) : nominal;
  }

  // Validated schedule from the configured values (doubles, as stored in app.solversparam).
  static NewtonGmresCap make(double first, double growth) {
    NewtonGmresCap c;
    if (!(first == 0 || (first >= 1 && first <= kNewtonGmresFirstMax && first == std::floor(first))))
      throw std::invalid_argument("NewtonGMRESfirst must be 0 (off) or a positive integer up to 100000");
    if (!(growth == 0 || (growth > 1.0 && growth <= 1000.0)))
      throw std::invalid_argument("NewtonGMRESgrowth must be 0 (off) or a number in (1,1000]");
    c.first = int(first);
    c.growth = growth;
    return c;
  }
};

// Schedule from app.solversparam (n values). Disabled unless the trailing marker is present.
template <class T> NewtonGmresCap decodeNewtonGmres(const T* values, long long n) {
  if (!values || n < 7 || double(values[n - 1]) != kNewtonGmresMarker) return NewtonGmresCap{};
  return NewtonGmresCap::make(double(values[n - 3]), double(values[n - 2]));
}

// Appends the schedule trailer to a solversparam vector (fixed values and user extras
// already in place). Nothing is appended when both settings are 0.
inline void appendNewtonGmres(std::vector<double>& solversparam, double first, double growth) {
  if (first == 0 && growth == 0) return;
  NewtonGmresCap::make(first, growth);
  solversparam.push_back(first);
  solversparam.push_back(growth);
  solversparam.push_back(kNewtonGmresMarker);
}

// Strict scalar parse of NewtonGMRESgrowth from a pdeapp.txt value (text before ';').
inline double parseNewtonGmresGrowth(const std::string& text) {
  std::size_t consumed = 0;
  double value;
  try {
    value = std::stod(text, &consumed);
  } catch (const std::exception&) {
    throw std::invalid_argument("NewtonGMRESgrowth must be a finite number");
  }
  if (text.find_first_not_of(" \t\r\n", consumed) != std::string::npos)
    throw std::invalid_argument("NewtonGMRESgrowth must be a scalar number");
  if (!std::isfinite(value)) throw std::invalid_argument("NewtonGMRESgrowth must be a finite number");
  NewtonGmresCap::make(0, value);
  return value;
}

// Restores the configured GMRES limit on every exit from the nonlinear solve.
template <class I> struct GmresLimitRestore {
  I& limit;
  const I nominal;
  explicit GmresLimitRestore(I& l) : limit(l), nominal(l) {}
  ~GmresLimitRestore() { limit = nominal; }
  GmresLimitRestore(const GmresLimitRestore&) = delete;
  GmresLimitRestore& operator=(const GmresLimitRestore&) = delete;
};

}  // namespace exasim

#endif
