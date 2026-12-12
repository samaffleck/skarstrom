#pragma once

// Forward-mode automatic differentiation with N directional derivatives
// ("tangent lanes") carried next to each value.
//
//   Dual<N> x;   x.v: the value;  x.d[k]: the derivative along seed direction k.
//
// A residual written once as a template on its scalar type evaluates to the
// same doubles when the scalar is double, and to the value plus N columns of
// its Jacobian (or N compressed colour groups) when it is Dual<N>.
//
// Conventions (they decide which derivative AD gives at a kink; AD smooths
// nothing, it differentiates the branch the value takes):
//  * Comparisons compare the values only, so a branch is written once and is
//    taken on the value: `if (x < 0.0)` means the same for a double and a dual.
//  * max(a, b) returns a when a.v >= b.v: at a tie the derivative is a's.
//    min(a, b) returns a when a.v <= b.v: at a tie the derivative is a's.
//    These are the conventions of std::max / std::min for equal arguments.
//  * clamp(x, lo, hi) returns lo when x < lo, hi when x > hi, and x otherwise:
//    at a bound the derivative is x's; strictly outside it is the bound's (0
//    for a constant bound), so a clamped value has a one-sided (zero)
//    derivative.
//  * abs(x) at x == 0 has derivative +x.d (the right-hand derivative).
//  * clip_low(x, lo) returns the value max(x, lo) but ALWAYS the derivative of
//    x: the right-hand derivative of the clip at x <= lo. Use it where a clip
//    at zero only guards a non-physical iterate (an activity, a coverage) and
//    the Newton matrix should keep the coupling. It changes only derivatives,
//    never values.
//  * sqrt, cbrt and pow with a non-integer exponent have an unbounded
//    derivative at 0; they return the derivative the formula gives (inf or
//    nan), as a difference quotient would blow up. Guard the argument first.
//
// Values are computed with exactly the double operations the double code
// performs (a / b is a division, never a * (1 / b)), so a dual's value is
// bit-identical to the double evaluation of the same expression.
//
// The mixed double (op) Dual operators matter for speed: without them every
// constant would be promoted to a dual with N zero derivatives.
//
// val(x) returns the value of a dual and x itself for a double, so code that
// must leave the derivative path (a log message, a table look-up index) can
// say so explicitly.

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

namespace adsim::ad {

  template <int N>
  struct Dual {
    static_assert(N > 0, "Dual<N> needs at least one lane");
    static constexpr int kWidth = N;

    double v = 0.0;
    std::array<double, N> d{};

    constexpr Dual() = default;
    constexpr Dual(double value) : v(value), d{} {}  // NOLINT: implicit by design (constants)
    constexpr Dual(double value, const std::array<double, N>& derivs) : v(value), d(derivs) {}

    // A variable seeded along lane k (derivative 1 there, 0 elsewhere).
    static constexpr Dual Variable(double value, int lane) {
      Dual x(value);
      if (lane >= 0 && lane < N) x.d[lane] = 1.0;
      return x;
    }

    // --- compound assignment ------------------------------------------------
    Dual& operator+=(const Dual& b) { v += b.v; for (int k = 0; k < N; ++k) d[k] += b.d[k]; return *this; }
    Dual& operator-=(const Dual& b) { v -= b.v; for (int k = 0; k < N; ++k) d[k] -= b.d[k]; return *this; }
    Dual& operator*=(const Dual& b) {
      for (int k = 0; k < N; ++k) d[k] = d[k] * b.v + v * b.d[k];
      v *= b.v;
      return *this;
    }
    Dual& operator/=(const Dual& b) {
      const double inv = 1.0 / b.v;
      const double q = v / b.v;  // the value exactly as double division gives it
      for (int k = 0; k < N; ++k) d[k] = (d[k] - q * b.d[k]) * inv;
      v = q;
      return *this;
    }
    Dual& operator+=(double b) { v += b; return *this; }
    Dual& operator-=(double b) { v -= b; return *this; }
    Dual& operator*=(double b) { v *= b; for (int k = 0; k < N; ++k) d[k] *= b; return *this; }
    Dual& operator/=(double b) { const double inv = 1.0 / b; v /= b; for (int k = 0; k < N; ++k) d[k] *= inv; return *this; }

    // --- arithmetic (hidden friends: found by ADL only) ---------------------
    friend Dual operator+(const Dual& a) { return a; }
    friend Dual operator-(const Dual& a) {
      Dual r;
      r.v = -a.v;
      for (int k = 0; k < N; ++k) r.d[k] = -a.d[k];
      return r;
    }
    friend Dual operator+(const Dual& a, const Dual& b) {
      Dual r;
      r.v = a.v + b.v;
      for (int k = 0; k < N; ++k) r.d[k] = a.d[k] + b.d[k];
      return r;
    }
    friend Dual operator-(const Dual& a, const Dual& b) {
      Dual r;
      r.v = a.v - b.v;
      for (int k = 0; k < N; ++k) r.d[k] = a.d[k] - b.d[k];
      return r;
    }
    friend Dual operator*(const Dual& a, const Dual& b) {
      Dual r;
      r.v = a.v * b.v;
      for (int k = 0; k < N; ++k) r.d[k] = a.d[k] * b.v + a.v * b.d[k];
      return r;
    }
    friend Dual operator/(const Dual& a, const Dual& b) {
      Dual r;
      const double inv = 1.0 / b.v;
      r.v = a.v / b.v;
      for (int k = 0; k < N; ++k) r.d[k] = (a.d[k] - r.v * b.d[k]) * inv;
      return r;
    }
    // Mixed: the double is a constant, no lanes to combine.
    friend Dual operator+(const Dual& a, double b) { Dual r = a; r.v += b; return r; }
    friend Dual operator+(double a, const Dual& b) { Dual r = b; r.v += a; return r; }
    friend Dual operator-(const Dual& a, double b) { Dual r = a; r.v -= b; return r; }
    friend Dual operator-(double a, const Dual& b) {
      Dual r;
      r.v = a - b.v;
      for (int k = 0; k < N; ++k) r.d[k] = -b.d[k];
      return r;
    }
    friend Dual operator*(const Dual& a, double b) {
      Dual r;
      r.v = a.v * b;
      for (int k = 0; k < N; ++k) r.d[k] = a.d[k] * b;
      return r;
    }
    friend Dual operator*(double a, const Dual& b) {
      Dual r;
      r.v = a * b.v;
      for (int k = 0; k < N; ++k) r.d[k] = a * b.d[k];
      return r;
    }
    friend Dual operator/(const Dual& a, double b) {
      Dual r;
      r.v = a.v / b;
      const double inv = 1.0 / b;
      for (int k = 0; k < N; ++k) r.d[k] = a.d[k] * inv;
      return r;
    }
    friend Dual operator/(double a, const Dual& b) {
      Dual r;
      const double inv = 1.0 / b.v;
      r.v = a / b.v;
      const double s = -r.v * inv;  // d(a / b) = -a / b^2 db
      for (int k = 0; k < N; ++k) r.d[k] = s * b.d[k];
      return r;
    }

    // --- comparisons: on the value only -------------------------------------
    friend bool operator==(const Dual& a, const Dual& b) { return a.v == b.v; }
    friend bool operator!=(const Dual& a, const Dual& b) { return a.v != b.v; }
    friend bool operator<(const Dual& a, const Dual& b) { return a.v < b.v; }
    friend bool operator<=(const Dual& a, const Dual& b) { return a.v <= b.v; }
    friend bool operator>(const Dual& a, const Dual& b) { return a.v > b.v; }
    friend bool operator>=(const Dual& a, const Dual& b) { return a.v >= b.v; }
    friend bool operator==(const Dual& a, double b) { return a.v == b; }
    friend bool operator!=(const Dual& a, double b) { return a.v != b; }
    friend bool operator<(const Dual& a, double b) { return a.v < b; }
    friend bool operator<=(const Dual& a, double b) { return a.v <= b; }
    friend bool operator>(const Dual& a, double b) { return a.v > b; }
    friend bool operator>=(const Dual& a, double b) { return a.v >= b; }
    friend bool operator==(double a, const Dual& b) { return a == b.v; }
    friend bool operator!=(double a, const Dual& b) { return a != b.v; }
    friend bool operator<(double a, const Dual& b) { return a < b.v; }
    friend bool operator<=(double a, const Dual& b) { return a <= b.v; }
    friend bool operator>(double a, const Dual& b) { return a > b.v; }
    friend bool operator>=(double a, const Dual& b) { return a >= b.v; }

    // --- elementary functions (chain rule: f(v), f'(v) d) -------------------
    friend Dual exp(const Dual& a) { const double e = std::exp(a.v); return Chain(a, e, e); }
    friend Dual log(const Dual& a) { return Chain(a, std::log(a.v), 1.0 / a.v); }
    friend Dual sqrt(const Dual& a) { const double s = std::sqrt(a.v); return Chain(a, s, 0.5 / s); }
    friend Dual cbrt(const Dual& a) { const double c = std::cbrt(a.v); return Chain(a, c, 1.0 / (3.0 * c * c)); }
    friend Dual tanh(const Dual& a) { const double t = std::tanh(a.v); return Chain(a, t, 1.0 - t * t); }
    friend Dual atan(const Dual& a) { return Chain(a, std::atan(a.v), 1.0 / (1.0 + a.v * a.v)); }
    friend Dual sin(const Dual& a) { return Chain(a, std::sin(a.v), std::cos(a.v)); }
    friend Dual cos(const Dual& a) { return Chain(a, std::cos(a.v), -std::sin(a.v)); }
    friend Dual erf(const Dual& a) {
      constexpr double k2OverSqrtPi = 1.1283791670955126;  // 2 / sqrt(pi)
      return Chain(a, std::erf(a.v), k2OverSqrtPi * std::exp(-a.v * a.v));
    }
    friend Dual abs(const Dual& a) { return a.v < 0.0 ? -a : a; }  // derivative +d at 0
    friend Dual fabs(const Dual& a) { return abs(a); }
    // x^p, p constant: p x^(p-1) dx. The integer powers 1 and 2 are exact.
    friend Dual pow(const Dual& a, double p) {
      if (p == 1.0) return a;
      if (p == 2.0) return a * a;
      const double f = std::pow(a.v, p);
      return Chain(a, f, p * std::pow(a.v, p - 1.0));
    }
    // b^x, b constant: b^x ln b dx.
    friend Dual pow(double b, const Dual& a) { const double f = std::pow(b, a.v); return Chain(a, f, f * std::log(b)); }
    // x^y: x^y (y' ln x + y x' / x).
    friend Dual pow(const Dual& a, const Dual& b) {
      Dual r;
      r.v = std::pow(a.v, b.v);
      const double da = b.v * std::pow(a.v, b.v - 1.0);
      const double db = a.v > 0.0 ? r.v * std::log(a.v) : 0.0;
      for (int k = 0; k < N; ++k) r.d[k] = da * a.d[k] + db * b.d[k];
      return r;
    }

  private:
    // f(a) with value f and derivative df / da = slope.
    static Dual Chain(const Dual& a, double f, double slope) {
      Dual r;
      r.v = f;
      for (int k = 0; k < N; ++k) r.d[k] = slope * a.d[k];
      return r;
    }
  };

  // --- generic helpers: the same call for double and Dual ---------------------

  template <class T> struct IsDual : std::false_type {};
  template <int N> struct IsDual<Dual<N>> : std::true_type {};

  inline double val(double x) { return x; }
  template <int N> inline double val(const Dual<N>& x) { return x.v; }

  // max / min / clamp over any mix of double and Dual (see the conventions
  // above). The result type is the dual type when either argument is one.
  inline double max(double a, double b) { return a >= b ? a : b; }
  inline double min(double a, double b) { return a <= b ? a : b; }
  template <int N> inline Dual<N> max(const Dual<N>& a, const Dual<N>& b) { return a.v >= b.v ? a : b; }
  template <int N> inline Dual<N> max(const Dual<N>& a, double b) { return a.v >= b ? a : Dual<N>(b); }
  template <int N> inline Dual<N> max(double a, const Dual<N>& b) { return a >= b.v ? Dual<N>(a) : b; }
  template <int N> inline Dual<N> min(const Dual<N>& a, const Dual<N>& b) { return a.v <= b.v ? a : b; }
  template <int N> inline Dual<N> min(const Dual<N>& a, double b) { return a.v <= b ? a : Dual<N>(b); }
  template <int N> inline Dual<N> min(double a, const Dual<N>& b) { return a <= b.v ? Dual<N>(a) : b; }

  inline double clamp(double x, double lo, double hi) { return x < lo ? lo : (hi < x ? hi : x); }
  template <class X, class L, class H>
  inline X clamp(const X& x, const L& lo, const H& hi) {
    if (x < lo) return X(lo);
    if (hi < x) return X(hi);
    return x;
  }

  // The value max(x, lo) with the derivative of x (see the conventions).
  inline double clip_low(double x, double lo) { return x > lo ? x : lo; }
  template <int N> inline Dual<N> clip_low(const Dual<N>& x, double lo) {
    Dual<N> r = x;
    if (!(x.v > lo)) r.v = lo;
    return r;
  }

  // The engine's one AD type: 16 lanes, i.e. 16 colour groups per pass. A
  // Jacobian with G colour groups takes ceil(G / 16) passes.
  inline constexpr int kJetWidth = 16;
  using Jet = Dual<kJetWidth>;

} // namespace adsim::ad
