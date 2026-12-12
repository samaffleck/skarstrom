// test_ad.cpp
//
// adsim/math/ad.h: forward-mode AD with N tangent lanes. Derivatives against
// closed forms, values bit-identical to the double expression, the mixed
// double (op) Dual operators, comparisons on the value, and the kink
// conventions (max / min ties, clamp, abs at 0, clip_low).

#include <cmath>

#include <gtest/gtest.h>

#include "adsim/math/ad.h"

namespace adsim::ad {

  namespace {
    using D2 = Dual<2>;
    constexpr double kTol = 1e-14;
  } // namespace

  TEST(Dual, ArithmeticDerivatives) {
    const D2 x = D2::Variable(1.7, 0);
    const D2 y = D2::Variable(-0.4, 1);
    const D2 f = x * y + x / y - (x - y) * (x - y);
    // df/dx = y + 1/y - 2 (x - y); df/dy = x - x/y^2 + 2 (x - y)
    EXPECT_NEAR(f.d[0], -0.4 + 1 / -0.4 - 2 * (1.7 + 0.4), kTol * 10);
    EXPECT_NEAR(f.d[1], 1.7 - 1.7 / 0.16 + 2 * (1.7 + 0.4), kTol * 100);
    EXPECT_EQ(f.v, 1.7 * -0.4 + 1.7 / -0.4 - (1.7 + 0.4) * (1.7 + 0.4));
  }

  TEST(Dual, ValuesAreTheDoubleExpression) {
    // Division is a division (not a * (1 / b)), so values match bit for bit.
    const double a = 0.1, b = 3.0, c = 7.3;
    const D2 A = D2::Variable(a, 0), B = D2::Variable(b, 1);
    EXPECT_EQ((A / B).v, a / b);
    EXPECT_EQ((c / B).v, c / b);
    EXPECT_EQ((A / c).v, a / c);
    D2 Q = A;
    Q /= B;
    EXPECT_EQ(Q.v, a / b);
    EXPECT_EQ(exp(A * c / B).v, std::exp(a * c / b));
    EXPECT_EQ(tanh(A).v, std::tanh(a));
  }

  TEST(Dual, MixedOperatorsLeaveTheConstantWithoutLanes) {
    const D2 x = D2::Variable(2.0, 0);
    const D2 r = 3.0 * x + 1.0 - x / 4.0 + 2.0 / x - (5.0 - x);
    // dr/dx = 3 - 1/4 - 2/x^2 + 1
    EXPECT_NEAR(r.d[0], 3.0 - 0.25 - 0.5 + 1.0, kTol);
    EXPECT_EQ(r.d[1], 0.0);
  }

  TEST(Dual, ElementaryFunctions) {
    const double v = 0.37;
    const D2 x = D2::Variable(v, 0);
    EXPECT_NEAR(exp(x).d[0], std::exp(v), kTol);
    EXPECT_NEAR(log(x).d[0], 1 / v, kTol * 10);
    EXPECT_NEAR(sqrt(x).d[0], 0.5 / std::sqrt(v), kTol * 10);
    EXPECT_NEAR(cbrt(x).d[0], 1.0 / (3.0 * std::cbrt(v) * std::cbrt(v)), kTol * 10);
    EXPECT_NEAR(tanh(x).d[0], 1 - std::tanh(v) * std::tanh(v), kTol);
    EXPECT_NEAR(atan(x).d[0], 1 / (1 + v * v), kTol);
    EXPECT_NEAR(erf(x).d[0], 2 / std::sqrt(M_PI) * std::exp(-v * v), kTol);
    EXPECT_NEAR(pow(x, 2.5).d[0], 2.5 * std::pow(v, 1.5), kTol);
    EXPECT_NEAR(pow(2.0, x).d[0], std::pow(2.0, v) * std::log(2.0), kTol);
    const D2 y = D2::Variable(1.3, 1);
    const D2 p = pow(x, y);  // x^y: y x^(y-1) dx + x^y ln x dy
    EXPECT_NEAR(p.d[0], 1.3 * std::pow(v, 0.3), kTol * 10);
    EXPECT_NEAR(p.d[1], std::pow(v, 1.3) * std::log(v), kTol * 10);
  }

  TEST(Dual, ComparisonsUseTheValue) {
    const D2 a = D2::Variable(1.0, 0);
    D2 b(1.0);
    b.d[1] = 5.0;
    EXPECT_TRUE(a == b);
    EXPECT_FALSE(a < b);
    EXPECT_TRUE(a <= 1.0);
    EXPECT_TRUE(0.5 < a);
  }

  TEST(Dual, KinkConventions) {
    const D2 a = D2::Variable(1.0, 0);
    const D2 b = D2::Variable(1.0, 1);
    // Ties: the first argument's derivative.
    EXPECT_EQ(max(a, b).d[0], 1.0);
    EXPECT_EQ(max(a, b).d[1], 0.0);
    EXPECT_EQ(min(b, a).d[1], 1.0);
    EXPECT_EQ(max(a, 1.0).d[0], 1.0);
    EXPECT_EQ(max(1.0, a).d[0], 0.0);
    // clamp: at a bound the derivative is x's; outside, the bound's (0).
    EXPECT_EQ(clamp(a, 0.0, 1.0).d[0], 1.0);
    EXPECT_EQ(clamp(D2::Variable(1.5, 0), 0.0, 1.0).d[0], 0.0);
    EXPECT_EQ(clamp(D2::Variable(1.5, 0), 0.0, 1.0).v, 1.0);
    // abs at 0: the right-hand derivative.
    EXPECT_EQ(abs(D2::Variable(0.0, 0)).d[0], 1.0);
    EXPECT_EQ(abs(D2::Variable(-2.0, 0)).d[0], -1.0);
    // clip_low: the value of max(x, lo), always the derivative of x.
    const D2 c = clip_low(D2::Variable(-1e-9, 0), 0.0);
    EXPECT_EQ(c.v, 0.0);
    EXPECT_EQ(c.d[0], 1.0);
    EXPECT_EQ(clip_low(-1e-9, 0.0), 0.0);
  }

  TEST(Dual, DoubleHelpersMatchTheStandardOnes) {
    EXPECT_EQ(max(2.0, 3.0), 3.0);
    EXPECT_EQ(min(2.0, 3.0), 2.0);
    EXPECT_EQ(clamp(4.0, 0.0, 1.0), 1.0);
    EXPECT_EQ(val(2.5), 2.5);
    EXPECT_EQ(val(D2::Variable(2.5, 0)), 2.5);
  }

  TEST(Dual, JetIsSixteenLanes) {
    static_assert(Jet::kWidth == 16);
    Jet x = Jet::Variable(0.5, 15);
    const Jet y = x * x;
    EXPECT_EQ(y.d[15], 1.0);
    EXPECT_EQ(y.d[0], 0.0);
  }

} // namespace adsim::ad
