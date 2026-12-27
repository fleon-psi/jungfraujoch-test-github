// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

// A forward-mode dual number with N derivative lanes: a value and its gradient with respect to N
// parameters. The residuals of the crystal refinement are written as templates over their scalar type,
// so the same code runs on a plain double and on this. The value part of every operation is the plain
// double arithmetic of the same expression - written the way ceres::Jet writes it, division through the
// reciprocal - so a residual evaluated on a Dual has the same value as on a Jet.
//
// EIGEN_STRONG_INLINE is __forceinline under MSVC, which otherwise leaves some of these operators as calls
// and runs the residuals at two thirds of the speed; elsewhere it is a plain inline.

#include <cmath>
#include <limits>

#include <Eigen/Core>

template<int N>
struct Dual {
    double a = 0.0;
    double v[N] = {};

    Dual() = default;
    Dual(double value) : a(value) {}   // NOLINT: implicit, a constant is a dual with zero derivatives

    static Dual Variable(double value, int lane) {
        Dual d(value);
        d.v[lane] = 1.0;
        return d;
    }

    EIGEN_STRONG_INLINE Dual &operator+=(const Dual &o) { a += o.a; for (int i = 0; i < N; i++) v[i] += o.v[i]; return *this; }
    EIGEN_STRONG_INLINE Dual &operator-=(const Dual &o) { a -= o.a; for (int i = 0; i < N; i++) v[i] -= o.v[i]; return *this; }
    EIGEN_STRONG_INLINE Dual &operator*=(const Dual &o) { *this = *this * o; return *this; }
    EIGEN_STRONG_INLINE Dual &operator/=(const Dual &o) { *this = *this / o; return *this; }

    friend EIGEN_STRONG_INLINE Dual operator+(const Dual &x) { return x; }
    friend EIGEN_STRONG_INLINE Dual operator-(const Dual &x) {
        Dual r(-x.a);
        for (int i = 0; i < N; i++) r.v[i] = -x.v[i];
        return r;
    }

    friend EIGEN_STRONG_INLINE Dual operator+(const Dual &x, const Dual &y) {
        Dual r(x.a + y.a);
        for (int i = 0; i < N; i++) r.v[i] = x.v[i] + y.v[i];
        return r;
    }
    friend EIGEN_STRONG_INLINE Dual operator+(const Dual &x, double s) { Dual r = x; r.a += s; return r; }
    friend EIGEN_STRONG_INLINE Dual operator+(double s, const Dual &x) { Dual r = x; r.a += s; return r; }

    friend EIGEN_STRONG_INLINE Dual operator-(const Dual &x, const Dual &y) {
        Dual r(x.a - y.a);
        for (int i = 0; i < N; i++) r.v[i] = x.v[i] - y.v[i];
        return r;
    }
    friend EIGEN_STRONG_INLINE Dual operator-(const Dual &x, double s) { Dual r = x; r.a -= s; return r; }
    friend EIGEN_STRONG_INLINE Dual operator-(double s, const Dual &x) {
        Dual r(s - x.a);
        for (int i = 0; i < N; i++) r.v[i] = -x.v[i];
        return r;
    }

    friend EIGEN_STRONG_INLINE Dual operator*(const Dual &x, const Dual &y) {
        Dual r(x.a * y.a);
        for (int i = 0; i < N; i++) r.v[i] = x.a * y.v[i] + x.v[i] * y.a;
        return r;
    }
    friend EIGEN_STRONG_INLINE Dual operator*(const Dual &x, double s) {
        Dual r(x.a * s);
        for (int i = 0; i < N; i++) r.v[i] = x.v[i] * s;
        return r;
    }
    friend EIGEN_STRONG_INLINE Dual operator*(double s, const Dual &x) { return x * s; }

    friend EIGEN_STRONG_INLINE Dual operator/(const Dual &x, const Dual &y) {
        const double y_inv = 1.0 / y.a;
        const double q = x.a * y_inv;
        Dual r(q);
        for (int i = 0; i < N; i++) r.v[i] = (x.v[i] - q * y.v[i]) * y_inv;
        return r;
    }
    friend EIGEN_STRONG_INLINE Dual operator/(const Dual &x, double s) {
        const double s_inv = 1.0 / s;
        return x * s_inv;
    }
    friend EIGEN_STRONG_INLINE Dual operator/(double s, const Dual &y) {
        const double y_inv = 1.0 / y.a;
        const double d = -s * y_inv * y_inv;
        Dual r(s * y_inv);
        for (int i = 0; i < N; i++) r.v[i] = d * y.v[i];
        return r;
    }

    friend bool operator<(const Dual &x, const Dual &y) { return x.a < y.a; }
    friend bool operator>(const Dual &x, const Dual &y) { return x.a > y.a; }
    friend bool operator<=(const Dual &x, const Dual &y) { return x.a <= y.a; }
    friend bool operator>=(const Dual &x, const Dual &y) { return x.a >= y.a; }
    friend bool operator==(const Dual &x, const Dual &y) { return x.a == y.a; }
    friend bool operator!=(const Dual &x, const Dual &y) { return x.a != y.a; }

    // The chain rule for a function of one argument: value f, derivative df.
    EIGEN_STRONG_INLINE Dual Chain(double f, double df) const {
        Dual r(f);
        for (int i = 0; i < N; i++) r.v[i] = df * v[i];
        return r;
    }

    friend EIGEN_STRONG_INLINE Dual sqrt(const Dual &x) {
        const double s = std::sqrt(x.a);
        return x.Chain(s, 0.5 / s);
    }
    friend EIGEN_STRONG_INLINE Dual cos(const Dual &x) { return x.Chain(std::cos(x.a), -std::sin(x.a)); }
    friend EIGEN_STRONG_INLINE Dual sin(const Dual &x) { return x.Chain(std::sin(x.a), std::cos(x.a)); }
    friend EIGEN_STRONG_INLINE Dual hypot(const Dual &x, const Dual &y, const Dual &z) {
        // As ceres::hypot(Jet, Jet, Jet): the value is std::hypot, the derivative x/h dx + y/h dy + z/h dz.
        const double h = std::hypot(x.a, y.a, z.a);
        Dual r(h);
        for (int i = 0; i < N; i++) r.v[i] = x.a / h * x.v[i] + y.a / h * y.v[i] + z.a / h * z.v[i];
        return r;
    }
    friend int fpclassify(const Dual &x) { return std::fpclassify(x.a); }
};

// What Eigen needs to hold a Dual in a fixed-size matrix (the reciprocal basis is built in one).
namespace Eigen {
    template<int N>
    struct NumTraits<Dual<N>> : GenericNumTraits<double> {
        typedef Dual<N> Real;
        typedef Dual<N> NonInteger;
        typedef Dual<N> Nested;
        typedef Dual<N> Literal;
        enum {
            IsComplex = 0, IsInteger = 0, IsSigned = 1, RequireInitialization = 1,
            ReadCost = 1, AddCost = 1, MulCost = 1
        };
        static inline Real epsilon() { return Real(std::numeric_limits<double>::epsilon()); }
        static inline Real dummy_precision() { return Real(1e-12); }
        static inline Real highest() { return Real(std::numeric_limits<double>::max()); }
        static inline Real lowest() { return Real(-std::numeric_limits<double>::max()); }
        static inline int digits10() { return NumTraits<double>::digits10(); }
    };
}
