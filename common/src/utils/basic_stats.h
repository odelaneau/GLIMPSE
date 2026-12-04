/*******************************************************************************
 * Copyright (C) 2022-2026 Simone Rubinacci
 * Copyright (C) 2022-2026 Olivier Delaneau
 *
 * MIT Licence
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#ifndef _BASIC_STATS_H
#define _BASIC_STATS_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>
#include <utils/checksum_utils.h>

// Quantile of the standard normal distribution for p in (0, 1), to double precision: Newton's
// method on std::erfc, which converges from 0 on either side.
inline double normal_quantile(double p) {
	const double sqrt_2 = 1.4142135623730951, sqrt_2pi = 2.5066282746310002;
	double z = 0.0;
	for (int i = 0 ; i < 100 ; i ++) {
		const double step = (0.5 * std::erfc(-z / sqrt_2) - p) / (std::exp(-0.5 * z * z) / sqrt_2pi);
		z -= step;
		if (std::abs(step) <= 1e-15 * std::max(1.0, std::abs(z))) break;
	}
	return z;
}

namespace stats2D_detail {

// Co-moments of (x, y) pairs: sums of products of the deviations from the means
struct comoments { double n = 0, xx = 0, yy = 0, xy = 0, x4 = 0, y4 = 0, x2y2 = 0, x3y = 0, xy3 = 0; };

inline bool defined(const comoments & c) { return c.n > 1 && c.xx > 0.0 && c.yy > 0.0; }

inline double r(const comoments & c) {
	if (!defined(c)) return std::numeric_limits<double>::quiet_NaN();
	return std::clamp(c.xy / (std::sqrt(c.xx) * std::sqrt(c.yy)), -1.0, 1.0);
}

// Interval of r: Fisher's z, with the standard error of r from the sample moments (delta
// method) instead of 1/sqrt(n-3), which is far too narrow for genotypes. NaN when r is
// undefined or n < 4.
inline std::pair<double, double> r_interval(const comoments & c, double level) {
	const double nan = std::numeric_limits<double>::quiet_NaN();
	if (!defined(c) || c.n < 4 || !(level > 0.0 && level < 1.0)) return {nan, nan};
	const double rho = r(c);
	if (1.0 - std::abs(rho) < 1e-9) return {rho, rho};	// r is +-1 up to rounding
	// standardised moments rho_jk = (M_jk / n) / (sd_x^j sd_y^k), with sd from M_20 / n
	const double sx2 = c.xx / c.n, sy2 = c.yy / c.n, sx = std::sqrt(sx2), sy = std::sqrt(sy2);
	const double r40 = c.x4 / c.n / (sx2 * sx2);
	const double r04 = c.y4 / c.n / (sy2 * sy2);
	const double r22 = c.x2y2 / c.n / (sx2 * sy2);
	const double r31 = c.x3y / c.n / (sx2 * sx * sy);
	const double r13 = c.xy3 / c.n / (sx * sy2 * sy);
	// n Var(r) = E[(zx zy - r (zx^2 + zy^2) / 2)^2], a mean of squares: >= 0 up to rounding
	const double var_r = std::max(0.0, (rho * rho / 4.0 * (r40 + r04 + 2.0 * r22) - rho * (r31 + r13) + r22) / c.n);
	const double q = normal_quantile(0.5 + level / 2.0);
	const double z = std::atanh(rho), half = q * std::sqrt(var_r) / (1.0 - rho * rho);
	return {std::tanh(z - half), std::tanh(z + half)};
}

// Interval of r2, from the interval of r (from 0 when it includes 0)
inline std::pair<double, double> r2_interval(const comoments & c, double level) {
	const auto [lo, hi] = r_interval(c, level);
	if (std::isnan(lo)) return {lo, hi};
	if (lo <= 0.0 && hi >= 0.0) return {0.0, std::max(lo * lo, hi * hi)};
	return {std::min(lo * lo, hi * hi), std::max(lo * lo, hi * hi)};
}

}

// Pearson r of (x, y) pairs, updated one pair at a time (Welford, in double).
// Values are shifted by the first pair so that data far from 0 keep their digits.
// r() is NaN when undefined: fewer than two pairs, or x or y constant.
// basic_stats2D<true> also keeps the 3rd and 4th order co-moments, for r_interval().
template <bool with_interval>
class basic_stats2D {
	std::uint64_t n = 0;
	double shift_x = 0.0, shift_y = 0.0;	// first pair
	double mean_x = 0.0, mean_y = 0.0;		// of the shifted values
	double ss_x = 0.0, ss_y = 0.0;			// sums of squared deviations from the mean
	double co_xy = 0.0;						// sum of products of the deviations
	// with_interval: sums of dx^j dy^k (deviations from the means) for j + k = 3 and 4
	double m30 = 0.0, m21 = 0.0, m12 = 0.0, m03 = 0.0;
	double m40 = 0.0, m31 = 0.0, m22 = 0.0, m13 = 0.0, m04 = 0.0;

	// 3rd and 4th order co-moments, expanded around the new means. dx, dy: deviations from the
	// old means; m: pairs before this one; u, v: shifts of the means; a, b: deviations of the new
	// pair. Order 4 first, as it reads the order 3 sums; order 3 reads the order 2 sums, which
	// push() updates after.
	void push_higher(double dx, double dy, double m, double inv_n) {
		const double u = -dx * inv_n, v = -dy * inv_n, a = dx * m * inv_n, b = dy * m * inv_n;
		const double u2 = u * u, u3 = u2 * u, u4 = u3 * u, v2 = v * v, v3 = v2 * v, v4 = v3 * v;
		const double a2 = a * a, a3 = a2 * a, a4 = a3 * a, b2 = b * b, b3 = b2 * b, b4 = b3 * b;
		m40 += a4 + u4 * m + 6.0 * u2 * ss_x + 4.0 * u * m30;
		m31 += a3 * b + u3 * v * m + 3.0 * u2 * co_xy + 3.0 * u * v * ss_x + 3.0 * u * m21 + v * m30;
		m22 += a2 * b2 + u2 * v2 * m + u2 * ss_y + 4.0 * u * v * co_xy + 2.0 * u * m12 + v2 * ss_x + 2.0 * v * m21;
		m13 += a * b3 + u * v3 * m + 3.0 * u * v * ss_y + u * m03 + 3.0 * v2 * co_xy + 3.0 * v * m12;
		m04 += b4 + v4 * m + 6.0 * v2 * ss_y + 4.0 * v * m03;
		m30 += a3 + u3 * m + 3.0 * u * ss_x;
		m21 += a2 * b + u2 * v * m + 2.0 * u * co_xy + v * ss_x;
		m12 += a * b2 + u * v2 * m + u * ss_y + 2.0 * v * co_xy;
		m03 += b3 + v3 * m + 3.0 * v * ss_y;
	}

public:
	void clear() { *this = basic_stats2D(); }

	void push(double x, double y) {
		if (n == 0) { shift_x = x; shift_y = y; }
		x -= shift_x;
		y -= shift_y;
		const double dx = x - mean_x;	// deviations from the previous means
		const double dy = y - mean_y;
		const double inv_n = 1.0 / (n + 1);
		if constexpr (with_interval) push_higher(dx, dy, static_cast<double>(n), inv_n);
		n++;
		mean_x += dx * inv_n;
		mean_y += dy * inv_n;
		ss_x += dx * (x - mean_x);
		ss_y += dy * (y - mean_y);
		co_xy += dx * (y - mean_y);
	}

	std::uint64_t size() const { return n; }
	double meanX() const { return shift_x + mean_x; }
	double meanY() const { return shift_y + mean_y; }
	double varX() const { return n > 1 ? ss_x / (n - 1) : 0.0; }
	double varY() const { return n > 1 ? ss_y / (n - 1) : 0.0; }
	bool variesX() const { return n > 1 && ss_x > 0.0; }
	bool variesY() const { return n > 1 && ss_y > 0.0; }
	bool defined() const { return variesX() && variesY(); }

	// NaN when undefined, clamped to [-1, 1] against rounding
	double r() const {
		if (!defined()) return std::numeric_limits<double>::quiet_NaN();
		return std::clamp(co_xy / (std::sqrt(ss_x) * std::sqrt(ss_y)), -1.0, 1.0);
	}

	// with_interval: the co-moments, for the interval
	stats2D_detail::comoments moments() const {
		static_assert(with_interval, "needs basic_stats2D<true> (stats2D_ci)");
		return {static_cast<double>(n), ss_x, ss_y, co_xy, m40, m04, m22, m31, m13};
	}
	std::pair<double, double> r_interval(double level = 0.95) const { return stats2D_detail::r_interval(moments(), level); }
	std::pair<double, double> r2_interval(double level = 0.95) const { return stats2D_detail::r2_interval(moments(), level); }
};

using stats2D = basic_stats2D<false>;		// r only
using stats2D_ci = basic_stats2D<true>;		// r and its confidence interval

// Same r and interval as stats2D_ci, when y only takes the values 0 .. K-1 (genotypes): the
// moments of x up to order 4 are kept for each value of y, and combined when asked for. About
// three times faster to push than stats2D_ci.
template <int K>
class stats2D_ci_by_y {
	std::uint64_t n[K] = {};
	double mean[K] = {}, m2[K] = {}, m3[K] = {}, m4[K] = {};	// of x, for each value of y

public:
	void clear() { *this = stats2D_ci_by_y(); }

	// y must be in [0, K)
	void push(double x, int y) {
		const double c = static_cast<double>(++n[y]);
		const double d = x - mean[y], dn = d / c, dn2 = dn * dn, t = d * dn * (c - 1.0);
		mean[y] += dn;
		m4[y] += t * dn2 * (c * c - 3.0 * c + 3.0) + 6.0 * dn2 * m2[y] - 4.0 * dn * m3[y];
		m3[y] += t * dn * (c - 2.0) - 3.0 * dn * m2[y];
		m2[y] += t;
	}

	// Co-moments of (x, y): each group's sums of powers of (x - overall mean of x) come from its
	// own central moments, and y - overall mean of y is constant within a group.
	stats2D_detail::comoments moments() const {
		stats2D_detail::comoments c;
		double sum_x = 0.0, sum_y = 0.0;
		for (int y = 0 ; y < K ; y ++) { c.n += n[y]; sum_x += n[y] * mean[y]; sum_y += static_cast<double>(n[y]) * y; }
		if (c.n == 0) return c;
		const double mx = sum_x / c.n, my = sum_y / c.n;
		for (int y = 0 ; y < K ; y ++) {
			if (n[y] == 0) continue;
			const double k = static_cast<double>(n[y]), a = mean[y] - mx, b = y - my;
			const double s1 = k * a;
			const double s2 = m2[y] + k * a * a;
			const double s3 = m3[y] + 3.0 * a * m2[y] + k * a * a * a;
			const double s4 = m4[y] + 4.0 * a * m3[y] + 6.0 * a * a * m2[y] + k * a * a * a * a;
			c.xx += s2; c.xy += b * s1; c.yy += b * b * k;
			c.x4 += s4; c.x3y += b * s3; c.x2y2 += b * b * s2; c.xy3 += b * b * b * s1; c.y4 += b * b * b * b * k;
		}
		return c;
	}

	std::uint64_t size() const { std::uint64_t s = 0; for (int y = 0 ; y < K ; y ++) s += n[y]; return s; }
	bool defined() const { return stats2D_detail::defined(moments()); }
	double r() const { return stats2D_detail::r(moments()); }
	std::pair<double, double> r_interval(double level = 0.95) const { return stats2D_detail::r_interval(moments(), level); }
	std::pair<double, double> r2_interval(double level = 0.95) const { return stats2D_detail::r2_interval(moments(), level); }
};

// Code taken from there: https://www.johndcook.com/blog/standard_deviation/ and there: https://en.wikipedia.org/wiki/Algorithms_for_calculating_variance
class stats1D {
protected:
	unsigned long int m_n;
	double m_oldM;
	double m_newM;
	double m_oldS;
	double m_newS;

public:
	stats1D() {
		m_n = 0;
		m_oldM = 0;
		m_newM = 0;
		m_oldS = 0;
		m_newS = 0;
	}

	template <class T>
	stats1D(std::vector < T > & X) {
		m_n = 0;
		m_oldM = 0;
		m_newM = 0;
		m_oldS = 0;
		m_newS = 0;
		for (uint32_t e = 0 ; e < X.size() ; e ++) push(X[e]);
	}

	void clear() {
		m_n = 0;
		m_oldM = 0;
		m_newM = 0;
		m_oldS = 0;
		m_newS = 0;
	}

	template <class T>
	void push(T x) {
		m_n++;
		if (m_n == 1) {
			m_oldM = m_newM = x;
			m_oldS = 0.0;
		} else {
			m_newM = m_oldM + (x - m_oldM)/m_n;
            m_newS = m_oldS + (x - m_oldM)*(x - m_newM);
            m_oldM = m_newM;
            m_oldS = m_newS;
		}
	}

	unsigned long int size() const {
		return m_n;
	}

	double mean() const {
		return (m_n > 0) ? m_newM : 0.0;
	}

	double variance() const {
		return ( (m_n > 1) ? m_newS/(m_n - 1) : 0.0 );
	}

	double sd() const {
		return sqrt( variance() );
	}

	friend class boost::serialization::access;
	template<class Archive>
	void serialize(Archive & ar, const unsigned int version)
	{
		ar & m_n;
		ar & m_oldM;
		ar & m_newM;
		ar & m_oldS;
		ar & m_newS;
	}

	void update_checksum(checksum &crc) const
	{
		crc.process_data(m_n);
		crc.process_data(m_oldM);
		crc.process_data(m_newM);
		crc.process_data(m_oldS);
		crc.process_data(m_newS);
	}
};

#endif
