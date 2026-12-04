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
#include <vector>
#include <utils/checksum_utils.h>

// Pearson r of (x, y) pairs, updated one pair at a time (Welford, in double).
// Values are shifted by the first pair so that data far from 0 keep their digits.
// r() is NaN when undefined: fewer than two pairs, or x or y constant.
class stats2D {
	std::uint64_t n = 0;
	double shift_x = 0.0, shift_y = 0.0;	// first pair
	double mean_x = 0.0, mean_y = 0.0;		// of the shifted values
	double ss_x = 0.0, ss_y = 0.0;			// sums of squared deviations from the mean
	double co_xy = 0.0;						// sum of products of the deviations

public:
	void clear() { *this = stats2D(); }

	void push(double x, double y) {
		if (n == 0) { shift_x = x; shift_y = y; }
		x -= shift_x;
		y -= shift_y;
		const double dx = x - mean_x;	// deviations from the previous means
		const double dy = y - mean_y;
		n++;
		const double inv_n = 1.0 / n;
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
