#pragma once

#include "FFT.h"
#include "FFTWindow.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>


struct WelchResult
{
	std::vector<double> frequencies;
	std::vector<double> values;    // Linear: PSD [V^2 / Hz], Amplitude: [V]
	std::vector<double> values_db; // Log: PDF [dbV^2 / Hz], Amplitude: [dBV]
	std::size_t         frames_used{0};
};

/*
 * Examples:
 * Hanning hann;
 *  auto res_hann = welch_psd(stream, sample_freq=10000.0, frame_len=3000, hann, overlap=0.5);
 *
 *  BlackmanHarris bh;
 *  auto res_bh   = welch_psd(stream, sample_freq=10000.0, frame_len=3000, bh,   overlap=0.75);
 *
 *  auto* g_bh = new TGraph(static_cast<int>(res_bh.frequencies.size()),
 *                          res_bh.frequencies.data(),
 *                          res_bh.psd_db.data());
 *  g_bh->Draw("AL");
 *
 * Notes:
 *    Overlap Recommendation:
 *     Rectangle        :  0% overlap -- all samples are weighted equally so overlapping is of little use
 *     Hanning / Hamming: 50% overlap -- standard overlap
 *     Blackman-Harris  : 75% overlap -- compensates for the heavier tapering
 *     FlatTop          : 75% overlap -- compensates for the heavier tapering
 */
WelchResult welch_psd(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap = 0.5, double db_ref = 1.0, double floor = 1e-16);
WelchResult welch_amp(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap = 0.5, double db_ref = 1.0, double floor = 1e-16);
