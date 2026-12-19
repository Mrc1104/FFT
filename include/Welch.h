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
	std::vector<double> psd;    // Linear V^2 / Hz
	std::vector<double> psd_db; // 10 * log(psd / ref)
	std::size_t         frames_used{0};
};

WelchResult welch_psd(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap = 0.5, double db_ref = 1.0, double floor = 1e-16);
