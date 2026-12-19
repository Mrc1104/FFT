#ifndef __FFT_H__
#define __FFT_H__
#include <vector>
#include <TGraph.h>
#include <complex>
#include <memory>
#include <limits>
#include <span>
#include "FFTWindow.h"

class FFT
{
	std::unique_ptr<Window> window_mnger;
	Window* window;
	std::vector<std::complex<double>> buffer;
	void init(std::span<const double> data, Window& filter);
	void compute_fft();
public:
	FFT(std::span<const double> data, std::unique_ptr<Window> filter = nullptr);
	FFT(std::span<const double> data, Window& filter);
	std::vector<double> get_magnitudes() const;
	std::vector<double> get_magnitudes_db(double const ref = 1) const;
	std::vector<double> get_power(double const sample_freq) const;
	std::vector<double> get_power_db(double const sample_freq, const double ref = 1) const;
	std::vector<double> get_frequencies(double const sample_freq) const;
};


#endif
