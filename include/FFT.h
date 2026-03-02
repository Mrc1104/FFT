#ifndef __FFT_H__
#define __FFT_H__
#include <vector>
#include <TGraph.h>
#include <complex>
#include <memory>
#include <limits>

class FFT
{
public:
	enum class FFT_TYPE{
		IMAGINARY,
		REAL,
		MAGNITUDE,
		AMPLITUDE,
		POWER_SPECTRUM,
		POWER_SPECTRUM_DENSITY
	};
public:
	FFT(const std::vector<double> &data, const double sample_rate, const double total_sample_time);
	double GetLargestFreq() const;
	double GetLargestMag()  const;
	[[nodiscard]]
	std::unique_ptr<TGraph> GetPlot(const FFT_TYPE = FFT_TYPE::AMPLITUDE) const;
private:
	double nyquist_freq;
	double total_time;
	std::vector<std::complex<double>> transform;
	double largest_freq{0};
	double largest_mag{0};
private:
	void compute_fft(const std::vector<double> &data);
	void ConfigureTGraph(TGraph *g, const char* title) const;
	std::unique_ptr<TGraph> make_real_plot() const;
	std::unique_ptr<TGraph> make_imaginary_plot() const;
	std::unique_ptr<TGraph> make_magnitude_plot() const;
	std::unique_ptr<TGraph> make_amplitude_plot() const;
	std::unique_ptr<TGraph> make_ps_plot() const;

};


#endif
