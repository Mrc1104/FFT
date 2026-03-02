#include "FFT.h"
#include <complex>
#include <cmath>
#include <TMath.h>
#include <TGraph.h>
#include <memory>

FFT::FFT(const std::vector<double> &data, const double sample_rate, const double total_sample_time)
: nyquist_freq( sample_rate / 2.0 )
, total_time( total_sample_time )
{
	compute_fft(data);
}

void FFT::compute_fft(const std::vector<double> &data)
{
	using namespace std::complex_literals;

	int N = data.size();
	for(int k = 0; k < N/2.0 + 1; k++) {
		int i =0;
		std::complex<double> sum(0,0);
		for_each(std::begin(data), std::end(data),[&](double y){
			std::complex<double> yc(y);
			std::complex<double> arg(0, (-2.0f*k*TMath::Pi()*i)/N);
			i++;
			sum+=std::exp(arg)*yc;
		});
		transform.push_back( sum );
		if(k) {
			double freq = (k/total_time);
			if( (std::abs(sum) > largest_mag) && (freq <= nyquist_freq) ) {
				largest_mag = std::abs(sum);
				largest_freq= freq;
			}
		}
	}
}

double FFT::GetLargestFreq() const
{
	return largest_freq;
}
double FFT::GetLargestMag()  const
{
	return largest_mag;
}

std::unique_ptr<TGraph> FFT::make_magnitude_plot() const
{
	auto gfft = std::make_unique<TGraph>(transform.size());
	ConfigureTGraph(gfft.get(), "FFT; freq [Hz]; |C_{k}|");
	size_t npoints = 0;
	for( auto const &c : transform ) {
		gfft->SetPoint(npoints, npoints/total_time, std::abs(c));
		npoints++;
	}
	return gfft;
}

std::unique_ptr<TGraph> FFT::make_real_plot() const
{
	auto gfft = std::make_unique<TGraph>(transform.size());
	ConfigureTGraph(gfft.get(), "FFT; freq [Hz]; Re[C_{k}]");
	size_t npoints = 0;
	for( auto const &c : transform ) {
		gfft->SetPoint(npoints, npoints, c.real());
		npoints++;
	}
	return gfft;
}
std::unique_ptr<TGraph> FFT::make_imaginary_plot() const
{
	auto gfft = std::make_unique<TGraph>(transform.size());
	ConfigureTGraph(gfft.get(), "FFT; freq [Hz]; Im[C_{k}]");
	size_t npoints = 0;
	for( auto const &c : transform ) {
		gfft->SetPoint(npoints, npoints, c.imag());
		npoints++;
	}
	return gfft;
}

std::unique_ptr<TGraph> FFT::make_amplitude_plot() const
{
	size_t N = transform.size();
	auto gfft = std::make_unique<TGraph>(N);
	ConfigureTGraph(gfft.get(), "FFT; freq [Hz]; Amplitude");
	size_t npoints = 0;
	for( auto const &c : transform ) {
		double amplitude;
		double frequency = npoints / total_time;
		if(npoints == 0 || ((frequency - nyquist_freq) < 1e-6)) {
			amplitude = std::abs(c) / N;
		} else {
			amplitude = 2*std::abs(c) / N;
		}
		gfft->SetPoint(npoints, frequency, amplitude);
		npoints++;
	}
	return gfft;
}

// Power Spectrum of a sinusoidal
std::unique_ptr<TGraph> FFT::make_ps_plot() const
{
	size_t N = transform.size();
	auto gfft = std::make_unique<TGraph>(N);
	ConfigureTGraph(gfft.get(), "FFT: Power Spectrum; freq [Hz]; Power [dB]");
	size_t npoints = 0;
	for( auto const &c : transform ) {
		double amplitude_in_watts;
		double frequency = npoints / total_time;
		// Calculate Power [W]
		if(npoints == 0 || ((frequency - nyquist_freq) < 1e-6)) {
			amplitude_in_watts = std::abs(c) / N;
			amplitude_in_watts *= amplitude_in_watts / 2;
		} else {
			amplitude_in_watts = 2*std::abs(c) / N;
			amplitude_in_watts *= amplitude_in_watts / 2;
		}
		// Convert W to dB
		double amplitude_in_db = TMath::Abs(amplitude_in_watts < 1e-3) ? 0 : 10*TMath::Log10(amplitude_in_watts);
		// double amplitude_in_db = amplitude_in_watts;
		gfft->SetPoint(npoints, frequency, amplitude_in_db);
		npoints++;
	}
	return gfft;
}


std::unique_ptr<TGraph> FFT::GetPlot(FFT_TYPE type) const
{
	std::unique_ptr<TGraph> plot{nullptr};
	switch( type ) {
		case FFT_TYPE::IMAGINARY:
			plot = make_imaginary_plot();
			break;
		case FFT_TYPE::REAL:
			plot = make_real_plot();
			break;
		case FFT_TYPE::MAGNITUDE:
			plot = make_magnitude_plot();
			break;
		case FFT_TYPE::AMPLITUDE:
			plot = make_amplitude_plot();
			break;
		case FFT_TYPE::POWER_SPECTRUM:
			plot = make_ps_plot();
			break;
		case FFT_TYPE::POWER_SPECTRUM_DENSITY:
			throw std::runtime_error("PSD NOT IMPLEMENTED!");
			break;
		default:
			break;
	};
	return plot;
}


void FFT::ConfigureTGraph(TGraph *g, const char *title) const
{
	g->SetMarkerStyle(8);
	g->SetTitle(title);
}
