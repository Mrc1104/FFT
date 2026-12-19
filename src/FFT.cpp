#include "FFT.h"
#include <complex>
#include <cmath>
#include <TMath.h>
#include <TGraph.h>
#include "FFTWindow.h"


namespace detail
{
	bool is_power_of_two(std::size_t const input)  { return input && ((input & (input-1)) == 0); }
	std::size_t next_power_of_two(std::uint32_t input) {
		if(input == 0) return 1;
		input--;
		input |= input >> 1;
		input |= input >> 2;
		input |= input >> 4;
		input |= input >> 8;
		input |= input >> 16;
		return input+1;
	}
	template<typename T>
	void bit_reverse_position(std::span<T> input) {
		std::size_t N = input.size();
		for(std::size_t i = 1, j = 0; i < N; i++) {
			std::size_t bit = N >> 1;
			for(; j & bit; bit = bit >> 1) {
				j ^= bit;
			}
			j ^= bit;
			if(i < j) std::swap(input[i], input[j]);
		}	
	}

	template<typename T>
	void convert_to_db(std::span<T> input, const double scale, const double ref, const double floor = 1e-16)
	{
		std::transform(input.begin(), input.end(), input.begin(), [scale, floor, ref](T p) {
				return scale * std::log10(std::max(p / ref, floor));
		});
	}
}

FFT::FFT(std::span<const double> data, std::unique_ptr<Window> filter)
: window_mnger(filter ? std::move(filter) : std::make_unique<Rectangle>())
, window(window_mnger.get())
, buffer(detail::next_power_of_two(data.size()), std::complex<double>(0.0, 0.0))
{
	init(data, *window);
}

FFT::FFT(std::span<const double> data, Window& filter)
: window_mnger(nullptr)
, window(&filter)
, buffer(detail::next_power_of_two(data.size()), std::complex<double>(0.0, 0.0))
{
	init(data, *window);
}


void FFT::init(std::span<const double> data, Window& filter)
{
	if( data.empty() ) return;
	std::copy(data.begin(), data.end(), buffer.begin());
	filter(std::span{buffer.data(), data.size()});
	detail::bit_reverse_position(std::span{buffer});
	compute_fft();
}


void FFT::compute_fft()
{
	const std::size_t N = buffer.size();
	for(std::size_t len = 2; len <= N; len = len << 1) {
		std::size_t half_len = len / 2;
		double angle = -2.0 * TMath::Pi() / static_cast<double>(len);
		std::complex<double> w_len(std::cos(angle), std::sin(angle));
		for( std::size_t i = 0; i < N; i += len ) {
			std::complex w(1.0, 0.0);
			for( std::size_t j = 0; j < half_len; j++ ) {
				std::complex<double> even = buffer[i + j];
				std::complex<double> odd  = buffer[i + j + half_len] * w;

				buffer[i + j]            = even + odd;
				buffer[i + j + half_len] = even - odd;
				w *= w_len;
			}
		}
	}
}


std::vector<double> FFT::get_magnitudes() const
{
	if( buffer.empty() ) return std::vector<double>{};
	std::size_t const N        = buffer.size();
	std::size_t const nbins     = N / 2 + 1;
	double const gain          = window->coherent_gain();

	std::vector<double> mag(nbins);
	mag[0] = std::abs( buffer[0] ) / gain;
	for(std::size_t idx = 1; idx < N / 2; idx++) {
		mag[idx] = 2.0 * std::abs( buffer[idx] ) / gain;
	}
	if( N > 1 ) mag[N / 2] = std::abs( buffer[N / 2] ) / gain;
	return mag;
}

std::vector<double> FFT::get_power(double const sample_freq) const
{
	if( buffer.empty() ) return std::vector<double>{};
	std::size_t const N        = buffer.size();
	std::size_t const nbins     = N / 2 + 1;
	double const gain          = sample_freq * window->power_sum();

	std::vector<double> spectrum(nbins);
	spectrum[0] = std::norm(buffer[0]) / gain;
	for(std::size_t idx = 1; idx < N / 2; idx++) {
		spectrum[idx] = 2.0 * std::norm( buffer[idx] ) / gain;
	}
	if( N > 1 ) spectrum[N / 2] = std::norm( buffer[N / 2] ) / gain;
	return spectrum;
}

std::vector<double> FFT::get_frequencies(double const sample_freq) const
{
	if( buffer.empty() ) return std::vector<double>{};
	std::size_t const N        = buffer.size();
	std::size_t const nbins     = N / 2 + 1;
	std::vector<double> frequencies(nbins);
	double df = sample_freq / static_cast<double>(N);
	std::generate(frequencies.begin(), frequencies.end(), [df, i = 0]() mutable
	{
		return  i++ * df;
	});
	return frequencies;
}


std::vector<double> FFT::get_power_db(double const sample_freq, const double ref) const
{
	auto db = get_power(sample_freq);
	if( db.empty() ) return db;
	const double floor = 1e-16;
	detail::convert_to_db(std::span(db), 10.0, ref, floor);
	return db;
}

std::vector<double> FFT::get_magnitudes_db(double const ref) const
{
	auto db = get_magnitudes();
	if( db.empty() ) return db;
	const double floor = 1e-16;
	detail::convert_to_db(std::span(db), 20.0, ref, floor);
	return db;
}
