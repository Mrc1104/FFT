#include "FFTWindow.h"
#include <TMath.h>
#include <cmath>
#include <numeric>
#include <functional>
#include <algorithm>

void Rectangle::operator()(std::span<valueType> input)
{
	size_ = input.size();
	return;
}

double Rectangle::coherent_gain() const noexcept { return size_; }
double Rectangle::power_sum() const noexcept     { return size_; }





void CachedWindow::operator()(std::span<valueType> input)
{
	if( input.size() <= 1) {
		coherent_gain_ = input.size();
		power_sum_     = input.size();
		return;
	}
	if(weights_.size() != input.size()) cache_weights(input.size());
	std::transform(input.begin(), input.end(), weights_.begin(), input.begin(), std::multiplies<>());
}
double CachedWindow::coherent_gain() const noexcept { return coherent_gain_; }
double CachedWindow::power_sum() const noexcept     { return power_sum_;     }
void   CachedWindow::cache_weights(std::size_t const size)
{
	weights_.resize(size);
	double scale = 2.0 * TMath::Pi() / (static_cast<double>(size) - 1);
	std::generate(weights_.begin(), weights_.end(), [this, scale, i = std::size_t{0}]() mutable {
		return compute_weights(scale * i++);
	});

	coherent_gain_ = std::accumulate(weights_.begin(), weights_.end(), 0.0);
	power_sum_     = std::inner_product(weights_.begin(), weights_.end(), weights_.begin(), 0.0);
}


double Hanning::compute_weights(double phase) const noexcept
{
	return 0.5 * (1.0 - std::cos(phase));
}

double Hamming::compute_weights(double phase) const noexcept
{
	return 0.54 - 0.46*std::cos(phase);
}

double BlackmanHarris::compute_weights(double phase) const noexcept
{
	return 0.35875
		   - 0.48829 * std::cos(phase)
		   + 0.14128 * std::cos(2.0 * phase)
		   - 0.01168 * std::cos(3.0 * phase);
}


double FlatTop::compute_weights(double phase) const noexcept
{
	return 1.0
		- 1.93  * std::cos(phase)
		+ 1.29  * std::cos(2.0 * phase)
		- 0.388 * std::cos(3.0 * phase)
		+ 0.028 * std::cos(4.0 * phase);
}
