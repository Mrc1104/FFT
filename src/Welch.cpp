#include "Welch.h"

namespace detail
{

	WelchResult welch_impl(std::span<const double> stream, bool psd, double sample_freq, std::size_t frame_len, Window& window, double overlap, double db_ref, double floor)
	{
		if( frame_len == 0   || stream.size() < frame_len)
			return WelchResult{};
		if( overlap < 0.0    || overlap >= 1.0)
			throw std::invalid_argument("Welch overlap must be between [0, 1)");
		if( sample_freq <= 0 || db_ref <= 0.0 )
			throw std::invalid_argument("Sample Freq and dB Ref must be positive");

		std::size_t const step =std::max<std::size_t>(
				1,
				static_cast<std::size_t>( std::llround(static_cast<double>(frame_len) * (1.0 - overlap))));

		WelchResult result;
		std::vector<double> accum;
		for(std::size_t offset = 0; offset + frame_len <= stream.size(); offset += step) {
			std::span<const double> frame = stream.subspan(offset, frame_len);
			FFT fft(frame, window);

			if(result.frames_used == 0) {
				result.frequencies = fft.get_frequencies(sample_freq);
				accum.assign(result.frequencies.size(), 0.0);
			}
			if(psd) {
				std::vector<double> const frame_psd = fft.get_power(sample_freq);
				for(std::size_t k = 0; k < accum.size(); k++) {
					accum[k] += frame_psd[k];
				}
			} else {
				std::vector<double> const frame_mag = fft.get_magnitudes();
				for(std::size_t k = 0; k < accum.size(); k++) {
					accum[k] += frame_mag[k] * frame_mag[k];
				}
			}
			++result.frames_used;
		}

		double const inv_frames = 1.0 / static_cast<double>( result.frames_used );
		result.values.resize(accum.size());
		result.values_db.resize(accum.size());

		for(std::size_t k = 0; k < accum.size(); k++) {
			double const mean_sq = accum[k] * inv_frames;
			if(psd) {
				result.values[k]    = mean_sq;
				result.values_db[k] = 10 * std::log10(std::max(mean_sq / db_ref, floor));
			} else {
				const double amp    = std::sqrt(mean_sq);
				result.values[k]    = amp;
				result.values_db[k] = 20 * std::log10(std::max(amp / db_ref, floor));
			}
		}
		return result;
	}
}; // namespace detai;



WelchResult welch_psd(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap, double db_ref, double floor)
{
	return detail::welch_impl(stream, true, sample_freq, frame_len, window, overlap, db_ref, floor);
}
WelchResult welch_amp(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap, double db_ref, double floor)
{
	return detail::welch_impl(stream, false, sample_freq, frame_len, window, overlap, db_ref, floor);
}
