#include "Welch.h"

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

WelchResult welch_psd(std::span<const double> stream, double sample_freq, std::size_t frame_len, Window& window, double overlap, double db_ref, double floor)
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
	for(std::size_t offset = 0; offset + frame_len <= stream.size(); offset += step) {
		std::span<const double> frame = stream.subspan(offset, frame_len);
		FFT fft(frame, window);

		if(result.frames_used == 0) {
			result.frequencies = fft.get_frequencies(sample_freq);
			result.psd.assign(result.frequencies.size(), 0.0);
		}

		std::vector<double> const frame_psd = fft.get_power(sample_freq);
		for(std::size_t k = 0; k < result.psd.size(); k++) {
			result.psd[k] += frame_psd[k];
		}
		++result.frames_used;
	}

	double const inv_frames = 1.0 / static_cast<double>( result.frames_used );
	result.psd_db.resize(result.psd.size());

	for(std::size_t k = 0; k < result.psd.size(); k++) {
		result.psd[k] *= inv_frames;
		result.psd_db[k] = 10 * std::log10(std::max(result.psd[k] / db_ref, floor));
	}
	return result;
}
