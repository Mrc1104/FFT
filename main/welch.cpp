#include "FFT.h"
#include "FFTWindow.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMultiGraph.h>
#include <TAxis.h>
#include <TApplication.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <random>
#include <span>
#include <string>
#include <vector>

int main()
{
	TApplication *app = new TApplication("FFT", 0, 0);

    // 1. Welch & signal parameters
    constexpr std::size_t N          = 4096;    // FFT segment length
    constexpr std::size_t step       = N / 2;   // 50% overlap (2048 samples)
    constexpr std::size_t n_segments = 64;      // Number of averaged frames (~8x noise variance reduction)
    constexpr std::size_t total_len  = N + (n_segments - 1) * step;

    constexpr double fs    = 10000.0; // 10 kHz sampling rate
    constexpr double sigma = 0.01;    // White Gaussian noise RMS = 10 mV

    // Theoretical one-sided white noise PSD: 2 * sigma^2 / fs = 2e-8 V^2/Hz = -76.99 dBV^2/Hz
    const double expected_psd_db = 10.0 * std::log10((2.0 * sigma * sigma) / fs);

    constexpr double f_carrier = 1004.5;
    constexpr double a_carrier = 1.0;      // 0 dBV peak
    constexpr double f_spur    = 1350.0;
    constexpr double a_spur    = 2e-3;     // -54 dBV peak

    // Generate one continuous time-series so phase stays coherent across overlapping frames
    std::mt19937 rng(42);
    std::normal_distribution<double> noise(0.0, sigma);

    std::vector<double> stream(total_len);
    for (std::size_t n = 0; n < total_len; ++n) {
        const double t = static_cast<double>(n) / fs;
        stream[n] = a_carrier * std::sin(2.0 * M_PI * f_carrier * t)
                  + a_spur    * std::sin(2.0 * M_PI * f_spur    * t)
                  + noise(rng);
    }

    // 2. Define window factories so each Welch segment gets a Window instance
    struct WindowSpec {
        std::string                        label;
        std::function<std::unique_ptr<Window>()> make_window;
        Color_t                            color;
    };

    std::vector<WindowSpec> specs = {
        {"Rectangle",       [] { return std::make_unique<Rectangle>(); },      kGray + 2},
        {"Hanning",         [] { return std::make_unique<Hanning>(); },        kAzure + 1},
        {"Hamming",         [] { return std::make_unique<Hamming>(); },        kGreen + 2},
        {"Blackman-Harris", [] { return std::make_unique<BlackmanHarris>(); }, kRed + 1},
        {"Flat Top",        [] { return std::make_unique<FlatTop>(); },        kOrange + 7}
    };

    // 3. Welch averaging loop: accumulate linear PSD across overlapping segments, then convert to dB
    auto* mg     = new TMultiGraph();
    auto* legend = new TLegend(0.63, 0.60, 0.89, 0.88);
    legend->SetBorderSize(1);
    legend->SetFillColor(kWhite);

    std::vector<double> freqs;

    for (const auto& spec : specs) {
        std::vector<double> avg_psd(N / 2 + 1, 0.0);

        for (std::size_t seg = 0; seg < n_segments; ++seg) {
            std::span<const double> frame{stream.data() + seg * step, N};
            FFT fft(frame, spec.make_window());

            if (freqs.empty()) {
                freqs = fft.get_frequencies(fs);
            }

            const std::vector<double> frame_psd = fft.get_power(fs); // Linear V^2/Hz
            for (std::size_t k = 0; k < avg_psd.size(); ++k) {
                avg_psd[k] += frame_psd[k];
            }
        }

        // Divide by n_segments and convert to dB
        std::vector<double> avg_psd_db(avg_psd.size());
        constexpr double floor = 1e-16;
        for (std::size_t k = 0; k < avg_psd.size(); ++k) {
            const double mean_p = avg_psd[k] / static_cast<double>(n_segments);
            avg_psd_db[k] = 10.0 * std::log10(std::max(mean_p, floor));
        }

        auto* g = new TGraph(static_cast<int>(freqs.size()), freqs.data(), avg_psd_db.data());
        g->SetLineColor(spec.color);
        g->SetLineWidth(2);

        mg->Add(g, "L");
        legend->AddEntry(g, spec.label.c_str(), "l");
    }

    // 4. Draw averaged spectra + theoretical noise floor
    auto* canvas = new TCanvas("c_welch_psd", "Welch Averaged PSD Comparison", 1100, 650);
    canvas->SetGrid();
    canvas->SetLeftMargin(0.11);
    canvas->SetRightMargin(0.05);

    mg->SetTitle(Form("Welch PSD (%zu frames, 50%% overlap, #sigma = 10 mV);Frequency [Hz];PSD [dBV^{2}/Hz]", n_segments));
    mg->Draw("A");

    mg->GetXaxis()->SetRangeUser(500.0, 2500.0);
    mg->SetMinimum(-90.0);
    mg->SetMaximum(-10.0);

    auto* floor_line = new TLine(500.0, expected_psd_db, 2500.0, expected_psd_db);
    floor_line->SetLineColor(kBlack);
    floor_line->SetLineStyle(2);
    floor_line->SetLineWidth(2);
    floor_line->Draw("SAME");

    legend->AddEntry(floor_line, Form("Theory Floor (%.2f dB)", expected_psd_db), "l");
    legend->Draw();

    canvas->Modified();
    canvas->Update();

	app->Run();
	return 0;
}

