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

#include <cmath>
#include <cstddef>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

// Adjust the R__LOAD_LIBRARY path to match your compiled shared library
// R__LOAD_LIBRARY(libFFT.so)

int main()
{
	TApplication *app = new TApplication("FFT", 0, 0);

    // 1. Signal & noise parameters
    constexpr std::size_t N     = 4096;    // Larger N smooths visual variance of the noise floor
    constexpr double      fs    = 10000.0; // 10 kHz sampling rate -> Nyquist = 5 kHz
    constexpr double      sigma = 0.01;    // White Gaussian noise RMS = 10 mV (variance = 1e-4 V^2)

    // Theoretical one-sided PSD of white noise: 2 * sigma^2 / fs
    // For sigma = 0.01 V, fs = 10000 Hz -> 2e-8 V^2/Hz = -76.99 dBV^2/Hz
    const double expected_psd    = (2.0 * sigma * sigma) / fs;
    const double expected_psd_db = 10.0 * std::log10(expected_psd);

    // Off-bin carrier + weak spur buried near the noise floor
    constexpr double f_carrier = 1004.5;
    constexpr double a_carrier = 1.0;      // 0 dBV peak
    constexpr double f_spur    = 1350.0;
    constexpr double a_spur    = 2e-3;     // -54 dBV peak

    std::mt19937 rng(42);
    std::normal_distribution<double> noise(0.0, sigma);

    std::vector<double> signal(N);
    for (std::size_t n = 0; n < N; ++n) {
        const double t = static_cast<double>(n) / fs;
        signal[n] = a_carrier * std::sin(2.0 * M_PI * f_carrier * t)
                  + a_spur    * std::sin(2.0 * M_PI * f_spur    * t)
                  + noise(rng);
    }

    // 2. Define the five windows and their plot styles
    struct WindowSpec {
        std::string             label;
        std::unique_ptr<Window> window;
        Color_t                 color;
    };

    std::vector<WindowSpec> specs;
    specs.push_back({"Rectangle",       std::make_unique<Rectangle>(),      kGray + 2});
    specs.push_back({"Hanning",         std::make_unique<Hanning>(),        kAzure + 1});
    specs.push_back({"Hamming",         std::make_unique<Hamming>(),        kGreen + 2});
    specs.push_back({"Blackman-Harris", std::make_unique<BlackmanHarris>(), kRed + 1});
    specs.push_back({"Flat Top",        std::make_unique<FlatTop>(),        kOrange + 7});

    // 3. Run FFT and compute PSD in dB (10 * log10) for each window
    auto* mg     = new TMultiGraph();
    auto* legend = new TLegend(0.65, 0.62, 0.89, 0.88);
    legend->SetBorderSize(1);
    legend->SetFillColor(kWhite);

    for (auto& spec : specs) {
        FFT fft(signal, std::move(spec.window));

        std::vector<double> freqs  = fft.get_frequencies(fs);
        std::vector<double> psd_db = fft.get_power_db(fs);

        auto* g = new TGraph(static_cast<int>(freqs.size()), freqs.data(), psd_db.data());
        g->SetLineColor(spec.color);
        g->SetLineWidth(1);

        mg->Add(g, "L");
        legend->AddEntry(g, spec.label.c_str(), "l");
    }

    // 4. Draw spectra + theoretical white noise floor line
    auto* canvas = new TCanvas("c_windows_psd", "FFT Window PSD Comparison", 1100, 650);
    canvas->SetGrid();
    canvas->SetLeftMargin(0.11);
    canvas->SetRightMargin(0.05);

    mg->SetTitle("Single-Sided PSD with White Gaussian Noise (#sigma = 10 mV);Frequency [Hz];PSD [dBV^{2}/Hz]");
    mg->Draw("A");

    mg->GetXaxis()->SetRangeUser(500.0, 2500.0);
    mg->SetMinimum(-105.0);
    mg->SetMaximum(-10.0);

    // Horizontal reference line at theoretical white noise PSD
    auto* floor_line = new TLine(500.0, expected_psd_db, 2500.0, expected_psd_db);
    floor_line->SetLineColor(kBlack);
    floor_line->SetLineStyle(2);
    floor_line->SetLineWidth(2);
    floor_line->Draw("SAME");

    legend->AddEntry(floor_line, Form("Theory Floor (%.1f dB)", expected_psd_db), "l");
    legend->Draw();

    canvas->Modified();
    canvas->Update();

	app->Run();
	return 0;
}

