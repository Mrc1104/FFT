#include "FFT.h"
#include "FFTWindow.h"

#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMath.h>
#include <TMultiGraph.h>
#include <TAxis.h>
#include <TApplication.h>

#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

int main()
{

	TApplication *app = new TApplication("FFT", 0, 0);

    // 1. Generate a test signal:
    //    - Strong 50.3 Hz tone (non-integer cycles -> shows spectral leakage & scalloping loss)
    //    - Weak 120.0 Hz tone (-60 dB below main tone -> shows side-lobe masking)
    constexpr double fs      = 1000.0; // Sampling frequency [Hz]
    constexpr std::size_t N  = 512;    // Sample count
    constexpr double f_main  = 50.3;   // Off-bin tone [Hz]
    constexpr double a_main  = 1.0;    // 0 dBV peak
    constexpr double f_spur  = 120.0;  // Weak nearby spur [Hz]
    constexpr double a_spur  = 0.001;  // -60 dBV peak

    std::vector<double> signal(N);
    for (std::size_t n = 0; n < N; ++n) {
        const double t = static_cast<double>(n) / fs;
        signal[n] = a_main * std::sin(2.0 * TMath::Pi() * f_main * t)
                  + a_spur * std::sin(2.0 * TMath::Pi() * f_spur * t);
    }

    // 2. Define the five windows and plot styles
    struct WindowEntry {
        std::string name;
        std::unique_ptr<Window> window;
        Color_t color;
    };

    std::vector<WindowEntry> entries;
    entries.push_back({"Rectangle",       std::make_unique<Rectangle>(),      kGray + 2});
    entries.push_back({"Hanning",         std::make_unique<Hanning>(),        kAzure + 1});
    entries.push_back({"Hamming",         std::make_unique<Hamming>(),        kGreen + 2});
    entries.push_back({"Blackman-Harris", std::make_unique<BlackmanHarris>(), kOrange + 7});
    entries.push_back({"Flat Top",        std::make_unique<FlatTop>(),        kMagenta + 1});

    // 3. Run FFT for each window and add its spectrum to a TMultiGraph
    auto* mg     = new TMultiGraph();
    auto* legend = new TLegend(0.68, 0.65, 0.89, 0.88);
    legend->SetBorderSize(1);
    legend->SetFillStyle(1001);

    for (auto& entry : entries) {
        FFT fft(signal, std::move(entry.window));
        const std::vector<double> freqs  = fft.get_frequencies(fs);
        const std::vector<double> mag_db = fft.get_magnitudes_db(); // 20 * log10(|X| / CG)

        auto* graph = new TGraph(static_cast<int>(freqs.size()), freqs.data(), mag_db.data());
        graph->SetLineColor(entry.color);
        graph->SetLineWidth(2);

        mg->Add(graph, "L");
        legend->AddEntry(graph, entry.name.c_str(), "l");
    }

    // 4. Draw everything on a single canvas
    auto* canvas = new TCanvas("c_windows", "FFT Window Comparison", 1000, 600);
    canvas->SetGrid();

    mg->SetTitle("FFT Window Comparison (50.3 Hz @ 0 dBV + 120 Hz @ -60 dBV);Frequency [Hz];Magnitude [dBV]");
    mg->Draw("A");
    mg->GetXaxis()->SetRangeUser(0.0, 250.0);
    mg->SetMinimum(-130.0);
    mg->SetMaximum(5.0);

    legend->Draw();
    canvas->Modified();
    canvas->Update();

	app->Run();
	return 0;
}

