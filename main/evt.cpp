#include <iostream>
#include <vector>
#include <TMath.h>
#include <TApplication.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TMultiGraph.h>
#include <memory>
#include <span>
#include <ranges>
#include <TFile.h>
#include <TTree.h>

#include "FFT.h"

std::size_t add_subblock_data(TTree* tree, const char* command, const char* cut, const char* opt, std::vector<double> &v)
{
	auto nentries = tree->Draw(command, cut, opt);
	auto signal = tree->GetV1();
	std::span<const double> data(signal, nentries);
	v.insert(v.end(), data.begin()+1, data.end());
	return nentries;
}

void PlotFFTGraph(const FFT& fft, double fs)
{
	std::vector<double> const freqs = fft.get_frequencies(fs);
	std::vector<double> const magni = fft.get_magnitudes();
	std::vector<double> const power = fft.get_power(fs);

	if(freqs.empty()) return;

	auto canvas = std::make_unique<TCanvas>("FFT Graph");
	canvas->Divide(1,2);
	canvas->SetGrid();

	canvas->cd(1);
	auto gAmp = std::make_unique<TGraph>(freqs.size(), freqs.data(), magni.data());
	gAmp->SetTitle("Single-Sided FFT Spectrum;Frequency [Hz];Magnitude");
	gAmp->SetLineColor(kBlue+1);
	gAmp->SetLineWidth(2);
	gAmp->Draw("AL");

	canvas->cd(2);
	auto gPow = std::make_unique<TGraph>(freqs.size(), freqs.data(), power.data());
	gPow->SetTitle("Power Spectral Density;Frequency [Hz];PSD [V^{2}/Hz]");
	gPow->SetLineColor(kBlue+1);
	gPow->SetLineWidth(2);
	gPow->Draw("AL");


	canvas.release();
	gAmp.release();
	gPow.release();
}

void PlotFFTHist(const FFT& fft, double fs)
{
	std::vector<double> const freqs = fft.get_frequencies(fs);
	std::vector<double> const magni = fft.get_magnitudes();
	std::vector<double> const power = fft.get_power(fs);

	if(freqs.empty()) return;

	const int nbins = freqs.size();
	const double df = fs / (2.0*(nbins - 1));
	// center the bins around 0 hz by shifting the lower edge by -df/2 and +df/2
	const double lower = -0.5*df;
	const double upper = (fs*0.5) + 0.5*df;


	auto canvas = std::make_unique<TCanvas>("FFT Hist");
	canvas->Divide(1,2);
	canvas->SetGrid();

	canvas->cd(1);
	auto hAmp = std::make_unique<TH1D>("h_mag",
									   "Single-Sided FFT Spectrum;Frequency [Hz];Magnitude",
									   nbins,
									   lower,
									   upper
	);
	hAmp->SetStats(false);
	hAmp->SetLineColor(kAzure+2);
	hAmp->SetLineWidth(2);
	for(int i = 0; i < nbins; i++) {
		// Bin[0] == underflow
		hAmp->SetBinContent(i+1, magni[i]);
	}
	hAmp->Draw("HIST");



	canvas->cd(2);
	auto hPow = std::make_unique<TH1D>("h_psd",
									   "Power Spectral Density;Frequency [Hz];PSD [V^{2}/Hz]",
									   nbins,
									   lower,
									   upper
	);
	hPow->SetStats(false);
	hPow->SetLineColor(kAzure+2);
	hPow->SetLineWidth(2);
	for(int i = 0; i < nbins; i++) {
		// Bin[0] == underflow
		hPow->SetBinContent(i+1, power[i]);
	}
	hPow->Draw("HIST");


	canvas.release();
	hAmp.release();
	hPow.release();
}


int main()
{
	TApplication *app = new TApplication("FFT", 0, 0);
	std::unique_ptr<TFile> finput = std::make_unique<TFile>("../rootfiles/nucat_integrating_997.000.root");
	auto evt = finput->Get<TTree>("evt");
	evt->SetMarkerStyle(8);


	const double SAMPLE_FREQ = 4*240;

	std::vector<double> signal;
	std::size_t entries{};
	entries += add_subblock_data(evt, "qwk_mod0ch0.block0:Entry$", "", "goff", signal);
	entries += add_subblock_data(evt, "qwk_mod0ch0.block1:Entry$", "", "goff", signal);
	entries += add_subblock_data(evt, "qwk_mod0ch0.block2:Entry$", "", "goff", signal);
	entries += add_subblock_data(evt, "qwk_mod0ch0.block3:Entry$", "", "goff", signal);

	std::vector<double> xvals;
	auto seq = std::views::iota(std::size_t{0},entries);
	xvals.insert(xvals.end(), seq.begin(), seq.end());

	auto cSignal = std::make_unique<TCanvas>();
	cSignal->Divide(1,2);
	cSignal->cd(1);
	auto gSignal = std::make_unique<TGraph>(entries, xvals.data(), signal.data());
	gSignal->SetMarkerStyle(8);
	gSignal->Draw("AP");


	FFT fft(signal);
	PlotFFTGraph(fft, SAMPLE_FREQ);
	PlotFFTHist(fft, SAMPLE_FREQ);

	app->Run();
	return 0;
}
