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

struct Signal
{
	size_t size = 0;
	std::vector<double> samples;
	std::vector<double> time;
	void push(double t, double s) {
		time.push_back(t);
		samples.push_back(s);
		size++;
	}
};

Signal generate_signal(const double signal_freq, const double sample_rate, const double duration = 1.0 /*sec*/ )
{
	Signal signal;
	double time = 0;
	double time_incr = 1.0/sample_rate;

	while(time < duration) {
		double t = time;
		double val = 25*TMath::Sin( 2.0*TMath::Pi() * signal_freq * t) + TMath::Sin( 2.0*TMath::Pi() * 2*signal_freq * t) + 2.5*TMath::Sin( 2.0*TMath::Pi() * 20*signal_freq * t);
		// double val = 25*TMath::Sin( 2.0*TMath::Pi() * signal_freq * t) ;
		signal.push(t, val);
		time += time_incr;
	}
	return signal;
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


	const double SIGNAL_FREQ = 30.0;
	const double SAMPLE_FREQ = 1920;
	const double NCYCLES     = 100;
	const double DURATION    = NCYCLES / SIGNAL_FREQ;

	auto signal = generate_signal(SIGNAL_FREQ, SAMPLE_FREQ, DURATION);


	TApplication *app = new TApplication("FFT", 0, 0);
	std::unique_ptr<TFile> finput = std::make_unique<TFile>("../rootfiles/nucat_integrating_997.000.root");
	auto evt = finput->Get<TTree>("evt");
	evt->SetMarkerStyle(8);


	FFT fft(signal.samples, std::make_unique<Hamming>());
	PlotFFTGraph(fft, SAMPLE_FREQ);
	PlotFFTHist(fft, SAMPLE_FREQ);

	app->Run();
	return 0;
}
