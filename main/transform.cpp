#include <iostream>
#include <vector>
#include <TMath.h>
#include <TApplication.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TMultiGraph.h>
#include <memory>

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
		double t   = time;
		double val = 5*TMath::Sin( 2.0*TMath::Pi() * signal_freq * t) + TMath::Sin( 2.0*TMath::Pi() * 2*signal_freq * t) + 2.5*TMath::Sin( 2.0*TMath::Pi() * 20*signal_freq * t);
		signal.push(t, val);
		time += time_incr;
	}
	return signal;
}


int main()
{
	const double SIGNAL_FREQ = 30.0;
	const double SAMPLE_FREQ = SIGNAL_FREQ * 1000;
	const double NCYCLES     = 5;
	const double DURATION    = NCYCLES / SIGNAL_FREQ;

	auto signal = generate_signal(SIGNAL_FREQ, SAMPLE_FREQ, DURATION);

	TApplication *app = new TApplication("FFT", 0, 0);
	auto cSignal = std::make_unique<TCanvas>();
	cSignal->Divide(1,2);

	cSignal->cd(1);
	auto gSignal = std::make_unique<TGraph>(signal.size, signal.time.data(), signal.samples.data());
	gSignal->SetMarkerStyle(8);
	gSignal->Draw("AP");

	FFT fft(signal.samples, SAMPLE_FREQ, DURATION);
	auto gFFT = fft.GetPlot(FFT::FFT_TYPE::MAGNITUDE);
	
	cSignal->cd(2);
	gFFT->Draw("AP");

	auto cComponents = std::make_unique<TCanvas>();
	auto gFFT_imag = fft.GetPlot(FFT::FFT_TYPE::IMAGINARY);
	gFFT_imag->SetMarkerColor(kRed);
	auto gFFT_real = fft.GetPlot(FFT::FFT_TYPE::REAL);
	gFFT_real->SetMarkerColor(kBlue);
	auto mgComponents = std::make_unique<TMultiGraph>();
	mgComponents->Add(gFFT_imag.release(), "AP");
	mgComponents->Add(gFFT_real.release(), "AP");
	mgComponents->Draw("A");


	auto cAmplitude = std::make_unique<TCanvas>();
	auto gAmplitude = fft.GetPlot(FFT::FFT_TYPE::AMPLITUDE);
	gAmplitude->Draw("AP");

	auto cPower = std::make_unique<TCanvas>();
	auto gPower = fft.GetPlot(FFT::FFT_TYPE::POWER_SPECTRUM);
	gPower->Draw("AP");




	app->Run();
	return 0;
}
