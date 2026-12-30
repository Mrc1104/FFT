#include <cmath>
#include <cstddef>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>
#include <format>

#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMultiGraph.h>
#include <TAxis.h>
#include <TApplication.h>
#include <TFile.h>
#include <TTree.h>

#include "FFT.h"
#include "FFTWindow.h"
#include "ArgParser.h"
#include "Welch.h"


std::size_t add_subblock_data(TTree* tree, const char* command, const char* cut, const char* opt, std::vector<double> &v)
{
	auto nentries = tree->Draw(command, cut, opt);
	auto signal = tree->GetV1();
	std::span<const double> data(signal, nentries);
	v.insert(v.end(), data.begin(), data.end());
	return nentries;
}

void Usage()
{
	std::cout << "Usage: ./<program> -r <Run Number> -m <Mod Number> -f <Sample Frequency>  -v <Ref. Voltage> -l <log> -w <window [0:Rectanlge, 1:Hanning, 2:Hamming, 3:Blackman-Harris, 4:FlatTop]> -i <interactive> -a <use Mul tree>\n";
}


std::unique_ptr<Window> GetWindowFromSelection(int const sel)
{
	std::unique_ptr<Window> window;
	switch(sel) {
		case 0: window = std::make_unique<Rectangle>()     ; break;
		case 1: window = std::make_unique<Hanning>()       ; break;
		case 2: window = std::make_unique<Hamming>()       ; break;
		case 3: window = std::make_unique<BlackmanHarris>(); break;
		case 4: window = std::make_unique<FlatTop>()       ; break;
		default:window = std::make_unique<Rectangle>()     ; break;
	};
	return window;		
}


double GetOverlapFromSelection(int const sel)
{
	double overlap = 0.0;
	switch(sel) {
		case 0:  overlap = 0.0 ; break;
		case 1:  overlap = 0.5 ; break;
		case 2:  overlap = 0.5 ; break;
		case 3:  overlap = 0.75; break;
		case 4:  overlap = 0.75; break;
		default: overlap = 0.0 ; break;
	};
	return overlap;		
}

int main(int argc, char** argv)
{

	if(argc == 1) {
		Usage();
		return 0;
	}
	InputParser input(argc, argv);
	std::size_t run_number = 0;
	std::size_t mod_number = 0;
	double fs      = 0.0;
	bool use_log   = input.cmdOptionExists("-l");
	bool use_mul   = input.cmdOptionExists("-a");
	int window_sel = input.getCmdOption<int>("-w").value_or(0);
	auto window    = GetWindowFromSelection(window_sel);
	double const overlap = GetOverlapFromSelection(window_sel);

	double ref     = input.getCmdOption<double>("-v").value_or(1.0);
	if( auto opt = input.getCmdOption<std::size_t>("-r"); opt ) {
		run_number = *opt;
	} else {
		Usage();
		throw std::runtime_error("Missing -r argument");
	}
	if( auto opt = input.getCmdOption<std::size_t>("-m"); opt ) {
		mod_number = *opt;
	} else {
		Usage();
		throw std::runtime_error("Missing -m argument");
	}
	if( auto opt = input.getCmdOption<double>("-f"); opt ) {
		fs = *opt;
	} else {
		Usage();
		throw std::runtime_error("Missing -f argument");
	}

	struct channel_data
	{
		int channel;
		Color_t color;
		std::vector<double> data;	
		WelchResult amp;
		WelchResult psd;
	};
	
	std::size_t constexpr N_CHAN = 8;
	std::array<channel_data, N_CHAN> chan_data = {
		channel_data{ 0, kGray + 2, {}, {}, {} },
		channel_data{ 1, kAzure+ 1, {}, {}, {} },
		channel_data{ 2, kGreen+ 2, {}, {}, {} },
		channel_data{ 3, kRed  + 1, {}, {}, {} },
		channel_data{ 4, kOrange+7, {}, {}, {} },
		channel_data{ 5, kCyan + 2, {}, {}, {} },
		channel_data{ 6, kOrange-5, {}, {}, {} },
		channel_data{ 7, kBlack   , {}, {}, {} }
	};
	auto get_label = [](channel_data chan) -> std::string {
		return "Chan " + std::to_string(chan.channel);
	};


	bool interactive = input.cmdOptionExists("-i");
	TApplication *app = interactive ? new TApplication("FFT", 0, 0) : nullptr;
	std::unique_ptr<TFile> finput = std::make_unique<TFile>(::Form("../Rootfiles/test_%zu.root", run_number));
	auto tree  = finput->Get<TTree>(use_mul ? "mul" : "evt");

	auto cAmp = std::make_unique<TCanvas>("Amplitude");      cAmp->SetGrid(); cAmp->SetLeftMargin(0.11); cAmp->SetRightMargin(0.05);
	auto cPow = std::make_unique<TCanvas>("PSD"); cPow->SetGrid(); cPow->SetLeftMargin(0.11); cPow->SetRightMargin(0.05);

	auto mgAmp  = std::make_unique<TMultiGraph>();
	auto mgPow  = std::make_unique<TMultiGraph>();
	auto legend = std::make_unique<TLegend>(0.85, 0.62, 0.95, 0.88);
    legend->SetBorderSize(1);
    legend->SetFillColor(kWhite);
	legend->SetTextSize(0.03);




	for(auto& chan : chan_data) {
		// 1) Extract out the channel data from the tree
		std::string branch_name = use_mul ? "asym_" : std::string{} + "qwk" + std::to_string(mod_number) + "_bcm" + std::to_string(chan.channel);
		auto entries = add_subblock_data(tree, branch_name.c_str(), "", "goff", chan.data);
	
		// 2) Get Amp and Pow
		chan.amp = welch_amp(chan.data, fs, 2*1028, *window, overlap, ref, 1e-16);
		chan.psd = welch_psd(chan.data, fs, 2*1028, *window, overlap, ref, 1e-16);
	
		// 4) Plot Amp
		auto gAmp = std::make_unique<TGraph>(
				chan.amp.frequencies.size(),
				chan.amp.frequencies.data(),
				(use_log) ? chan.amp.values_db.data() : chan.amp.values.data());
		gAmp->SetLineColor(chan.color);
		gAmp->SetLineWidth(1);
		legend->AddEntry(gAmp.get(), get_label(chan).c_str(), "l");
		mgAmp->Add(gAmp.release(), "L");

		// 5) plot PSD
		auto gPow = std::make_unique<TGraph>(
				chan.psd.frequencies.size(),
				chan.psd.frequencies.data(),
				(use_log) ? chan.psd.values_db.data() : chan.psd.values.data());
		gPow->SetLineColor(chan.color);
		gPow->SetLineWidth(1);
		mgPow->Add(gPow.release(), "L");

	}
	cAmp->cd();
	mgAmp->Draw("APC");
	if(use_log) {
		std::string title   = "Run " + std::to_string(run_number) + ", mod " + std::to_string(mod_number) + " | Amplitude;Frequency [Hz];Magnitude [dBV] (ref = " + std::format("{:.2f}",ref) + "V)";
		mgAmp->SetTitle(title.c_str());
	} else {
		std::string title   = "Run " + std::to_string(run_number) + ", mod " + std::to_string(mod_number) + " | Amplitude;Frequency [Hz];Magnitude [V]";
		mgAmp->SetTitle(title.c_str());
	}
    mgAmp->GetXaxis()->SetRangeUser(-1.0, 2500.0);
    // mgAmp->SetMinimum(-105.0);
    // mgAmp->SetMaximum(0.0);
	legend->DrawClone();

	cPow->cd();
	mgPow->Draw("APC");
	if(use_log) {
		std::string title   = "Run " + std::to_string(run_number) + ", mod " + std::to_string(mod_number) + " | Power Spectrum Density;Frequency [Hz];PSD [dBV^{2} / Hz] (ref = " + std::format("{:.2f}",ref) + "V)";
		mgPow->SetTitle(title.c_str());
	} else {
		std::string title   = "Run " + std::to_string(run_number) + ", mod " + std::to_string(mod_number) + " | Power Spectrum Density;Frequency [Hz];PSD [V^{2} / Hz]";
		mgPow->SetTitle(title.c_str());
	}
    mgPow->GetXaxis()->SetRangeUser(-1.0, 2500.0);
    // mgPow->SetMinimum(-105.0);
    // mgPow->SetMaximum(-10.0);
	legend->DrawClone();

	std::string save_file = "./Output/FFT_" + std::to_string(run_number);
	std::string save_rootfile = save_file + ".root";
	std::string save_pdffile = save_file + ".pdf";
	{
		auto save = std::make_unique<TFile>(save_rootfile.c_str(), "RECREATE");
		save->cd();
		mgAmp->Write("Amp");
		mgPow->Write("PSD");
		save->Close();
	}

	cAmp->Print(std::string(save_pdffile + "[").c_str());
	cAmp->Print(save_pdffile.c_str());
	cPow->Print(save_pdffile.c_str());
	cPow->Print(std::string(save_pdffile + "]").c_str());

	if(app)
		app->Run();
	return 0;
}
