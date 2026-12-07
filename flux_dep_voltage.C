#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
//ROOT:
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TMath.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TStyle.h"

using namespace std;

void flux_dep_voltage(){

    const int N_PIN = 4;
    const int N_LGAD = 3;

    double pin_flux[N_PIN] = {0., 1e14, 8e14, 1e15};
    double lgad_flux[N_LGAD] = {0., 8e14, 1e15};

    double pin_V_dep[N_PIN] = {6.47442, 4.27686, 9.38174, 11.075};
    double lgad_V_dep[N_LGAD] = {30.1867, 29.3514, 34.642};

    double sig_pin_V_dep[N_PIN] = {0.0340175, 0.0441169, 0.037543, 0.044515};
    double sig_lgad_V_dep[N_LGAD] = {0.0491874, 0.101759, 0.118702};

    TGraphErrors *g1 = new TGraphErrors(N_PIN, pin_flux, pin_V_dep, nullptr, sig_pin_V_dep);
    TGraphErrors *g2 = new TGraphErrors(N_LGAD, lgad_flux, lgad_V_dep, nullptr, sig_lgad_V_dep);

    g1->SetTitle("Tensione di svuotamento vs irraggiamento - PIN; #Phi [cm^{-2}s^{-1}]; V_{dep} [V]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kRed);
    g1->SetLineColor(kRed);

    g2->SetTitle("Tensione di svuotamento vs irraggiamento - LGAD; #Phi [cm^{-2}s^{-1}]; V_{dep} [V]");
    g2->SetMarkerStyle(20);
    g2->SetMarkerSize(1.0);
    g2->SetMarkerColor(kBlue);
    g2->SetLineColor(kBlue);

    TCanvas *canv = new TCanvas("canv", "V vs Flux", 1000, 1000);
    canv->Divide(1,2);
    
    canv->cd(1);
    gPad->SetGrid();
    g1->Draw("AP");
    
    canv->cd(2);
    gPad->SetGrid();
    g2->Draw("AP");

}