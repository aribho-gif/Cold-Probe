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

void flux_n_eff(){

    const int N_PIN = 4;
    //const int N_LGAD = 3;

    double pin_flux[N_PIN] = {0., 1e14, 8e14, 1e15};
    //double lgad_flux[N_LGAD] = {0., 8e14, 1e15};

    double pin_n_eff[N_PIN] = {9.43007490636704e12, 6.23546192259675e12, 13.7809259259259e12, 16.1308780690803e12};
    //double lgad_v_dep[N_LGAD] = {30.1867, 29.3514, 34.642};

    double sig_pin_n_eff[N_PIN] = {0.0908104162616274e12, 0.0820106718259536e12, 0.20812261260015e12, 0.11176146790556e12};
    //double sig_lgad_V_dep[N_LGAD] = {0.0491874, 0.101759, 0.118702};

    TGraphErrors *g1 = new TGraphErrors(N_PIN, pin_flux, pin_n_eff, nullptr, sig_pin_n_eff);
    //TGraphErrors *g2 = new TGraphErrors(N_LGAD, lgad_flux, lgad_V_dep, nullptr, sig_lgad_V_dep);

    g1->SetTitle("Drogaggio Efficace vs irraggiamento - PIN; #Phi [cm^{-2}]; N_{eff} [cm^{-3}]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kRed);
    g1->SetLineColor(kRed);

    //g2->SetTitle("Tensione di svuotamento vs irraggiamento - LGAD; #Phi [cm^{-2}s^{-1}]; V_{dep} [V]");
    //g2->SetMarkerStyle(20);
    //g2->SetMarkerSize(1.0);
    //g2->SetMarkerColor(kBlue);
    //g2->SetLineColor(kBlue);

    TCanvas *canv = new TCanvas("canv", "N vs Flux", 800, 600);
    //canv->Divide(1,2);
    
    //canv->cd(1);
    canv->SetGrid();
    g1->Draw("AP");

    TF1 *f1 = new TF1("f1", "9.43007490636704e12*exp(-[0]*x)+[1]*x", 0., 1e15);
    f1->SetParameters(7e-15, 1.6e-2);
    f1->SetLineColor(kBlue);
    g1->Fit(f1, "R");
    
    double c = f1->GetParameter(0);
    double g_c = f1->GetParameter(1);
    double sig_c = f1->GetParError(0);
    double sig_g_c = f1->GetParError(1);
    double chi2 = f1->GetChisquare();
    double ndf = f1->GetNDF();

    cout << "=========RESULTS=========" << endl;
    cout << "c = " << c << " +- " << sig_c << endl;
    cout << "g_c = " << g_c << " +- " << sig_g_c << endl;
    cout << "CHI2/NDF = " << chi2 << "/" << ndf << endl;
    cout << "=========================" << endl;

    //canv->cd(2);
    //gPad->SetGrid();
    //g2->Draw("AP");

}