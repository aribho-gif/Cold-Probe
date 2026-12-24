#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
//ROOT:
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TH1D.h"
#include "TH1F.h"
#include "TMath.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TStyle.h"

using namespace std;

void acceptor_removal(){
    const int N_LGAD = 3;
    double flux[3] = {0., 8e14, 15e14};
    double sig_flux[3] = {0., 8e13, 1e14};
    double V_gl[3] = {23.1203, 20.4094, 19.1757};
    double sig_V_gl[3] = {0.0314881, 0.0525067, 0.0161841};
    vector<double> y_series;
    vector<double> sig_y_series;

    for (int k=0; k<N_LGAD; k++){
        y_series.push_back(log(V_gl[k]/V_gl[0]));
        double y_err = sqrt((sig_V_gl[k]/V_gl[k])*(sig_V_gl[k]/V_gl[k]) + (sig_V_gl[0]/V_gl[0])*(sig_V_gl[0]/V_gl[0]));
        sig_y_series.push_back(y_err);
    }

    TGraphErrors *g = new TGraphErrors(N_LGAD, flux, y_series.data(), sig_flux, sig_y_series.data());
    g->SetTitle("Acceptor Removal - LGAD; #Phi [cm^{-2}]; log(V_{gl}(#Phi)/V_{gl}(0)) [a.u.]");
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.0);
    g->SetMarkerColor(kBlue);
    g->SetLineColor(kBlue);

     TF1 *f = new TF1("f", "[0] + [1]*x", 0, 16e14);
    f->SetParameters(0, -1e-16);
    g->Fit(f, "R");

    cout << "c = " << -f->GetParameter(1) << " +/- " << f->GetParError(1) << " cm^2" << endl;

    TCanvas *canv = new TCanvas("canv", "Caratteristica Phi-V_gl", 800, 600);
    canv->SetGrid();
    g->Draw("AP");

}