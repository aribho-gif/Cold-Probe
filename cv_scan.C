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

void cv_scan(){

    ifstream infile("Misure_Capacità/LGAD-CV-15e14+25C.txt");

    double a, b, e, d;
    string row;
    //butto via la prima riga
    getline(infile, row);
    vector<double> v, c, c2;
    vector<double> sig_v, sig_c, sig_c2;

    while (infile >> a >> b >> e >> d){
        v.push_back(-a);
        double newb = b*1e12;
        c.push_back(newb);
        c2.push_back(1/(newb * newb));
        //butto via e perchè mi da le info su R che non mi interessano
    }

    double inc1 = 0.025;
    double inc2 = 0.02;
    double inc3;

    for (int i=0; i<v.size(); i++){
        sig_v.push_back(inc1);
        sig_c.push_back(inc2);
        inc3 = 2 * inc2 / (c[i]*c[i]*c[i]);
        sig_c2.push_back(inc3);
    }

    //ok ora dovrei avere tutti i dati che mi servono per fare i plot/fit
    // v -- sig_v : rispettivamente i valori medi e le incertezze sulla tensione di bias, espressi in V
    // c -- sig_c : i valori di capacità e le incertezze, espressi in pF
    // c2 -- sig_C2 : valori per 1/C^2, in modo da poter fare il fit lineare e ricavare la concentrazione del drogaggio

    const int n = v.size();

    TGraphErrors *g1 = new TGraphErrors(n, v.data(), c.data(), sig_v.data(), sig_c.data());
    TGraphErrors *g2 = new TGraphErrors(n, v.data(), c2.data(), sig_v.data(), sig_c2.data());

    g1->SetTitle("Caratteristica C-V; |V_{bias}| [V]; C [pF]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kGreen);
    g1->SetLineColor(kGreen);

    g2->SetTitle("Caratteristica V-1/C^{2}; V [V]; 1/C^{2} [pF^{-2}]");
    g2->SetMarkerStyle(20);
    g2->SetMarkerSize(1.0);
    g2->SetMarkerColor(kRed);
    g2->SetLineColor(kRed);

    TCanvas *canv = new TCanvas("canv", "Caratteristica C-V", 1000, 1000);
    canv->Divide(1,2);
    
    canv->cd(1);
    gPad->SetGrid();
    g1->Draw("AP");
    
    canv->cd(2);
    gPad->SetGrid();
    g2->Draw("AP");

    infile.close();
}