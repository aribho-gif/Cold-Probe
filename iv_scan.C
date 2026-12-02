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

void iv_scan(){
    
    ifstream infile("Misure_Temperatura/PIN-IV-NEW-25C.txt");

    double a, b, e, d;
    string row;
    //butto via la prima riga
    getline(infile, row);
    vector<double> v, i;
    vector<double> sig_v, sig_i;

    while (infile >> a >> b >> e >> d){
        v.push_back(-a);
        double c = 1e12;
        i.push_back(c*e); //corrente in pA
    }


    const int n = v.size();
    int half = n/2;
    double s = 0, s2 = 0;
    for (int k = 0; k < half; k++){
        double diff = i[k] - i[n-1-k];
        if (fabs(v[k] - v[n-1-k]) > 0.1)
        cout << "Attenzione: punti non accoppiati a k = " << k << endl;
        s  += diff;
        s2 += diff*diff;
    }
    double media = s/half;
    double sd = sqrt((s2 - half*media*media)/(half-1));
    double inc2 = sd/sqrt(2.);
    cout << "Media andata-ritorno: " << media << " pA" << endl;
    cout << "sigma_I = " << inc2 << " pA" << endl;

    for(int i=0; i<v.size(); i++){
        sig_i.push_back(inc2);
        sig_v.push_back((0.0003*fabs(v[i])+0.040)/sqrt(3.));
    }

    TGraphErrors *g1 = new TGraphErrors(n, v.data(), i.data(), sig_v.data(), sig_i.data());

    g1->SetTitle("Caratteristica I-V; |V_{bias}| [V]; I_{pad} [pA]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kOrange);
    g1->SetLineColor(kOrange);

    TCanvas *canv = new TCanvas("canv", "Caratteristica I-V", 800, 600);
    canv->SetGrid();

    g1->Draw("AP");

    infile.close();
}