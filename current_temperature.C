#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
//ROOT:
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TF1.h"

using namespace std;

// Legge un file I-V, converte in pA e calcola le incertezze
void leggi_file(const string& nome, vector<double>& v_med, vector<double>& i_med,
                vector<double>& sig_v_med, vector<double>& sig_i_med){

    ifstream infile(nome);
    if (!infile){ cout << "File non trovato: " << nome << endl; return; }

    string row;
    getline(infile, row);   // butto via l'intestazione

    vector<double> v, i;
    double a, b, e, d;
    while (infile >> a >> b >> e >> d){
        v.push_back(-a);
        i.push_back(e*1e6);   // corrente in uA
    }
    infile.close();

    const int n = v.size();
    int half = n/2;
    double s = 0, s2 = 0;
    for (int k = 0; k < half; k++){
        if (fabs(v[k] - v[n-1-k]) > 0.1)
            cout << nome << ": punti non accoppiati a k = " << k << endl;
        v_med.push_back(0.5*(v[k] + v[n-1-k]));
        i_med.push_back(0.5*(i[k] + i[n-1-k]));
        double diff = i[k] - i[n-1-k];
        s  += diff;
        s2 += diff*diff;
    }
    double media = s/half;
    double sd = sqrt((s2 - half*media*media)/(half-1));
    double inc = sd/sqrt(2.);
    double inc_med = sd/2.;

    for (int k = 0; k < half; k++){
        sig_i_med.push_back(inc_med);
        sig_v_med.push_back((0.0003*fabs(v_med[k]) + 0.040)/sqrt(3.));
    }

    cout << nome << ": " << n << " punti, media andata-ritorno = " << media
         << " #muA, sigma_I = " << inc << " #muA" << endl;
}

void current_temperature(){

    const int NT = 5;
    string files[NT] = {"Misure_Temperatura/PIN-IV-NEW+25C.txt",
                        "Misure_Temperatura/PIN-IV-NEW+10C.txt",
                        "Misure_Temperatura/PIN-IV-NEW+0C.txt",
                        "Misure_Temperatura/PIN-IV-NEW-10C.txt",
                        "Misure_Temperatura/PIN-IV-NEW-25C.txt"};

    double temperatures[5] = {298.15, 283.15, 273.15, 263.15, 248.15};
    double sigT = 0.1;
    vector<double> x_series, sig_x_series;
    for (int k=0; k<5; k++){
        x_series.push_back(1000./temperatures[k]);
        double x_err = 1000. * (1/(temperatures[k]*temperatures[k])*sigT);
        sig_x_series.push_back(x_err);
    }
    
    vector<double> y_series, sig_y_series;
    const int k = 18;
    //PIN NEW: k=19
    //PIN 1e14: k=12
    //PIN 8e14: k=30
    //PIN 15e14: k=10 ma tanto fa schifo ovunque

    //UPDATE: k=18 per TUTTI I PIN
    vector<double> i_dep, sig_i_dep;
    for (int t = 0; t < NT; t++){
        vector<double> v_med, i_med, sig_v_med, sig_i_med;
        leggi_file(files[t], v_med, i_med, sig_v_med, sig_i_med);
        i_dep.push_back(i_med[k]);
        sig_i_dep.push_back(sig_i_med[k]);
        y_series.push_back(log(i_dep[t]/(temperatures[t]*temperatures[t])));
        sig_y_series.push_back(sig_i_dep[t]/i_dep[t]);
    }

    TGraphErrors *g1 = new TGraphErrors(NT, x_series.data(), y_series.data(), sig_x_series.data(), sig_y_series.data());
    g1->SetTitle("Caratteristica I-T; 1000/T [1/K]; ln(I/T^{2}) [u.a.]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kGreen);
    g1->SetLineColor(kGreen);

    TCanvas *canv = new TCanvas("canv", "Andamento I-T", 800, 600);
    canv->SetGrid();
    g1->Draw("AP");


    //Fit
    double xmin = *min_element(x_series.begin(), x_series.end());
    double xmax = *max_element(x_series.begin(), x_series.end());

    TF1 *f1 = new TF1("f1", "pol1", xmin, xmax); //[0] è q, [1] è m
    const double kB = 8.617333262e-5;
    g1->Fit(f1, "RS");

    double slope = f1->GetParameter(1);
    double sig_slope = f1->GetParError(1);
    double Eg_eff = -2 * slope * kB * 1000; 
    double sig_Eg_eff = abs(2*sig_slope*kB);

    cout << "=========================" << endl;
    cout << "Eg_eff = " << Eg_eff << " +- " << sig_Eg_eff << endl;
    cout << "=========================" << endl;
}