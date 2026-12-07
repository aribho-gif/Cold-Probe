#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
//ROOT:
#include "TGraphErrors.h"
#include "TMultiGraph.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TAxis.h"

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
        i.push_back(e*1e6);   // corrente in pA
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
    string files[NT] = {"Misure_Temperatura/PIN-IV-15e14+25.txt",
                        "Misure_Temperatura/PIN-IV-15E14+10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14+0.txt",
                        "Misure_Temperatura/PIN-IV-15e14-10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14-25.txt"};

    double temperature[5] = {298.15, 283.15, 273.15, 263.15, 248.15};
    double sig_temp[5] = {0.1, 0.1, 0.1, 0.1, 0.1};

    const int k = 54;
    vector<double> i_dep, sig_i_dep;
    for (int t = 0; t < NT; t++){
        vector<double> v_med, i_med, sig_v_med, sig_i_med;
        leggi_file(files[t], v_med, i_med, sig_v_med, sig_i_med);
        i_dep.push_back(i_med[k]);
        sig_i_dep.push_back(sig_i_med[k]);
    }

    TGraphErrors *g1 = new TGraphErrors(NT, temperature, i_dep.data(), sig_temp, sig_i_dep.data());
    g1->SetTitle("Caratteristica I-T; T [K]; I_{pad} [#muA]");
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(1.0);
    g1->SetMarkerColor(kOrange);
    g1->SetLineColor(kOrange);

    //Fit
    TF1 *f1 = new TF1("f1", "[0]*x*x*exp(-[1]/(2*8.617333262e-5*x))", 240., 305.);
    const double kB = 8.617333262e-5;
    double A0 = i_dep[0] / (temperature[0]*temperature[0]*exp(-1.2/(2*kB*temperature[0])));
    f1->SetParameters(A0, 1.2);
    g1->Fit(f1, "RS");

    TCanvas *canv = new TCanvas("canv", "Andamento I-T", 800, 600);
    canv->SetGrid();
    g1->Draw("AP");
}