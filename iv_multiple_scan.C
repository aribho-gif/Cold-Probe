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
void leggi_file(const string& nome, vector<double>& v, vector<double>& i,
                vector<double>& sig_v, vector<double>& sig_i){

    ifstream infile(nome);
    if (!infile){ cout << "File non trovato: " << nome << endl; return; }

    string row;
    getline(infile, row);   // butto via l'intestazione

    double a, b, e, d;
    while (infile >> a >> b >> e >> d){
        v.push_back(-a);
        i.push_back(e*1e6);   // corrente in pA
    }
    infile.close();

    // sigma_I da andata-ritorno
    const int n = v.size();
    int half = n/2;
    double s = 0, s2 = 0;
    for (int k = 0; k < half; k++){
        if (fabs(v[k] - v[n-1-k]) > 0.1)
            cout << nome << ": punti non accoppiati a k = " << k << endl;
        double diff = i[k] - i[n-1-k];
        s  += diff;
        s2 += diff*diff;
    }
    double media = s/half;
    double sd = sqrt((s2 - half*media*media)/(half-1));
    double inc = sd/sqrt(2.);

    for (int k = 0; k < n; k++){
        sig_i.push_back(inc);
        sig_v.push_back((0.0003*fabs(v[k]) + 0.040)/sqrt(3.));
    }

    cout << nome << ": " << n << " punti, media andata-ritorno = " << media
         << " pA, sigma_I = " << inc << " pA" << endl;
}

void iv_multiple_scan(){

    const int NT = 5;
    string files[NT] = {"Misure_Temperatura/PIN-IV-15e14+25.txt",
                        "Misure_Temperatura/PIN-IV-15E14+10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14+0.txt",
                        "Misure_Temperatura/PIN-IV-15e14-10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14-25.txt"};
    string etichette[NT] = {"+25 #circC", "+10 #circC", "0 #circC", "-10 #circC", "-25 #circC"};
    int colori[NT] = {kRed, kOrange+1, kGreen+2, kBlue, kViolet};

    TMultiGraph *mg = new TMultiGraph();
    TLegend *leg = new TLegend(0.15, 0.65, 0.35, 0.88);

    for (int t = 0; t < NT; t++){
        vector<double> v, i, sig_v, sig_i;
        leggi_file(files[t], v, i, sig_v, sig_i);

        TGraphErrors *g = new TGraphErrors(v.size(), v.data(), i.data(),
                                           sig_v.data(), sig_i.data());
        g->SetMarkerStyle(20);
        g->SetMarkerSize(0.8);
        g->SetMarkerColor(colori[t]);
        g->SetLineColor(colori[t]);

        mg->Add(g, "P");
        leg->AddEntry(g, etichette[t].c_str(), "p");
    }

    TCanvas *canv = new TCanvas("canv", "Caratteristiche I-V", 800, 600);
    canv->SetGrid();

    mg->SetTitle("Caratteristiche I-V; |V_{bias}| [V]; I_{pad} [mA]");
    mg->Draw("A");
    leg->Draw();
}