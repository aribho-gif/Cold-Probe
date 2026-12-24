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
#include "TColor.h"

using namespace std;

// Legge un file I-V, converte in uA e calcola le incertezze
bool leggi_file(const string& nome, vector<double>& v_med, vector<double>& i_med,
                vector<double>& sig_v_med, vector<double>& sig_i_med){

    ifstream infile(nome);
    if (!infile){ cout << "File non trovato: " << nome << endl; return false; }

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
    return true;
}

void current_temperature_all(){

    // ---- PIN da analizzare (tag nel nome file + etichetta in legenda) ----
    const int NPIN = 4;
    string pin_tag[NPIN]   = {"NEW", "1e14", "8e14", "15e14"};   // <-- adatta ai nomi reali dei file
    string pin_label[NPIN] = {"PIN NEW", "PIN 1e14", "PIN 8e14", "PIN 15e14"};
    int    colori[NPIN]    = {kGreen+2, kBlue, kRed, kMagenta+1};
    int    marker[NPIN]    = {20, 21, 22, 23};

    // ---- Temperature ----
    const int NT = 5;
    string temp_tag[NT] = {"+25C", "+10C", "+0C", "-10C", "-25C"};
    double temperatures[NT] = {298.15, 283.15, 273.15, 263.15, 248.15};
    double sigT = 0.1;

    vector<double> x_series, sig_x_series;
    for (int k = 0; k < NT; k++){
        x_series.push_back(1000./temperatures[k]);
        sig_x_series.push_back(1000. * (1/(temperatures[k]*temperatures[k])*sigT));
    }
    double xmin = *min_element(x_series.begin(), x_series.end());
    double xmax = *max_element(x_series.begin(), x_series.end());

    const int k = 18;   // indice del punto di tensione (k=18 per TUTTI i PIN)
    const double kB = 8.617333262e-5;

    TCanvas *canv = new TCanvas("canv", "Andamento I-T", 800, 600);
    canv->SetGrid();
    TMultiGraph *mg = new TMultiGraph();
    mg->SetTitle("Caratteristica I-T; 1000/T [1/K]; ln(I/T^{2}) [u.a.]");
    TLegend *leg = new TLegend(0.60, 0.70, 0.89, 0.89);

    vector<TGraphErrors*> graphs;
    vector<TF1*> fits;

    for (int p = 0; p < NPIN; p++){
        vector<double> y_series, sig_y_series, x_ok, sig_x_ok;

        for (int t = 0; t < NT; t++){
            string nome = "Misure_Temperatura/PIN-IV-" + pin_tag[p] + temp_tag[t] + ".txt";
            vector<double> v_med, i_med, sig_v_med, sig_i_med;
            if (!leggi_file(nome, v_med, i_med, sig_v_med, sig_i_med) || (int)i_med.size() <= k) continue;
            double I = i_med[k];
            y_series.push_back(log(I/(temperatures[t]*temperatures[t])));
            sig_y_series.push_back(sig_i_med[k]/I);
            x_ok.push_back(x_series[t]);
            sig_x_ok.push_back(sig_x_series[t]);
        }
        if (x_ok.size() < 3){
            cout << "PIN " << pin_tag[p] << ": troppi pochi punti, salto" << endl;
            continue;
        }

        TGraphErrors *g = new TGraphErrors(x_ok.size(), x_ok.data(), y_series.data(),
                                           sig_x_ok.data(), sig_y_series.data());
        g->SetMarkerStyle(marker[p]);
        g->SetMarkerSize(1.0);
        g->SetMarkerColor(colori[p]);
        g->SetLineColor(colori[p]);
        mg->Add(g, "P");
        graphs.push_back(g);

        // Fit (N = non disegnare ora, lo disegno dopo sopra al multigraph)
        TF1 *f = new TF1(("f_" + pin_tag[p]).c_str(), "pol1", xmin, xmax);
        f->SetLineColor(colori[p]);
        f->SetLineWidth(2);
        g->Fit(f, "RSNQ");
        fits.push_back(f);

        double slope = f->GetParameter(1);
        double sig_slope = f->GetParError(1);
        double Eg_eff = -2 * slope * kB * 1000;
        double sig_Eg_eff = fabs(2 * sig_slope * kB * 1000);

        cout << "=========================" << endl;
        cout << pin_label[p] << ":  Eg_eff = " << Eg_eff << " +- " << sig_Eg_eff << " eV"
             << "   (chi2/ndf = " << f->GetChisquare() << "/" << f->GetNDF() << ")" << endl;
        cout << "=========================" << endl;

        leg->AddEntry(g, Form("%s: #chi^{2}/NDF = %.2f/%d", pin_label[p].c_str(), f->GetChisquare(), f->GetNDF()), "p");
    }

    mg->Draw("AP");
    for (auto f : fits) f->Draw("same");
    leg->Draw();
    canv->Update();
}
