#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
//ROOT:
#include "TGraphErrors.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TStyle.h"
#include "TLine.h"

using namespace std;

// Legge un file I-V, media andata e ritorno e calcola le incertezze (corrente in pA)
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
    double inc = sd/sqrt(2.);     // sigma della singola misura
    double inc_med = sd/2.;       // sigma del valore mediato

    for (int k = 0; k < half; k++){
        sig_i_med.push_back(inc_med);
        sig_v_med.push_back((0.0003*fabs(v_med[k]) + 0.040)/sqrt(3.));
    }

    cout << nome << ": " << n << " punti, media andata-ritorno = " << media
         << " #muA, sigma_I = " << inc << " #muA" << endl;
}

void ea_scan(){

    const double kB = 8.617333262e-5;   // costante di Boltzmann [eV/K]

    const int NT = 5;
    string files[NT] = {"Misure_Temperatura/PIN-IV-15e14+25.txt",
                        "Misure_Temperatura/PIN-IV-15E14+10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14+0.txt",
                        "Misure_Temperatura/PIN-IV-15e14-10C.txt",
                        "Misure_Temperatura/PIN-IV-15e14-25.txt"};

    double temperature[NT] = {298.15, 283.15, 273.15, 263.15, 248.15};
    double sig_temp[NT]    = {0.1, 0.1, 0.1, 0.1, 0.1};

    int    k_min  = 9;     // primo punto sopra lo svuotamento (14 V per il PIN nuovo)
    double V_stab = 50.;   // da qui in su calcolo media e dispersione di Ea (da scegliere guardando il grafico)

    // ---- 1) Leggo tutti i file una volta sola ----
    vector<vector<double>> V(NT), I(NT), SV(NT), SI(NT);
    for (int t = 0; t < NT; t++){
        leggi_file(files[t], V[t], I[t], SV[t], SI[t]);
        if (I[t].empty()){ cout << "Dati mancanti, interrompo." << endl; return; }
    }

    // numero di tensioni disponibili in TUTTI i file
    int npunti = I[0].size();
    for (int t = 1; t < NT; t++) npunti = min(npunti, (int)I[t].size());
    int k_max = npunti - 1;

    // ---- 2) Scan in tensione: fit I(T) per ogni k ----
    vector<double> V_scan, Ea, sig_Ea, chi2ndf;
    int n_scartati = 0;

    for (int k = k_min; k <= k_max; k++){

        // controllo che a questo k tutti i file abbiano la stessa tensione
        bool allineati = true;
        for (int t = 1; t < NT; t++)
            if (fabs(V[t][k] - V[0][k]) > 0.5) allineati = false;
        if (!allineati){
            cout << "V = " << V[0][k] << " V: tensioni diverse tra i file, salto" << endl;
            n_scartati++;
            continue;
        }

        vector<double> i_k, sig_k;
        bool positive = true;
        for (int t = 0; t < NT; t++){
            i_k.push_back(I[t][k]);
            sig_k.push_back(SI[t][k]);
            if (I[t][k] <= 0) positive = false;
        }

        // il modello A*T^2*exp(...) e' sempre positivo: una corrente <= 0 e' solo rumore
        if (!positive){
            cout << "V = " << V[0][k] << " V: corrente <= 0, salto. Correnti: ";
            for (int t = 0; t < NT; t++) cout << i_k[t] << " ";
            cout << " pA" << endl;
            n_scartati++;
            continue;
        }

        TGraphErrors gk(NT, temperature, i_k.data(), sig_temp, sig_k.data());
        TF1 fk("fk", "[0]*x*x*exp(-[1]/(2*8.617333262e-5*x))", 240., 305.);
        // valori iniziali: Ea = 1.2 eV, A stimato dal punto a 298 K
        double A0 = i_k[0] / (temperature[0]*temperature[0]*exp(-1.2/(2*kB*temperature[0])));
        fk.SetParameters(A0, 1.2);

        TFitResultPtr r = gk.Fit(&fk, "RQNS");   // Q = senza output, N = senza disegnare, S = restituisce il risultato

        if ((int)r != 0 || !r->IsValid()){
            cout << "V = " << V[0][k] << " V: fit NON convergente, salto. Correnti: ";
            for (int t = 0; t < NT; t++) cout << i_k[t] << " ";
            cout << " pA" << endl;
            n_scartati++;
            continue;
        }

        V_scan.push_back(V[0][k]);
        Ea.push_back(fk.GetParameter(1));
        sig_Ea.push_back(fk.GetParError(1));
        chi2ndf.push_back(fk.GetChisquare()/fk.GetNDF());

        cout << "V = " << V[0][k] << " V:  Ea = " << fk.GetParameter(1)
             << " +- " << fk.GetParError(1) << " eV,  chi2/ndf = "
             << fk.GetChisquare() << "/" << fk.GetNDF() << endl;
    }

    cout << "Fit validi: " << V_scan.size() << ", scartati: " << n_scartati << endl;
    if (V_scan.empty()){ cout << "Nessun fit valido." << endl; return; }

    // ---- 3) Media e dispersione di Ea nella zona stabile (V >= V_stab) ----
    double sum = 0, sum2 = 0;
    int ns = 0;
    for (size_t j = 0; j < V_scan.size(); j++){
        if (V_scan[j] >= V_stab){
            sum  += Ea[j];
            sum2 += Ea[j]*Ea[j];
            ns++;
        }
    }
    if (ns > 1){
        double Ea_media = sum/ns;
        double Ea_sd    = sqrt((sum2 - ns*Ea_media*Ea_media)/(ns-1));
        cout << "Zona V >= " << V_stab << " V (" << ns << " punti): Ea media = "
             << Ea_media << " eV, dispersione = " << Ea_sd << " eV" << endl;
    }

    // ---- 4) Grafici ----
    TCanvas *canv = new TCanvas("canv", "Energia di attivazione vs tensione", 900, 900);
    canv->Divide(1, 2);

    canv->cd(1);
    gPad->SetGrid();
    TGraphErrors *gEa = new TGraphErrors(V_scan.size(), V_scan.data(), Ea.data(),
                                         nullptr, sig_Ea.data());
    gEa->SetTitle("Energia di attivazione; |V_{bias}| [V]; E_{a} [eV]");
    gEa->SetMarkerStyle(20);
    gEa->SetMarkerSize(0.8);
    gEa->SetMarkerColor(kBlue);
    gEa->SetLineColor(kBlue);
    gEa->Draw("AP");

    // riferimento: Ea = 1.21 eV
    TLine *ref = new TLine(V_scan.front(), 1.21, V_scan.back(), 1.21);
    ref->SetLineColor(kRed);
    ref->SetLineStyle(2);
    ref->Draw();

    canv->cd(2);
    gPad->SetGrid();
    TGraph *gChi = new TGraph(V_scan.size(), V_scan.data(), chi2ndf.data());
    gChi->SetTitle("Qualita' del fit; |V_{bias}| [V]; #chi^{2}/ndf");
    gChi->SetMarkerStyle(20);
    gChi->SetMarkerSize(0.8);
    gChi->SetMarkerColor(kRed);
    gChi->Draw("AP");
}