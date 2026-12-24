#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
//ROOT:
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TF1.h"

using namespace std;

// Legge un file I-V, converte in uA e calcola le incertezze (come in current_temperature_all.C)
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
        v_med.push_back(0.5*(v[k] + v[n-1-k]));
        i_med.push_back(0.5*(i[k] + i[n-1-k]));
        double diff = i[k] - i[n-1-k];
        s  += diff;
        s2 += diff*diff;
    }
    double media = s/half;
    double sd = sqrt((s2 - half*media*media)/(half-1));
    double inc_med = sd/2.;

    for (int k = 0; k < half; k++){
        sig_i_med.push_back(inc_med);
        sig_v_med.push_back((0.0003*fabs(v_med[k]) + 0.040)/sqrt(3.));
    }
    return true;
}

void damage_rate(){

    // ---- Geometria ----
    const double lato = 0.13;            // cm  (1.3 mm)
    const double spessore = 30e-4;       // cm  (30 um)
    const double Vol = lato*lato*spessore;   // cm^3 (stessa geometria per tutti i PIN)

    // ---- PIN: il primo (NEW) e' il PIN-0 di riferimento ----
    const int NPIN = 4;
    string pin_tag[NPIN] = {"NEW", "1e14", "8e14", "15e14"};   // <-- adatta ai nomi reali dei file
    double fluenza[NPIN] = {0., 1.0e14, 8.0e14, 1.5e15};       // Phi_eq [cm^-2]
    const double sig_flu_rel = 0.10;                           // incertezza relativa sulla fluenza

    // ---- Temperatura di misura usata per il confronto ----
    string temp_tag = "+25C";
    double T_meas = 298.15;              // K
    const double sig_T_rel = 0.10;       // ~1 K di errore = ~10% sulla corrente

    // Riscalo le correnti alla temperatura di riferimento della letteratura (20 C)
    const bool scala_a_20C = true;
    const double T_ref = 293.15;
    const double Eg = 1.21;              // eV (formula standard per I(T))
    const double kB = 8.617333262e-5;
    double fT = 1.0;
    if (scala_a_20C)
        fT = pow(T_ref/T_meas, 2) * exp(-Eg/(2*kB) * (1./T_ref - 1./T_meas));

    const int k = 18;                    // indice del punto di tensione (come nell'analisi I-T)

    // ---- Lettura correnti ----
    vector<double> I(NPIN), sI(NPIN);
    for (int p = 0; p < NPIN; p++){
        string nome = "Misure_Temperatura/PIN-IV-" + pin_tag[p] + temp_tag + ".txt";
        vector<double> v_med, i_med, sig_v_med, sig_i_med;
        if (!leggi_file(nome, v_med, i_med, sig_v_med, sig_i_med) || (int)i_med.size() <= k){
            cout << "Impossibile leggere " << nome << ", esco." << endl;
            return;
        }
        I[p]  = i_med[k]     * fT;       // uA, riscalata a T_ref
        sI[p] = sig_i_med[k] * fT;
    }

    // ---- Delta I / Vol  (PIN-0 sottratto) ----
    // Unita' scelte per il fit: x = Phi/1e14 [1e14 cm^-2], y = DeltaI/Vol [mA/cm^3]
    // => la pendenza e' direttamente alpha in unita' di 1e-17 A/cm
    vector<double> x, sx, y, sy;
    cout << "Vol = " << Vol << " cm^3,  fattore scala T = " << fT << endl;
    for (int p = 1; p < NPIN; p++){
        double dI_uA   = I[p] - I[0];
        double sdI_stat = sqrt(sI[p]*sI[p] + sI[0]*sI[0]);
        double sdI_T    = sig_T_rel * dI_uA;                    // sistematico da T (correlato tra le correnti)
        double sdI_uA   = sqrt(sdI_stat*sdI_stat + sdI_T*sdI_T);

        double dI_Vol  = dI_uA  * 1e-6 / Vol * 1e3;             // mA/cm^3
        double sdI_Vol = sdI_uA * 1e-6 / Vol * 1e3;

        x.push_back(fluenza[p]/1e14);
        sx.push_back(sig_flu_rel * fluenza[p]/1e14);
        y.push_back(dI_Vol);
        sy.push_back(sdI_Vol);

        cout << pin_tag[p] << ": DeltaI = " << dI_uA << " +- " << sdI_uA << " uA"
             << "  ->  DeltaI/Vol = " << dI_Vol << " +- " << sdI_Vol << " mA/cm^3" << endl;
    }

    TGraphErrors *g = new TGraphErrors(x.size(), x.data(), y.data(), sx.data(), sy.data());
    g->SetTitle("Damage rate; #Phi_{eq} [10^{14} cm^{-2}]; #DeltaI/V_{ol} [mA/cm^{3}]");
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.0);
    g->SetMarkerColor(kBlue);
    g->SetLineColor(kBlue);

    TCanvas *canv = new TCanvas("canv_alpha", "Damage rate", 800, 600);
    canv->SetGrid();
    g->Draw("AP");
    g->GetXaxis()->SetLimits(0, 1.1*(*max_element(x.begin(), x.end())));
    g->SetMinimum(0);

    // ---- Fit: retta per l'origine ----
    double xmax = 1.1*(*max_element(x.begin(), x.end()));
    TF1 *f = new TF1("f_alpha", "[0]*x", 0, xmax);
    f->SetParameter(0, 4.);
    f->SetLineColor(kBlue);
    f->SetLineWidth(2);
    g->Fit(f, "RSN");
    f->Draw("same");

    double alpha = f->GetParameter(0);          // in unita' di 1e-17 A/cm
    double sig_alpha = f->GetParError(0);

    // ---- Valore di letteratura (Moll): ~4.0e-17 A/cm a 20 C dopo 80 min a 60 C ----
    const double alpha_lit = 4.0;
    TF1 *flit = new TF1("f_lit", "[0]*x", 0, xmax);
    flit->SetParameter(0, alpha_lit);
    flit->SetLineColor(kRed);
    flit->SetLineStyle(2);
    flit->SetLineWidth(2);
    flit->Draw("same");

    TLegend *leg = new TLegend(0.15, 0.72, 0.55, 0.89);
    leg->AddEntry(g, "Data", "p");
    leg->AddEntry(f, Form("Fit: #chi^{2}/NDF = %.2f/%d", f->GetChisquare(), f->GetNDF()), "l");
    leg->AddEntry(flit, "Expected", "l");
    leg->Draw();
    canv->Update();

    cout << "=========================" << endl;
    cout << "alpha     = (" << alpha << " +- " << sig_alpha << ") e-17 A/cm" << endl;
    cout << "alpha_lit = " << alpha_lit << " e-17 A/cm   (alpha/alpha_lit = " << alpha/alpha_lit << ")" << endl;
    cout << "compatibilita' = " << fabs(alpha - alpha_lit)/sig_alpha << " sigma" << endl;
    cout << "chi2/ndf  = " << f->GetChisquare() << "/" << f->GetNDF() << endl;
    cout << "=========================" << endl;
}
