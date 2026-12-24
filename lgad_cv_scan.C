#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
//ROOT:
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TAxis.h"
#include "TStyle.h"
#include "TLine.h"

using namespace std;

// Stima V_gl dal massimo di |dC/dV|.
// s = semiampiezza della derivata centrata (1 -> k+-1, 2 -> k+-2)
// parabola = true per l'interpolazione parabolica attorno al massimo
// Restituisce -1 se il massimo non si trova o cade sul bordo della finestra.
double stima_Vgl(const vector<double>& v, const vector<double>& c, int s, bool parabola,
                 double Vmin, double Vmax){

    int n = v.size();
    vector<double> vd, dd;
    for (int k = s; k < n-s; k++){
        vd.push_back(v[k]);
        dd.push_back((c[k+s] - c[k-s])/(v[k+s] - v[k-s]));
    }

    int jmax = -1;
    double dmax = 0;
    for (int j = 0; j < (int)vd.size(); j++){
        if (vd[j] < Vmin || vd[j] > Vmax) continue;
        if (fabs(dd[j]) > dmax){ dmax = fabs(dd[j]); jmax = j; }
    }
    if (jmax <= 0 || jmax >= (int)vd.size()-1) return -1;

    if (!parabola) return vd[jmax];

    double y1 = fabs(dd[jmax-1]), y2 = fabs(dd[jmax]), y3 = fabs(dd[jmax+1]);
    double h = 0.5*(vd[jmax+1] - vd[jmax-1]);
    double delta = 0.5*(y1 - y3)/(y1 - 2*y2 + y3);
    return vd[jmax] + delta*h;
}

void lgad_cv_scan(){

    // =====================================================================
    // CONFIGURAZIONE: scegli il dispositivo (0 = NEW, 1 = 8e14, 2 = 15e14)
    // =====================================================================
    int scelta = 0;

    // ATTENZIONE: controlla che i nomi dei file coincidano con quelli veri
    string files[3] = {"Misure_Capacità/LGAD-CV-NEW+25C.txt",
                       "Misure_Capacità/LGAD-CV-8e14+25C.txt",
                       "Misure_Capacità/LGAD-CV-15e14+25C.txt"};
    string nomi[3]  = {"LGAD NEW", "LGAD 8e14", "LGAD 15e14"};

    // intervalli dei fit su 1/C^2 (dai tuoi appunti)
    double salita_min[3]  = {24.,  25.,  28.};
    double salita_max[3]  = {28.,  27.5, 32.};
    double plateau_min[3] = {33.,  40.,  48.};
    double plateau_max[3] = {40.,  50.,  60.};

    // finestra in cui cercare il massimo di |dC/dV| (V_gl): esclude la zona vicino a 0 V
    double Vmin_cerca[3] = {15., 15., 15.};
    double Vmax_cerca[3] = {30., 30., 30.};

    // parametri per il drogaggio del bulk
    const double q   = 1.602e-19;            // C
    const double eps = 11.9*8.854e-12;       // F/m
    const double A   = 1.3*1.3;              // mm^2

    // =====================================================================
    // LETTURA DATI
    // =====================================================================
    ifstream infile(files[scelta]);
    if (!infile){ cout << "File non trovato: " << files[scelta] << endl; return; }

    double a, b, e, d;
    string row;
    getline(infile, row);   // butto via l'intestazione
    vector<double> v, c, c2;
    vector<double> sig_v, sig_c, sig_c2;

    while (infile >> a >> b >> e >> d){
        v.push_back(-a);
        double newb = b*1e12;                 // capacita' in pF
        c.push_back(newb);
        c2.push_back(1/(newb*newb));          // 1/C^2 in pF^-2
        // e = R, non serve
    }
    infile.close();

    double inc1 = 0.025;   // sigma_V [V]
    double inc2 = 0.02;    // sigma_C [pF]
    for (int i = 0; i < (int)v.size(); i++){
        sig_v.push_back(inc1);
        sig_c.push_back(inc2);
        sig_c2.push_back(2*inc2/(c[i]*c[i]*c[i]));
    }

    const int n = v.size();
    cout << nomi[scelta] << ": " << n << " punti letti" << endl;

    // =====================================================================
    // GRAFICI C-V e 1/C^2-V
    // =====================================================================
    TGraphErrors *g1 = new TGraphErrors(n, v.data(), c.data(), sig_v.data(), sig_c.data());
    TGraphErrors *g2 = new TGraphErrors(n, v.data(), c2.data(), sig_v.data(), sig_c2.data());

    g1->SetTitle((nomi[scelta] + " - Caratteristica C-V; |V_{bias}| [V]; C [pF]").c_str());
    g1->SetMarkerStyle(20);
    g1->SetMarkerSize(0.8);
    g1->SetMarkerColor(kGreen+2);
    g1->SetLineColor(kGreen+2);

    g2->SetTitle((nomi[scelta] + " - Caratteristica 1/C^{2}-V; |V_{bias}| [V]; 1/C^{2} [pF^{-2}]").c_str());
    g2->SetMarkerStyle(20);
    g2->SetMarkerSize(0.8);
    g2->SetMarkerColor(kBlack);
    g2->SetLineColor(kBlack);

    // =====================================================================
    // V_dep: intersezione tra salita e plateau su 1/C^2
    // =====================================================================
    TF1 *f_salita  = new TF1("f_salita",  "pol1", salita_min[scelta],  salita_max[scelta]);
    TF1 *f_plateau = new TF1("f_plateau", "pol1", plateau_min[scelta], plateau_max[scelta]);
    f_salita->SetLineColor(kBlue);
    f_plateau->SetLineColor(kMagenta);

    TFitResultPtr r1 = g2->Fit(f_salita,  "RSQ");
    TFitResultPtr r2 = g2->Fit(f_plateau, "RSQ+");

    double q1 = f_salita->GetParameter(0),  m1 = f_salita->GetParameter(1);
    double q2 = f_plateau->GetParameter(0), m2 = f_plateau->GetParameter(1);
    double sig_q1 = f_salita->GetParError(0),  sig_m1 = f_salita->GetParError(1);
    double sig_q2 = f_plateau->GetParError(0), sig_m2 = f_plateau->GetParError(1);
    double cov1 = r1->CovMatrix(0, 1);   // cov(q1, m1)
    double cov2 = r2->CovMatrix(0, 1);   // cov(q2, m2)

    cout << "---------SALITA----------" << endl;
    cout << "q1 = " << q1 << " +- " << sig_q1 << endl;
    cout << "m1 = " << m1 << " +- " << sig_m1 << " pF^-2/V" << endl;
    cout << "CHI2/NDF = " << f_salita->GetChisquare() << "/" << f_salita->GetNDF() << endl;
    cout << "---------PLATEAU----------" << endl;
    cout << "q2 = " << q2 << " +- " << sig_q2 << endl;
    cout << "m2 = " << m2 << " +- " << sig_m2 << " pF^-2/V" << endl;
    cout << "CHI2/NDF = " << f_plateau->GetChisquare() << "/" << f_plateau->GetNDF() << endl;

    double dm = m1 - m2;
    double V_dep = (q2 - q1)/dm;
    double sig_Vdep = sqrt( (q2-q1)*(q2-q1)/(dm*dm*dm*dm)*(sig_m1*sig_m1 + sig_m2*sig_m2)
                          + 1/(dm*dm)*(sig_q1*sig_q1 + sig_q2*sig_q2)
                          + 2*(q2-q1)/(dm*dm*dm)*(cov1 + cov2) );

    // =====================================================================
    // V_gl: massimo di |dC/dV| con interpolazione parabolica
    // =====================================================================
    vector<double> v_der, dCdV;
    for (int k = 1; k < n-1; k++){
        v_der.push_back(v[k]);
        dCdV.push_back((c[k+1] - c[k-1])/(v[k+1] - v[k-1]));   // derivata centrata [pF/V]
    }

    int jmax = -1;
    double dmax = 0;
    for (int j = 0; j < (int)v_der.size(); j++){
        if (v_der[j] < Vmin_cerca[scelta] || v_der[j] > Vmax_cerca[scelta]) continue;
        if (fabs(dCdV[j]) > dmax){ dmax = fabs(dCdV[j]); jmax = j; }
    }

    double V_gl = 0, sig_Vgl = 0;
    bool Vgl_ok = (jmax > 0 && jmax < (int)v_der.size()-1);
    if (!Vgl_ok){
        cout << "V_gl: massimo di |dC/dV| non trovato o sul bordo della finestra" << endl;
    } else {
        double y1 = fabs(dCdV[jmax-1]), y2 = fabs(dCdV[jmax]), y3 = fabs(dCdV[jmax+1]);
        double h = 0.5*(v_der[jmax+1] - v_der[jmax-1]);          // passo in tensione
        double delta = 0.5*(y1 - y3)/(y1 - 2*y2 + y3);            // spostamento del vertice [passi]
        V_gl = v_der[jmax] + delta*h;
        sig_Vgl = h/sqrt(12.);                                    // incertezza di risoluzione
        cout << "---------V_gl (derivata)----------" << endl;
        cout << "|dC/dV|max = " << dmax << " pF/V a V = " << v_der[jmax] << " V" << endl;
    }

    // =====================================================================
    // SISTEMATICO SU V_gl: confronto tra stimatori diversi
    // valore centrale = k+-1 con parabola (lo stesso calcolato sopra)
    // sistematico = deviazione massima degli altri stimatori dal valore centrale
    // =====================================================================
    int    s_val[4]   = {1, 2, 1, 2};
    bool   par_val[4] = {true, true, false, false};
    string descr[4]   = {"k+-1 con parabola  ", "k+-2 con parabola  ",
                         "k+-1 senza parabola", "k+-2 senza parabola"};

    double Vgl_stime[4];
    double sys_Vgl = 0;
    if (Vgl_ok){
        cout << "---------Stimatori di V_gl----------" << endl;
        for (int s = 0; s < 4; s++){
            Vgl_stime[s] = stima_Vgl(v, c, s_val[s], par_val[s], Vmin_cerca[scelta], Vmax_cerca[scelta]);
            if (Vgl_stime[s] > 0){
                cout << descr[s] << ": V_gl = " << Vgl_stime[s] << " V" << endl;
                sys_Vgl = max(sys_Vgl, fabs(Vgl_stime[s] - Vgl_stime[0]));
            } else {
                cout << descr[s] << ": massimo non trovato, escluso" << endl;
            }
        }
    }

    // =====================================================================
    // DROGAGGIO DEL BULK dalla pendenza della salita
    // N = 2/(q*eps*A^2*m), con A in mm^2 (x1e-12 -> m^4) e m in pF^-2/V (x1e24 -> F^-2/V)
    // =====================================================================
    double N_bulk = 2/(q*eps*A*A*1e12*m1);   // m^-3
    double sig_N  = N_bulk*sig_m1/m1;

    // =====================================================================
    // RISULTATI
    // =====================================================================
    cout << "=========== RISULTATI " << nomi[scelta] << " ===========" << endl;
    cout << "V_dep        = " << V_dep << " +- " << sig_Vdep << " V" << endl;
    if (Vgl_ok){
        cout << "V_gl         = " << V_gl << " +- " << sig_Vgl << " (stat) +- "
             << sys_Vgl << " (sys) V" << endl;
        cout << "V_dep - V_gl = " << V_dep - V_gl << " +- "
             << sqrt(sig_Vdep*sig_Vdep + sig_Vgl*sig_Vgl) << " (stat) +- "
             << sys_Vgl << " (sys, solo da V_gl) V" << endl;
    }
    cout << "N_bulk       = " << N_bulk*1e-6 << " +- " << sig_N*1e-6 << " cm^-3" << endl;

    // =====================================================================
    // DISEGNO
    // =====================================================================
    TCanvas *canv = new TCanvas("canv", ("Analisi C-V " + nomi[scelta]).c_str(), 1000, 1000);
    canv->Divide(1, 2);

    // C-V con le linee verticali a V_gl e V_dep
    canv->cd(1);
    gPad->SetGrid();
    g1->Draw("AP");
    gPad->Update();
    double ymin = gPad->GetUymin(), ymax = gPad->GetUymax();
    if (Vgl_ok){
        TLine *l_gl = new TLine(V_gl, ymin, V_gl, ymax);
        l_gl->SetLineColor(kRed);
        l_gl->SetLineStyle(2);
        l_gl->Draw();
    }
    TLine *l_dep = new TLine(V_dep, ymin, V_dep, ymax);
    l_dep->SetLineColor(kBlue);
    l_dep->SetLineStyle(2);
    l_dep->Draw();

    // 1/C^2 con i due fit
    canv->cd(2);
    gPad->SetGrid();
    g2->Draw("AP");

    // derivata dC/dV, per controllo visivo del picco
    //canv->cd(3);
    //gPad->SetGrid();
    //TGraph *gder = new TGraph(v_der.size(), v_der.data(), dCdV.data());
    //gder->SetTitle("Derivata della capacita'; |V_{bias}| [V]; dC/dV [pF/V]");
    //gder->SetMarkerStyle(20);
    //gder->SetMarkerSize(0.6);
    //gder->SetMarkerColor(kRed);
    //gder->Draw("AP");
}