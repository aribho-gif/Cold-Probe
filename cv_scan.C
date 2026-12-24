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
    g2->SetMarkerColor(kBlack);
    g2->SetLineColor(kBlack);

    TCanvas *canv = new TCanvas("canv", "Caratteristica C-V", 1000, 1000);
    canv->Divide(1,2);
    
    canv->cd(1);
    gPad->SetGrid();
    g1->Draw("AP");
    
    canv->cd(2);
    gPad->SetGrid();
    g2->Draw("AP");


    //Adesso possiamo fare i fit lineari e dall'intersezione ricavare la tensione di svuotamento
    TF1 *f_salita = new TF1("f_salita", "pol1", 28.3, 32.);
    //Per LGAD NEW: da 24 a 28
    //Per LGAD 8e14: da 25.2 a 27.5
    //Per LGAD 15e14: da 28.3 a 32
    //Per PIN NEW: da 2 a 5
    //Per PIN 1: da 2 a 3.5
    //Per PIN 8: da 4 a 8
    //Per PIN 15: da 5 a 8.5

    //Per PIN 15e14: da 6 a 8.5
    TF1 *f_plateau = new TF1("f_plateau", "pol1", 46., 60.);
    //Per LGAD NEW: da 33 a 40
    //Per LGAD 8e14: da 40 a 50
    //Per LGAD 15e14: da 46 a 60
    //Per PIN NEW: da 10 a 20
    //Per PIN 1: da 7.5 a 19
    //Per PIN 8: da 15.5 a 30
    //Per PIN 15e14: da 17 a 27


    TF1 *f_lgad = new TF1("f_lgad", "pol1", 9., 19.);
    //Per LGAD NEW: da 10 a 22
    //Per LGAD 8e14: da 18 a 21
    //Per LGAD 15e14: da 9 a 19

    TF1 *f_incl = new TF1("f_incl", "pol1", 20.5, 26.);
    //Per LGAD 15e14: da 20.5 a 26
    //Per LGAD 8e14: da 21 a 24

    f_salita->SetLineColor(kBlue);
    f_plateau->SetLineColor(kViolet);
    f_lgad->SetLineColor(kGreen);
    f_incl->SetLineColor(kOrange);

    g2->Fit(f_salita, "R");
    g2->Fit(f_plateau, "R+");
    g2->Fit(f_lgad, "R+");
    g2->Fit(f_incl, "R+");

    //Parametri
    double q1 = f_salita->GetParameter(0);
    double m1 = f_salita->GetParameter(1);
    double q2 = f_plateau->GetParameter(0);
    double m2 = f_plateau->GetParameter(1);
    //Per gli LGAD si aggiungono i parametri del terzo fit (la prima retta orizzontale)
    double q3 = f_lgad->GetParameter(0);
    double m3 = f_lgad->GetParameter(1);
    double q4 = f_incl->GetParameter(0);
    double m4 = f_incl->GetParameter(1);

    //Errori
    double sig_q1 = f_salita->GetParError(0);
    double sig_m1 = f_salita->GetParError(1);
    double sig_q2 = f_plateau->GetParError(0);
    double sig_m2 = f_plateau->GetParError(1);
    double sig_q3 = f_lgad->GetParError(0);
    double sig_m3 = f_lgad->GetParError(1);
    double sig_q4 = f_incl->GetParError(0);
    double sig_m4 = f_incl->GetParError(1);
    double chi2_salita = f_salita->GetChisquare();
    double chi2_plateau = f_plateau->GetChisquare();
    double chi2_lgad = f_lgad->GetChisquare();
    double chi2_incl = f_incl->GetChisquare();
    double df_salita = f_salita->GetNDF();
    double df_plateau = f_plateau->GetNDF();
    double df_lgad = f_lgad->GetNDF();
    double df_incl = f_incl->GetNDF();

    cout << "---------SALITA----------" << endl;
    cout << "q1 = " << q1 << " +- " << sig_q1 << endl;
    cout << "m1 = " << m1 << " +- " << sig_m1 << endl;
    cout << "CHI2/NDF = " << chi2_salita << "/" << df_salita << endl;
    cout << "---------PLATEAU----------" << endl;
    cout << "q2 = " << q2 << " +- " << sig_q2 << endl;
    cout << "m2 = " << m2 << " +- " << sig_m2 << endl;
    cout << "CHI2/NDF = " << chi2_plateau << "/" << df_plateau << endl;
    cout << "---------LGAD----------" << endl;
    cout << "q3 = " << q3 << " +- " << sig_q3 << endl;
    cout << "m3 = " << m3 << " +- " << sig_m3 << endl;
    cout << "CHI2/NDF = " << chi2_lgad << "/" << df_lgad << endl;
    cout << "---------INCL----------" << endl;
    cout << "q4 = " << q4 << " +- " << sig_q4 << endl;
    cout << "m4 = " << m4 << " +- " << sig_m4 << endl;
    cout << "CHI2/NDF = " << chi2_incl << "/" << df_incl << endl;

    //covarianze: parametri dello stesso fit sono correlati, tutti gli altri no e dunque le covarianze sono nulle!
    TFitResultPtr r1 = g2->Fit(f_salita, "RS");
    TFitResultPtr r2 = g2->Fit(f_plateau, "RS+");
    TFitResultPtr r3 = g2->Fit(f_lgad, "RS+");
    TFitResultPtr r4 = g2->Fit(f_incl, "RS+");
    double cov1 = r1->CovMatrix(0, 1);   // cov(q1, m1)
    double cov2 = r2->CovMatrix(0, 1);   // cov(q2, m2)
    double cov3 = r3->CovMatrix(0, 1);   // cov(q3, m3)
    double cov4 = r4->CovMatrix(0, 1);   // cov(q4, m4)

    double V_dep = (q2 - q1)/(m1 - m2);
    double sig_Vdep = sqrt(((q2-q1)*(q2-q1))/((m1-m2)*(m1-m2)*(m1-m2)*(m1-m2))*(sig_m1*sig_m1+sig_m2*sig_m2) + 1/((m1-m2)*(m1-m2))*(sig_q1*sig_q1+sig_q2*sig_q2) + 2*(q2-q1)/((m1-m2)*(m1-m2)*(m1-m2))*(cov1+cov2));

    //
    double V_gl = (q3 - q4)/(m4 - m3);
    double sig_Vgl = sqrt(((q3-q4)*(q3-q4))/((m4-m3)*(m4-m3)*(m4-m3)*(m4-m3))*(sig_m3*sig_m3+sig_m4*sig_m4) + 1/((m4-m3)*(m4-m3))*(sig_q3*sig_q3+sig_q4*sig_q4) + 2*(q3-q4)/((m4-m3)*(m4-m3)*(m4-m3))*(cov3+cov4));

    cout << "V_dep = " << V_dep << " +- " << sig_Vdep << endl;
    cout << "V_gl = " << V_gl << " +- " << sig_Vgl << endl;

    //Prolungamento delle rette e punto di intersezione
    TF1 *ext_salita = new TF1("ext_salita", "pol1", 26., 36.);
    //LGAD NEW: 22 - 32
    //LGAD 8: same
    //LGAD 15: 26 - 36
    //PIN NEW: 1 - 8
    //PIN 1: 1 - 5.5
    //PIN 8: 3 - 11
    //PIN 15: 3 - 12
    ext_salita->SetParameters(q1, m1);
    ext_salita->SetLineColor(kBlue);
    ext_salita->SetLineStyle(2); //2 è tratteggiata
    ext_salita->Draw("same");

    TF1 *ext_plateau = new TF1("ext_plateau", "pol1", 30., 60.);
    //LGAD NEW: 28 - 42
    //LGAD 8: same
    //LGAD 15: 30 - 60
    //PIN NEW: 5 - 21
    //PIN 1: 3 - 21
    //PIN 8: 7 - 32
    //PIN 15: 9 - 30 
    ext_plateau->SetParameters(q2, m2);
    ext_plateau->SetLineColor(kViolet);
    ext_plateau->SetLineStyle(2); //2 è tratteggiata
    ext_plateau->Draw("same");

    TF1 *ext_lgad = new TF1("ext_lgad", "pol1", 0., 22.);
    //LGAD NEW: 0 - 25
    //LGAD 8: same
    //LGAD 15: 15 - 30
    ext_lgad->SetParameters(q3, m3);
    ext_lgad->SetLineColor(kGreen);
    ext_lgad->SetLineStyle(2); //2 è tratteggiata
    ext_lgad->Draw("same");

    TF1 *ext_incl = new TF1("ext_incl", "pol1", 19., 28.);
    //LGAD NEW: 0 - 25
    //LGAD 8: same
    //LGAD 15: 18 - 28
    ext_incl->SetParameters(q4, m4);
    ext_incl->SetLineColor(kOrange);
    ext_incl->SetLineStyle(2); //2 è tratteggiata
    ext_incl->Draw("same");

    double y_dep = m1*V_dep + q1;
    double ex_dep[1] = {sig_Vdep}, ey_dep[1] = {0.};
    double xp_dep[1] = {V_dep},    yp_dep[1] = {y_dep};
    TGraphErrors *g_int_dep = new TGraphErrors(1, xp_dep, yp_dep, ex_dep, ey_dep);
    g_int_dep->SetMarkerStyle(29);           // stella
    g_int_dep->SetMarkerSize(2.0);
    g_int_dep->SetMarkerColor(kMagenta);
    g_int_dep->SetLineColor(kMagenta);
    g_int_dep->Draw("P same");

    double y_gl = m3*V_gl + q3;
    double ex_gl[1] = {sig_Vgl}, ey_gl[1] = {0.};
    double xp_gl[1] = {V_gl},    yp_gl[1] = {y_gl};
    TGraphErrors *g_int_gl = new TGraphErrors(1, xp_gl, yp_gl, ex_gl, ey_gl);
    g_int_gl->SetMarkerStyle(29);           // stella
    g_int_gl->SetMarkerSize(2.0);
    g_int_gl->SetMarkerColor(kOrange);
    g_int_gl->SetLineColor(kOrange);
    g_int_gl->Draw("P same");


    infile.close();
}