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
    TF1 *f_salita = new TF1("f_salita", "pol1", 28., 31.5);
    //Per LGAD NEW: da 24 a 28
    //Per LGAD 8e14: da 25 a 27.5
    //Per LGAD 15e14: da 28 a 32
    TF1 *f_plateau = new TF1("f_plateau", "pol1", 48., 60.);
    //Per LGAD NEW: da 33 a 40
    //Per LGAD 8e14: da 40 a 50
    //Per LGAD 15e14: da 48 a 60
    TF1 *f_lgad = new TF1("f_lgad", "pol1", 21., 26.);
    //Per LGAD NEW: da 0 a 22
    //Per LGAD 8e14: da 18 a 21
    //Per LGAD 15e14: da 21 a 26


    f_salita->SetLineColor(kBlue);
    f_plateau->SetLineColor(kMagenta);
    f_lgad->SetLineColor(kRed);

    g2->Fit(f_salita, "R");
    g2->Fit(f_plateau, "R+");
    g2->Fit(f_lgad, "R+");

    //Parametri
    double q1 = f_salita->GetParameter(0);
    double m1 = f_salita->GetParameter(1);
    double q2 = f_plateau->GetParameter(0);
    double m2 = f_plateau->GetParameter(1);
    //Per gli LGAD si aggiungono i parametri del terzo fit (la prima retta orizzontale)
    double q3 = f_lgad->GetParameter(0);
    double m3 = f_lgad->GetParameter(1);

    //Errori
    double sig_q1 = f_salita->GetParError(0);
    double sig_m1 = f_salita->GetParError(1);
    double sig_q2 = f_plateau->GetParError(0);
    double sig_m2 = f_plateau->GetParError(1);
    double sig_q3 = f_lgad->GetParError(0);
    double sig_m3 = f_lgad->GetParError(1);
    double chi2_salita = f_salita->GetChisquare();
    double chi2_plateau = f_plateau->GetChisquare();
    double chi2_lgad = f_lgad->GetChisquare();
    double df_salita = f_salita->GetNDF();
    double df_plateau = f_plateau->GetNDF();
    double df_lgad = f_lgad->GetNDF();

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

    //covarianze: parametri dello stesso fit sono correlati, tutti gli altri no e dunque le covarianze sono nulle!
    TFitResultPtr r1 = g2->Fit(f_salita, "RS");
    TFitResultPtr r2 = g2->Fit(f_plateau, "RS+");
    TFitResultPtr r3 = g2->Fit(f_lgad, "RS+");
    double cov1 = r1->CovMatrix(0, 1);   // cov(q1, m1)
    double cov2 = r2->CovMatrix(0, 1);   // cov(q2, m2)
    double cov3 = r3->CovMatrix(0, 1);   // cov(q3, m3)


    double V_dep = (q2 - q1)/(m1 - m2);
    double sig_Vdep = sqrt(((q2-q1)*(q2-q1))/((m1-m2)*(m1-m2)*(m1-m2)*(m1-m2))*(sig_m1*sig_m1+sig_m2*sig_m2) + 1/((m1-m2)*(m1-m2))*(sig_q1*sig_q1+sig_q2*sig_q2) + 2*(q2-q1)/((m1-m2)*(m1-m2)*(m1-m2))*(cov1+cov2));

    double V_gl = (q3 - q1)/(m1 - m3);
    double sig_Vgl = sqrt(((q3-q1)*(q3-q1))/((m1-m3)*(m1-m3)*(m1-m3)*(m1-m3))*(sig_m1*sig_m1+sig_m3*sig_m3) + 1/((m1-m3)*(m1-m3))*(sig_q1*sig_q1+sig_q3*sig_q3) + 2*(q3-q1)/((m1-m3)*(m1-m3)*(m1-m3))*(cov1+cov3));;


    cout << "V_dep = " << V_dep << " +- " << sig_Vdep << endl;
    cout << "V_gl = " << V_gl << " +- " << sig_Vgl << endl;

    infile.close();
}