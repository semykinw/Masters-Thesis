#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iostream>
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TAxis.h"

struct ScanData {
    std::vector<double> mn4;
    std::vector<double> r;
    std::vector<double> val;
};

ScanData readScanFile(const char* fname, double mwr) {
    ScanData res;
    std::ifstream in(fname);
    if (!in.is_open()) {
        std::cerr << "Warning: cannot open file " << fname << std::endl;
        return res;
    }
    std::string line;
    std::getline(in, line);

    while (std::getline(in, line)) {
        for (char& ch : line) {
            if (ch == '&' || ch == '|') ch = ' ';
        }
        std::istringstream ss(line);
        double mn4, mn5, mn6, value;
        if (ss >> mn4 >> mn5 >> mn6 >> value) {
            res.mn4.push_back(mn4);
            res.r.push_back(mn4 / mwr);
            res.val.push_back(value);
        }
    }
    return res;
}

double calcBrN4(double mn4, double mwr, double partial_eud) {
    const double mt = 172.5;
    double gamma_ejj_plus = 2.0 * partial_eud;

    double phase_tb = (mn4 > mt + 4.7) ? std::pow(1.0 - (mt * mt) / (mn4 * mn4), 2) : 0.0;
    double gamma_etb_plus = partial_eud * phase_tb;

    double gamma_tot = 2.0 * (gamma_ejj_plus + gamma_etb_plus);

    if (gamma_tot <= 0.0) return 0.0;
    return gamma_ejj_plus / gamma_tot;
}

double calcBrHpp(double gamma_ee, double gamma_ww) {
    double gamma_tot = 3.0 * gamma_ee + gamma_ww;
    if (gamma_tot <= 0.0) return 0.0;
    return gamma_ee / gamma_tot;
}

void Cross_1() {
    const char* tags[3] = {"3400", "4400", "5400"};
    double mwr[3] = {3400., 4400., 5400.};
    int col[3] = {kMagenta + 2, kOrange + 1, kGreen + 2};

    auto c = new TCanvas("c", "Cross_1", 750, 650);
    c->SetLogy();
    c->SetGrid();

    auto mg = new TMultiGraph();
    auto leg = new TLegend(0.52, 0.62, 0.88, 0.88);
    leg->SetBorderSize(1);
    leg->SetFillColor(kWhite);

    auto dummyDashed = new TGraph();
    dummyDashed->SetLineStyle(kDashed);
    dummyDashed->SetLineWidth(2);
    dummyDashed->SetLineColor(kBlack);

    auto dummySolid = new TGraph();
    dummySolid->SetLineStyle(kSolid);
    dummySolid->SetLineWidth(2);
    dummySolid->SetLineColor(kBlack);

    for (int i = 0; i < 3; ++i) {
        ScanData ppeN4 = readScanFile(Form("out1_%s_ppeN4.txt", tags[i]), mwr[i]);
        ScanData Ndec  = readScanFile(Form("out1_%s_Ndec.txt",  tags[i]), mwr[i]);

        ScanData ppH = readScanFile(Form("out1_%s_ppH.txt", tags[i]), mwr[i]);
        ScanData Hee   = readScanFile(Form("out1_%s_H_ee.txt",   tags[i]), mwr[i]);
        ScanData Hww   = readScanFile(Form("out1_%s_H_ww.txt",   tags[i]), mwr[i]);

        std::vector<double> r_pts, y_N_only, y_total;
        size_t n = ppeN4.r.size();

        for (size_t k = 0; k < n; ++k) {
            double r_val = ppeN4.r[k];
            double mn4   = ppeN4.mn4[k];

            double br_n = (k < Ndec.val.size()) ? calcBrN4(mn4, mwr[i], Ndec.val[k]) : 0.5;
            double sigma_N_fb = ppeN4.val[k] * br_n * 1000.0;

            double sigma_H_fb = 0.0;
            if (k < ppH.val.size() && k < Hee.val.size()) {
                double g_ww = (k < Hww.val.size()) ? Hww.val[k] : 0.0;
                double br_h = calcBrHpp(Hee.val[k], g_ww);
                sigma_H_fb = (ppH.val[k] * 2.0) * br_h * 1000.0;
            }

            r_pts.push_back(r_val);
            y_N_only.push_back(sigma_N_fb);
            y_total.push_back(sigma_N_fb + sigma_H_fb);
        }

        auto g_N = new TGraph(r_pts.size(), r_pts.data(), y_N_only.data());
        g_N->SetLineColor(col[i]);
        g_N->SetLineStyle(kDashed);
        g_N->SetLineWidth(2);

        auto g_tot = new TGraph(r_pts.size(), r_pts.data(), y_total.data());
        g_tot->SetLineColor(col[i]);
        g_tot->SetLineStyle(kSolid);
        g_tot->SetLineWidth(2);

        mg->Add(g_N, "L");
        mg->Add(g_tot, "L");
        leg->AddEntry(g_tot, Form("M_{W_{R}} = %.1f TeV", mwr[i] / 1000.), "l");
    }

    leg->AddEntry(dummyDashed, "N_{e} mediated channel", "l");
    leg->AddEntry(dummySolid,  "#delta_{R}^{#pm#pm} mediated channel added", "l");

    mg->SetTitle(";r = M_{N_{e}}/M_{W_{R}};#sigma(pp #rightarrow e^{#pm}e^{#pm}j_{1}j_{2}) [fb]");
    mg->Draw("A");

    mg->GetXaxis()->SetLimits(0.0, 7.5);
    mg->SetMinimum(1e-10);
    mg->SetMaximum(10.0);

    leg->Draw();
    c->SaveAs("Cross-section_plot_1.pdf");
}
