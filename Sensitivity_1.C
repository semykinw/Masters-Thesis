#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iostream>
#include <algorithm>

#include "TH2D.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TObjArray.h"
#include "TList.h"
#include "TStyle.h"
#include "TROOT.h"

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

std::vector<TGraph*> extractContours(TH2D* h, double level, int color, int style, int width) {
    std::vector<TGraph*> graphs;
    TCanvas* tmp = new TCanvas("tmp", "", 100, 100);
    double levels[1] = {level};
    h->SetContour(1, levels);
    h->Draw("CONT LIST");
    tmp->Update();

    TObjArray* conts = (TObjArray*)gROOT->GetListOfSpecials()->FindObject("contours");
    if (conts && conts->GetSize() > 0) {
        TList* list = (TList*)conts->At(0);
        for (int i = 0; i < list->GetSize(); ++i) {
            TGraph* g = (TGraph*)((TGraph*)list->At(i))->Clone();
            g->SetLineColor(color);
            g->SetLineStyle(style);
            g->SetLineWidth(width);
            graphs.push_back(g);
        }
    }
    delete tmp;
    return graphs;
}

void Sensitivity_1() {
    gStyle->SetOptStat(0);

    std::vector<std::string> tags = {
        "3000", "3200", "3400", "3600", "3800", "4000",
        "4200", "4400", "4600", "4800", "5000", "5200", "5400"
    };

    ScanData sample;
    for (const auto& t : tags) {
        sample = readScanFile(Form("out7_%s_ppeN4.txt", t.c_str()), std::stod(t));
        if (!sample.mn4.empty()) break;
    }
    if (sample.mn4.empty()) {
        std::cerr << "ERROR: Не найден ни один файл out7_*_ppeN4.txt в текущей папке!" << std::endl;
        return;
    }

    int nx = tags.size();
    std::vector<double> xbins(nx + 1);
    for (int i = 0; i < nx; ++i) {
        double cur  = std::stod(tags[i]) / 1000.0;
        double prev = (i > 0) ? std::stod(tags[i - 1]) / 1000.0 : cur - 0.1;
        double next = (i + 1 < nx) ? std::stod(tags[i + 1]) / 1000.0 : cur + 0.1;
        xbins[i] = 0.5 * (prev + cur);
        if (i == nx - 1) xbins[i + 1] = 0.5 * (cur + next);
    }

    int ny = sample.mn4.size();
    std::vector<double> ybins(ny + 1);
    for (int k = 0; k < ny; ++k) {
        double cur  = sample.mn4[k] / 1000.0;
        double prev = (k > 0) ? sample.mn4[k - 1] / 1000.0 : 0.0;
        double next = (k + 1 < ny) ? sample.mn4[k + 1] / 1000.0 : cur + 1.5;
        ybins[k] = (k == 0) ? 0.0 : 0.5 * (prev + cur);
        if (k == ny - 1) ybins[k + 1] = 0.5 * (cur + next);
    }

    TH2D* h_N    = new TH2D("h_N",    "", nx, xbins.data(), ny, ybins.data());
    TH2D* h_H    = new TH2D("h_H",    "", nx, xbins.data(), ny, ybins.data());
    TH2D* h_Comb = new TH2D("h_Comb", "", nx, xbins.data(), ny, ybins.data());

    const double L_int  = 300.0;
    const double K_fac  = 1.3;
    const double eps_H  = 0.45;
    const double NS_min = 10.0;

    for (int i = 0; i < nx; ++i) {
        double mwr_gev = std::stod(tags[i]);
        double mwr_tev = mwr_gev / 1000.0;

        ScanData ppeN4 = readScanFile(Form("out1_%s_ppeN4.txt", tags[i].c_str()), mwr_gev);
        ScanData Ndec  = readScanFile(Form("out1_%s_Ndec.txt",  tags[i].c_str()), mwr_gev);
        ScanData ppH   = readScanFile(Form("out1_%s_ppH.txt",   tags[i].c_str()), mwr_gev);
        ScanData Hee   = readScanFile(Form("out1_%s_Hee.txt",   tags[i].c_str()), mwr_gev);
        ScanData Hww   = readScanFile(Form("out1_%s_Hww.txt",   tags[i].c_str()), mwr_gev);

        for (size_t k = 0; k < ppeN4.mn4.size(); ++k) {
            double mn4_gev = ppeN4.mn4[k];
            double mn4_tev = mn4_gev / 1000.0;
            double r_val   = ppeN4.r[k];

            double br_n = (k < Ndec.val.size()) ? calcBrN4(mn4_gev, mwr_gev, Ndec.val[k]) : 0.5;
            double sigma_N_fb = ppeN4.val[k] * br_n * 1000.0;

            // Учёт падения эффективности при малых r = M_Ne / M_WR (Table 2)
            double eps_N = (r_val < 0.5) ? (0.06 + (0.42 - 0.06) * std::max(0.0, (r_val - 0.1) / 0.4)) : 0.43;

            // Сечение HR++ канала [fb]
            double sigma_H_fb = 0.0;
            if (k < ppH.val.size() && k < Hee.val.size()) {
                double g_ww = (k < Hww.val.size()) ? Hww.val[k] : 0.0;
                double br_h = calcBrHpp(Hee.val[k], g_ww);
                sigma_H_fb = (ppH.val[k] * 2.0) * br_h * 1000.0;
            }

            // Ожидаемое число событий после обрезок
            double N_ev_N = sigma_N_fb * K_fac * L_int * eps_N;
            double N_ev_H = sigma_H_fb * K_fac * L_int * eps_H;

            int binX = h_N->GetXaxis()->FindBin(mwr_tev);
            int binY = h_N->GetYaxis()->FindBin(mn4_tev);

            h_N->SetBinContent(binX, binY, N_ev_N);
            h_H->SetBinContent(binX, binY, N_ev_H);
            h_Comb->SetBinContent(binX, binY, N_ev_N + N_ev_H);
        }
    }

    std::cout << "Max events -> N: " << h_N->GetMaximum()
              << ", H: " << h_H->GetMaximum()
              << ", Comb: " << h_Comb->GetMaximum() << std::endl;

    auto g_N_vec    = extractContours(h_N,    NS_min, kBlue + 1,    kDashed, 2);
    auto g_H_vec    = extractContours(h_H,    NS_min, kGreen + 2,   kDashed, 2);
    auto g_Comb_vec = extractContours(h_Comb, NS_min, kMagenta + 1, kSolid,  2);

    std::cout << "Contours found -> N: " << g_N_vec.size()
              << ", H: " << g_H_vec.size()
              << ", Comb: " << g_Comb_vec.size() << std::endl;

    TCanvas* c = new TCanvas("c", "Sensitivity", 600, 850);

    TPad* padTop = new TPad("padTop", "padTop", 0.0, 0.45, 1.0, 1.0);
    padTop->SetBottomMargin(0.0);
    padTop->SetTopMargin(0.06);
    padTop->SetLeftMargin(0.15);
    padTop->SetRightMargin(0.05);
    padTop->SetGrid();
    padTop->Draw();

    TPad* padBot = new TPad("padBot", "padBot", 0.0, 0.0, 1.0, 0.45);
    padBot->SetTopMargin(0.0);
    padBot->SetBottomMargin(0.14);
    padBot->SetLeftMargin(0.15);
    padBot->SetRightMargin(0.05);
    padBot->SetGrid();
    padBot->Draw();

    double ymax_plot = std::max(35.0, ybins.back());

    padTop->cd();
    TH2D* frameTop = new TH2D("frameTop", "", 10, 3.0, 5.4, 10, 5.0, ymax_plot);
    frameTop->GetYaxis()->SetTitle("M_{N_{e}} (TeV)");
    frameTop->GetYaxis()->SetTitleSize(0.055);
    frameTop->GetYaxis()->SetLabelSize(0.045);
    frameTop->GetXaxis()->SetLabelSize(0);
    frameTop->Draw("AXIS");

    double x_na[4] = {3.0, 3.0, ymax_plot / 7.3, 3.0};
    double y_na[4] = {7.3 * 3.0, ymax_plot, ymax_plot, 7.3 * 3.0};
    TGraph* g_notAllowed = new TGraph(4, x_na, y_na);
    g_notAllowed->SetFillColorAlpha(kRed - 9, 0.45);
    g_notAllowed->SetLineColor(kRed - 7);
    g_notAllowed->Draw("F SAME");

    TLatex tex;
    tex.SetTextColor(kRed + 1);
    tex.SetTextSize(0.045);
    tex.DrawLatex(3.35, 31.5, "Not allowed");

    for (auto* g : g_N_vec)    g->Draw("L SAME");
    for (auto* g : g_H_vec)    g->Draw("L SAME");
    for (auto* g : g_Comb_vec) g->Draw("L SAME");
    padTop->Update();

    TLegend* leg = new TLegend(0.45, 0.35, 0.92, 0.82);
    leg->SetFillColor(kYellow - 9);
    leg->SetBorderSize(1);
    if (!g_N_vec.empty())    leg->AddEntry(g_N_vec[0],    "N_{e} Channel", "l");
    if (!g_H_vec.empty())    leg->AddEntry(g_H_vec[0],    "#delta_{R}^{#pm#pm} Channel", "l");
    if (!g_Comb_vec.empty()) leg->AddEntry(g_Comb_vec[0], "Combined", "l");
    leg->AddEntry((TObject*)0, "L_{INT} = 300 fb^{-1}", "");
    leg->AddEntry((TObject*)0, "M_{N_{e}} = M_{N_{#mu}} = M_{N_{#tau}}", "");
    leg->AddEntry((TObject*)0, "#delta_{R}^{#pm#pm} = 0.8 TeV", "");
    leg->Draw();

    padBot->cd();
    TH2D* frameBot = new TH2D("frameBot", "", 10, 3.0, 5.4, 10, 0.0, 5.0);
    frameBot->GetXaxis()->SetTitle("M_{W_{R}} (TeV)");
    frameBot->GetXaxis()->SetTitleSize(0.065);
    frameBot->GetXaxis()->SetLabelSize(0.055);
    frameBot->GetYaxis()->SetLabelSize(0.055);
    frameBot->GetYaxis()->SetNdivisions(505);
    frameBot->Draw("AXIS");

    for (auto* g : g_N_vec)    g->Draw("L SAME");
    for (auto* g : g_H_vec)    g->Draw("L SAME");
    for (auto* g : g_Comb_vec) g->Draw("L SAME");

    c->SaveAs("Sensitivity_plot_1.pdf");
}
