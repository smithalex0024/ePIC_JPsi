#include <iomanip>
#include <cstdlib>
#include <cmath>
#include <numeric>
#include <TFile.h>
#include <TH1.h>
#include <TH3.h>
#include <TBranch.h>
#include <TH2.h>
#include <TTree.h>
#include <TChain.h>
#include <TCut.h>
#include <TProfile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TMath.h>
#include <TRandom.h>
#include <TEventList.h>
#include <TMultiLayerPerceptron.h>
#include <TComplex.h>
#include <TVirtualGeoPainter.h>
#include <TFile.h>
#include <TSystem.h>
#include <TClassTree.h>
#include <TPaveText.h>
#include <TPaveLabel.h>
#include <TCanvas.h>
#include <TGClient.h>
#include <RQ_OBJECT.h>
#include <TApplication.h>
#include <TRint.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TF1.h>
#include <TF2.h>
#include <TGenPhaseSpace.h>
#include <TLorentzVector.h>
#include <Riostream.h>
#include <TObjString.h>
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TLatex.h>
#include <Math/Boost.h>
#include <TLegend.h>
#include <TLine.h>

#include "ePICStyle.C"

void DVMP_InitialHistograms()
{
    //gROOT->SetBatch(kTRUE);
    gROOT->ProcessLine("SetePICStyle()");
    gStyle->SetOptStat(0);

    gStyle->SetCanvasPreferGL(true);


    std::vector<int> sixColourScheme = {
    TColor::GetColor("#f89c20"),     // yellow
    TColor::GetColor("#e42536"),     // red
    TColor::GetColor("#5790fc"),     // blue
    TColor::GetColor("#7021dd"),     // violet
    TColor::GetColor("#964a8b"),     // grape
    TColor::GetColor("#9c9ca1"),     // grey
    };

    TString infileN = "outputs/DVMP_JPsi_AnalysisOutput_10ifb_18x275ep.root";
    TFile *inFile = new TFile(infileN);

    std::string outFileDir = "outputs/InitialHistograms/";
    std::string outfilename = outFileDir + "DVMP_JPsi_InitialHists_10ifb_18x275ep.root";

    // Set output file for the histograms
    TFile *ofile = TFile::Open(outfilename.c_str(),"RECREATE");

    // Load Eta and Momentum Histograms

    TH1D *electronEta = (TH1D*) inFile->Get("electrons/electronEta");
    TH1D *matchedElectronEta = (TH1D*) inFile->Get("electrons/matchedElectronEta");

    TH2D *electronEtaMom = (TH2D*) inFile->Get("electrons/electronEtaMom");
    TH2D *matchedElectronEtaMom = (TH2D*) inFile->Get("electrons/matchedElectronEtaMom");

    TH1D *protonEta = (TH1D*) inFile->Get("protons/protonEta");
    TH1D *matchedProtonEta = (TH1D*) inFile->Get("protons/matchedProtonEta");

    TH2D *protonEtaMom = (TH2D*) inFile->Get("protons/protonEtaMom");
    TH2D *matchedProtonEtaMom = (TH2D*) inFile->Get("protons/matchedProtonEtaMom");

    TH1D *muonEta = (TH1D*) inFile->Get("muons/muonEta");
    TH1D *matchedMuonEta = (TH1D*) inFile->Get("muons/matchedMuonEta");

    TH2D *muonEtaMom = (TH2D*) inFile->Get("muons/muonEtaMom");
    TH2D *matchedMuonEtaMom = (TH2D*) inFile->Get("muons/matchedMuonEtaMom");

    TH1D *JPsiEta = (TH1D*) inFile->Get("JPsi/JPsiEta");
    TH1D *matchedJPsiEta = (TH1D*) inFile->Get("JPsi/matchedJPsiEta");

    TH2D *JPsiEtaMom = (TH2D*) inFile->Get("JPsi/JPsiEtaMom");
    TH2D *matchedJPsiEtaMom = (TH2D*) inFile->Get("JPsi/matchedJPsiEtaMom");

    // Plot all eta plots on the same axis

    TLegend *etaLegend = new TLegend(0.65, 0.7, 0.8, 0.9);

    TCanvas *C_eta = new TCanvas("C_eta", "Eta Distributions", 1900, 1000);
    electronEta->SetFillColor(sixColourScheme[0]);
    electronEta->SetFillStyle(3001);
    etaLegend->AddEntry(electronEta, "Electrons", "f");
    electronEta->GetXaxis()->SetRangeUser(-10, 15);
    electronEta->GetXaxis()->SetTitle("#eta");
    electronEta->Draw("HIST");
    protonEta->SetFillColor(sixColourScheme[1]);
    protonEta->SetFillStyle(3001);
    etaLegend->AddEntry(protonEta, "Protons", "f");
    protonEta->Draw("HIST SAME");
    JPsiEta->SetFillColor(sixColourScheme[2]);
    JPsiEta->SetFillStyle(3001);
    etaLegend->AddEntry(JPsiEta, "J/Psi", "f");
    muonEta->SetFillColor(sixColourScheme[3]);
    muonEta->SetFillStyle(3001);
    etaLegend->AddEntry(muonEta, "Muons", "f");
    muonEta->Draw("HIST SAME");
    JPsiEta->Draw("HIST SAME");
    etaLegend->Draw();
    C_eta->Update();
    C_eta->SaveAs("outputs/InitialHistograms/18x275ep_etaDistributions.pdf");

    TCanvas *C_etaMatched = new TCanvas("C_etaMatched", "Eta Distributions for Reconstructed Tracks", 1900, 1000);
    matchedProtonEta->SetFillColor(sixColourScheme[1]);
    matchedProtonEta->SetFillStyle(3001);
    matchedProtonEta->GetXaxis()->SetRangeUser(-10, 15);
    matchedProtonEta->GetXaxis()->SetTitle("#eta");
    matchedProtonEta->Draw("HIST");
    matchedElectronEta->SetFillColor(sixColourScheme[0]);
    matchedElectronEta->SetFillStyle(3001);
    matchedElectronEta->Draw("HIST SAME");
    matchedJPsiEta->SetFillColor(sixColourScheme[2]);
    matchedJPsiEta->SetFillStyle(3001);
    matchedMuonEta->SetFillColor(sixColourScheme[3]);
    matchedMuonEta->SetFillStyle(3001);
    matchedMuonEta->Draw("HIST SAME");
    matchedJPsiEta->Draw("HIST SAME");
    etaLegend->Draw();

    TLine *CentralDetectorL = new TLine(-3.7, 0, -3.7, matchedProtonEta->GetBinContent(matchedProtonEta->GetMaximumBin()));
    CentralDetectorL->SetLineColor(kBlack);
    CentralDetectorL->SetLineStyle(2);   // dashed (optional)
    CentralDetectorL->SetLineWidth(2);
    CentralDetectorL->Draw();

    TLine *BarrelL = new TLine(-0.85, 0, -0.85, matchedProtonEta->GetBinContent(matchedProtonEta->GetMaximumBin()));
    BarrelL->SetLineColor(sixColourScheme[5]);
    BarrelL->SetLineStyle(2);   // dashed (optional)
    BarrelL->SetLineWidth(2);
    BarrelL->Draw();

    TLine *BarrelR = new TLine(0.85, 0, 0.85, matchedProtonEta->GetBinContent(matchedProtonEta->GetMaximumBin()));
    BarrelR->SetLineColor(sixColourScheme[5]);
    BarrelR->SetLineStyle(2);   // dashed (optional)
    BarrelR->SetLineWidth(2);
    BarrelR->Draw();

    TLine *CentralDetectorR = new TLine(3.7, 0, 3.7, matchedProtonEta->GetBinContent(matchedProtonEta->GetMaximumBin()));
    CentralDetectorR->SetLineColor(kBlack);
    CentralDetectorR->SetLineStyle(2);   // dashed (optional)
    CentralDetectorR->SetLineWidth(2);
    CentralDetectorR->Draw();

    C_etaMatched->Update();
    C_etaMatched->SaveAs("outputs/InitialHistograms/18x275ep_etaMatchedDistributions.pdf");

    // Define canvases and legends for the 2D histograms

    TCanvas *C_electronEtaMom = new TCanvas("C_electronEtaMom", "Electron eta vs Momentum", 1900, 1000);
    electronEtaMom->GetXaxis()->SetRangeUser(-5, 1);
    electronEtaMom->GetYaxis()->SetRangeUser(-5, 20);
    electronEtaMom->Draw("COLZ");
    C_electronEtaMom->Update();

    TPaletteAxis *palette_electronEtaMom = (TPaletteAxis*)electronEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_electronEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_electronEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_electronEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_electronEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_electronEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_electronEtaMom->SetLabelOffset(0.01);
        
        C_electronEtaMom->Modified();
        C_electronEtaMom->Update();
    }

    C_electronEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_electronEtaMom.pdf");

    TCanvas *C_matchedElectronEtaMom = new TCanvas("C_matchedElectronEtaMom", "Matched Electron eta vs Momentum", 1900, 1000);
    matchedElectronEtaMom->GetXaxis()->SetRangeUser(-5, 1);
    matchedElectronEtaMom->GetYaxis()->SetRangeUser(-5, 20);
    matchedElectronEtaMom->Draw("COLZ");
    C_matchedElectronEtaMom->Update();

    TPaletteAxis *palette_matchedElectronEtaMom = (TPaletteAxis*)matchedElectronEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_matchedElectronEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_matchedElectronEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_matchedElectronEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_matchedElectronEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_matchedElectronEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_matchedElectronEtaMom->SetLabelOffset(0.01);
        
        C_matchedElectronEtaMom->Modified();
        C_matchedElectronEtaMom->Update();
    }

    C_matchedElectronEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_matchedElectronEtaMom.pdf");

    TCanvas *C_protonEtaMom = new TCanvas("C_protonEtaMom", "Proton eta vs Momentum", 1900, 1000);
    protonEtaMom->GetXaxis()->SetRangeUser(3, 10);
    protonEtaMom->GetYaxis()->SetRangeUser(200, 300);
    protonEtaMom->Draw("COLZ");
    C_protonEtaMom->SetLogz();
    C_protonEtaMom->Update();

    TPaletteAxis *palette_protonEtaMom = (TPaletteAxis*)protonEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_protonEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_protonEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_protonEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_protonEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_protonEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_protonEtaMom->SetLabelOffset(0.01);
        
        C_protonEtaMom->Modified();
        C_protonEtaMom->Update();
    }

    C_protonEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_protonEtaMom.pdf");


    TCanvas *C_matchedProtonEtaMom = new TCanvas("C_matchedProtonEtaMom", "Matched Proton eta vs Momentum", 1900, 1000);
    matchedProtonEtaMom->GetXaxis()->SetRangeUser(3, 10);
    matchedProtonEtaMom->GetYaxis()->SetRangeUser(200, 300);
    matchedProtonEtaMom->Draw("COLZ");
    C_matchedProtonEtaMom->SetLogz();
    C_matchedProtonEtaMom->Update();

    TPaletteAxis *palette_matchedProtonEtaMom = (TPaletteAxis*)matchedProtonEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_matchedProtonEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_matchedProtonEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_matchedProtonEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_matchedProtonEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_matchedProtonEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_matchedProtonEtaMom->SetLabelOffset(0.01);
        
        C_matchedProtonEtaMom->Modified();
        C_matchedProtonEtaMom->Update();
    }

    C_matchedProtonEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_matchedProtonEtaMom.pdf");


    TCanvas *C_jpsiEtaMom = new TCanvas("C_jpsiEtaMom", "J/Psi eta vs Momentum", 1900, 1000);
    JPsiEtaMom->GetXaxis()->SetRangeUser(-5, 5);
    JPsiEtaMom->GetYaxis()->SetRangeUser(0, 20);
    JPsiEtaMom->Draw("COLZ");
    C_jpsiEtaMom->Update();

    TPaletteAxis *palette_jpsiEtaMom = (TPaletteAxis*)JPsiEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_jpsiEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_jpsiEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_jpsiEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_jpsiEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_jpsiEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_jpsiEtaMom->SetLabelOffset(0.01);
        
        C_jpsiEtaMom->Modified();
        C_jpsiEtaMom->Update();
    }

    C_jpsiEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_jpsiEtaMom.pdf");


    TCanvas *C_matchedJPsiEtaMom = new TCanvas("C_matchedJPsiEtaMom", "Matched J/Psi eta vs Momentum", 1900, 1000);
    matchedJPsiEtaMom->GetXaxis()->SetRangeUser(-5, 5);
    matchedJPsiEtaMom->GetYaxis()->SetRangeUser(0, 20);
    matchedJPsiEtaMom->Draw("COLZ");
    C_matchedJPsiEtaMom->Update();

    TPaletteAxis *palette_matchedJPsiEtaMom = (TPaletteAxis*)matchedJPsiEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_matchedJPsiEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_matchedJPsiEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_matchedJPsiEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_matchedJPsiEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_matchedJPsiEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_matchedJPsiEtaMom->SetLabelOffset(0.01);
        
        C_matchedJPsiEtaMom->Modified();
        C_matchedJPsiEtaMom->Update();
    }

    C_matchedJPsiEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_matchedJPsiEtaMom.pdf");

    TCanvas *C_muonEtaMom = new TCanvas("C_muonEtaMom", "Muon eta vs Momentum", 1900, 1000);
    muonEtaMom->GetXaxis()->SetRangeUser(-5, 5);
    muonEtaMom->GetYaxis()->SetRangeUser(0, 20);
    muonEtaMom->Draw("COLZ");
    C_muonEtaMom->Update();

    TPaletteAxis *palette_muonEtaMom = (TPaletteAxis*)muonEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_muonEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_muonEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_muonEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_muonEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_muonEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_muonEtaMom->SetLabelOffset(0.01);
        
        C_muonEtaMom->Modified();
        C_muonEtaMom->Update();
    }

    C_muonEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_muonEtaMom.pdf");


    TCanvas *C_matchedMuonEtaMom = new TCanvas("C_matchedMuonEtaMom", "Matched Muon eta vs Momentum", 1900, 1000);
    matchedMuonEtaMom->GetXaxis()->SetRangeUser(-5,5);
    matchedMuonEtaMom->GetYaxis()->SetRangeUser(0, 20);
    matchedMuonEtaMom->Draw("COLZ");
    C_matchedMuonEtaMom->Update();

    TPaletteAxis *palette_matchedMuonEtaMom = (TPaletteAxis*)matchedMuonEtaMom->GetListOfFunctions()->FindObject("palette");

    if (palette_matchedMuonEtaMom) {
        // SetPosition(x1, y1, x2, y2)
        palette_matchedMuonEtaMom->SetX1NDC(0.840); // Move slightly right of the frame
        palette_matchedMuonEtaMom->SetX2NDC(0.875); // Width of the palette
        palette_matchedMuonEtaMom->SetY1NDC(0.155); // Align with bottom margin
        palette_matchedMuonEtaMom->SetY2NDC(0.955); // Align with top margin
        
        // Optional: Offset the axis labels so they don't overlap the box
        palette_matchedMuonEtaMom->SetLabelOffset(0.01);
        
        C_matchedMuonEtaMom->Modified();
        C_matchedMuonEtaMom->Update();
    }

    C_matchedMuonEtaMom->SaveAs("outputs/InitialHistograms/18x275ep_matchedMuonEtaMom.pdf");

}