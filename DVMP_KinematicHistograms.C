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

void DVMP_KinematicHistograms()
{
    //gROOT->SetBatch(kTRUE);
    gROOT->ProcessLine("SetePICStyle()");
    gStyle->SetOptStat(0);
    TGaxis::SetMaxDigits(2);
    gStyle->SetCanvasPreferGL(true);


    std::vector<int> sixColourScheme = {
    TColor::GetColor("#7021dd"),     // violet
    TColor::GetColor("#964a8b"),     // grape
    TColor::GetColor("#e42536"),     // red
    TColor::GetColor("#f89c20"),     // yellow
    TColor::GetColor("#5790fc"),     // blue
    TColor::GetColor("#9c9ca1"),     // grey
    };

    TString infileN = "outputs/DVMP_JPsi_AnalysisOutput_10ifb_18x275ep.root";
    TFile *inFile = new TFile(infileN);

    double lumi = 10.0; // Luminosity in fb^-1, adjust as needed

    std::string outfilename = "outputs/KinematicHistograms/DVMP_JPsi_hists_10ifb_18x275ep.root";

    // Set output file for the histograms
    TFile *ofile = TFile::Open(outfilename.c_str(),"RECREATE");

    // Load Invariant Mass, Missing Mass, and Angle Histograms

    TH1D *muonScatterAngle = (TH1D*) inFile->Get("invariantMass/muonScatterAngle");

    TH1D *invMassMuMu = (TH1D*) inFile->Get("invariantMass/invMassMuMu");
    TH1D *matchedMuMuInvMass = (TH1D*) inFile->Get("invariantMass/matchedMuMuInvMass");

    TH1D *matchedMissingMassEpToJPsiX = (TH1D*) inFile->Get("invariantMass/matchedMissingMassEpToJPsiX");
    TH1D *matchedMissingMass2EpToJPsiX = (TH1D*) inFile->Get("invariantMass/matchedMissingMass2EpToJPsiX");

    // Load Kinematics Histograms
    TH1D* trueQ2 = (TH1D*) inFile->Get("kinematics/trueQ^{2}");
    TH1D* reconQ2_DA = (TH1D*) inFile->Get("kinematics/reconQ^{2}_DA");
    TH1D* reconQ2_JB = (TH1D*) inFile->Get("kinematics/reconQ^{2}_JB");
    TH1D* reconQ2_e = (TH1D*) inFile->Get("kinematics/reconQ^{2}_e");
    TH1D* reconQ2_sigma = (TH1D*) inFile->Get("kinematics/reconQ^{2}_sigma");

    TH1D* deltaQ2_DA = (TH1D*) inFile->Get("kinematicDifferences/deltaQ2_DA");
    TH1D* deltaQ2_JB = (TH1D*) inFile->Get("kinematicDifferences/deltaQ2_JB");
    TH1D* deltaQ2_e = (TH1D*) inFile->Get("kinematicDifferences/deltaQ2_e");
    TH1D* deltaQ2_sigma = (TH1D*) inFile->Get("kinematicDifferences/deltaQ2_sigma");

    TH2D* reconQ2_DA_vs_trueQ2 = (TH2D*) inFile->Get("kinematicDifferences/reconQ2_DA_vs_trueQ2");

    TH1D* truet = (TH1D*) inFile->Get("tDistributions/truet");
    TH1D* truet_accepted = (TH1D*) inFile->Get("tDistributions/truet_accepted");
    TH1D* t_acceptanceScale = (TH1D*) inFile->Get("tDistributions/t_acceptanceScale");

    TH1D* recont_eXBABE = (TH1D*) inFile->Get("tDistributions/recont_eXBABE");
    TH1D* recont_eXBABE_scaled = (TH1D*) inFile->Get("tDistributions/recont_eXBABE_scaled");

    TH1D* recont_eXPT = (TH1D*) inFile->Get("tDistributions/recont_eXPT");
    TH1D* recont_eX = (TH1D*) inFile->Get("tDistributions/recont_eX");
    TH1D* recont_BABE = (TH1D*) inFile->Get("tDistributions/recont_BABE");

    TH2D* recont_eXBABE_vs_truet = (TH2D*) inFile->Get("tDistributions/recont_eXBABE_vs_truet");

    TH1D* deltat_eXBABE = (TH1D*) inFile->Get("kinematicDifferences/deltat_eXBABE");
    TH1D* deltat_eXPT = (TH1D*) inFile->Get("kinematicDifferences/deltat_eXPT");
    TH1D* deltat_eX = (TH1D*) inFile->Get("kinematicDifferences/deltat_eX");
    TH1D* deltat_BABE = (TH1D*) inFile->Get("kinematicDifferences/deltat_BABE");

    TH2D* deltat_eXBABE_vs_truet = (TH2D*) inFile->Get("kinematicDifferences/deltat_eXBABE_vs_truet");

    TH1D* truey = (TH1D*) inFile->Get("kinematics/truey");
    TH1D* recony_DA = (TH1D*) inFile->Get("kinematics/recony_DA");
    TH1D* recony_JB = (TH1D*) inFile->Get("kinematics/recony_JB");
    TH1D* recony_e = (TH1D*) inFile->Get("kinematics/recony_e");
    TH1D* recony_sigma = (TH1D*) inFile->Get("kinematics/recony_sigma");

    TH2D* recony_DA_vs_truey = (TH2D*) inFile->Get("kinematicDifferences/recony_DA_vs_truey");

    TH1D* deltay_DA = (TH1D*) inFile->Get("kinematicDifferences/deltay_DA");
    TH1D* deltay_JB = (TH1D*) inFile->Get("kinematicDifferences/deltay_JB");
    TH1D* deltay_e = (TH1D*) inFile->Get("kinematicDifferences/deltay_e");
    TH1D* deltay_sigma = (TH1D*) inFile->Get("kinematicDifferences/deltay_sigma");

    TH1D* truex = (TH1D*) inFile->Get("kinematics/truex");
    TH1D* reconx_DA = (TH1D*) inFile->Get("kinematics/reconx_DA");
    TH1D* reconx_JB = (TH1D*) inFile->Get("kinematics/reconx_JB");
    TH1D* reconx_e = (TH1D*) inFile->Get("kinematics/reconx_e");
    TH1D* reconx_sigma = (TH1D*) inFile->Get("kinematics/reconx_sigma");

    TH1D* deltax_DA = (TH1D*) inFile->Get("kinematicDifferences/deltax_DA");
    TH1D* deltax_JB = (TH1D*) inFile->Get("kinematicDifferences/deltax_JB");
    TH1D* deltax_e = (TH1D*) inFile->Get("kinematicDifferences/deltax_e");
    TH1D* deltax_sigma = (TH1D*) inFile->Get("kinematicDifferences/deltax_sigma");

    TH1D* truet_XbjkA = (TH1D*) inFile->Get("tDistributionsByXbjk/truet_XbjkA");
    TH1D* recont_XbjkA = (TH1D*) inFile->Get("tDistributionsByXbjk/recont_XbjkA");
    TH1D* truet_XbjkB = (TH1D*) inFile->Get("tDistributionsByXbjk/truet_XbjkB");
    TH1D* recont_XbjkB = (TH1D*) inFile->Get("tDistributionsByXbjk/recont_XbjkB");
    TH1D* truet_XbjkC = (TH1D*) inFile->Get("tDistributionsByXbjk/truet_XbjkC");
    TH1D* recont_XbjkC = (TH1D*) inFile->Get("tDistributionsByXbjk/recont_XbjkC");
    
    TF1* fBT_true = (TF1*) inFile->Get("bTDistributions/fBT_true_normalised");
    TF1* fBT_recon = (TF1*) inFile->Get("bTDistributions/fBT_recon_normalised");

    //
    // True kinematic variables
    //

    TCanvas *C_TrueQ2 = new TCanvas("C_TrueQ2", "C_TrueQ2", 1900, 1000);
    trueQ2->Scale(1.0/(lumi*10e5));
    trueQ2->GetXaxis()->SetTitle("Q^2 (GeV^2)");
    trueQ2->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    trueQ2->SetMarkerColor(sixColourScheme[3]);
    trueQ2->SetMarkerStyle(20);
    trueQ2->Draw("HIST P");
    C_TrueQ2->Update();

    C_TrueQ2->SaveAs("outputs/KinematicHistograms/18x275ep_trueQ2.pdf");

    TCanvas *C_Truey = new TCanvas("C_Truey", "C_Truey", 1900, 1000);
    truey->Scale(1.0/(lumi*10e5));
    truey->GetXaxis()->SetTitle("y");
    truey->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    truey->SetMarkerColor(sixColourScheme[1]);
    truey->SetMarkerStyle(22);
    truey->Draw("HIST P");
    C_Truey->Update();

    C_Truey->SaveAs("outputs/KinematicHistograms/18x275ep_truey.pdf");

    TCanvas *C_Truex = new TCanvas("C_Truex", "C_Truex", 1900, 1000);
    truex->Scale(1.0/(lumi*10e5));
    truex->GetXaxis()->SetTitle("x");
    truex->GetXaxis()->SetMaxDigits(3);
    truex->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    truex->SetMarkerColor(sixColourScheme[0]);
    truex->SetMarkerStyle(23);
    truex->Draw("HIST P");
    C_Truex->SetLogy();
    C_Truex->Update();

    C_Truex->SaveAs("outputs/KinematicHistograms/18x275ep_truex.pdf");

    TCanvas *C_Truet = new TCanvas("C_Truet", "C_Truet", 1900, 1000);
    truet->GetXaxis()->SetTitle("-t (GeV^2)");
    truet->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    truet->SetMarkerColor(sixColourScheme[2]);
    truet->SetMarkerStyle(21);
    truet->Draw("HIST P");
    C_Truet->Update();

    C_Truet->SaveAs("outputs/KinematicHistograms/18x275ep_truet.pdf");

    //
    // Q2 diff
    //

    TCanvas* C_Q2diff = new TCanvas("C_Q2diff", "C_Q2diff", 1900, 1000);
    TLegend* legend_Q2diff = new TLegend(0.55, 0.7, 0.8, 0.9);

    deltaQ2_DA->SetFillColor(sixColourScheme[0]);
    deltaQ2_DA->SetFillStyle(3001);
    deltaQ2_DA->GetXaxis()->SetMaxDigits(3);
    deltaQ2_DA->Scale(1.0/(lumi*10e5));
    deltaQ2_DA->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})"); 
    deltaQ2_DA->Draw("HIST F");
    deltaQ2_e->SetFillStyle(3001);
    deltaQ2_e->SetFillColor(sixColourScheme[3]);
    deltaQ2_e->Scale(1.0/(lumi*10e5));
    deltaQ2_e->Draw("HIST F SAME");
    deltaQ2_sigma->SetFillStyle(3001);
    deltaQ2_sigma->SetFillColor(sixColourScheme[4]);
    deltaQ2_sigma->Scale(1.0/(lumi*10e5));
    deltaQ2_sigma->Draw("HIST F SAME");
    deltaQ2_JB->SetFillStyle(3001);
    deltaQ2_JB->SetFillColor(sixColourScheme[2]);
    deltaQ2_JB->Scale(1.0/(lumi*10e5));
    deltaQ2_JB->Draw("HIST F SAME");
    legend_Q2diff->AddEntry(deltaQ2_e, "Electron Method", "f");
    legend_Q2diff->AddEntry(deltaQ2_JB, "JB Method", "f");
    legend_Q2diff->AddEntry(deltaQ2_DA, "DA Method", "f");
    legend_Q2diff->AddEntry(deltaQ2_sigma, "Sigma Method", "f");

    /*
    TPaveText* text_Q2diff = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_Q2diff->AddText("ePIC Performance");
    text_Q2diff->AddText("e+p, 10ex130p");
    text_Q2diff->AddText("lAger 3.6.1");
    text_Q2diff->AddText("DVMP J/#psi -> #mu#mu");
    text_Q2diff->SetTextAlign(12);
    text_Q2diff->SetFillStyle(0);
    text_Q2diff->SetBorderSize(0);
    */

    C_Q2diff->Update();
    legend_Q2diff->Draw();
    //text_Q2diff->Draw();

    C_Q2diff->SaveAs("outputs/KinematicHistograms/18x275ep_Q2diff.pdf");

    //
    // y diff
    //

    TCanvas* C_ydiff = new TCanvas("C_ydiff", "C_ydiff", 1900, 1000);
    TLegend* legend_ydiff = new TLegend(0.55, 0.7, 0.8, 0.9);

    deltay_JB->SetFillStyle(3001);
    deltay_JB->SetFillColor(sixColourScheme[2]);
    deltay_JB->GetXaxis()->SetMaxDigits(3);
    deltay_JB->Scale(1.0/(lumi*10e5));
    deltay_JB->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    deltay_JB->Draw("HIST F");
    deltay_sigma->SetFillStyle(3001);
    deltay_sigma->SetFillColor(sixColourScheme[4]);
    deltay_sigma->Scale(1.0/(lumi*10e5));
    deltay_sigma->Draw("HIST F SAME");
    deltay_DA->SetFillColor(sixColourScheme[0]);
    deltay_DA->Scale(1.0/(lumi*10e5));
    deltay_DA->SetFillStyle(3001);
    deltay_DA->Draw("HIST F SAME");
    deltay_e->SetFillStyle(3001);
    deltay_e->SetFillColor(sixColourScheme[3]);
    deltay_e->Scale(1.0/(lumi*10e5));
    deltay_e->Draw("HIST F SAME");
    legend_ydiff->AddEntry(deltay_e, "Electron Method", "f");
    legend_ydiff->AddEntry(deltay_JB, "JB Method", "f");
    legend_ydiff->AddEntry(deltay_DA, "DA Method", "f");
    legend_ydiff->AddEntry(deltay_sigma, "Sigma Method", "f");

    /*
    TPaveText* text_ydiff = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_ydiff->AddText("ePIC Performance");
    text_ydiff->AddText("e+p, 10ex130p");
    text_ydiff->AddText("lAger 3.6.1");
    text_ydiff->AddText("DVMP J/#psi -> #mu#mu");
    text_ydiff->SetTextAlign(12);
    text_ydiff->SetFillStyle(0);
    text_ydiff->SetBorderSize(0);
    */

    C_ydiff->Update();
    legend_ydiff->Draw();
    //text_ydiff->Draw();

    C_ydiff->SaveAs("outputs/KinematicHistograms/18x275ep_ydiff.pdf");

    //
    // x diff
    //

    TCanvas* C_xdiff = new TCanvas("C_xdiff", "C_xdiff", 1900, 1000);
    TLegend* legend_xdiff = new TLegend(0.55, 0.7, 0.8, 0.9);

    deltax_DA->SetFillColor(sixColourScheme[0]);
    deltax_DA->SetFillStyle(3001);
    deltax_DA->GetXaxis()->SetMaxDigits(3);
    deltax_DA->Scale(1.0/(lumi*10e5));
    deltax_DA->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    deltax_DA->Draw("HIST F");
    deltax_sigma->SetFillStyle(3001);
    deltax_sigma->SetFillColor(sixColourScheme[4]);
    deltax_sigma->Scale(1.0/(lumi*10e5));
    deltax_sigma->Draw("HIST F SAME");
    deltax_e->SetFillStyle(3001);
    deltax_e->SetFillColor(sixColourScheme[3]);
    deltax_e->Scale(1.0/(lumi*10e5));
    deltax_e->Draw("HIST F SAME");
    deltax_JB->SetFillStyle(3001);
    deltax_JB->SetFillColor(sixColourScheme[2]);
    deltax_JB->Scale(1.0/(lumi*10e5));
    deltax_JB->Draw("HIST F SAME");
    legend_xdiff->AddEntry(deltax_e, "Electron Method", "f");
    legend_xdiff->AddEntry(deltax_JB, "JB Method", "f");
    legend_xdiff->AddEntry(deltax_DA, "DA Method", "f");
    legend_xdiff->AddEntry(deltax_sigma, "Sigma Method", "f");

    /*
    TPaveText* text_xdiff = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_xdiff->AddText("ePIC Performance");
    text_xdiff->AddText("e+p, 10ex130p");
    text_xdiff->AddText("lAger 3.6.1");
    text_xdiff->AddText("DVMP J/#psi -> #mu#mu");
    text_xdiff->SetTextAlign(12);
    text_xdiff->SetFillStyle(0);
    text_xdiff->SetBorderSize(0);
    */

    C_xdiff->Update();
    legend_xdiff->Draw();
    //text_xdiff->Draw();

    C_xdiff->SaveAs("outputs/KinematicHistograms/18x275ep_xdiff.pdf");
    
    //
    // t diff
    //

    TCanvas* C_tdiff = new TCanvas("C_tdiff", "C_tdiff", 1900, 1000);
    TLegend* legend_tdiff = new TLegend(0.55, 0.7, 0.8, 0.9);

    deltat_eXBABE->SetFillStyle(3003);
    deltat_eXBABE->SetFillColor(sixColourScheme[0]);
    deltat_eXBABE->GetXaxis()->SetMaxDigits(3);
    deltat_eXBABE->Scale(1.0/(lumi*10e5));
    deltat_eXBABE->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    deltat_eXBABE->Draw("HIST F");
    deltat_BABE->SetFillStyle(3001);
    deltat_BABE->SetFillColor(sixColourScheme[4]);
    deltat_BABE->Scale(1.0/(lumi*10e5));
    deltat_BABE->Draw("HIST F SAME");
    deltat_eXPT->SetFillStyle(3001);
    deltat_eXPT->SetFillColor(sixColourScheme[2]);
    deltat_eXPT->Scale(1.0/(lumi*10e5));
    deltat_eXPT->Draw("HIST F SAME");
    deltat_eX->SetFillStyle(3001);
    deltat_eX->SetFillColor(sixColourScheme[3]);
    deltat_eX->Scale(1.0/(lumi*10e5));
    deltat_eX->Draw("HIST F SAME");
    legend_tdiff->AddEntry(deltat_BABE, "BABE Method", "f");
    legend_tdiff->AddEntry(deltat_eXBABE, "eXBABE Method", "f");
    legend_tdiff->AddEntry(deltat_eXPT, "eXPt Method", "f");
    legend_tdiff->AddEntry(deltat_eX, "eX Method", "f");

    /*
    TPaveText* text_tdiff = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_tdiff->AddText("ePIC Performance");
    text_tdiff->AddText("e+p, 10ex130p");
    text_tdiff->AddText("lAger 3.6.1");
    text_tdiff->AddText("DVMP J/#psi -> #mu#mu");
    text_tdiff->SetTextAlign(12);
    text_tdiff->SetFillStyle(0);
    text_tdiff->SetBorderSize(0);
    */

    C_tdiff->Update();
    legend_tdiff->Draw();
    //text_tdiff->Draw();

    C_tdiff->SaveAs("outputs/KinematicHistograms/18x275ep_tdiff.pdf");

    //
    // Muon angle
    //

    TCanvas* C_MuonAngle = new TCanvas("C_MuonAngle", "C_MuonAngle", 1900, 1000);
    TLegend* legend_MuonAngle = new TLegend(0.55, 0.7, 0.8, 0.9);
    muonScatterAngle->Scale(1.0/(lumi*10e5));
    muonScatterAngle->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    muonScatterAngle->Draw("HIST");
    legend_MuonAngle->AddEntry(muonScatterAngle, "Scattered angle", "l");

    /*
    TPaveText* text_MuonAngle = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_MuonAngle->AddText("ePIC Performance");
    text_MuonAngle->AddText("e+p, 10ex130p");
    text_MuonAngle->AddText("lAger 3.6.1");
    text_MuonAngle->AddText("DVMP J/#psi -> #mu#mu");
    text_MuonAngle->SetTextAlign(12);
    text_MuonAngle->SetFillStyle(0);
    text_MuonAngle->SetBorderSize(0);
    */

    TLine *MuonAngleL_line = new TLine(2.5, 0, 2.5, muonScatterAngle->GetBinContent(muonScatterAngle->GetMaximumBin()));
    MuonAngleL_line->SetLineColor(kRed);
    MuonAngleL_line->SetLineStyle(2);   // dashed (optional)
    MuonAngleL_line->SetLineWidth(2);
    MuonAngleL_line->Draw();

    TLine *MuonAngleU_line = new TLine(4, 0, 4, muonScatterAngle->GetBinContent(muonScatterAngle->GetMaximumBin()));
    MuonAngleU_line->SetLineColor(kRed);
    MuonAngleU_line->SetLineStyle(2);   // dashed (optional)
    MuonAngleU_line->SetLineWidth(2);
    MuonAngleU_line->Draw();


    C_MuonAngle->Update();
    //legend_MuonAngle->Draw();
    //text_MuonAngle->Draw();
    
    C_MuonAngle->SaveAs("outputs/KinematicHistograms/18x275ep_MuonAngle.pdf");

    //
    // Missing mass
    //

    TCanvas* C_MissingMass = new TCanvas("C_MissingMass", "C_MissingMass", 1900, 1000);
    TLegend* legend_MissingMass = new TLegend(0.5, 0.7, 0.7, 0.9);
    matchedMissingMassEpToJPsiX->Scale(1.0/(lumi*10e5));
    matchedMissingMassEpToJPsiX->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    matchedMissingMassEpToJPsiX->Draw("HIST");
    legend_MissingMass->AddEntry(matchedMissingMassEpToJPsiX, "Missing Mass", "l");

    /*
    TPaveText* text_MissingMass = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_MissingMass->AddText("ePIC Performance");
    text_MissingMass->AddText("e+p, 10ex130p");
    text_MissingMass->AddText("lAger 3.6.1");
    text_MissingMass->AddText("DVMP J/#psi -> #mu#mu");
    text_MissingMass->SetTextAlign(12);
    text_MissingMass->SetFillStyle(0);
    text_MissingMass->SetBorderSize(0);
    */

    TLine *MM_line = new TLine(2, 0, 2, matchedMissingMassEpToJPsiX->GetBinContent(matchedMissingMassEpToJPsiX->GetMaximumBin()));
    MM_line->SetLineColor(kRed);
    MM_line->SetLineStyle(2);   // dashed (optional)
    MM_line->SetLineWidth(2);
    MM_line->Draw();

    C_MissingMass->SetLogy();
    C_MissingMass->Update();
    //legend_MissingMass->Draw();
    //text_MissingMass->Draw();
    
    C_MissingMass->SaveAs("outputs/KinematicHistograms/18x275ep_MissingMass.pdf");

    //
    // Missing mass squared
    //

    TCanvas* C_MissingMass2 = new TCanvas("C_MissingMass2", "C_MissingMass2", 1900, 1000);
    TLegend* legend_MissingMass2 = new TLegend(0.5, 0.7, 0.7, 0.9);
    matchedMissingMass2EpToJPsiX->Scale(1.0/(lumi*10e5));
    matchedMissingMass2EpToJPsiX->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    matchedMissingMass2EpToJPsiX->Draw("HIST");
    legend_MissingMass2->AddEntry(matchedMissingMass2EpToJPsiX, "Missing Mass Squared", "l");

    /*
    TPaveText* text_MissingMass2 = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_MissingMass2->AddText("ePIC Performance");
    text_MissingMass2->AddText("e+p, 10ex130p");
    text_MissingMass2->AddText("lAger 3.6.1");
    text_MissingMass2->AddText("DVMP J/#psi -> #mu#mu");
    text_MissingMass2->SetTextAlign(12);
    text_MissingMass2->SetFillStyle(0);
    text_MissingMass2->SetBorderSize(0);
    */

    TLine *MM2_line = new TLine(-1, 0, -1, matchedMissingMass2EpToJPsiX->GetBinContent(matchedMissingMass2EpToJPsiX->GetMaximumBin()));
    MM2_line->SetLineColor(kRed);
    MM2_line->SetLineStyle(2);   // dashed (optional)
    MM2_line->SetLineWidth(2);
    MM2_line->Draw();

    C_MissingMass2->SetLogy();
    C_MissingMass2->Update();
    //legend_MissingMass2->Draw();
    //text_MissingMass2->Draw();

    C_MissingMass2->SaveAs("outputs/KinematicHistograms/18x275ep_MissingMass2.pdf");

    //
    // True Invariant mass
    //

    TCanvas* C_InvMassTrue = new TCanvas("C_InvMassTrue", "C_InvMassTrue", 1900, 1000);
    TLegend* legend_InvMassTrue = new TLegend(0.2, 0.3, 0.4, 0.6);
    invMassMuMu->Scale(1.0/(lumi*10e5));
    invMassMuMu->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    invMassMuMu->Draw("HIST");
    legend_InvMassTrue->AddEntry(invMassMuMu, "Invariant Mass of #mu#mu", "l");

    /*
    TPaveText* text_InvMassTrue = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_InvMassTrue->AddText("ePIC Performance");
    text_InvMassTrue->AddText("e+p, 10ex130p");
    text_InvMassTrue->AddText("lAger 3.6.1");
    text_InvMassTrue->AddText("DVMP J/#psi -> #mu#mu");
    text_InvMassTrue->SetTextAlign(12);
    text_InvMassTrue->SetFillStyle(0);
    text_InvMassTrue->SetBorderSize(0);
    */

    C_InvMassTrue->Update();
    //legend_InvMassTrue->Draw();
    //text_InvMassTrue->Draw();
    
    
    //
    // Rec Invariant mass
    //

    TCanvas* C_InvMassRec = new TCanvas("C_InvMassRec", "C_InvMassRec", 1900, 1000);
    TLegend* legend_InvMassRec = new TLegend(0.2, 0.3, 0.4, 0.6);
    matchedMuMuInvMass->Scale(1.0/(lumi*10e5));
    matchedMuMuInvMass->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    matchedMuMuInvMass->Draw("HIST");
    legend_InvMassRec->AddEntry(matchedMuMuInvMass, "Invariant Mass of #mu#mu", "l");

    /*
    TPaveText* text_InvMassRec = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_InvMassRec->AddText("ePIC Performance");
    text_InvMassRec->AddText("e+p, 10ex130p");
    text_InvMassRec->AddText("lAger 3.6.1");
    text_InvMassRec->AddText("DVMP J/#psi -> #mu#mu");
    text_InvMassRec->SetTextAlign(12);
    text_InvMassRec->SetFillStyle(0);
    text_InvMassRec->SetBorderSize(0);
    */

    TLine *InvMassL_line = new TLine(2.5, 0, 2.5, matchedMuMuInvMass->GetBinContent(matchedMuMuInvMass->GetMaximumBin()));
    InvMassL_line->SetLineColor(kRed);
    InvMassL_line->SetLineStyle(2);   // dashed (optional)
    InvMassL_line->SetLineWidth(2);
    InvMassL_line->Draw();

    TLine *InvMassU_line = new TLine(4, 0, 4, matchedMuMuInvMass->GetBinContent(matchedMuMuInvMass->GetMaximumBin()));
    InvMassU_line->SetLineColor(kRed);
    InvMassU_line->SetLineStyle(2);   // dashed (optional)
    InvMassU_line->SetLineWidth(2);
    InvMassU_line->Draw();

    C_InvMassRec->Update();
    //legend_InvMassRec->Draw();
    //text_InvMassRec->Draw();

    C_InvMassRec->SaveAs("outputs/KinematicHistograms/18x275ep_InvMassRec.pdf");
    
    //
    // recon kinematics
    //
    
    TCanvas *C_ReconQ2_DA = new TCanvas("C_ReconQ2_DA", "C_ReconQ2_DA", 1900, 1000);
    TLegend* legend_ReconQ2_DA = new TLegend(0.4, 0.7, 0.65, 0.9);
    reconQ2_DA->Scale(1.0/(lumi*10e5));
    reconQ2_DA->Scale(trueQ2->Integral()/reconQ2_DA->Integral());
    reconQ2_DA->GetXaxis()->SetTitle("Q^2 (GeV^2)");
    reconQ2_DA->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    reconQ2_DA->SetMarkerColor(sixColourScheme[3]);
    reconQ2_DA->SetMarkerStyle(24);
    reconQ2_DA->Draw("HIST P");
    legend_ReconQ2_DA->AddEntry(reconQ2_DA, "Scaled Reconstructed Q^2", "p");
    trueQ2->SetLineColor(sixColourScheme[3]);
    trueQ2->SetLineStyle(2);
    trueQ2->Draw("HIST L SAME");
    legend_ReconQ2_DA->AddEntry(trueQ2, "True Q^2", "l");
    legend_ReconQ2_DA->Draw();
    C_ReconQ2_DA->Update();

    C_ReconQ2_DA->SaveAs("outputs/KinematicHistograms/18x275ep_reconQ2_DA.pdf");

    TCanvas *C_Recony_DA = new TCanvas("C_Recony_DA", "C_Recony_DA", 1900, 1000);
    TLegend* legend_Recony_DA = new TLegend(0.4, 0.7, 0.65, 0.9);
    recony_DA->Scale(1.0/(lumi*10e5));
    recony_DA->Scale(truey->Integral()/recony_DA->Integral());
    recony_DA->GetXaxis()->SetTitle("y");
    recony_DA->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    recony_DA->SetMarkerColor(sixColourScheme[1]);
    recony_DA->SetMarkerStyle(26);
    recony_DA->Draw("HIST P");
    legend_Recony_DA->AddEntry(recony_DA, "Scaled Reconstructed y", "p");
    truey->SetLineColor(sixColourScheme[1]);
    truey->SetLineStyle(2);
    truey->Draw("HIST L SAME");
    legend_Recony_DA->AddEntry(truey, "True y", "l");
    legend_Recony_DA->Draw();
    C_Recony_DA->Update();

    C_Recony_DA->SaveAs("outputs/KinematicHistograms/18x275ep_recony_DA.pdf");

    TCanvas *C_Teconx_DA = new TCanvas("C_Teconx_DA", "C_Teconx_DA", 1900, 1000);
    TLegend* legend_Reconx_DA = new TLegend(0.4, 0.7, 0.65, 0.9);
    reconx_DA->GetXaxis()->SetMaxDigits(3);
    reconx_DA->Scale(1.0/(lumi*10e5));
    reconx_DA->Scale(truex->Integral()/reconx_DA->Integral());
    reconx_DA->GetXaxis()->SetTitle("x");
    reconx_DA->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    reconx_DA->SetMarkerColor(sixColourScheme[0]);
    reconx_DA->SetMarkerStyle(27);
    reconx_DA->Draw("HIST P");
    legend_Reconx_DA->AddEntry(reconx_DA, "Scaled Reconstructed x", "p");
    truex->SetLineColor(sixColourScheme[0]);
    truex->SetLineStyle(2);
    truex->Draw("HIST L SAME");
    legend_Reconx_DA->AddEntry(truex, "True x", "l");
    legend_Reconx_DA->Draw();
    C_Teconx_DA->SetLogy();
    C_Teconx_DA->Update();

    C_Teconx_DA->SaveAs("outputs/KinematicHistograms/18x275ep_reconx_DA.pdf");


    TCanvas *C_Recont_eXBABE = new TCanvas("C_Recont_eXBABE", "C_Recont_eXBABE", 1900, 1000);
    TLegend* legend_Recont_eXBABE = new TLegend(0.4, 0.7, 0.65, 0.9);
    recont_eXBABE->Scale(1.0/(lumi*10e5));
    truet_accepted->Scale(truet->Integral()/recont_eXBABE->Integral());
    recont_eXBABE->Scale(truet->Integral()/recont_eXBABE->Integral());
    recont_eXBABE->GetXaxis()->SetTitle("-t (GeV^2)");
    recont_eXBABE->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    recont_eXBABE->SetMarkerColor(sixColourScheme[2]);
    recont_eXBABE->SetMarkerStyle(25);
    recont_eXBABE->Draw("HIST P");
    legend_Recont_eXBABE->AddEntry(recont_eXBABE, "Scaled Reconstructed -t", "p");
    truet->SetLineColor(sixColourScheme[2]);
    truet->SetLineStyle(2);
    truet->Draw("HIST L SAME");
    legend_Recont_eXBABE->AddEntry(truet, "True -t", "l");
    truet_accepted->SetLineStyle(2);
    truet_accepted->Scale(1.0/(lumi*10e5));
    truet_accepted->SetLineColor(sixColourScheme[5]);
    truet_accepted->SetLineStyle(2);
    truet_accepted->Draw("HIST L SAME");
    legend_Recont_eXBABE->AddEntry(truet_accepted, "Accepted and Scaled True -t", "l");
    legend_Recont_eXBABE->Draw();
    C_Recont_eXBABE->Update();

    C_Recont_eXBABE->SaveAs("outputs/KinematicHistograms/18x275ep_recont_eXBABE.pdf");

    TCanvas *C_Recont_eXBABE_scaled = new TCanvas("C_Recont_eXBABE_scaled", "C_Recont_eXBABE_scaled", 1900, 1000);
    TLegend* legend_Recont_eXBABE_scaled = new TLegend(0.4, 0.7, 0.65, 0.9);
    recont_eXBABE_scaled->GetXaxis()->SetTitle("-t (GeV^2)");
    recont_eXBABE_scaled->GetYaxis()->SetTitle("d#sigma/dt (nb/GeV^{2})");
    recont_eXBABE_scaled->SetMarkerColor(sixColourScheme[2]);
    recont_eXBABE_scaled->SetMarkerStyle(25);
    recont_eXBABE_scaled->Draw("HIST P");
    legend_Recont_eXBABE_scaled->AddEntry(recont_eXBABE_scaled, "Scaled Reconstructed -t", "p");
    truet->SetLineColor(sixColourScheme[2]);
    truet->SetLineStyle(2);
    truet->Draw("HIST L SAME");
    legend_Recont_eXBABE_scaled->AddEntry(truet, "True -t", "l");
    legend_Recont_eXBABE_scaled->Draw();
    C_Recont_eXBABE_scaled->Update();

    C_Recont_eXBABE_scaled->SaveAs("outputs/KinematicHistograms/18x275ep_recont_eXBABE_scaled.pdf");

    //
    // t_xbjk
    //

    recont_XbjkA->Divide(t_acceptanceScale);
    recont_XbjkB->Divide(t_acceptanceScale);
    recont_XbjkC->Divide(t_acceptanceScale);

    TCanvas* C_t_xbjk = new TCanvas("C_t_xbjk", "C_t_xbjk", 1900, 1000);
    TLegend* legend_t_xbjk = new TLegend(0.5, 0.7, 0.7, 0.9);

    recont_XbjkA->SetMarkerColor(sixColourScheme[0]);
    recont_XbjkA->Draw("HIST P");
    recont_XbjkA->GetXaxis()->SetTitle("-t_{eXBABE (GeV^2)}");
    recont_XbjkA->GetYaxis()->SetRangeUser(0.0000001, 0.1);
    legend_t_xbjk->AddEntry(recont_XbjkA, "0.0016 < x < 0.0025", "p");
    recont_XbjkB->SetMarkerColor(sixColourScheme[3]);
    recont_XbjkB->Draw("HIST P SAME");
    legend_t_xbjk->AddEntry(recont_XbjkB, "0.016 < x < 0.025", "p");
    recont_XbjkC->SetMarkerColor(sixColourScheme[1]);
    recont_XbjkC->Draw("HIST P SAME");
    legend_t_xbjk->AddEntry(recont_XbjkC, "0.16 < x < 0.25", "p");

    /*
    TPaveText* text_t_xbjk = new TPaveText(0.6, 0.495, 0.8, 0.695, "NDC");
    text_t_xbjk->AddText("ePIC Performance");
    text_t_xbjk->AddText("e+p, 10ex130p");
    text_t_xbjk->AddText("lAger 3.6.1");
    text_t_xbjk->AddText("DVMP J/#psi -> #mu#mu");
    text_t_xbjk->SetTextAlign(12);
    text_t_xbjk->SetFillStyle(0);
    text_t_xbjk->SetBorderSize(0);
    */

    C_t_xbjk->SetLogy();
    legend_t_xbjk->Draw();
    //text_t_xbjk->Draw();
    C_t_xbjk->Update();

    C_t_xbjk->SaveAs("outputs/KinematicHistograms/18x275ep_t_xbjk.pdf");

    //
    // bT distribution
    //

    TCanvas* C_bT = new TCanvas("C_bT", "C_bT", 1900, 1000);
    TLegend* legend_bT = new TLegend(0.55, 0.7, 0.7, 0.9);

    fBT_recon->SetMarkerColor(sixColourScheme[4]);
    fBT_recon->GetYaxis()->SetMaxDigits(3);
    fBT_recon->GetXaxis()->SetRangeUser(0.0, 1.6);
    fBT_recon->GetXaxis()->SetTitle("b_{T} (fm)");
    fBT_recon->GetYaxis()->SetTitle("F(^{}b_{T})/ #int F(^{}b_{T}) d^{}b_{T}");
    fBT_recon->SetMarkerSize(1.75);
    fBT_recon->SetMarkerStyle(24);
    fBT_recon->Draw("P");
    legend_bT->AddEntry(fBT_recon, "Reconstructed b_{T}", "p");
    fBT_true->SetLineColor(sixColourScheme[4]);
    fBT_true->SetLineStyle(2);
    fBT_true->Draw("SAME");
    legend_bT->AddEntry(fBT_true, "True b_{T}", "l");

    /*
    TPaveText* text_bT = new TPaveText(0.2, 0.7, 0.4, 0.9, "NDC");
    text_bT->AddText("ePIC Performance");
    text_bT->AddText("e+p, 10ex130p");
    text_bT->AddText("lAger 3.6.1");
    text_bT->AddText("DVMP J/#psi -> #mu#mu");
    text_bT->SetTextAlign(12);
    text_bT->SetFillStyle(0);
    text_bT->SetBorderSize(0);
    */

    legend_bT->Draw();
    //text_bT->Draw();
    C_bT->Update();

    C_bT->SaveAs("outputs/KinematicHistograms/18x275ep_t_bT.pdf");

}