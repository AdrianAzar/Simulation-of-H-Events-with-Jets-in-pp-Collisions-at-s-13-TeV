#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TMath.h>
#include <TLegend.h>
#include <TLatex.h>
#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
//In my linux env, I used gedit. No need for most of these #

// Diphoton mass calculation
double calcMass(double pt1,double eta1,double phi1,double pt2,double eta2,double phi2){
    double px1 = pt1*cos(phi1), py1 = pt1*sin(phi1), pz1 = pt1*sinh(eta1), E1 = pt1*cosh(eta1);
    double px2 = pt2*cos(phi2), py2 = pt2*sin(phi2), pz2 = pt2*sinh(eta2), E2 = pt2*cosh(eta2);
    double px = px1+px2, py = py1+py2, pz = pz1+pz2, E = E1+E2;
    double mass2 = E*E - (px*px + py*py + pz*pz);
    return (mass2>0)? sqrt(mass2) : 0;
}

// Draw histogram with error bars and  Gaussian fit
void DrawHist(TH1D* h,const char* xlabel,const char* title,const char* filename,bool fitMass=false){
    TCanvas* c = new TCanvas("c","c",900,700);
    c->SetGrid();
    c->SetLeftMargin(0.12); c->SetBottomMargin(0.12);
    c->SetRightMargin(0.05); c->SetTopMargin(0.08);

    h->SetMarkerStyle(20);
    h->SetMarkerColor(kBlack);
    h->SetLineColor(kBlue);
    h->SetFillColorAlpha(kCyan,0.3); // shaded bars
    h->SetStats(0);
    h->GetXaxis()->SetTitle(xlabel);
    h->GetYaxis()->SetTitle("Events");
    h->SetTitle(title);

    // Draw with error bars
    h->Draw("E2");

    TF1* gausFit = nullptr;
    double mu=0, sigma=0, chi2ndf=0;
    if(fitMass){
        gausFit = new TF1("gausFit","gaus",h->GetXaxis()->GetXmin(),h->GetXaxis()->GetXmax());
        h->Fit(gausFit,"RQ");
        mu = gausFit->GetParameter(1);
        sigma = gausFit->GetParameter(2);
        chi2ndf = gausFit->GetNDF()>0 ? gausFit->GetChisquare()/gausFit->GetNDF() : 0;
        gausFit->SetLineColor(kRed);
        gausFit->SetLineWidth(2);
        gausFit->Draw("same");
    }

    // Legend
    TLegend leg(0.55,0.7,0.88,0.88);
    leg.AddEntry(h,"Simulated Data","fpe");
    if(fitMass){
        leg.AddEntry(gausFit,"Gaussian Fit","l");
        leg.AddEntry((TObject*)0,Form("Mean = %.2f GeV",mu),"");
        leg.AddEntry((TObject*)0,Form("#sigma = %.2f GeV",sigma),"");
        leg.AddEntry((TObject*)0,Form("#chi^{2}/ndf = %.2f",chi2ndf),"");
    }
    leg.Draw();

    
    TLatex txt;
    txt.SetNDC(); txt.SetTextSize(0.04);
    txt.DrawLatex(0.12,0.92,"#bf{#sqrt{s} = 13 TeV, pp collisions}");

    c->SetTickx(1); c->SetTicky(1);
    c->SaveAs(filename);
    delete c;
}


// Main function

void Higgs2P(){
    std::ifstream file("/home/adrian/pythia8316/higgs_photons_jets.csv");
    if(!file.is_open()){ std::cerr<<"Cannot open CSV file\n"; return; }

    std::string line;
    std::getline(file,line); // skip header

    TFile outFile("higgs_mass_only.root","RECREATE");
    TTree tree("HiggsTree","Higgs Mass Analysis");

    double pt1,eta1,phi1,pt2,eta2,phi2,M_h;
    tree.Branch("pt1",&pt1); tree.Branch("eta1",&eta1); tree.Branch("phi1",&phi1);
    tree.Branch("pt2",&pt2); tree.Branch("eta2",&eta2); tree.Branch("phi2",&phi2);
    tree.Branch("M_h",&M_h);

    TH1D* h_Mh = new TH1D("h_Mh","Higgs Boson Mass;M_{H} [GeV];Events",80,110,140);

    while(std::getline(file,line)){
        if(line.empty()) continue;
        sscanf(line.c_str(),"%*d,%lf,%lf,%lf,%lf,%lf,%lf",
               &pt1,&eta1,&phi1,&pt2,&eta2,&phi2);
        M_h = calcMass(pt1,eta1,phi1,pt2,eta2,phi2);
        tree.Fill();
        h_Mh->Fill(M_h);
    }

    file.close();
    tree.Write();
    h_Mh->Write();

    DrawHist(h_Mh,"M_{H} [GeV]","Higgs Boson Mass","HiggsMass.png",true);

    outFile.Close();
    std::cout<<"Higgs mass analysis complete. ROOT file saved.\n";
}

