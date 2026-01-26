#include <iostream>
#include <fstream>
#include <vector>
#include <random>
#include "Pythia8/Pythia.h"
#include "fastjet/ClusterSequence.hh"

using namespace Pythia8;
using namespace fastjet;

// Random number generator
std::mt19937 gen(42);

// Simple Gaussian smearing function
double smear(double value, double resolution) {
    std::normal_distribution<> gauss(0.0, resolution);
    return value + gauss(gen);
}

// Photon smearing
double smearPhotonPt(double pt) { return smear(pt, 0.01); }    // 1% pt resolution
double smearPhotonEta(double eta) { return smear(eta, 0.02); } // 0.02 eta resolution
double smearPhotonPhi(double phi) { return smear(phi, 0.02); } // 0.02 phi resolution

// Jet smearing
double smearJetPt(double pt) { return smear(pt, 0.10); }       // 10% pt resolution
double smearJetEta(double eta) { return smear(eta, 0.02); }    // 0.02 eta resolution
double smearJetPhi(double phi) { return smear(phi, 0.02); }    // 0.02 phi resolution

// Higgs mass smearing
double smearHiggsMass(double mh=125.0) { return smear(mh, 0.004); }

// Calculate diphoton invariant mass from smeared photons
double calcDiphotonMass(double pt1, double eta1, double phi1,
                        double pt2, double eta2, double phi2) {
    double coshDeltaEta = cosh(eta1 - eta2);
    double cosDeltaPhi = cos(phi1 - phi2);
    return sqrt(2 * pt1 * pt2 * (coshDeltaEta - cosDeltaPhi));
}

int main() {

    const int nEvents = 30000;

    Pythia pythia;

    // Setup proton-proton beams at 13 TeV
    pythia.readString("Beams:idA = 2212");
    pythia.readString("Beams:idB = 2212");
    pythia.readString("Beams:eCM = 13000.");

    // Enable Higgs production via gluon-gluon fusion
    pythia.readString("HiggsSM:gg2H = on");

    // Higgs decay: only H -> gamma gamma
    pythia.readString("25:onMode = off");       // turn off all decays
    pythia.readString("25:onIfMatch = 22 22");  // enable H->gamma gamma

    // Turn on parton showers, multiparton interactions, and QED radiation
    pythia.readString("PartonLevel:ISR = on");
    pythia.readString("PartonLevel:FSR = on");
    pythia.readString("PartonLevel:MPI = on");
    pythia.readString("TimeShower:QEDshowerByL = on");

    pythia.init();

    std::ofstream outFile("higgs_photons_jets.csv");
    outFile << "event,pt1,eta1,phi1,pt2,eta2,phi2,"
            << "HiggsMassRnd,mgg,nJets,"
            << "ptJet1,etaJet1,phiJet1,ptJet2,etaJet2,phiJet2\n";

    for (int iEvent = 0; iEvent < nEvents; ++iEvent) {

        if (!pythia.next()) continue;

        // Select final-state photons from Higgs decay
        std::vector<Particle> photons;
        for (int i=0; i<pythia.event.size(); ++i) {
            const Particle &p = pythia.event[i];
            if (p.id() != 22 || !p.isFinal()) continue;

            int mother = p.mother1();
            if (mother <= 0) continue;
            if (pythia.event[mother].id() != 25) continue;

            photons.push_back(p);
        }

        if (photons.size() != 2) continue;

        // Smear photon kinematics
        double pt1  = smearPhotonPt(photons[0].pT());
        double eta1 = smearPhotonEta(photons[0].eta());
        double phi1 = smearPhotonPhi(photons[0].phi());

        double pt2  = smearPhotonPt(photons[1].pT());
        double eta2 = smearPhotonEta(photons[1].eta());
        double phi2 = smearPhotonPhi(photons[1].phi());

        // Smear Higgs mass
        double mH_sampled = smearHiggsMass();

        // Calculate diphoton invariant mass using smeared photons
        double mgg = calcDiphotonMass(pt1, eta1, phi1, pt2, eta2, phi2);

        // Collect final-state particles for jet clustering (exclude photons and neutrinos)
        std::vector<PseudoJet> particles;
        for (int i=0; i<pythia.event.size(); ++i) {
            const Particle &p = pythia.event[i];
            if (!p.isFinal()) continue;
            if (abs(p.id()) == 22) continue;       // skip photons
            if (abs(p.id())==12 || abs(p.id())==14 || abs(p.id())==16) continue; // skip neutrinos
            particles.push_back(PseudoJet(p.px(), p.py(), p.pz(), p.e()));
        }

        // Cluster jets using anti-kt algorithm with R=0.4 and pt > 20 GeV
        double R = 0.4;
        JetDefinition jetDef(antikt_algorithm, R);
        ClusterSequence cs(particles, jetDef);
        std::vector<PseudoJet> jets = sorted_by_pt(cs.inclusive_jets(20.0));

        // Smear leading two jets if they exist
        int nJets = jets.size();
        double ptJet1=0, etaJet1=0, phiJet1=0;
        double ptJet2=0, etaJet2=0, phiJet2=0;

        if (jets.size() > 0) {
            ptJet1  = smearJetPt(jets[0].pt());
            etaJet1 = smearJetEta(jets[0].eta());
            phiJet1 = smearJetPhi(jets[0].phi());
        }
        if (jets.size() > 1) {
            ptJet2  = smearJetPt(jets[1].pt());
            etaJet2 = smearJetEta(jets[1].eta());
            phiJet2 = smearJetPhi(jets[1].phi());
        }

        // Write event information to CSV
        outFile << iEvent << ","
                << pt1 << "," << eta1 << "," << phi1 << ","
                << pt2 << "," << eta2 << "," << phi2 << ","
                << mH_sampled << "," << mgg << "," << nJets << ","
                << ptJet1 << "," << etaJet1 << "," << phiJet1 << ","
                << ptJet2 << "," << etaJet2 << "," << phiJet2
                << "\n";
    }

    outFile.close();
    pythia.stat();
    std::cout << "Finished generating " << nEvents << " events with photons and jets.\n";

    return 0;
}

