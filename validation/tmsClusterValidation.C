// tmsClusterValidation.C
//
// Scores Pandora's own clusters against the truth, from the tree written by LArTMSClusterDump: 3D clusters (TMSRECOTRACK)
// or 2D clusters (TMSRECO, views U and V). A true particle is scored separately in each view it has hits in, because
// 2D clusters hold one view only (a muon with U and V hits is one particle in U and one in V).
// Same definitions as the offline replay used in the talk:
//   purity       (per cluster)  = hits of its main true particle / all its hits     -> averaged hit-weighted
//   completeness (per particle) = its hits in its largest cluster / all its hits   -> averaged over particles
//   one cluster  (per particle) = all its hits in a single cluster                 -> fraction of particles
//   only true particles with >= 10 hits in the event are scored.
// Also checks the pseudolayers (TMS plugin: one per plane, from 1000) and writes every hit to a CSV for plots.
//
// Run from the folder with the ROOT file:
//   root -l -b -q 'tmsClusterValidation.C("TMSClusters_3D.root")'
//   root -l -b -q 'tmsClusterValidation.C("TMSClusters_2D.root", "tms_clusters_2D.csv")'

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "TFile.h"
#include "TTree.h"

void tmsClusterValidation(const char *fileName = "TMSClusters_3D.root", const char *csvName = "tms_clusters_3D.csv", const int minHits = 10)
{
    TFile *pFile = TFile::Open(fileName);
    if (!pFile || pFile->IsZombie()) { std::cout << "Cannot open " << fileName << std::endl; return; }
    TTree *pTree = dynamic_cast<TTree *>(pFile->Get("hits"));
    if (!pTree) { std::cout << "No tree 'hits' in " << fileName << std::endl; return; }

    int event(0), nClusters(0);
    std::vector<int> *pCluster(nullptr), *pMcUid(nullptr), *pMcPdg(nullptr), *pLayer(nullptr), *pView(nullptr);
    std::vector<float> *pX(nullptr), *pY(nullptr), *pZ(nullptr), *pEnergy(nullptr);
    pTree->SetBranchAddress("event", &event);
    pTree->SetBranchAddress("nClusters", &nClusters);
    pTree->SetBranchAddress("cluster", &pCluster);
    pTree->SetBranchAddress("mcUid", &pMcUid);
    pTree->SetBranchAddress("mcPdg", &pMcPdg);
    pTree->SetBranchAddress("layer", &pLayer);
    pTree->SetBranchAddress("view", &pView);
    pTree->SetBranchAddress("x", &pX);
    pTree->SetBranchAddress("y", &pY);
    pTree->SetBranchAddress("z", &pZ);
    pTree->SetBranchAddress("energy", &pEnergy);

    std::ofstream csv(csvName);
    csv << "entry,event,x,y,z,energy,layer,cluster,mcUid,mcPdg,view\n";

    long long nHits(0), nUnclustered(0), nNoTruth(0), nClustersTotal(0), nParticles(0), nOneCluster(0), nPieces(0);
    double purityHits(0.), clusteredHits(0.), completenessSum(0.);
    int minLayer(1 << 30), maxLayer(-1);
    std::map<int, int> piecesHistogram;
    std::map<int, long long> viewHits, viewParticles, viewOneCluster; // per view (0 U, 1 V, 3 3D)
    std::map<int, double> viewCompleteness, viewPurityHits, viewClusteredHits;

    for (long long entry = 0; entry < pTree->GetEntries(); ++entry)
    {
        pTree->GetEntry(entry);
        const std::size_t n(pCluster->size());
        nHits += n;
        nClustersTotal += nClusters;

        std::map<int, std::map<int, int>> clusterToParticleHits;                  // cluster -> (particle -> hits)
        std::map<std::pair<int, int>, std::map<int, int>> particleToClusterHits;  // (particle, view) -> (cluster -> hits)
        std::map<int, int> clusterView;                                            // cluster -> its view

        for (std::size_t i = 0; i < n; ++i)
        {
            const int cluster(pCluster->at(i)), uid(pMcUid->at(i)), view(pView->at(i));
            ++viewHits[view];
            minLayer = std::min(minLayer, pLayer->at(i));
            maxLayer = std::max(maxLayer, pLayer->at(i));
            if (cluster < 0) ++nUnclustered;
            if (0 == uid) ++nNoTruth;
            if (cluster >= 0) { ++clusterToParticleHits[cluster][uid]; clusterView[cluster] = view; }
            if (0 != uid) ++particleToClusterHits[std::make_pair(uid, view)][cluster];

            csv << entry << "," << event << "," << pX->at(i) << "," << pY->at(i) << "," << pZ->at(i) << "," << pEnergy->at(i) << ","
                << pLayer->at(i) << "," << cluster << "," << uid << "," << pMcPdg->at(i) << "," << view << "\n";
        }

        for (const auto &clusterEntry : clusterToParticleHits)
        {
            int total(0), best(0);
            for (const auto &particleEntry : clusterEntry.second) { total += particleEntry.second; best = std::max(best, particleEntry.second); }
            purityHits += best;
            clusteredHits += total;
            viewPurityHits[clusterView[clusterEntry.first]] += best;
            viewClusteredHits[clusterView[clusterEntry.first]] += total;
        }

        for (const auto &particleEntry : particleToClusterHits)
        {
            int total(0), best(0);
            for (const auto &clusterHits : particleEntry.second) { total += clusterHits.second; best = std::max(best, clusterHits.second); }
            if (total < minHits) continue;
            const int pieces(static_cast<int>(particleEntry.second.size()));
            ++nParticles;
            nPieces += pieces;
            completenessSum += static_cast<double>(best) / total;
            if (1 == pieces) ++nOneCluster;
            ++piecesHistogram[std::min(pieces, 4)];
            const int view(particleEntry.first.second);
            ++viewParticles[view];
            viewCompleteness[view] += static_cast<double>(best) / total;
            if (1 == pieces) ++viewOneCluster[view];
        }
    }

    std::cout << "\n==== Pandora clusters vs truth (" << fileName << ") ====" << std::endl;
    std::cout << "events                 " << pTree->GetEntries() << std::endl;
    std::cout << "hits                   " << nHits << "   (not in any cluster: " << nUnclustered << ", without truth: " << nNoTruth << ")" << std::endl;
    std::cout << "clusters               " << nClustersTotal << std::endl;
    std::cout << "pseudolayers           " << minLayer << " to " << maxLayer << "   (TMS plugin: 1000 to 1081 expected)" << std::endl;
    std::cout << "purity (hit-weighted)  " << (clusteredHits > 0 ? purityHits / clusteredHits : 0.) << std::endl;
    std::cout << "particles >= " << minHits << " hits   " << nParticles << std::endl;
    if (nParticles > 0)
    {
        std::cout << "completeness (mean)    " << completenessSum / nParticles << std::endl;
        std::cout << "one cluster            " << static_cast<double>(nOneCluster) / nParticles << std::endl;
        std::cout << "pieces per particle    " << static_cast<double>(nPieces) / nParticles << std::endl;
        std::cout << "split into 1/2/3/4+    ";
        for (int k = 1; k <= 4; ++k) std::cout << piecesHistogram[k] << (k < 4 ? " / " : "\n");
    }
    if (viewHits.size() > 1 || (1 == viewHits.size() && 3 != viewHits.begin()->first))
    {
        std::cout << "per view (particle = one true particle in one view):" << std::endl;
        for (const auto &viewEntry : viewHits)
        {
            const int view(viewEntry.first);
            const long long nP(viewParticles[view]);
            std::cout << "  view " << (0 == view ? "U" : 1 == view ? "V" : 3 == view ? "3D" : "?") << ": hits " << viewEntry.second
                      << ", purity " << (viewClusteredHits[view] > 0 ? viewPurityHits[view] / viewClusteredHits[view] : 0.)
                      << ", particles >= " << minHits << " hits " << nP;
            if (nP > 0)
                std::cout << ", completeness " << viewCompleteness[view] / nP << ", one cluster " << static_cast<double>(viewOneCluster[view]) / nP;
            std::cout << std::endl;
        }
    }
    std::cout << "per-hit table written to " << csvName << std::endl;
}
