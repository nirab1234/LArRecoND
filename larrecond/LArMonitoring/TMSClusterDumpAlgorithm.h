/**
 *  @file   larrecond/LArMonitoring/TMSClusterDumpAlgorithm.h
 *
 *  @brief  Header file for the TMS cluster dump algorithm: writes every hit with its cluster, particle (PFO) and true particle
 *
 *  $Log: $
 */
#ifndef LAR_TMS_CLUSTER_DUMP_ALGORITHM_H
#define LAR_TMS_CLUSTER_DUMP_ALGORITHM_H 1

#include "Pandora/Algorithm.h"

#include <string>
#include <unordered_set>
#include <vector>

namespace lar_content
{

/**
 *  @brief  TMSClusterDumpAlgorithm class
 *
 *  One tree entry per event. For each hit (the 2D hits of the input hit lists, and the 3D hits of the particles) it stores:
 *  view (0 = U: x-measuring bars, 1 = V: y-measuring bars, 3 = 3D), Pandora position, energy, pseudo layer, the index of its
 *  2D cluster (-1 if unclustered), of its particle (-1 if in none), and its main true particle (uid and PDG; uid 0 = no truth).
 *  The cluster index counts over all input cluster lists, so it is unique in an event.
 *
 *  tmsClusterValidation.C computes the per-particle purity and completeness from this tree.
 */
class TMSClusterDumpAlgorithm : public pandora::Algorithm
{
public:
    TMSClusterDumpAlgorithm();
    ~TMSClusterDumpAlgorithm();

private:
    pandora::StatusCode Run();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

    /**
     *  @brief  The main true particle of a hit: the 3D hits made by Pandora carry no truth, so use the 2D hit they came from
     */
    const pandora::MCParticle *GetMainMCParticle(const pandora::CaloHit *const pCaloHit, const std::unordered_set<const void *> &knownHits) const;

    pandora::StringVector m_caloHitListNames; ///< The 2D hit lists to write (all hits, clustered or not)
    pandora::StringVector m_clusterListNames; ///< The 2D cluster lists
    std::string m_pfoListName;                ///< The particle list (optional)
    std::string m_fileName;                   ///< The output file
    std::string m_treeName;                   ///< The output tree
    int m_eventNumber;                        ///< The event counter
};

} // namespace lar_content

#endif // #ifndef LAR_TMS_CLUSTER_DUMP_ALGORITHM_H
