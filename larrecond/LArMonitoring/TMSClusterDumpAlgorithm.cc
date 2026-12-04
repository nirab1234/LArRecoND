/**
 *  @file   larrecond/LArMonitoring/TMSClusterDumpAlgorithm.cc
 *
 *  @brief  Implementation of the TMS cluster dump algorithm: writes every hit with its cluster, particle (PFO) and true particle
 *
 *  $Log: $
 */

#include "Pandora/AlgorithmHeaders.h"

#include "larpandoracontent/LArHelpers/LArPfoHelper.h"

#include "larrecond/LArMonitoring/TMSClusterDumpAlgorithm.h"

#include <cstdint>
#include <map>
#include <unordered_set>

using namespace pandora;

namespace lar_content
{

TMSClusterDumpAlgorithm::TMSClusterDumpAlgorithm() :
    m_fileName("TMSClusters.root"),
    m_treeName("hits"),
    m_eventNumber(0)
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

TMSClusterDumpAlgorithm::~TMSClusterDumpAlgorithm()
{
    PANDORA_MONITORING_API(SaveTree(this->GetPandora(), m_treeName, m_fileName, "UPDATE"));
}

//------------------------------------------------------------------------------------------------------------------------------------------

const MCParticle *TMSClusterDumpAlgorithm::GetMainMCParticle(const CaloHit *const pCaloHit, const std::unordered_set<const void *> &knownHits) const
{
    const CaloHit *pTruthHit(pCaloHit);

    // A 3D hit made by Pandora has the 2D hit it was made from as its parent address. Hits read from the input file
    // carry an integer hit counter there instead (TMSRecoEventInput), so only follow the address if it is a real hit.
    if (TPC_3D == pCaloHit->GetHitType() && pCaloHit->GetMCParticleWeightMap().empty() && pCaloHit->GetParentAddress() &&
        knownHits.count(pCaloHit->GetParentAddress()))
        pTruthHit = static_cast<const CaloHit *>(pCaloHit->GetParentAddress());

    try
    {
        return MCParticleHelper::GetMainMCParticle(pTruthHit);
    }
    catch (const StatusCodeException &)
    {
        return nullptr;
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode TMSClusterDumpAlgorithm::Run()
{
    // 1. Hit -> cluster index, over all cluster lists
    std::map<const CaloHit *, int> hitToCluster;
    int nClusters(0);

    for (const std::string &listName : m_clusterListNames)
    {
        const ClusterList *pClusterList(nullptr);

        if (STATUS_CODE_SUCCESS != PandoraContentApi::GetList(*this, listName, pClusterList) || !pClusterList)
            continue;

        for (const Cluster *const pCluster : *pClusterList)
        {
            CaloHitList caloHits;
            pCluster->GetOrderedCaloHitList().FillCaloHitList(caloHits);
            caloHits.insert(caloHits.end(), pCluster->GetIsolatedCaloHitList().begin(), pCluster->GetIsolatedCaloHitList().end());

            for (const CaloHit *const pCaloHit : caloHits)
                hitToCluster[pCaloHit] = nClusters;

            ++nClusters;
        }
    }

    // 2. Hit -> particle index (2D and 3D hits), and the particles' 3D hits
    std::map<const CaloHit *, int> hitToPfo;
    CaloHitList threeDHits;
    int nPfos(0);
    const PfoList *pPfoList(nullptr);

    if (!m_pfoListName.empty() && STATUS_CODE_SUCCESS == PandoraContentApi::GetList(*this, m_pfoListName, pPfoList) && pPfoList)
    {
        for (const ParticleFlowObject *const pPfo : *pPfoList)
        {
            CaloHitList pfoHits;
            LArPfoHelper::GetCaloHits(pPfo, TPC_VIEW_U, pfoHits);
            LArPfoHelper::GetCaloHits(pPfo, TPC_VIEW_V, pfoHits);

            CaloHitList pfoThreeDHits;
            LArPfoHelper::GetCaloHits(pPfo, TPC_3D, pfoThreeDHits);

            for (const CaloHit *const pCaloHit : pfoHits)
                hitToPfo[pCaloHit] = nPfos;

            for (const CaloHit *const pCaloHit : pfoThreeDHits)
            {
                hitToPfo[pCaloHit] = nPfos;
                threeDHits.push_back(pCaloHit);
            }

            ++nPfos;
        }
    }

    // 3. All 2D hits of the input lists, then the 3D hits
    CaloHitList allHits;

    for (const std::string &listName : m_caloHitListNames)
    {
        const CaloHitList *pCaloHitList(nullptr);

        if (STATUS_CODE_SUCCESS == PandoraContentApi::GetList(*this, listName, pCaloHitList) && pCaloHitList)
            allHits.insert(allHits.end(), pCaloHitList->begin(), pCaloHitList->end());
    }

    allHits.insert(allHits.end(), threeDHits.begin(), threeDHits.end());

    // Addresses of every hit we know about, used to check a parent address before following it
    std::unordered_set<const void *> knownHits;

    for (const CaloHit *const pCaloHit : allHits)
        knownHits.insert(pCaloHit);

    std::vector<int> view, layer, cluster, pfo, mcUid, mcPdg;
    std::vector<float> x, y, z, energy;

    for (const CaloHit *const pCaloHit : allHits)
    {
        const HitType hitType(pCaloHit->GetHitType());
        const MCParticle *const pMCParticle(this->GetMainMCParticle(pCaloHit, knownHits));
        const auto clusterIter(hitToCluster.find(pCaloHit));
        const auto pfoIter(hitToPfo.find(pCaloHit));

        view.push_back((TPC_VIEW_U == hitType) ? 0 : (TPC_VIEW_V == hitType) ? 1 : (TPC_VIEW_W == hitType) ? 2 : 3);
        x.push_back(pCaloHit->GetPositionVector().GetX());
        y.push_back(pCaloHit->GetPositionVector().GetY());
        z.push_back(pCaloHit->GetPositionVector().GetZ());
        energy.push_back(pCaloHit->GetInputEnergy());
        layer.push_back(static_cast<int>(pCaloHit->GetPseudoLayer()));
        cluster.push_back((hitToCluster.end() != clusterIter) ? clusterIter->second : -1);
        pfo.push_back((hitToPfo.end() != pfoIter) ? pfoIter->second : -1);
        mcUid.push_back(pMCParticle ? static_cast<int>(reinterpret_cast<std::uintptr_t>(pMCParticle->GetUid())) : 0);
        mcPdg.push_back(pMCParticle ? pMCParticle->GetParticleId() : 0);
    }

    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "event", m_eventNumber));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "nClusters", nClusters));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "nPfos", nPfos));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "view", &view));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "x", &x));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "y", &y));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "z", &z));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "energy", &energy));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "layer", &layer));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "cluster", &cluster));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "pfo", &pfo));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "mcUid", &mcUid));
    PANDORA_MONITORING_API(SetTreeVariable(this->GetPandora(), m_treeName, "mcPdg", &mcPdg));
    PANDORA_MONITORING_API(FillTree(this->GetPandora(), m_treeName));

    ++m_eventNumber;
    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode TMSClusterDumpAlgorithm::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadVectorOfValues(xmlHandle, "CaloHitListNames", m_caloHitListNames));
    PANDORA_RETURN_RESULT_IF(STATUS_CODE_SUCCESS, !=, XmlHelper::ReadVectorOfValues(xmlHandle, "ClusterListNames", m_clusterListNames));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "PfoListName", m_pfoListName));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "FileName", m_fileName));
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "TreeName", m_treeName));

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_content
