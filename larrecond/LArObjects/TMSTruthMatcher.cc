/**
 *  @file   larrecond/LArObjects/TMSTruthMatcher.cc
 *
 *  @brief  Implementation of the TMS truth matcher: the MC particles of a dune-tms TMSRECO file and the hit -> MC links
 *
 *  $Log: $
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>

#include "Api/PandoraApi.h"

#include "larpandoracontent/LArObjects/LArMCParticle.h"

#include "larrecond/LArHelpers/NDNuanceHelper.h"
#include "larrecond/LArObjects/TMSTruthMatcher.h"

#include "TFile.h"
#include "TTree.h"

namespace
{
// PDG code given to an interaction's MC neutrino when Truth_Info has no entry for it (FHC beam: numu).
const int kFallbackNeutrinoPDG{14};

/**
 *  @brief  Detector coordinates -> Pandora coordinates: Pandora (x, y, z) = TMS (x, y, z), scaled to cm (or GeV)
 */
pandora::CartesianVector ToPandoraFrame(const float detX, const float detY, const float detZ, const float scale)
{
    return pandora::CartesianVector(detX * scale, detY * scale, detZ * scale);
}

/**
 *  @brief  Turn an integer key into a Pandora "parent address" (Pandora only uses it as a unique key)
 */
const void *ToAddress(const std::uintptr_t key)
{
    return reinterpret_cast<const void *>(key);
}

/**
 *  @brief  Connect a branch, reporting (not throwing) when it is missing
 */
template <typename T>
bool ConnectBranch(TTree *const pTree, const char *const name, T *const pAddress)
{
    if (!pTree->GetBranch(name))
    {
        std::cout << "TMSTruthMatcher: tree " << pTree->GetName() << " has no branch " << name << std::endl;
        return false;
    }

    pTree->SetBranchStatus(name, 1);
    return (pTree->SetBranchAddress(name, pAddress) >= 0);
}
} // namespace

namespace lar_nd_reco
{

TMSTruthMatcher::TMSTruthMatcher(TFile *pFile, TTree *pInputTree, const int maxHitsPerEntry, const pandora::Pandora *pPandora,
    const pandora::Pandora *pMainPandora, const float lengthScale, const float energyScale) :
    m_pPandora{pPandora},
    m_pMainPandora{pMainPandora},
    m_lengthScale{lengthScale},
    m_energyScale{energyScale},
    m_isAvailable{false},
    m_hitTruth{std::make_unique<HitTruthBuffers>()},
    m_pTruthTree{nullptr},
    m_truth{std::make_unique<TruthBuffers>()},
    m_spillToTruthEntry{},
    m_neutrinoInfo{}
{
    if (!pFile || !pInputTree)
    {
        std::cout << "TMSTruthMatcher: no input file or tree, no MC particles or hit-MC links will be made" << std::endl;
        return;
    }

    // 1. Per-RecoHit truth: the hit's main contributing true particle, in the input tree itself
    const std::size_t nMax(static_cast<std::size_t>(std::max(1, maxHitsPerEntry)));
    HitTruthBuffers &hitTruth(*m_hitTruth);
    hitTruth.m_primaryParticleIndex.resize(nMax);
    hitTruth.m_primaryTrackId.resize(nMax);
    hitTruth.m_primaryVertexGlobalId.resize(nMax);
    hitTruth.m_primaryTrueEnergy.resize(nMax);
    hitTruth.m_otherTrueEnergy.resize(nMax);

    const bool hasHitTruth(ConnectBranch(pInputTree, "RecoHitPrimaryParticleIndex", hitTruth.m_primaryParticleIndex.data()) &&
        ConnectBranch(pInputTree, "RecoHitPrimaryTrackId", hitTruth.m_primaryTrackId.data()) &&
        ConnectBranch(pInputTree, "RecoHitPrimaryVertexGlobalId", hitTruth.m_primaryVertexGlobalId.data()) &&
        ConnectBranch(pInputTree, "RecoHitPrimaryTrueEnergy", hitTruth.m_primaryTrueEnergy.data()) &&
        ConnectBranch(pInputTree, "RecoHitOtherTrueEnergy", hitTruth.m_otherTrueEnergy.data()));

    if (!hasHitTruth)
    {
        std::cout << "TMSTruthMatcher: per-hit truth branches missing, no MC particles or hit-MC links will be made" << std::endl;
        return;
    }

    // 2. The true particles and neutrinos
    m_isAvailable = this->SetUpTruthTrees(pFile);
}

//------------------------------------------------------------------------------------------------------------------------------------------

TMSTruthMatcher::~TMSTruthMatcher()
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool TMSTruthMatcher::IsAvailable() const
{
    return m_isAvailable;
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool TMSTruthMatcher::SetUpTruthTrees(TFile *pFile)
{
    m_pTruthTree = dynamic_cast<TTree *>(pFile->Get("Truth_Spill"));

    if (!m_pTruthTree)
    {
        std::cout << "TMSTruthMatcher: no Truth_Spill tree, no MC particles or hit-MC links will be made" << std::endl;
        return false;
    }

    TruthBuffers &truth(*m_truth);

    // 1. Which Truth_Spill entry holds which spill
    m_pTruthTree->SetBranchStatus("*", 0);
    ConnectBranch(m_pTruthTree, "SpillNo", &truth.m_spillNo);
    ConnectBranch(m_pTruthTree, "nTrueParticles", &truth.m_nTrueParticles);

    for (long long entry = 0; entry < m_pTruthTree->GetEntries(); ++entry)
    {
        m_pTruthTree->GetEntry(entry);

        if (!m_spillToTruthEntry.emplace(truth.m_spillNo, entry).second)
            std::cout << "TMSTruthMatcher: spill " << truth.m_spillNo << " appears twice in Truth_Spill, using its first entry" << std::endl;
    }

    // 2. Size the particle buffers to the largest spill, then connect the branches
    const std::size_t nMax(static_cast<std::size_t>(std::max(1, static_cast<int>(m_pTruthTree->GetMaximum("nTrueParticles")))));
    truth.m_trackId.resize(nMax);
    truth.m_parent.resize(nMax);
    truth.m_pdg.resize(nMax);
    truth.m_vertexGlobalId.resize(nMax);
    truth.m_isPrimary = std::make_unique<bool[]>(nMax);
    truth.m_visibleEnergy.resize(nMax);
    truth.m_birthPosition.resize(4 * nMax);
    truth.m_birthMomentum.resize(4 * nMax);
    truth.m_deathPosition.resize(4 * nMax);
    truth.m_deathMomentum.resize(4 * nMax);

    const bool connected(ConnectBranch(m_pTruthTree, "TrackId", truth.m_trackId.data()) &&
        ConnectBranch(m_pTruthTree, "Parent", truth.m_parent.data()) && ConnectBranch(m_pTruthTree, "PDG", truth.m_pdg.data()) &&
        ConnectBranch(m_pTruthTree, "VertexGlobalID", truth.m_vertexGlobalId.data()) &&
        ConnectBranch(m_pTruthTree, "IsPrimary", truth.m_isPrimary.get()) &&
        ConnectBranch(m_pTruthTree, "TrueVisibleEnergy", truth.m_visibleEnergy.data()) &&
        ConnectBranch(m_pTruthTree, "BirthPosition", truth.m_birthPosition.data()) &&
        ConnectBranch(m_pTruthTree, "BirthMomentum", truth.m_birthMomentum.data()) &&
        ConnectBranch(m_pTruthTree, "DeathPosition", truth.m_deathPosition.data()) &&
        ConnectBranch(m_pTruthTree, "DeathMomentum", truth.m_deathMomentum.data()));

    if (!connected)
    {
        std::cout << "TMSTruthMatcher: Truth_Spill is missing branches, no MC particles or hit-MC links will be made" << std::endl;
        m_pTruthTree = nullptr;
        return false;
    }

    std::cout << "TMSTruthMatcher: Truth_Spill has " << m_spillToTruthEntry.size() << " spills, max " << nMax << " true particles per spill"
              << std::endl;

    // 3. Neutrino details per interaction. Truth_Info has one entry per dune-tms slice, describing the interaction that
    //    put the most energy in that slice. Interactions that dominate no slice get a placeholder neutrino later.
    TTree *const pInfoTree(dynamic_cast<TTree *>(pFile->Get("Truth_Info")));

    if (!pInfoTree)
    {
        std::cout << "TMSTruthMatcher: no Truth_Info tree, all MC neutrinos will be placeholders" << std::endl;
        return true;
    }

    long long vertexGlobalId(-1);
    NeutrinoInfo info;
    std::string *pInteraction(nullptr); // ROOT allocates the string for a std::string branch

    pInfoTree->SetBranchStatus("*", 0);
    const bool infoConnected(ConnectBranch(pInfoTree, "VertexGlobalIDOfMostEnergyInEvent", &vertexGlobalId) &&
        ConnectBranch(pInfoTree, "NeutrinoPDG", &info.m_pdg) && ConnectBranch(pInfoTree, "NeutrinoP4", info.m_p4) &&
        ConnectBranch(pInfoTree, "NeutrinoX4", info.m_x4) && ConnectBranch(pInfoTree, "IsCC", &info.m_isCC) &&
        ConnectBranch(pInfoTree, "Interaction", &pInteraction));

    if (infoConnected)
    {
        for (long long entry = 0; entry < pInfoTree->GetEntries(); ++entry)
        {
            pInfoTree->GetEntry(entry);

            if (vertexGlobalId < 0)
                continue;

            info.m_interaction = pInteraction ? *pInteraction : std::string();
            m_neutrinoInfo.emplace(vertexGlobalId, info); // several slices can share an interaction: keep the first
        }
    }
    else
    {
        std::cout << "TMSTruthMatcher: Truth_Info is missing branches, all MC neutrinos will be placeholders" << std::endl;
    }

    // The branch addresses point to local variables: disconnect them before they go out of scope
    pInfoTree->ResetBranchAddresses();
    delete pInteraction;

    std::cout << "TMSTruthMatcher: Truth_Info gives neutrino details for " << m_neutrinoInfo.size() << " interactions" << std::endl;
    return true;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSTruthMatcher::CreateMCParticles(const int spillNo)
{
    TruthBuffers &truth(*m_truth);
    truth.m_loaded = false;
    truth.m_nLoaded = 0;
    truth.m_created.clear();

    if (!m_isAvailable)
        return;

    const auto truthIter(m_spillToTruthEntry.find(spillNo));

    if (m_spillToTruthEntry.end() == truthIter)
    {
        std::cout << "TMSTruthMatcher: spill " << spillNo << " has no Truth_Spill entry, no MC particles" << std::endl;
        return;
    }

    m_pTruthTree->GetEntry(truthIter->second);

    const int nParticles(truth.m_nTrueParticles);
    truth.m_loaded = true;
    truth.m_nLoaded = nParticles;
    truth.m_created.assign(static_cast<std::size_t>(std::max(0, nParticles)), 0);

    lar_content::LArMCParticleFactory mcParticleFactory;

    // 1. Index the particles by (interaction, TrackId), for the parent look-up. TrackId alone repeats between interactions.
    std::map<std::pair<long long, int>, int> keyToRow;
    std::map<long long, int> vertexToFirstRow;

    for (int i = 0; i < nParticles; ++i)
    {
        keyToRow.emplace(std::make_pair(truth.m_vertexGlobalId.at(i), truth.m_trackId.at(i)), i);
        vertexToFirstRow.emplace(truth.m_vertexGlobalId.at(i), i);
    }

    // 2. One MC neutrino per interaction. Addresses nParticles + 1, nParticles + 2, ... cannot clash with the particles (1..nParticles).
    std::map<long long, std::uintptr_t> vertexToNeutrinoAddress;
    std::map<long long, int> vertexToNuanceCode;
    std::map<long long, bool> vertexToIsCC;
    std::uintptr_t nextNeutrinoAddress(static_cast<std::uintptr_t>(nParticles) + 1);
    int nPlaceholderNeutrinos(0);

    for (const auto &vertexAndRow : vertexToFirstRow)
    {
        const long long vertexGlobalId(vertexAndRow.first);
        const int firstRow(vertexAndRow.second);
        const auto infoIter(m_neutrinoInfo.find(vertexGlobalId));
        const bool hasInfo(m_neutrinoInfo.end() != infoIter);

        lar_content::LArMCParticleParameters nuParameters;

        if (hasInfo)
        {
            const NeutrinoInfo &info(infoIter->second);
            const pandora::CartesianVector nuVertex(ToPandoraFrame(info.m_x4[0], info.m_x4[1], info.m_x4[2], m_lengthScale));
            nuParameters.m_particleId = info.m_pdg;
            nuParameters.m_energy = info.m_p4[3] * m_energyScale;
            nuParameters.m_momentum = ToPandoraFrame(info.m_p4[0], info.m_p4[1], info.m_p4[2], m_energyScale);
            nuParameters.m_vertex = nuVertex;
            nuParameters.m_endpoint = nuVertex;
            nuParameters.m_nuanceCode = GetNuanceCode(info.m_interaction);
            nuParameters.m_isCC = info.m_isCC;
        }
        else
        {
            // Placeholder: no neutrino record for this interaction. Put it where the interaction's first particle starts.
            const float *const birth(&truth.m_birthPosition.at(4 * firstRow));
            const pandora::CartesianVector nuVertex(ToPandoraFrame(birth[0], birth[1], birth[2], m_lengthScale));
            nuParameters.m_particleId = kFallbackNeutrinoPDG;
            nuParameters.m_energy = 0.f;
            nuParameters.m_momentum = pandora::CartesianVector(0.f, 0.f, 0.f);
            nuParameters.m_vertex = nuVertex;
            nuParameters.m_endpoint = nuVertex;
            nuParameters.m_nuanceCode = 0;
            nuParameters.m_isCC = false;
            ++nPlaceholderNeutrinos;
        }

        // ATTN: LArMCParticle reads every one of these fields; an unset field throws STATUS_CODE_NOT_INITIALIZED
        nuParameters.m_process = lar_content::MC_PROC_INCIDENT_NU;
        nuParameters.m_visibleEnergy = 0.f;
        nuParameters.m_endDirection = pandora::CartesianVector(0.f, 0.f, 0.f);
        nuParameters.m_nTrajPoints = 0;
        nuParameters.m_mcParticleType = pandora::MC_3D;
        nuParameters.m_pParentAddress = ToAddress(nextNeutrinoAddress);

        try
        {
            PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, PandoraApi::MCParticle::Create(*m_pPandora, nuParameters, mcParticleFactory));
            vertexToNeutrinoAddress[vertexGlobalId] = nextNeutrinoAddress;
            vertexToNuanceCode[vertexGlobalId] = nuParameters.m_nuanceCode.Get();
            vertexToIsCC[vertexGlobalId] = nuParameters.m_isCC.Get();
        }
        catch (const pandora::StatusCodeException &)
        {
            std::cout << "TMSTruthMatcher: unable to create MC neutrino for interaction " << vertexGlobalId << std::endl;
        }

        ++nextNeutrinoAddress;
    }

    // 3. The true particles, address = row + 1
    int nFailed(0);

    for (int i = 0; i < nParticles; ++i)
    {
        const float *const birthPos(&truth.m_birthPosition.at(4 * i));
        const float *const birthMom(&truth.m_birthMomentum.at(4 * i));
        const float *const deathPos(&truth.m_deathPosition.at(4 * i));
        const float *const deathMom(&truth.m_deathMomentum.at(4 * i));
        const long long vertexGlobalId(truth.m_vertexGlobalId.at(i));

        const pandora::CartesianVector endMomentum(ToPandoraFrame(deathMom[0], deathMom[1], deathMom[2], 1.f));
        const bool hasEndMomentum(endMomentum.GetMagnitudeSquared() > std::numeric_limits<float>::epsilon());

        lar_content::LArMCParticleParameters parameters;
        parameters.m_particleId = truth.m_pdg.at(i);
        parameters.m_energy = birthMom[3] * m_energyScale;
        parameters.m_momentum = ToPandoraFrame(birthMom[0], birthMom[1], birthMom[2], m_energyScale);
        parameters.m_vertex = ToPandoraFrame(birthPos[0], birthPos[1], birthPos[2], m_lengthScale);
        parameters.m_endpoint = ToPandoraFrame(deathPos[0], deathPos[1], deathPos[2], m_lengthScale);
        parameters.m_nuanceCode = vertexToNuanceCode.count(vertexGlobalId) ? vertexToNuanceCode.at(vertexGlobalId) : 0;
        parameters.m_isCC = vertexToIsCC.count(vertexGlobalId) ? vertexToIsCC.at(vertexGlobalId) : false;
        parameters.m_process = truth.m_isPrimary[i] ? lar_content::MC_PROC_PRIMARY : lar_content::MC_PROC_UNKNOWN;
        parameters.m_visibleEnergy = truth.m_visibleEnergy.at(i) * m_energyScale;
        parameters.m_endDirection = hasEndMomentum ? endMomentum.GetUnitVector() : pandora::CartesianVector(0.f, 0.f, 0.f);
        parameters.m_nTrajPoints = 0;
        parameters.m_mcParticleType = pandora::MC_3D;
        parameters.m_pParentAddress = ToAddress(static_cast<std::uintptr_t>(i) + 1);

        try
        {
            PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, PandoraApi::MCParticle::Create(*m_pPandora, parameters, mcParticleFactory));
            truth.m_created.at(i) = 1;
        }
        catch (const pandora::StatusCodeException &)
        {
            ++nFailed;
        }
    }

    // 4. Parent -> daughter links, now that every particle exists. Primaries hang from their interaction's neutrino;
    //    the others from the particle with TrackId == Parent in the same interaction.
    int nToNeutrino(0), nToParticle(0), nOrphans(0);

    for (int i = 0; i < nParticles; ++i)
    {
        if (!truth.m_created.at(i))
            continue;

        const long long vertexGlobalId(truth.m_vertexGlobalId.at(i));
        std::uintptr_t parentAddress(0);

        if (truth.m_isPrimary[i])
        {
            const auto nuIter(vertexToNeutrinoAddress.find(vertexGlobalId));
            if (vertexToNeutrinoAddress.end() != nuIter)
            {
                parentAddress = nuIter->second;
                ++nToNeutrino;
            }
        }
        else
        {
            const auto parentIter(keyToRow.find(std::make_pair(vertexGlobalId, truth.m_parent.at(i))));
            if (keyToRow.end() != parentIter && truth.m_created.at(parentIter->second))
            {
                parentAddress = static_cast<std::uintptr_t>(parentIter->second) + 1;
                ++nToParticle;
            }
        }

        // A parent dune-tms did not save ("forgotten" particles) leaves the daughter without a parent: it is not made a primary
        if (0 == parentAddress)
        {
            ++nOrphans;
            continue;
        }

        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
            PandoraApi::SetMCParentDaughterRelationship(*m_pPandora, ToAddress(parentAddress), ToAddress(static_cast<std::uintptr_t>(i) + 1)));
    }

    std::cout << "TMSTruthMatcher: spill " << spillNo << ": " << vertexToFirstRow.size() << " interactions (" << nPlaceholderNeutrinos
              << " placeholder neutrinos), " << (nParticles - nFailed) << "/" << nParticles << " MC particles; parents: " << nToNeutrino
              << " neutrino, " << nToParticle << " particle, " << nOrphans << " none" << std::endl;
}

//------------------------------------------------------------------------------------------------------------------------------------------

TMSTruthMatcher::LinkResult TMSTruthMatcher::LinkHit(const int iRecoHit, const int hitAddress) const
{
    const HitTruthBuffers &hitTruth(*m_hitTruth);
    const TruthBuffers &truth(*m_truth);

    if (!m_isAvailable || !truth.m_loaded || iRecoHit < 0 || iRecoHit >= static_cast<int>(hitTruth.m_primaryParticleIndex.size()))
        return LinkResult::NO_TRUTH;

    // The truth of the RecoHit: its main contributing particle, a row of this spill's Truth_Spill entry
    const int particleIndex(hitTruth.m_primaryParticleIndex.at(iRecoHit));

    if (particleIndex < 0 || particleIndex >= truth.m_nLoaded || !truth.m_created.at(particleIndex))
        return LinkResult::NO_TRUTH;

    // Cross-check: the row must be the same particle the hit names
    if (truth.m_trackId.at(particleIndex) != hitTruth.m_primaryTrackId.at(iRecoHit) ||
        truth.m_vertexGlobalId.at(particleIndex) != hitTruth.m_primaryVertexGlobalId.at(iRecoHit))
        return LinkResult::MISMATCH;

    const float primaryE(hitTruth.m_primaryTrueEnergy.at(iRecoHit)), otherE(hitTruth.m_otherTrueEnergy.at(iRecoHit));
    const float weight((primaryE + otherE > 0.f) ? primaryE / (primaryE + otherE) : 1.f);
    const void *const pHitAddress(ToAddress(static_cast<std::uintptr_t>(hitAddress)));
    const void *const pMCAddress(ToAddress(static_cast<std::uintptr_t>(particleIndex) + 1));

    // As in LArNDEventInput: link in both instances (the MC particles themselves live in the TMS instance)
    PandoraApi::SetCaloHitToMCParticleRelationship(*m_pMainPandora, pHitAddress, pMCAddress, weight);
    PandoraApi::SetCaloHitToMCParticleRelationship(*m_pPandora, pHitAddress, pMCAddress, weight);
    return LinkResult::LINKED;
}

} // namespace lar_nd_reco
