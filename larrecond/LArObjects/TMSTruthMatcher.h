/**
 *  @file   larrecond/LArObjects/TMSTruthMatcher.h
 *
 *  @brief  Header file for the TMS truth matcher: the MC particles of a dune-tms TMSRECO file and the hit -> MC links
 *
 *  $Log: $
 */
#ifndef PANDORA_TMS_TRUTH_MATCHER_H
#define PANDORA_TMS_TRUTH_MATCHER_H 1

#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

class TFile;
class TTree;

namespace pandora
{
class Pandora;
}

namespace lar_nd_reco
{

/**
 *  @brief  TMSTruthMatcher class
 *
 *  All the truth handling of TMSRecoEventInput, kept apart from the hit making. It is created once, when the TMS Pandora
 *  instance is set up (in the TMSRecoEventInput constructor), and then used for every event:
 *   - CreateMCParticles: one MCParticle per particle of the spill's "Truth_Spill" entry (Pandora address = row + 1), one
 *     MC neutrino per interaction (details from "Truth_Info" where it has them), and the parent -> daughter links;
 *   - LinkHit: links a CaloHit to the main true particle of the Line_Candidates RecoHit it was made from
 *     (RecoHitPrimaryParticleIndex = the row in the spill's Truth_Spill entry), cross-checked with the RecoHit's
 *     TrackId and VertexGlobalId, with weight = PrimaryTrueEnergy / (PrimaryTrueEnergy + OtherTrueEnergy).
 *  The per-RecoHit truth branches are connected to the input tree (Line_Candidates) here, so reading an input entry fills them.
 *  The truth is only used for the MC links (validation); it never changes the hits.
 */
class TMSTruthMatcher
{
public:
    /**
     *  @brief  What LinkHit did
     */
    enum class LinkResult
    {
        LINKED,   ///< Linked to its MC particle
        NO_TRUTH, ///< The RecoHit has no (created) true particle
        MISMATCH  ///< The Truth_Spill row is not the particle the RecoHit names
    };

    /**
     *  @brief  Constructor: connect the truth trees and the per-RecoHit truth branches of the input tree
     *
     *  @param  pFile the TMSRECO file (owned by the caller)
     *  @param  pInputTree the Line_Candidates tree (owned by the file)
     *  @param  maxHitsPerEntry the largest nHits of the input tree (buffer size)
     *  @param  pPandora the TMS Pandora instance (the MC particles are created here)
     *  @param  pMainPandora the Main Pandora instance (the hits also live there, so they are linked there too)
     *  @param  lengthScale mm -> cm
     *  @param  energyScale MeV -> GeV
     */
    TMSTruthMatcher(TFile *pFile, TTree *pInputTree, int maxHitsPerEntry, const pandora::Pandora *pPandora,
        const pandora::Pandora *pMainPandora, float lengthScale, float energyScale);

    /**
     *  @brief  Destructor
     */
    ~TMSTruthMatcher();

    /**
     *  @brief  Whether the truth could be connected; if not, CreateMCParticles and LinkHit do nothing
     */
    bool IsAvailable() const;

    /**
     *  @brief  Create the MC particles of one spill (neutrinos, Truth_Spill particles, parent links)
     *
     *  @param  spillNo the spill (SpillNo) of the Pandora event
     */
    void CreateMCParticles(int spillNo);

    /**
     *  @brief  Link a created CaloHit to the main true particle of a RecoHit of the loaded input entry
     *
     *  @param  iRecoHit the RecoHit index in the loaded Line_Candidates entry
     *  @param  hitAddress the CaloHit's Pandora address
     *
     *  @return what was done
     */
    LinkResult LinkHit(int iRecoHit, int hitAddress) const;

private:
    /**
     *  @brief  Per-RecoHit truth branches of the input tree
     */
    struct HitTruthBuffers
    {
        std::vector<int> m_primaryParticleIndex;        ///< RecoHitPrimaryParticleIndex[nHits]: row in this spill's Truth_Spill entry
        std::vector<int> m_primaryTrackId;              ///< RecoHitPrimaryTrackId[nHits]
        std::vector<long long> m_primaryVertexGlobalId; ///< RecoHitPrimaryVertexGlobalId[nHits]
        std::vector<float> m_primaryTrueEnergy;         ///< RecoHitPrimaryTrueEnergy[nHits] (MeV)
        std::vector<float> m_otherTrueEnergy;           ///< RecoHitOtherTrueEnergy[nHits] (MeV)
    };

    /**
     *  @brief  The branch buffers of the Truth_Spill tree (one entry per spill), plus what was created from them
     */
    struct TruthBuffers
    {
        int m_spillNo{-1};                       ///< SpillNo
        int m_nTrueParticles{0};                 ///< nTrueParticles
        std::vector<int> m_trackId;              ///< TrackId[n] (unique only within one interaction)
        std::vector<int> m_parent;               ///< Parent[n]: TrackId of the parent, same interaction
        std::vector<int> m_pdg;                  ///< PDG[n]
        std::vector<long long> m_vertexGlobalId; ///< VertexGlobalID[n]: the interaction
        std::unique_ptr<bool[]> m_isPrimary;     ///< IsPrimary[n] (bool array: std::vector<bool> has no data())
        std::vector<float> m_visibleEnergy;      ///< TrueVisibleEnergy[n] (MeV)
        std::vector<float> m_birthPosition;      ///< BirthPosition[n][4]: x, y, z (mm), t
        std::vector<float> m_birthMomentum;      ///< BirthMomentum[n][4]: px, py, pz, E (MeV)
        std::vector<float> m_deathPosition;      ///< DeathPosition[n][4]
        std::vector<float> m_deathMomentum;      ///< DeathMomentum[n][4]

        bool m_loaded{false};                    ///< Whether a spill is loaded
        int m_nLoaded{0};                        ///< Number of particles in the loaded spill
        std::vector<char> m_created;             ///< For each particle: was its MCParticle created
    };

    /**
     *  @brief  Per-interaction neutrino information, from Truth_Info (one entry per dune-tms slice)
     */
    struct NeutrinoInfo
    {
        int m_pdg{0};                      ///< NeutrinoPDG
        float m_p4[4]{0.f, 0.f, 0.f, 0.f}; ///< NeutrinoP4: px, py, pz, E (MeV assumed)
        float m_x4[4]{0.f, 0.f, 0.f, 0.f}; ///< NeutrinoX4: x, y, z (mm), t
        bool m_isCC{false};                ///< IsCC
        std::string m_interaction;         ///< Interaction (GENIE reaction string)
    };

    /**
     *  @brief  Connect Truth_Spill and read the neutrino details of Truth_Info
     *
     *  @return whether Truth_Spill could be used
     */
    bool SetUpTruthTrees(TFile *pFile);

    const pandora::Pandora *m_pPandora;               ///< The TMS Pandora instance
    const pandora::Pandora *m_pMainPandora;           ///< The Main Pandora instance
    float m_lengthScale;                              ///< mm -> cm
    float m_energyScale;                              ///< MeV -> GeV
    bool m_isAvailable;                               ///< Whether the truth is connected

    std::unique_ptr<HitTruthBuffers> m_hitTruth;      ///< Per-RecoHit truth of the loaded input entry
    TTree *m_pTruthTree;                              ///< The Truth_Spill tree (owned by the file)
    std::unique_ptr<TruthBuffers> m_truth;            ///< Truth_Spill buffers and the loaded spill's state
    std::map<int, long long> m_spillToTruthEntry;     ///< SpillNo -> Truth_Spill entry
    std::map<long long, NeutrinoInfo> m_neutrinoInfo; ///< VertexGlobalID -> neutrino information (where Truth_Info has it)
};

} // namespace lar_nd_reco

#endif
