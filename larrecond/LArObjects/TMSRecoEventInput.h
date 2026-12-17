/**
 *  @file   larrecond/LArObjects/TMSRecoEventInput.h
 *
 *  @brief  Header file for the TMS event input that reads the dune-tms reconstructed hits (TMSRECO files)
 *
 *  $Log: $
 */
#ifndef PANDORA_TMS_RECO_EVENT_INPUT_H
#define PANDORA_TMS_RECO_EVENT_INPUT_H 1

#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "larrecond/LArObjects/NDEventInput.h"

namespace lar_nd_reco
{

class TMSCoordinateFiller;
class TMSTruthMatcher;

/**
 *  @brief  TMSRecoEventInput class
 *
 *  Reads a dune-tms TMSRECO file (<DataFormat>TMSRECOTRACK</DataFormat>) and creates one Pandora event per spill (the
 *  "Line_Candidates" tree has one entry per dune-tms time slice; the slices of a spill are grouped), or with
 *  <EventPerSlice>true</EventPerSlice> one event per slice with 3D hits (slice 0 left out).
 *
 *  Hits, chosen with <TMSHitSource>:
 *   - LineCandidates (default): only the Line_Candidates tree. Each RecoHit measures one transverse coordinate (bar type 1:
 *     x, bar type 0: y); TMSCoordinateFiller gives it the other one, from the paired dune-tms line of the other bar type.
 *     RecoHits on no paired line are not used.
 *   - RecoTree: the 3D hits of the dune-tms tracks (Reco_Tree TrackHitPos), each traced back to its RecoHit. Kept to
 *     compare with dune-tms's own 3D matching.
 *  Each hit is one RecoHit, so it has the RecoHit's energy, time and truth.
 *
 *  Truth: TMSTruthMatcher (created with this input, when the TMS instance is set up) makes the MC particles of each spill
 *  from Truth_Spill / Truth_Info and links each hit to its RecoHit's main true particle. It is used for validation only.
 *  Frame: the hits and MC particles are at their TMS positions, Pandora (x, y, z) = TMS (x, y, z), the frame of the TPC
 *  box from the geometry.
 */
class TMSRecoEventInput : public NDEventInput
{
public:
    /**
     *  @brief  Constructor
     *
     *  @param  pPandora the address of the Pandora instance
     *  @param  parameters the application parameters
     *  @param  tpcGeom the TPC geometry
     */
    TMSRecoEventInput(const pandora::Pandora *pPandora, const NDParameters &parameters, const NDSimpleTPCGeom &tpcGeom);

    /**
     *  @brief  Destructor
     */
    virtual ~TMSRecoEventInput();

    /**
     *  @brief  Create the MCParticles of one event's spill (see TMSTruthMatcher)
     *
     *  @param  eventIndex the event number
     */
    virtual void CreateMCParticles(int eventIndex) const override;

    /**
     *  @brief  Create the CaloHits of one event, with their links to the MCParticles
     *
     *  @param  eventIndex the event number
     *  @param  startHitIndex the starting hit index
     *
     *  @return the last hit index
     */
    virtual int CreateCaloHits(int eventIndex, int startHitIndex = 0) const override;

    /**
     *  @brief  Create the Tracks (none)
     *
     *  @param  eventIndex the event number
     *  @param  startTrackIndex the starting track index
     *
     *  @return the last track index
     */
    virtual int CreateTracks(int eventIndex, int startTrackIndex = 0) const override;

private:
    /**
     *  @brief  The branch buffers of the Line_Candidates tree
     */
    struct Buffers
    {
        int m_spillNo{-1};               ///< SpillNo
        int m_sliceNo{-1};               ///< SliceNo (dune-tms time slice, 0 = not in any slice)
        int m_nHits{0};                  ///< nHits
        std::vector<float> m_pos;        ///< RecoHitPos[nHits][4]: x, y, z (mm), t (ns)
        std::vector<float> m_energy;     ///< RecoHitEnergy[nHits] (MeV)
        std::vector<int> m_plane;        ///< RecoHitPlane[nHits]
        std::vector<int> m_bar;          ///< RecoHitBar[nHits]
        std::vector<int> m_barType;      ///< RecoHitBarType[nHits]: 1 = x-measuring, 0 = y-measuring (v3 geometry)
    };

    /**
     *  @brief  The branch buffers of the Reco_Tree tree (one entry per dune-tms slice), used with <TMSHitSource>RecoTree
     */
    struct TrackBuffers
    {
        int m_spillNo{-1};           ///< SpillNo
        int m_sliceNo{-1};           ///< SliceNo
        int m_nTracks{0};            ///< nTracks
        std::vector<int> m_nHits;    ///< nHits[nTracks]
        std::vector<float> m_pos;    ///< TrackHitPos[nTracks][200][4]: x, y, z (mm), t
        std::vector<int> m_barType;  ///< TrackHitBarType[nTracks][200]
        std::vector<float> m_energy; ///< TrackHitEnergies[nTracks][200] (MeV)
    };

    /**
     *  @brief  Counters for one event's hit creation
     */
    struct HitCounts
    {
        int m_nRead{0};             ///< Hits read (RecoHits, or track hits with the RecoTree source)
        int m_n3D{0};               ///< 3D hits made
        int m_nBadValue{0};         ///< Hits with non-finite or unphysical values
        int m_nOutsideSlices{0};    ///< Hits from slice 0 (not in any dune-tms slice)
        int m_nNotOnLine{0};        ///< LineCandidates: RecoHits on no dune-tms line
        int m_nNoPartnerLine{0};    ///< LineCandidates: RecoHits on a line with no partner line of the other bar type
        int m_nNoRecoHitMatch{0};   ///< RecoTree: track hits without a matching RecoHit
        int m_nShared{0};           ///< RecoTree: track hits whose RecoHit was already used by another track
        int m_nReestimated{0};      ///< RecoTree: track hits whose unmeasured coordinate was re-estimated from their track
        int m_nLinked{0};           ///< Hits linked to an MC particle
        int m_nNoTruth{0};          ///< Hits without truth
        int m_nTruthMismatch{0};    ///< Hits whose truth row does not name the same particle
    };

    /**
     *  @brief  Connect the Reco_Tree (RecoTree hit source)
     *
     *  @return whether the Reco_Tree could be used
     */
    bool SetUpTrackHits();

    /**
     *  @brief  Create the CaloHits of the loaded Line_Candidates entry (LineCandidates hit source)
     */
    void CreateLineCandidateHits(int &hitCounter, HitCounts &counts) const;

    /**
     *  @brief  Create the 3D track hits of the loaded slice, from its Reco_Tree entry (RecoTree hit source)
     *
     *  @param  lineEntry the loaded Line_Candidates entry (to remember which RecoHits were used)
     *  @param  usedRecoHits the (Line_Candidates entry, RecoHit) pairs already used in this event
     */
    void CreateThreeDHits(long long lineEntry, std::set<std::pair<long long, int>> &usedRecoHits, int &hitCounter, HitCounts &counts) const;

    /**
     *  @brief  Create one CaloHit in the Main and this Pandora instance
     */
    void CreateHit(const pandora::CartesianVector &position, pandora::HitType hitType, float cellSize0Cm, float cellSize1Cm,
        float cellThicknessCm, float energyGeV, float timeNs, unsigned int layer, int hitAddress) const;

    /**
     *  @brief  Link a created CaloHit to its RecoHit's main true particle (through TMSTruthMatcher) and count the result
     */
    void LinkToTruth(int iRecoHit, int hitAddress, HitCounts &counts) const;

    std::unique_ptr<Buffers> m_buffers;                    ///< Branch buffers (a pointer, so const methods can read entries)
    std::vector<std::vector<long long>> m_spillEntries;    ///< For each Pandora event: the tree entries (slices) of that event
    std::vector<int> m_spillNumbers;                       ///< For each Pandora event: the SpillNo
    int m_maxHitsPerEntry;                                 ///< Largest nHits in the tree (buffer size)
    unsigned int m_tpcVolumeId;                            ///< LArTPC volume id given to every TMS hit
    bool m_useRecoTree;                                    ///< Hit source: Reco_Tree track hits (true) or Line_Candidates (false)

    TTree *m_pRecoTree;                                    ///< The Reco_Tree (owned by the file), RecoTree hit source only
    std::unique_ptr<TrackBuffers> m_tracks;                ///< Reco_Tree buffers
    std::map<std::pair<int, int>, long long> m_sliceToRecoEntry; ///< (SpillNo, SliceNo) -> Reco_Tree entry

    std::unique_ptr<TMSCoordinateFiller> m_coordinateFiller; ///< Fills each RecoHit's missing coordinate (LineCandidates hit source only)
    std::unique_ptr<TMSTruthMatcher> m_truthMatcher;       ///< The MC particles and hit-MC links (validation only)
};

} // namespace lar_nd_reco

#endif
