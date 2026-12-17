/**
 *  @file   larrecond/LArObjects/TMSRecoEventInput.cc
 *
 *  @brief  Implementation of the TMS event input that reads the dune-tms reconstructed hits (TMSRECO files)
 *
 *  $Log: $
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <utility>

#include "Api/PandoraApi.h"

#include "larpandoracontent/LArObjects/LArCaloHit.h"

#include "larrecond/LArObjects/TMSRecoEventInput.h"
#include "larrecond/LArObjects/TMSTruthMatcher.h"

#include "TFile.h"
#include "TTree.h"

namespace
{
// The unmeasured transverse coordinate of a RecoHit is stored as -99999000 mm.
const float kUnmeasuredLimitMm{-1.e6f};

// Hit geometry and calibration:
//  - bar pitch 36 mm: measured, neighbouring bar positions in RecoHitPos are 36.0 mm apart (file 191: 186 of 192 gaps
//    for x-measuring bars, 93 of 96 for y-measuring bars);
//  - 16 mm scintillator thickness along the beam: from the geometry (tmsBarSizes.C on TMS_geometry.root): the bars
//    scinBoxlv_parallelTMS / scinBoxlv_orthoTMS are 36 x 3500 x 16 mm (width = pitch, length, thickness);
//  - MIP energy 3.2 MeV: measured, median RecoHitEnergy of track hits whose true particle is a muon (file 191,
//    27819 hits), i.e. 2.0 MeV/cm over the 1.6 cm bar, as expected for a MIP in plastic scintillator.
//    The MIP-equivalent energy of a muon hit is then ~1.
const float kBarPitchCm{3.6f};
const float kHitThicknessCm{1.6f};
const float kMipEnergyGeV{0.0032f};

// Material of the bars: polystyrene-based plastic scintillator (PDG material tables, density 1.06 g/cm3):
// radiation length X0 = 41.31 cm, nuclear interaction length lambda_I = 77.07 cm. A hit's material is one bar
// along the beam, kHitThicknessCm.
const float kScintillatorX0Cm{41.31f};
const float kScintillatorLambdaICm{77.07f};

// Reco_Tree TrackHitPos holds at most this many hits per track: [nTracks][200][4]
const std::size_t kMaxHitsPerTrack{200};

// Track-hit coordinates beyond this are placeholders, not positions
const float kMaxCoordinateMm{1.e5f};

// RecoHitBarType values seen in the v3 files: 1 measures x, 0 measures y.
const int kBarTypeMeasuresX{1};
const int kBarTypeMeasuresY{0};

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
        std::cout << "TMSRecoEventInput: tree " << pTree->GetName() << " has no branch " << name << std::endl;
        return false;
    }

    pTree->SetBranchStatus(name, 1);
    return (pTree->SetBranchAddress(name, pAddress) >= 0);
}

/**
 *  @brief  A measured coordinate of a track along z: (z, coordinate) points in mm, sorted by z, one per z
 */
typedef std::vector<std::pair<float, float>> TrackProfile;

/**
 *  @brief  The profiles of one track's measured coordinates: x(z) from its x-measuring hits and y(z) from its y-measuring
 *          hits. Several hits of one plane (same z) give their mean.
 */
void FillTrackProfiles(const float *const pos, const int *const barType, const int nHits, TrackProfile &xOfZ, TrackProfile &yOfZ)
{
    std::map<float, std::pair<double, int>> xSums, ySums; // z -> (sum, count)

    for (int k = 0; k < nHits; ++k)
    {
        const float *const p(pos + 4 * k);

        if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]) || std::fabs(p[0]) > kMaxCoordinateMm ||
            std::fabs(p[1]) > kMaxCoordinateMm)
            continue;

        if (kBarTypeMeasuresX == barType[k])
        {
            xSums[p[2]].first += p[0];
            ++xSums[p[2]].second;
        }
        else if (kBarTypeMeasuresY == barType[k])
        {
            ySums[p[2]].first += p[1];
            ++ySums[p[2]].second;
        }
    }

    xOfZ.clear();
    yOfZ.clear();

    for (const auto &entry : xSums)
        xOfZ.emplace_back(entry.first, static_cast<float>(entry.second.first / entry.second.second));

    for (const auto &entry : ySums)
        yOfZ.emplace_back(entry.first, static_cast<float>(entry.second.first / entry.second.second));
}

/**
 *  @brief  Linear interpolation of a profile at z; outside the profile, the value at its nearest end
 */
float Interpolate(const TrackProfile &profile, const float z)
{
    if (z <= profile.front().first)
        return profile.front().second;

    if (z >= profile.back().first)
        return profile.back().second;

    const auto upper(std::upper_bound(profile.begin(), profile.end(), z,
        [](const float value, const std::pair<float, float> &point) { return value < point.first; }));
    const auto lower(upper - 1);
    const float fraction((z - lower->first) / (upper->first - lower->first));

    return lower->second + fraction * (upper->second - lower->second);
}
} // namespace

namespace lar_nd_reco
{

TMSRecoEventInput::TMSRecoEventInput(const pandora::Pandora *pPandora, const NDParameters &parameters, const NDSimpleTPCGeom &tpcGeom) :
    NDEventInput(pPandora, parameters, tpcGeom),
    m_buffers{std::make_unique<Buffers>()},
    m_spillEntries{},
    m_spillNumbers{},
    m_maxHitsPerEntry{0},
    m_tpcVolumeId{tpcGeom.m_TPCs.empty() ? 0u : tpcGeom.m_TPCs.begin()->first},
    m_pRecoTree{nullptr},
    m_tracks{std::make_unique<TrackBuffers>()},
    m_sliceToRecoEntry{},
    m_truthMatcher{}
{
    if (!m_pTree)
    {
        std::cout << "TMSRecoEventInput: no input tree, nothing to read" << std::endl;
        m_nEntries = 0;
        return;
    }

    // 1. Group the tree entries (dune-tms slices) by spill: one Pandora event = one spill,
    //    so that the TMS events line up with the ND-LAr events, which are also spills.
    m_pTree->SetBranchStatus("*", 0);
    m_pTree->SetBranchStatus("SpillNo", 1);
    m_pTree->SetBranchAddress("SpillNo", &m_buffers->m_spillNo);
    m_pTree->SetBranchStatus("SliceNo", 1);
    m_pTree->SetBranchAddress("SliceNo", &m_buffers->m_sliceNo);

    std::map<int, std::vector<long long>> entriesBySpill;
    std::map<long long, int> sliceOfEntry;
    for (long long entry = 0; entry < m_pTree->GetEntries(); ++entry)
    {
        m_pTree->GetEntry(entry);
        entriesBySpill[m_buffers->m_spillNo].push_back(entry);
        sliceOfEntry[entry] = m_buffers->m_sliceNo;
    }

    //    EventPerSlice option: one Pandora event per dune-tms slice instead (slice 0, hits in no slice, is left out),
    //    so that each event holds roughly one interaction. Every event still knows its spill, for the truth.
    for (const auto &spillAndEntries : entriesBySpill)
    {
        if (!parameters.m_eventPerSlice)
        {
            m_spillNumbers.push_back(spillAndEntries.first);
            m_spillEntries.push_back(spillAndEntries.second);
            continue;
        }

        for (const long long entry : spillAndEntries.second)
        {
            if (0 == sliceOfEntry.at(entry))
                continue;

            m_spillNumbers.push_back(spillAndEntries.first);
            m_spillEntries.push_back(std::vector<long long>(1, entry));
        }
    }

    // 2. Size the hit buffers to the largest slice, then connect the branches we use.
    m_pTree->SetBranchStatus("nHits", 1);
    m_maxHitsPerEntry = static_cast<int>(m_pTree->GetMaximum("nHits"));
    const std::size_t nMax(static_cast<std::size_t>(std::max(1, m_maxHitsPerEntry)));

    Buffers &buffers(*m_buffers);
    buffers.m_pos.resize(4 * nMax);
    buffers.m_energy.resize(nMax);
    buffers.m_plane.resize(nMax);
    buffers.m_bar.resize(nMax);
    buffers.m_barType.resize(nMax);

    m_pTree->SetBranchAddress("nHits", &buffers.m_nHits);
    ConnectBranch(m_pTree, "SliceNo", &buffers.m_sliceNo);
    ConnectBranch(m_pTree, "RecoHitPos", buffers.m_pos.data());
    ConnectBranch(m_pTree, "RecoHitEnergy", buffers.m_energy.data());
    ConnectBranch(m_pTree, "RecoHitPlane", buffers.m_plane.data());
    ConnectBranch(m_pTree, "RecoHitBar", buffers.m_bar.data());
    ConnectBranch(m_pTree, "RecoHitBarType", buffers.m_barType.data());

    // Pandora events are spills (default) or single slices (EventPerSlice), not tree entries
    m_nEntries = static_cast<int>(m_spillEntries.size());

    std::cout << "TMSRecoEventInput: " << m_pTree->GetEntries() << " slices in " << entriesBySpill.size() << " spills -> " << m_nEntries
              << (parameters.m_eventPerSlice ? " Pandora events, one per slice (slice 0 left out)" : " Pandora events, one per spill") << ", max "
              << m_maxHitsPerEntry << " hits per slice, TPC volume id " << m_tpcVolumeId << std::endl;

    // 3. The hits: the 3D hits of the dune-tms tracks, from the Reco_Tree
    if (!this->SetUpTrackHits())
    {
        std::cout << "TMSRecoEventInput: TMSRECOTRACK needs the Reco_Tree; no hits will be made" << std::endl;
        m_nEntries = 0;
        return;
    }

    std::cout << "TMSRecoEventInput: TMSRECOTRACK mode: 3D hits from the dune-tms tracks (Reco_Tree TrackHitPos) only" << std::endl;

    // 4. EventPerSlice: keep only the slices that have dune-tms tracks. A slice without tracks gives an event with no hits,
    //    Pandora then never creates the hit lists and every algorithm fails (STATUS_CODE_NOT_INITIALIZED).
    if (parameters.m_eventPerSlice)
    {
        std::vector<std::vector<long long>> keptEntries;
        std::vector<int> keptSpills;

        for (std::size_t iEvent = 0; iEvent < m_spillEntries.size(); ++iEvent)
        {
            const long long lineEntry(m_spillEntries.at(iEvent).front());
            const auto recoIter(m_sliceToRecoEntry.find(std::make_pair(m_spillNumbers.at(iEvent), sliceOfEntry.at(lineEntry))));

            if (m_sliceToRecoEntry.end() == recoIter)
                continue;

            m_pRecoTree->GetEntry(recoIter->second);

            if (m_tracks->m_nTracks <= 0)
                continue;

            keptEntries.push_back(m_spillEntries.at(iEvent));
            keptSpills.push_back(m_spillNumbers.at(iEvent));
        }

        std::cout << "TMSRecoEventInput: " << keptEntries.size() << " of " << m_spillEntries.size()
                  << " slices have dune-tms tracks: one Pandora event for each of them" << std::endl;

        m_spillEntries.swap(keptEntries);
        m_spillNumbers.swap(keptSpills);
        m_nEntries = static_cast<int>(m_spillEntries.size());
    }

    // 5. Truth (validation only): the matcher is made here, as the TMS instance is set up, and used for every event.
    //    It connects the per-RecoHit truth branches of Line_Candidates and reads Truth_Spill / Truth_Info.
    m_truthMatcher = std::make_unique<TMSTruthMatcher>(m_pFile, m_pTree, m_maxHitsPerEntry, m_pPandora, m_pMainPandora,
        m_parameters.m_lengthScale, m_parameters.m_energyScale);
}

//------------------------------------------------------------------------------------------------------------------------------------------

TMSRecoEventInput::~TMSRecoEventInput()
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSRecoEventInput::CreateMCParticles(int eventIndex) const
{
    if (!m_truthMatcher || eventIndex < 0 || eventIndex >= static_cast<int>(m_spillNumbers.size()))
        return;

    m_truthMatcher->CreateMCParticles(m_spillNumbers.at(eventIndex));
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool TMSRecoEventInput::SetUpTrackHits()
{
    m_pRecoTree = m_pFile ? dynamic_cast<TTree *>(m_pFile->Get("Reco_Tree")) : nullptr;

    if (!m_pRecoTree)
    {
        std::cout << "TMSRecoEventInput: no Reco_Tree in the input file" << std::endl;
        return false;
    }

    TrackBuffers &tracks(*m_tracks);

    // 1. Which Reco_Tree entry holds which (spill, slice)
    m_pRecoTree->SetBranchStatus("*", 0);
    const bool keysConnected(ConnectBranch(m_pRecoTree, "SpillNo", &tracks.m_spillNo) && ConnectBranch(m_pRecoTree, "SliceNo", &tracks.m_sliceNo) &&
        ConnectBranch(m_pRecoTree, "nTracks", &tracks.m_nTracks));

    if (!keysConnected)
        return false;

    for (long long entry = 0; entry < m_pRecoTree->GetEntries(); ++entry)
    {
        m_pRecoTree->GetEntry(entry);

        if (!m_sliceToRecoEntry.emplace(std::make_pair(tracks.m_spillNo, tracks.m_sliceNo), entry).second)
            std::cout << "TMSRecoEventInput: spill " << tracks.m_spillNo << " slice " << tracks.m_sliceNo << " appears twice in Reco_Tree" << std::endl;
    }

    // 2. Size the track buffers to the largest slice: TrackHitPos is [nTracks][200][4]
    const std::size_t nMaxTracks(static_cast<std::size_t>(std::max(1, static_cast<int>(m_pRecoTree->GetMaximum("nTracks")))));
    tracks.m_nHits.resize(nMaxTracks);
    tracks.m_pos.resize(nMaxTracks * kMaxHitsPerTrack * 4);
    tracks.m_barType.resize(nMaxTracks * kMaxHitsPerTrack);
    tracks.m_energy.resize(nMaxTracks * kMaxHitsPerTrack);

    const bool connected(ConnectBranch(m_pRecoTree, "nHits", tracks.m_nHits.data()) &&
        ConnectBranch(m_pRecoTree, "TrackHitPos", tracks.m_pos.data()) && ConnectBranch(m_pRecoTree, "TrackHitBarType", tracks.m_barType.data()) &&
        ConnectBranch(m_pRecoTree, "TrackHitEnergies", tracks.m_energy.data()));

    std::cout << "TMSRecoEventInput: Reco_Tree has " << m_sliceToRecoEntry.size() << " slices, max " << nMaxTracks << " tracks per slice" << std::endl;

    return connected;
}

//------------------------------------------------------------------------------------------------------------------------------------------

int TMSRecoEventInput::CreateCaloHits(int eventIndex, int startHitIndex) const
{
    int hitCounter{startHitIndex};

    if (eventIndex < 0 || eventIndex >= static_cast<int>(m_spillEntries.size()))
    {
        std::cout << "TMSRecoEventInput: event " << eventIndex << " out of range (" << m_spillEntries.size() << " spills)" << std::endl;
        return hitCounter;
    }

    HitCounts counts;
    std::set<std::pair<long long, int>> usedRecoHits; // RecoHits already given to a track hit in this spill

    for (const long long entry : m_spillEntries.at(eventIndex))
    {
        m_pTree->GetEntry(entry); // this slice's RecoHits: energy, time and truth of the track hits
        this->CreateThreeDHits(entry, usedRecoHits, hitCounter, counts);
    }

    const int spill(m_spillNumbers.at(eventIndex));

    if (m_parameters.m_eventPerSlice)
        std::cout << "TMSRecoEventInput: event " << eventIndex << " = spill " << spill << ", slice " << m_buffers->m_sliceNo << std::endl;

    // Every track hit read is either created or counted as skipped
    if (counts.m_nRead != counts.m_n3D + counts.m_nBadValue + counts.m_nShared)
        throw pandora::StatusCodeException(pandora::STATUS_CODE_FAILURE);

    std::cout << "TMSRecoEventInput: spill " << spill << ": " << m_spillEntries.at(eventIndex).size() << " slices, " << counts.m_nRead
              << " dune-tms track hits -> " << counts.m_n3D << " 3D CaloHits; skipped: " << counts.m_nShared << " shared with another track, "
              << counts.m_nBadValue << " bad value; " << counts.m_nNoRecoHitMatch << " without a matching RecoHit; "
                  << counts.m_nReestimated << " with a re-estimated coordinate" << std::endl;

    std::cout << "TMSRecoEventInput: spill " << spill << ": truth links " << counts.m_nLinked << ", no truth " << counts.m_nNoTruth
              << ", truth mismatch " << counts.m_nTruthMismatch << std::endl;

    return hitCounter;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSRecoEventInput::CreateThreeDHits(
    const long long lineEntry, std::set<std::pair<long long, int>> &usedRecoHits, int &hitCounter, HitCounts &counts) const
{
    const Buffers &buffers(*m_buffers);
    const TrackBuffers &tracks(*m_tracks);

    // 1. This slice's Reco_Tree entry (slices without tracks have none, or nTracks = 0)
    const auto recoIter(m_sliceToRecoEntry.find(std::make_pair(buffers.m_spillNo, buffers.m_sliceNo)));

    if (m_sliceToRecoEntry.end() == recoIter)
        return;

    m_pRecoTree->GetEntry(recoIter->second);

    // 2. Look-up of this slice's RecoHits by (bar type, z, measured coordinate), in units of 0.1 mm.
    //    A track hit is a RecoHit with its other coordinate filled in from the matched track in the other view.
    std::map<std::tuple<int, long, long>, int> recoHitLookup;

    for (int iHit = 0; iHit < buffers.m_nHits; ++iHit)
    {
        const float *const pos(&buffers.m_pos.at(4 * iHit));
        const bool hasX(pos[0] > kUnmeasuredLimitMm);
        recoHitLookup.emplace(std::make_tuple(buffers.m_barType.at(iHit), std::lround(10.f * pos[2]), std::lround(10.f * (hasX ? pos[0] : pos[1]))), iHit);
    }

    // 3. The track hits
    for (int iTrack = 0; iTrack < tracks.m_nTracks; ++iTrack)
    {
        const int nTrackHits(std::min(static_cast<int>(kMaxHitsPerTrack), tracks.m_nHits.at(iTrack)));

        // Each track hit measures one transverse coordinate; dune-tms estimates the other. Optionally re-estimate it from
        // this track's own measured coordinates of the other bar type, interpolated along z (median error 2.4-4.4 cm -> ~1 cm).
        TrackProfile xOfZ, yOfZ;

        if (m_parameters.m_reestimateTrackHits)
        {
            const std::size_t first(static_cast<std::size_t>(iTrack) * kMaxHitsPerTrack);
            FillTrackProfiles(&tracks.m_pos.at(4 * first), &tracks.m_barType.at(first), nTrackHits, xOfZ, yOfZ);
        }

        for (int k = 0; k < nTrackHits; ++k)
        {
            ++counts.m_nRead;
            const std::size_t index(static_cast<std::size_t>(iTrack) * kMaxHitsPerTrack + static_cast<std::size_t>(k));
            const float *const pos(&tracks.m_pos.at(4 * index)); // x, y, z (mm), t
            const int barType(tracks.m_barType.at(index));

            if (!std::isfinite(pos[0]) || !std::isfinite(pos[1]) || !std::isfinite(pos[2]) || std::fabs(pos[0]) > kMaxCoordinateMm ||
                std::fabs(pos[1]) > kMaxCoordinateMm)
            {
                ++counts.m_nBadValue;
                continue;
            }

            // The RecoHit behind this track hit: it carries the truth, energy and time
            const float measured((kBarTypeMeasuresX == barType) ? pos[0] : pos[1]);
            const auto lookupIter(recoHitLookup.find(std::make_tuple(barType, std::lround(10.f * pos[2]), std::lround(10.f * measured))));
            const int iRecoHit((recoHitLookup.end() != lookupIter) ? lookupIter->second : -1);

            if (iRecoHit >= 0 && !usedRecoHits.insert(std::make_pair(lineEntry, iRecoHit)).second)
            {
                ++counts.m_nShared; // two tracks share this RecoHit: make it once, so its energy is not counted twice
                continue;
            }

            const float energyMeV((iRecoHit >= 0) ? buffers.m_energy.at(iRecoHit) : tracks.m_energy.at(index));
            const float timeNs((iRecoHit >= 0) ? buffers.m_pos.at(4 * iRecoHit + 3) : pos[3]);
            const float energyGeV(energyMeV * m_parameters.m_energyScale);

            if (!std::isfinite(energyGeV) || energyGeV <= 0.f || !std::isfinite(timeNs))
            {
                ++counts.m_nBadValue;
                continue;
            }

            // The unmeasured coordinate: as dune-tms gives it, or re-estimated from the track (the measured one is unchanged,
            // so the RecoHit match above is not affected)
            float hitX(pos[0]), hitY(pos[1]);

            if (kBarTypeMeasuresX == barType && !yOfZ.empty())
            {
                hitY = Interpolate(yOfZ, pos[2]);
                ++counts.m_nReestimated;
            }
            else if (kBarTypeMeasuresY == barType && !xOfZ.empty())
            {
                hitX = Interpolate(xOfZ, pos[2]);
                ++counts.m_nReestimated;
            }

            // 3D hit at its TMS position: Pandora (x, y, z) = TMS (x, y, z) in cm, the same frame as the TPC box from the geometry
            const pandora::CartesianVector position(ToPandoraFrame(hitX, hitY, pos[2], m_parameters.m_lengthScale));
            const unsigned int layer((iRecoHit >= 0) ? static_cast<unsigned int>(buffers.m_plane.at(iRecoHit)) : 0u);
            // Cell (normal along Pandora z): cellSize0 along Pandora y, cellSize1 along x, thickness along z. With Pandora = TMS
            // frame that is bar pitch in y and x, and the scintillator thickness along the beam (z).
            this->CreateHit(position, pandora::TPC_3D, kBarPitchCm, kBarPitchCm, kHitThicknessCm, energyGeV, timeNs, layer, ++hitCounter);
            ++counts.m_n3D;

            if (buffers.m_sliceNo == 0)
                ++counts.m_nOutsideSlices;

            if (iRecoHit < 0)
            {
                ++counts.m_nNoRecoHitMatch;
                ++counts.m_nNoTruth;
                continue;
            }

            this->LinkToTruth(iRecoHit, hitCounter, counts);
        }
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSRecoEventInput::CreateHit(const pandora::CartesianVector &position, const pandora::HitType hitType, const float cellSize0Cm,
    const float cellSize1Cm, const float cellThicknessCm, const float energyGeV, const float timeNs, const unsigned int layer, const int hitAddress) const
{
    lar_content::LArHitParameters caloHitParameters;
    caloHitParameters.m_positionVector = position;
    caloHitParameters.m_expectedDirection = pandora::CartesianVector(0.f, 0.f, 1.f);
    caloHitParameters.m_cellNormalVector = pandora::CartesianVector(0.f, 0.f, 1.f);
    caloHitParameters.m_cellGeometry = pandora::RECTANGULAR;
    caloHitParameters.m_cellSize0 = cellSize0Cm;
    caloHitParameters.m_cellSize1 = cellSize1Cm;
    caloHitParameters.m_cellThickness = cellThicknessCm;
    caloHitParameters.m_nCellRadiationLengths = kHitThicknessCm / kScintillatorX0Cm;        // 1.6 / 41.31 = 0.039
    caloHitParameters.m_nCellInteractionLengths = kHitThicknessCm / kScintillatorLambdaICm; // 1.6 / 77.07 = 0.021
    caloHitParameters.m_time = timeNs;
    caloHitParameters.m_inputEnergy = energyGeV;
    caloHitParameters.m_mipEquivalentEnergy = energyGeV / kMipEnergyGeV;
    caloHitParameters.m_electromagneticEnergy = energyGeV;
    caloHitParameters.m_hadronicEnergy = energyGeV;
    caloHitParameters.m_isDigital = false;
    caloHitParameters.m_hitType = hitType;
    caloHitParameters.m_hitRegion = pandora::SINGLE_REGION;
    caloHitParameters.m_layer = layer;
    caloHitParameters.m_isInOuterSamplingLayer = false;
    caloHitParameters.m_pParentAddress = ToAddress(static_cast<std::uintptr_t>(hitAddress));
    caloHitParameters.m_larTPCVolumeId = m_tpcVolumeId;
    caloHitParameters.m_daughterVolumeId = 0;

    // As in TMSEventInput: the same hit goes to the Main instance and to this TMS instance
    PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, PandoraApi::CaloHit::Create(*m_pMainPandora, caloHitParameters, m_LArCaloHitFactory));
    PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=, PandoraApi::CaloHit::Create(*m_pPandora, caloHitParameters, m_LArCaloHitFactory));
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSRecoEventInput::LinkToTruth(const int iRecoHit, const int hitAddress, HitCounts &counts) const
{
    const TMSTruthMatcher::LinkResult result(m_truthMatcher ? m_truthMatcher->LinkHit(iRecoHit, hitAddress) : TMSTruthMatcher::LinkResult::NO_TRUTH);

    if (TMSTruthMatcher::LinkResult::LINKED == result)
        ++counts.m_nLinked;
    else if (TMSTruthMatcher::LinkResult::MISMATCH == result)
        ++counts.m_nTruthMismatch;
    else
        ++counts.m_nNoTruth;
}

//------------------------------------------------------------------------------------------------------------------------------------------

int TMSRecoEventInput::CreateTracks(int, int) const
{
    return 0;
}

} // namespace lar_nd_reco
