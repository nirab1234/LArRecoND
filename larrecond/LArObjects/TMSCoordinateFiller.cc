/**
 *  @file   larrecond/LArObjects/TMSCoordinateFiller.cc
 *
 *  @brief  Implementation of the TMS coordinate filler: gives each TMS hit the transverse coordinate its bar does not measure
 *
 *  $Log: $
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <tuple>

#include "larrecond/LArObjects/TMSCoordinateFiller.h"

#include "TTree.h"

namespace
{
// Line_Candidates lines: TrackHitPosX/Y are [10][200][2] arrays of (z, coordinate) in mm; unused slots hold -1e9.
const int kMaxLines{10};
const int kMaxHitsPerLine{200};
const float kMinLineCoordinateMm{-1.e6f};

// Pairing of a line of x-measuring hits with a line of y-measuring hits: cost = |difference of first z| + |difference of
// last z| (mm); pairs are taken cheapest first, each line used once, up to this cost. Chosen on file 191 (truth used only
// to score): 2000 mm puts 39% of the RecoHits in 3D with 6.7% of them > 30 cm off (dune-tms Reco_Tree: 37% and 11%);
// 1000 mm: 34% and 5.2%; 4000 mm: 43% and 9.3%. A time term did not help.
const float kMaxLinePairCostMm{2000.f};

/**
 *  @brief  Connect a branch, reporting (not throwing) when it is missing
 */
template <typename T>
bool ConnectBranch(TTree *const pTree, const char *const name, T *const pAddress)
{
    if (!pTree->GetBranch(name))
    {
        std::cout << "TMSCoordinateFiller: tree " << pTree->GetName() << " has no branch " << name << std::endl;
        return false;
    }

    pTree->SetBranchStatus(name, 1);
    return (pTree->SetBranchAddress(name, pAddress) >= 0);
}

/**
 *  @brief  Sums of a coordinate per plane: z -> (sum, number of hits)
 */
typedef std::map<float, std::pair<double, int>> PlaneSums;

/**
 *  @brief  Add one hit to the sums of its plane
 */
void AddToPlane(PlaneSums &sums, const float z, const float coordinate)
{
    std::pair<double, int> &sum(sums[z]);
    sum.first += coordinate;
    ++sum.second;
}

/**
 *  @brief  The mean coordinate of each plane, in order of z
 */
lar_nd_reco::TMSCoordinateFiller::TrackProfile ToProfile(const PlaneSums &sums)
{
    lar_nd_reco::TMSCoordinateFiller::TrackProfile profile;

    for (const auto &entry : sums)
        profile.emplace_back(entry.first, static_cast<float>(entry.second.first / entry.second.second));

    return profile;
}
} // namespace

namespace lar_nd_reco
{

TMSCoordinateFiller::TMSCoordinateFiller(TTree *pInputTree) :
    m_nXLines{0},
    m_nYLines{0},
    m_nXLineHits{},
    m_nYLineHits{},
    m_xLinePos(static_cast<std::size_t>(kMaxLines * kMaxHitsPerLine * 2)),
    m_yLinePos(static_cast<std::size_t>(kMaxLines * kMaxHitsPerLine * 2)),
    m_isAvailable{false}
{
    // dune-tms names a line by the view it lives in: its "Y" lines hold the x-measuring hits as (z, x), its "X" lines the
    // y-measuring hits as (z, y) (checked on file 191: every line point is a RecoHit of that bar type, same z and coordinate)
    if (!pInputTree || !ConnectBranch(pInputTree, "nLinesY", &m_nXLines) || !ConnectBranch(pInputTree, "nLinesX", &m_nYLines))
        return;

    // nHitsInTrackX/Y have one value per line: size them to the most lines in a slice
    const int nMaxInFile(static_cast<int>(std::max(pInputTree->GetMaximum("nLinesX"), pInputTree->GetMaximum("nLinesY"))));
    m_nXLineHits.resize(static_cast<std::size_t>(std::max(kMaxLines, nMaxInFile)));
    m_nYLineHits.resize(static_cast<std::size_t>(std::max(kMaxLines, nMaxInFile)));

    m_isAvailable = ConnectBranch(pInputTree, "nHitsInTrackY", m_nXLineHits.data()) &&
        ConnectBranch(pInputTree, "nHitsInTrackX", m_nYLineHits.data()) && ConnectBranch(pInputTree, "TrackHitPosY", m_xLinePos.data()) &&
        ConnectBranch(pInputTree, "TrackHitPosX", m_yLinePos.data());
}

//------------------------------------------------------------------------------------------------------------------------------------------

bool TMSCoordinateFiller::IsAvailable() const
{
    return m_isAvailable;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSCoordinateFiller::FillHits(
    const int nHits, const float *const pos, const int *const barType, std::vector<FilledHit> &hits, SkipCounts &counts) const
{
    hits.clear();
    counts = SkipCounts();

    // 1. The lines of each bar type, and the x/y pairs (one particle seen by both bar types)
    const std::vector<Line> xLines(ReadLines(m_nXLines, m_nXLineHits, m_xLinePos));
    const std::vector<Line> yLines(ReadLines(m_nYLines, m_nYLineHits, m_yLinePos));
    const std::map<int, int> xToY(PairLines(xLines, yLines));
    std::map<int, int> yToX;

    for (const auto &pair : xToY)
        yToX[pair.second] = pair.first;

    // 2. The line of each line point, by (bar type, z, measured coordinate) in units of 0.1 mm. A point on two lines of the
    //    same bar type keeps the first.
    std::map<std::tuple<int, long, long>, int> pointToLine;

    for (const int type : {BAR_TYPE_MEASURES_X, BAR_TYPE_MEASURES_Y})
    {
        const std::vector<Line> &lines((BAR_TYPE_MEASURES_X == type) ? xLines : yLines);

        for (std::size_t k = 0; k < lines.size(); ++k)
        {
            for (const auto &point : lines[k].m_points)
                pointToLine.emplace(std::make_tuple(type, std::lround(10.f * point.first), std::lround(10.f * point.second)), static_cast<int>(k));
        }
    }

    // 3. Each RecoHit: its measured coordinate, and the other one interpolated along z from the line paired with its own line
    for (int iHit = 0; iHit < nHits; ++iHit)
    {
        const float *const p(pos + 4 * iHit); // x, y, z, t; the unmeasured coordinate is -99999000
        const int type(barType[iHit]);
        const bool measuresX(BAR_TYPE_MEASURES_X == type);
        const float measured(measuresX ? p[0] : p[1]);

        if ((!measuresX && BAR_TYPE_MEASURES_Y != type) || !std::isfinite(measured) || !std::isfinite(p[2]) || std::fabs(measured) > MAX_COORDINATE_MM)
        {
            ++counts.m_nBadValue;
            continue;
        }

        const auto lineIter(pointToLine.find(std::make_tuple(type, std::lround(10.f * p[2]), std::lround(10.f * measured))));

        if (pointToLine.end() == lineIter)
        {
            ++counts.m_nNotOnLine;
            continue;
        }

        const std::map<int, int> &partners(measuresX ? xToY : yToX);
        const auto partnerIter(partners.find(lineIter->second));

        if (partners.end() == partnerIter)
        {
            ++counts.m_nNoPartnerLine;
            continue;
        }

        // The missing coordinate: the partner line's measured coordinate at this hit's z
        const Line &partner(measuresX ? yLines.at(partnerIter->second) : xLines.at(partnerIter->second));
        const float other(Interpolate(partner.m_profile, p[2]));

        FilledHit hit;
        hit.m_iRecoHit = iHit;
        hit.m_x = measuresX ? measured : other;
        hit.m_y = measuresX ? other : measured;
        hit.m_z = p[2];
        hits.push_back(hit);
    }
}

//------------------------------------------------------------------------------------------------------------------------------------------

void TMSCoordinateFiller::FillTrackProfiles(
    const float *const pos, const int *const barType, const int nHits, TrackProfile &xOfZ, TrackProfile &yOfZ)
{
    PlaneSums xSums, ySums;

    for (int k = 0; k < nHits; ++k)
    {
        const float *const p(pos + 4 * k);

        if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]) || std::fabs(p[0]) > MAX_COORDINATE_MM ||
            std::fabs(p[1]) > MAX_COORDINATE_MM)
            continue;

        if (BAR_TYPE_MEASURES_X == barType[k])
            AddToPlane(xSums, p[2], p[0]);
        else if (BAR_TYPE_MEASURES_Y == barType[k])
            AddToPlane(ySums, p[2], p[1]);
    }

    xOfZ = ToProfile(xSums);
    yOfZ = ToProfile(ySums);
}

//------------------------------------------------------------------------------------------------------------------------------------------

float TMSCoordinateFiller::Interpolate(const TrackProfile &profile, const float z)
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

//------------------------------------------------------------------------------------------------------------------------------------------

std::vector<TMSCoordinateFiller::Line> TMSCoordinateFiller::ReadLines(
    const int nLines, const std::vector<int> &nLineHits, const std::vector<float> &linePos)
{
    std::vector<Line> lines(static_cast<std::size_t>(std::max(0, std::min(nLines, kMaxLines))));

    for (std::size_t k = 0; k < lines.size(); ++k)
    {
        PlaneSums sums;
        const int n(std::min(nLineHits.at(k), kMaxHitsPerLine));

        for (int i = 0; i < n; ++i)
        {
            const float *const p(&linePos.at(2 * (k * kMaxHitsPerLine + i))); // z, coordinate

            if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || p[0] < kMinLineCoordinateMm || std::fabs(p[1]) > MAX_COORDINATE_MM)
                continue;

            lines[k].m_points.emplace_back(p[0], p[1]);
            AddToPlane(sums, p[0], p[1]);
        }

        lines[k].m_profile = ToProfile(sums);
    }

    return lines;
}

//------------------------------------------------------------------------------------------------------------------------------------------

std::map<int, int> TMSCoordinateFiller::PairLines(const std::vector<Line> &xLines, const std::vector<Line> &yLines)
{
    std::vector<std::tuple<float, int, int>> candidates; // (cost, x line, y line)

    for (std::size_t a = 0; a < xLines.size(); ++a)
    {
        for (std::size_t b = 0; b < yLines.size(); ++b)
        {
            const TrackProfile &xProfile(xLines[a].m_profile), &yProfile(yLines[b].m_profile);

            if (xProfile.empty() || yProfile.empty())
                continue;

            const float cost(std::fabs(xProfile.front().first - yProfile.front().first) + std::fabs(xProfile.back().first - yProfile.back().first));

            if (cost < kMaxLinePairCostMm)
                candidates.emplace_back(cost, static_cast<int>(a), static_cast<int>(b));
        }
    }

    // Cheapest pairs first, each line at most once
    std::sort(candidates.begin(), candidates.end());
    std::map<int, int> xToY;
    std::set<int> usedY;

    for (const auto &candidate : candidates)
    {
        const int a(std::get<1>(candidate)), b(std::get<2>(candidate));

        if (xToY.count(a) || usedY.count(b))
            continue;

        xToY[a] = b;
        usedY.insert(b);
    }

    return xToY;
}

} // namespace lar_nd_reco
