/**
 *  @file   larrecond/LArObjects/TMSCoordinateFiller.h
 *
 *  @brief  Header file for the TMS coordinate filler: gives each TMS hit the transverse coordinate its bar does not measure
 *
 *  $Log: $
 */
#ifndef PANDORA_TMS_COORDINATE_FILLER_H
#define PANDORA_TMS_COORDINATE_FILLER_H 1

#include <map>
#include <utility>
#include <vector>

class TTree;

namespace lar_nd_reco
{

/**
 *  @brief  TMSCoordinateFiller class
 *
 *  A TMS bar measures one transverse coordinate (bar type 1: x, bar type 0: y) and the plane z. This class fills in the
 *  other one, from the hits of the same particle in the bars of the other type, interpolated along z:
 *   - FillHits, for the Line_Candidates RecoHits: dune-tms stores 2D lines of each bar type. Each line of x-measuring hits
 *     is paired with the line of y-measuring hits whose first and last z are closest, and a RecoHit on a paired line takes
 *     its other coordinate from the partner line. RecoHits on no line, or on an unpaired line, cannot be filled.
 *   - FillTrackProfiles and Interpolate, for the dune-tms 3D tracks (Reco_Tree): the same interpolation, with the track's
 *     own hits of the other bar type.
 *  It uses reconstructed quantities only, never the truth. All lengths are in mm, as in the file.
 */
class TMSCoordinateFiller
{
public:
    static constexpr int BAR_TYPE_MEASURES_X{1};        ///< RecoHitBarType of the x-measuring bars (v3 files)
    static constexpr int BAR_TYPE_MEASURES_Y{0};        ///< RecoHitBarType of the y-measuring bars (v3 files)
    static constexpr float MAX_COORDINATE_MM{1.e5f};    ///< Coordinates beyond this are placeholders, not positions

    /**
     *  @brief  A measured coordinate along z: (z, coordinate) points, sorted by z, one per z
     */
    typedef std::vector<std::pair<float, float>> TrackProfile;

    /**
     *  @brief  A RecoHit with both transverse coordinates
     */
    struct FilledHit
    {
        int m_iRecoHit{-1}; ///< The RecoHit index in the loaded input entry
        float m_x{0.f};     ///< x: measured, or filled from the partner line
        float m_y{0.f};     ///< y: measured, or filled from the partner line
        float m_z{0.f};     ///< z: the plane
    };

    /**
     *  @brief  Why RecoHits could not be filled
     */
    struct SkipCounts
    {
        int m_nBadValue{0};      ///< Non-finite or unphysical position, or unknown bar type
        int m_nNotOnLine{0};     ///< On no dune-tms line
        int m_nNoPartnerLine{0}; ///< On a line with no partner line of the other bar type
    };

    /**
     *  @brief  Constructor: connect the line branches of the input tree
     *
     *  @param  pInputTree the Line_Candidates tree (owned by the file)
     */
    TMSCoordinateFiller(TTree *pInputTree);

    /**
     *  @brief  Whether the line branches could be connected; if not, FillHits must not be used
     */
    bool IsAvailable() const;

    /**
     *  @brief  Fill the missing coordinate of the RecoHits of the loaded input entry
     *
     *  @param  nHits the number of RecoHits
     *  @param  pos the RecoHit positions, RecoHitPos[nHits][4]: x, y, z, t
     *  @param  barType the RecoHit bar types, RecoHitBarType[nHits]
     *  @param  hits to receive the RecoHits that could be filled
     *  @param  counts to receive the numbers of RecoHits that could not
     */
    void FillHits(int nHits, const float *pos, const int *barType, std::vector<FilledHit> &hits, SkipCounts &counts) const;

    /**
     *  @brief  The profiles of one track's measured coordinates: x(z) from its x-measuring hits, y(z) from its y-measuring hits
     *
     *  @param  pos the track hit positions [nHits][4]: x, y, z, t
     *  @param  barType the track hit bar types [nHits]
     *  @param  nHits the number of track hits
     *  @param  xOfZ to receive x(z)
     *  @param  yOfZ to receive y(z)
     */
    static void FillTrackProfiles(const float *pos, const int *barType, int nHits, TrackProfile &xOfZ, TrackProfile &yOfZ);

    /**
     *  @brief  Linear interpolation of a profile at z; outside the profile, the value at its nearest end
     *
     *  @param  profile the profile (must not be empty)
     *  @param  z where to interpolate
     */
    static float Interpolate(const TrackProfile &profile, float z);

private:
    /**
     *  @brief  One dune-tms 2D line
     */
    struct Line
    {
        std::vector<std::pair<float, float>> m_points; ///< The line's hits as stored, (z, coordinate)
        TrackProfile m_profile;                        ///< Sorted by z, one point per z (the mean of the hits in that plane)
    };

    /**
     *  @brief  Read the lines of one bar type from its branch buffers: nLineHits[nLines], linePos[10][200][2]
     */
    static std::vector<Line> ReadLines(int nLines, const std::vector<int> &nLineHits, const std::vector<float> &linePos);

    /**
     *  @brief  Pair the lines of x-measuring hits with the lines of y-measuring hits (one particle seen by both bar types)
     *
     *  @return x line index -> y line index
     */
    static std::map<int, int> PairLines(const std::vector<Line> &xLines, const std::vector<Line> &yLines);

    // ATTN: dune-tms calls the lines of x-measuring hits "Y" and the lines of y-measuring hits "X"
    int m_nXLines;                 ///< nLinesY: number of lines of x-measuring hits
    int m_nYLines;                 ///< nLinesX: number of lines of y-measuring hits
    std::vector<int> m_nXLineHits; ///< nHitsInTrackY[nLinesY]
    std::vector<int> m_nYLineHits; ///< nHitsInTrackX[nLinesX]
    std::vector<float> m_xLinePos; ///< TrackHitPosY[10][200][2]: (z, x)
    std::vector<float> m_yLinePos; ///< TrackHitPosX[10][200][2]: (z, y)
    bool m_isAvailable;            ///< Whether the line branches are connected

    // The branches point at the members above, so the object must stay where it is
    TMSCoordinateFiller(const TMSCoordinateFiller &) = delete;
    TMSCoordinateFiller &operator=(const TMSCoordinateFiller &) = delete;
};

} // namespace lar_nd_reco

#endif
