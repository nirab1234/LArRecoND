/**
 *  @file   larrecond/LArPlugins/TMSPseudoLayerPlugin.h
 *
 *  @brief  Header file for the TMS pseudo layer plugin: one pseudo layer per TMS scintillator plane
 *
 *  $Log: $
 */
#ifndef LAR_TMS_PSEUDO_LAYER_PLUGIN_H
#define LAR_TMS_PSEUDO_LAYER_PLUGIN_H 1

#include "Plugins/PseudoLayerPlugin.h"

#include <vector>

namespace lar_nd_reco
{

/**
 *  @brief  TMSPseudoLayerPlugin class
 *
 *  Pandora orders the hits of a cluster by pseudo layer and counts gaps in pseudo layers. The LAr plugin makes one layer per
 *  0.3 cm of Pandora z (one LAr wire). For TMS the natural layer is the scintillator plane, and the planes are not evenly
 *  spaced (6.5, 9 and 13 cm in the v3 geometry), so this plugin looks the position up in a table of plane positions:
 *
 *      pseudo layer = zeroth layer + index of the nearest plane
 *
 *  The plane coordinate is Pandora x for the 2D hits (TMSRECO: Pandora x = TMS z) and Pandora z for the 3D hits
 *  (TMSRECOTRACK: Pandora frame = TMS frame). The table and the coordinate can be set in the settings file:
 *
 *      <PseudoLayerPlugin>
 *          <PlaneCoordinate>X</PlaneCoordinate>
 *          <PlanePositions>1111.25 1117.75 ...</PlanePositions>   <!-- cm, increasing -->
 *      </PseudoLayerPlugin>
 */
class TMSPseudoLayerPlugin : public pandora::PseudoLayerPlugin
{
public:
    /**
     *  @brief  Constructor
     *
     *  @param  useXCoordinate whether the planes are along Pandora x (2D TMS hits) rather than Pandora z (3D TMS hits)
     */
    TMSPseudoLayerPlugin(const bool useXCoordinate);

    unsigned int GetPseudoLayer(const pandora::CartesianVector &positionVector) const;
    unsigned int GetPseudoLayerAtIp() const;

    /**
     *  @brief  The plane positions of the v3 TMS geometry (cm), measured from the RecoHits of the v3 TMSRECO files
     */
    static std::vector<float> GetDefaultPlanePositions();

private:
    pandora::StatusCode Initialize();
    pandora::StatusCode ReadSettings(const pandora::TiXmlHandle xmlHandle);

    bool m_useXCoordinate;               ///< Whether the plane coordinate is Pandora x (else Pandora z)
    std::vector<float> m_planePositions; ///< The plane positions along the plane coordinate (cm), increasing
    std::vector<float> m_boundaries;     ///< The midpoints between neighbouring planes (cm)
    unsigned int m_zerothLayer;          ///< The pseudo layer of the first plane
};

} // namespace lar_nd_reco

#endif // #ifndef LAR_TMS_PSEUDO_LAYER_PLUGIN_H
