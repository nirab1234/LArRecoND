/**
 *  @file   larrecond/LArPlugins/TMSPseudoLayerPlugin.cc
 *
 *  @brief  Implementation of the TMS pseudo layer plugin: one pseudo layer per TMS scintillator plane
 *
 *  $Log: $
 */

#include "Helpers/XmlHelper.h"

#include "larrecond/LArPlugins/TMSPseudoLayerPlugin.h"

#include <algorithm>
#include <iostream>

using namespace pandora;

namespace lar_nd_reco
{

TMSPseudoLayerPlugin::TMSPseudoLayerPlugin(const bool useXCoordinate) :
    m_useXCoordinate(useXCoordinate),
    m_planePositions(),
    m_boundaries(),
    // ATTN: an offset, so that "layer - n" in an algorithm cannot wrap around below zero (the LAr plugin uses 5000)
    m_zerothLayer(1000)
{
}

//------------------------------------------------------------------------------------------------------------------------------------------

unsigned int TMSPseudoLayerPlugin::GetPseudoLayer(const CartesianVector &positionVector) const
{
    const float coordinate(m_useXCoordinate ? positionVector.GetX() : positionVector.GetZ());

    // The boundaries are the midpoints between planes, so the number of boundaries below the position is the nearest plane.
    // Positions before the first plane or after the last one go to the first or last plane.
    const auto iter(std::upper_bound(m_boundaries.begin(), m_boundaries.end(), coordinate));

    return m_zerothLayer + static_cast<unsigned int>(iter - m_boundaries.begin());
}

//------------------------------------------------------------------------------------------------------------------------------------------

unsigned int TMSPseudoLayerPlugin::GetPseudoLayerAtIp() const
{
    return m_zerothLayer;
}

//------------------------------------------------------------------------------------------------------------------------------------------

std::vector<float> TMSPseudoLayerPlugin::GetDefaultPlanePositions()
{
    // v3 geometry (v2025.08.11), measured: 82 planes, RecoHitPos z of each RecoHitPlane in the TMSRECO files.
    // Spacing 6.5 cm (planes 0-34, thin steel), 7 cm, 9 cm (35-56, thick), 10 cm, 13 cm (57-81, double).
    std::vector<float> positions;
    float z(1111.25f);

    for (unsigned int plane = 0; plane < 82; ++plane)
    {
        positions.push_back(z);
        z += (plane < 34) ? 6.5f : (plane == 34) ? 7.f : (plane < 56) ? 9.f : (plane == 56) ? 10.f : 13.f;
    }

    return positions;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode TMSPseudoLayerPlugin::Initialize()
{
    if (m_planePositions.empty())
        m_planePositions = TMSPseudoLayerPlugin::GetDefaultPlanePositions();

    if (!std::is_sorted(m_planePositions.begin(), m_planePositions.end()))
    {
        std::cout << "TMSPseudoLayerPlugin::Initialize - PlanePositions must be in increasing order" << std::endl;
        return STATUS_CODE_INVALID_PARAMETER;
    }

    m_boundaries.clear();

    for (std::size_t i = 1; i < m_planePositions.size(); ++i)
        m_boundaries.push_back(0.5f * (m_planePositions.at(i - 1) + m_planePositions.at(i)));

    std::cout << "TMSPseudoLayerPlugin: " << m_planePositions.size() << " planes along Pandora " << (m_useXCoordinate ? "x" : "z") << ", "
              << m_planePositions.front() << " to " << m_planePositions.back() << " cm, pseudo layers " << m_zerothLayer << " to "
              << (m_zerothLayer + m_planePositions.size() - 1) << std::endl;

    return STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

StatusCode TMSPseudoLayerPlugin::ReadSettings(const TiXmlHandle xmlHandle)
{
    PANDORA_RETURN_RESULT_IF_AND_IF(
        STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadVectorOfValues(xmlHandle, "PlanePositions", m_planePositions));

    std::string coordinate;
    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "PlaneCoordinate", coordinate));

    if ("X" == coordinate || "x" == coordinate)
        m_useXCoordinate = true;
    else if ("Z" == coordinate || "z" == coordinate)
        m_useXCoordinate = false;
    else if (!coordinate.empty())
    {
        std::cout << "TMSPseudoLayerPlugin::ReadSettings - PlaneCoordinate must be X or Z, not " << coordinate << std::endl;
        return STATUS_CODE_INVALID_PARAMETER;
    }

    PANDORA_RETURN_RESULT_IF_AND_IF(STATUS_CODE_SUCCESS, STATUS_CODE_NOT_FOUND, !=, XmlHelper::ReadValue(xmlHandle, "ZerothLayer", m_zerothLayer));

    return STATUS_CODE_SUCCESS;
}

} // namespace lar_nd_reco
