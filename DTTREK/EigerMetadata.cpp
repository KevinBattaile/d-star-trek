#include "EigerMetadata.h"

#include <cstdio>
#include <cstdlib>
#include <string>

#include "Cimage.h"
#include "Cimage_header.h"
#include "dtrekdefs.h"
#include "dtreksys.h"

namespace dtrek {
namespace eiger {

namespace {

int ParseEigerSerial(const std::string& sn)
{
    if (sn.empty())
        return 0;
    // Handle Eiger strings like "E-32-0123" -> numeric portion
    std::string digits;
    for (char c : sn)
    {
        if (c >= '0' && c <= '9')
            digits.push_back(c);
    }
    return digits.empty() ? 0 : std::atoi(digits.c_str());
}

} // namespace

int nPopulateEigerHeader(const CEigerMetadata& oMeta,
                         Cimage_header* poHeader,
                         size_t nFrameIndex,
                         const std::string& sFrameLabel)
{
    if (!poHeader || oMeta.nDim0 <= 0 || oMeta.nDim1 <= 0)
        return 1;

    const Cstring sPrefix = "EIGER_";
    int a2nDims[2] = {oMeta.nDim0, oMeta.nDim1};
    float a10fTemp[10];

    poHeader->nReplaceValue(D_K_OriginalImageFormat,
                            Cimage_header::sGetFormatTypeName(enImage_format_EIGER_HDF5));
    poHeader->nReplaceValue(Cstring(D_K_Type), Cstring("mad"));
    poHeader->nReplaceValue(Cstring(D_K_Dim), Cstring("2"));
    poHeader->nReplaceValue(Cstring(D_K_Size1), a2nDims[0]);
    poHeader->nReplaceValue(Cstring(D_K_Size2), a2nDims[1]);
    poHeader->nReplaceValue(Cstring(D_K_DataType), Cstring(D_K_LongInt));
    poHeader->nReplaceValue(Cstring(D_K_ByteOrder), sGetByteOrderCPU());
    poHeader->nReplaceValue(Cstring(D_K_Compression), Cstring("None"));
    poHeader->nReplaceValue(Cstring(D_K_DtdisplayOrientation), Cstring("-X+Y"));

    poHeader->nReplaceValue(Cstring(D_K_DetectorNumber), 1);
    poHeader->nReplaceValue(Cstring(D_K_DetectorNames), sPrefix);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorDimensions, 2, a2nDims);

    a10fTemp[0] = static_cast<float>(oMeta.nDim0 * oMeta.dPixSize0_mm);
    a10fTemp[1] = static_cast<float>(oMeta.nDim1 * oMeta.dPixSize1_mm);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorSize, 2, a10fTemp, 5);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorDescription,
                            Cstring(oMeta.sDetectorDescription.c_str()));
    poHeader->nReplaceValue(sPrefix + D_K_DetectorVectors, Cstring("1 0 0 0 1 0"));

    if (!oMeta.sDetectorNumber.empty())
    {
        poHeader->nReplaceValue("DETECTOR_SN", ParseEigerSerial(oMeta.sDetectorNumber));
        poHeader->nReplaceValue("EIGER_DETECTOR_NUMBER", Cstring(oMeta.sDetectorNumber.c_str()));
    }
    if (oMeta.dSensorThickness_m > 0.0)
    {
        poHeader->nReplaceValue("EIGER_SENSOR_THICKNESS", oMeta.dSensorThickness_m, 6);
    }

    poHeader->nReplaceValue(sPrefix + D_K_GonioNumValues, 6);
    poHeader->nReplaceValue(sPrefix + D_K_GonioUnits, Cstring("deg deg deg mm mm mm"));
    poHeader->nReplaceValue(sPrefix + D_K_GonioNames,
                            Cstring("RotZ RotX/Swing RotY TransX TransY TransZ/Dist"));
    poHeader->nReplaceValue(sPrefix + D_K_GonioVectors,
                            Cstring("0 0 1 1 0 0 0 1 0 1 0 0 0 1 0 0 0 -1"));

    a10fTemp[0] = 0.0f;
    a10fTemp[1] = static_cast<float>(oMeta.dTwoTheta_deg);
    a10fTemp[2] = 0.0f;
    a10fTemp[3] = 0.0f;
    a10fTemp[4] = 0.0f;
    a10fTemp[5] = static_cast<float>(oMeta.dDistance_mm);
    poHeader->nReplaceValue(sPrefix + D_K_GonioValues, 6, a10fTemp, 3);

    poHeader->nReplaceValue(sPrefix + D_K_NonunfType, Cstring(D_K_NonunfStateNone));
    poHeader->nReplaceValue(sPrefix + D_K_NonunfInfo, Cstring("None"));

    const double beam0 = oMeta.bHasBeamCenter ? oMeta.dBeam0_px : 0.5 * oMeta.nDim0;
    const double beam1 = oMeta.bHasBeamCenter ? oMeta.dBeam1_px : 0.5 * oMeta.nDim1;

    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionType, Cstring(D_K_SpatialTypeSimple));
    a10fTemp[0] = static_cast<float>(beam0);
    a10fTemp[1] = static_cast<float>(beam1);
    a10fTemp[2] = static_cast<float>(oMeta.dPixSize0_mm);
    a10fTemp[3] = static_cast<float>(oMeta.dPixSize1_mm);
    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionInfo, 4, a10fTemp, 5);
    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionVectors, Cstring("1 0 0 -1"));

    poHeader->nReplaceValue(Cstring(D_K_SaturatedValue),
                            static_cast<INT4>(oMeta.dSaturationValue));
    poHeader->nReplaceValue(Cstring(D_K_MinRawPixOKValue), 0);

    // Source
    a10fTemp[0] = 1.0f;
    a10fTemp[1] = static_cast<float>(oMeta.dWavelength_A);
    poHeader->nReplaceValue(Cstring(D_K_SourcePrefix) + D_K_Wavelength, 2, a10fTemp, 6);

    a10fTemp[0] = static_cast<float>(oMeta.dPolarization);
    a10fTemp[1] = 0.0f;
    a10fTemp[2] = 1.0f;
    a10fTemp[3] = 0.0f;
    poHeader->nReplaceValue(Cstring(D_K_SourcePolarz), 4, a10fTemp);
    poHeader->nReplaceValue(Cstring(D_K_SourceSpectralDispersion), Cstring("0.0002 0.0002"));
    poHeader->nReplaceValue(Cstring(D_K_SourceCrossfire), Cstring("0.0002 0.0002 0.0 0.0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceSize), Cstring("0.0 0.0 0.0 0.0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceVectors), Cstring("0 0 1 0 1 0 1 0 0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceValues), Cstring("0 0"));

    // Crystal goniometer & per-frame rotation
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioNumValues, 3);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioNames, Cstring("Omega Chi Phi"));
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioUnits, Cstring("deg deg deg"));
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioVectors,
                            Cstring("1 0 0 0 0 1 1 0 0"));

    a10fTemp[0] = 0.0f;
    a10fTemp[1] = static_cast<float>(oMeta.dChi_deg);
    a10fTemp[2] = static_cast<float>(oMeta.dPhi_deg);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioValues, 3, a10fTemp, 3);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioDescription,
                            Cstring("Eiger single-axis/3-circle"));

    const double omegaStart = oMeta.dGetFrameOmegaStart(nFrameIndex);
    const double omegaEnd = omegaStart + oMeta.dOmegaIncrement_deg;

    a10fTemp[0] = static_cast<float>(omegaStart);
    a10fTemp[1] = static_cast<float>(omegaEnd);
    a10fTemp[2] = static_cast<float>(oMeta.dOmegaIncrement_deg);
    a10fTemp[3] = static_cast<float>(oMeta.dExposureTime_s);
    a10fTemp[4] = 1.0f;
    a10fTemp[5] = 0.0f;
    a10fTemp[6] = 0.0f;
    a10fTemp[7] = 0.0f;
    a10fTemp[8] = 0.0f;
    a10fTemp[9] = 0.0f;

    poHeader->nReplaceValue(Cstring(D_K_Rotation), 10, a10fTemp, 4);
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_Rotation, 10, a10fTemp, 4);
    poHeader->nReplaceValue(Cstring(D_K_RotAxisName), Cstring("Omega"));
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_RotAxisName, Cstring("Omega"));

    a10fTemp[0] = 1.0f;
    a10fTemp[1] = 0.0f;
    a10fTemp[2] = 0.0f;
    poHeader->nReplaceValue(Cstring(D_K_RotVector), 3, a10fTemp, 4);
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_RotVector, 3, a10fTemp, 4);

    // Scan template / sequence info
    if (!oMeta.sMasterFilename.empty())
    {
        std::string tmpl = oMeta.sMasterFilename + ":????";
        poHeader->nReplaceValue(Cstring(D_K_ScanTemplate), Cstring(tmpl.c_str()));
    }
    int a3nSeqInfo[3] = {static_cast<int>(nFrameIndex), 1,
                         static_cast<int>(oMeta.nTotalImages > 0 ? oMeta.nTotalImages : 1)};
    poHeader->nReplaceValue(Cstring(D_K_ScanSeqInfo), 3, a3nSeqInfo);

    if (!sFrameLabel.empty())
        poHeader->nReplaceValue(Cimage_header::ms_sFilename, Cstring(sFrameLabel.c_str()));
    else if (!oMeta.sMasterFilename.empty())
    {
        std::string label = oMeta.sMasterFilename + ":" + std::to_string(nFrameIndex);
        poHeader->nReplaceValue(Cimage_header::ms_sFilename, Cstring(label.c_str()));
    }

    poHeader->vSetState(eImage_header_available_state);
    return 0;
}

int nLoadEigerFrameIntoImage(const CEigerMetadata& oMeta,
                             size_t nFrameIndex,
                             const int32_t* pnPixels,
                             size_t nElements,
                             Cimage& oImage,
                             const std::string& sFrameLabel)
{
    if (!pnPixels || oMeta.nDim0 <= 0 || oMeta.nDim1 <= 0)
        return 1;
    const size_t expected = static_cast<size_t>(oMeta.nDim0) * static_cast<size_t>(oMeta.nDim1);
    if (nElements != expected)
        return 2;

    Cimage_header oHeader;
    if (0 != nPopulateEigerHeader(oMeta, &oHeader, nFrameIndex, sFrameLabel))
        return 3;

    std::string label = sFrameLabel;
    if (label.empty() && !oMeta.sMasterFilename.empty())
        label = oMeta.sMasterFilename + ":" + std::to_string(nFrameIndex);

    return oImage.nLoadFromMemory(oHeader, pnPixels, oMeta.nDim0, oMeta.nDim1,
                                  Cstring(label.c_str()));
}

} // namespace eiger
} // namespace dtrek
