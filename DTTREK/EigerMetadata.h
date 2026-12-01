#ifndef DT_EIGER_METADATA_H
#define DT_EIGER_METADATA_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

class Cimage;
class Cimage_header;

namespace dtrek {
namespace eiger {

struct CEigerMetadata
{
    int nDim0 = 0;                   // x_pixels_in_detector (fast)
    int nDim1 = 0;                   // y_pixels_in_detector (slow)
    double dPixSize0_mm = 0.075;     // x_pixel_size * 1000
    double dPixSize1_mm = 0.075;     // y_pixel_size * 1000
    double dBeam0_px = 0.0;          // beam_center_x (pixels)
    double dBeam1_px = 0.0;          // beam_center_y (pixels)
    bool bHasBeamCenter = false;

    double dDistance_mm = 100.0;     // detector_distance * 1000
    double dTwoTheta_deg = 0.0;      // two_theta (deg)
    double dWavelength_A = 1.0;      // incident_wavelength (Angstrom)
    double dPolarization = 0.99;

    double dOmegaStart_deg = 0.0;
    double dOmegaIncrement_deg = 0.1;
    std::vector<double> vecOmegaValues_deg; // Optional per-frame omega array from HDF5
    double dChi_deg = 0.0;
    double dPhi_deg = 0.0;
    double dKappa_deg = 0.0;

    double dExposureTime_s = 0.01;   // count_time or frame_time
    double dFrameTime_s = 0.01;
    double dSaturationValue = 1000000.0; // countrate_correction_count_cutoff
    double dSensorThickness_m = 0.00045;

    std::string sDetectorDescription = "Dectris Eiger";
    std::string sDetectorNumber;
    std::string sMasterFilename;
    size_t nTotalImages = 0;
    size_t nTrigger = 1;

    // Optional bad-pixel / module-gap mask (size == nDim0 * nDim1; non-zero = masked)
    std::vector<uint32_t> vecPixelMask;

    double dGetFrameOmegaStart(size_t nFrameIndex) const
    {
        if (nFrameIndex < vecOmegaValues_deg.size())
            return vecOmegaValues_deg[nFrameIndex];
        return dOmegaStart_deg + static_cast<double>(nFrameIndex) * dOmegaIncrement_deg;
    }
};

// Populate a d*TREK Cimage_header from Eiger metadata for a specific 0-based frame index.
int nPopulateEigerHeader(const CEigerMetadata& oMeta,
                         Cimage_header* poHeader,
                         size_t nFrameIndex = 0,
                         const std::string& sFrameLabel = "");

// Populate Cimage directly in memory from Eiger metadata + int32_t pixel buffer.
int nLoadEigerFrameIntoImage(const CEigerMetadata& oMeta,
                             size_t nFrameIndex,
                             const int32_t* pnPixels,
                             size_t nElements,
                             Cimage& oImage,
                             const std::string& sFrameLabel = "");

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_METADATA_H
