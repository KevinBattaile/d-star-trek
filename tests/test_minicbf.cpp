#include "Cdetector.h"
#include "Cimage.h"
#include "Crotation.h"
#include "Csource.h"
#include "minicbf.h"

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool NearlyEqual(double a, double b, double tol = 1e-3)
{
    return std::fabs(a - b) <= tol;
}

} // namespace

int main()
{
    // 1. Test byte-offset codec round-trip across 1-byte, 2-byte, and 4-byte deltas
    std::vector<int32_t> codecInput = {
        0, 1, -1, -2, 125, 252, 252, -100, 10000, -25000, 120000, -1, 0, 1048500, 5
    };
    std::vector<uint8_t> encoded = vecMiniCBFEncodeByteOffset(codecInput.data(), codecInput.size());
    std::vector<int32_t> decoded(codecInput.size(), 0);
    if (0 != nMiniCBFDecodeByteOffset(encoded.data(), encoded.size(), decoded.data(), decoded.size()))
    {
        std::cerr << "FAIL: nMiniCBFDecodeByteOffset failed\n";
        return 1;
    }
    if (decoded != codecInput)
    {
        std::cerr << "FAIL: byte-offset round-trip mismatch\n";
        return 1;
    }

    // 2. Write a synthetic Dectris Pilatus miniCBF image and read it via Cimage
    constexpr int kDim0 = 32;
    constexpr int kDim1 = 24;
    std::vector<int32_t> pixels(kDim0 * kDim1, 0);
    for (int y = 0; y < kDim1; ++y)
    {
        for (int x = 0; x < kDim0; ++x)
        {
            if (x == 15)
                pixels[y * kDim0 + x] = -1; // simulated module gap
            else if (x == 10 && y == 12)
                pixels[y * kDim0 + x] = 85000; // tests 4-byte delta
            else if (x == 20 && y == 5)
                pixels[y * kDim0 + x] = 1200; // tests 2-byte delta
            else
                pixels[y * kDim0 + x] = (x + 2 * y) % 50;
        }
    }

    std::vector<uint8_t> binPayload = vecMiniCBFEncodeByteOffset(pixels.data(), pixels.size());

    std::ostringstream hdr;
    hdr << "###CBF: VERSION 1.5, CBFlib v0.7.8 - PILATUS detectors\r\n\r\n"
        << "data_test_0001\r\n\r\n"
        << "_array_data.header_convention \"PILATUS_1.2\"\r\n"
        << "_array_data.header_contents\r\n"
        << ";\r\n"
        << "# Detector: PILATUS 6M, S/N 60-0102\r\n"
        << "# Pixel_size 172e-6 m x 172e-6 m\r\n"
        << "# Silicon sensor, thickness 0.000320 m\r\n"
        << "# Exposure_time 0.2500000 s\r\n"
        << "# Count_cutoff 1048500 counts\r\n"
        << "# Wavelength 0.97940 A\r\n"
        << "# Detector_distance 0.25000 m\r\n"
        << "# Beam_xy (15.50, 11.25) pixels\r\n"
        << "# Start_angle 12.5000 deg.\r\n"
        << "# Angle_increment 0.2000 deg.\r\n"
        << "# Detector_2theta 0.0000 deg.\r\n"
        << "# Polarization 0.990\r\n"
        << ";\r\n\r\n"
        << "_array_data.data\r\n"
        << ";\r\n"
        << "--CIF-BINARY-FORMAT-SECTION--\r\n"
        << "Content-Type: application/octet-stream;\r\n"
        << "     conversions=\"x-CBF_BYTE_OFFSET\"\r\n"
        << "Content-Transfer-Encoding: BINARY\r\n"
        << "X-Binary-Size: " << binPayload.size() << "\r\n"
        << "X-Binary-ID: 1\r\n"
        << "X-Binary-Element-Type: \"signed 32-bit integer\"\r\n"
        << "X-Binary-Element-Byte-Order: LITTLE_ENDIAN\r\n"
        << "X-Binary-Number-of-Elements: " << pixels.size() << "\r\n"
        << "X-Binary-Size-Fastest-Dimension: " << kDim0 << "\r\n"
        << "X-Binary-Size-Second-Dimension: " << kDim1 << "\r\n"
        << "\r\n";

    const std::string cbfPath = "test_synthetic_0001.cbf";
    {
        std::ofstream out(cbfPath, std::ios::binary);
        if (!out)
        {
            std::cerr << "FAIL: unable to write temporary miniCBF file\n";
            return 1;
        }
        const std::string h = hdr.str();
        out.write(h.data(), static_cast<std::streamsize>(h.size()));
        const uint8_t marker[4] = {0x0c, 0x1a, 0x04, 0xd5};
        out.write(reinterpret_cast<const char*>(marker), 4);
        out.write(reinterpret_cast<const char*>(binPayload.data()),
                  static_cast<std::streamsize>(binPayload.size()));
        const std::string trailer = "\r\n--CIF-BINARY-FORMAT-SECTION----\r\n;\r\n";
        out.write(trailer.data(), static_cast<std::streamsize>(trailer.size()));
    }

    Cimage oImg(Cstring(cbfPath.c_str()));

    if (!oImg.bIsAvailable())
    {
        std::remove(cbfPath.c_str());
        std::cerr << "FAIL: Cimage failed to load synthetic miniCBF file\n";
        return 1;
    }

    if (oImg.nGetDimension(0) != kDim0 || oImg.nGetDimension(1) != kDim1)
    {
        std::cerr << "FAIL: miniCBF dimensions mismatch: "
                  << oImg.nGetDimension(0) << "x" << oImg.nGetDimension(1) << "\n";
        return 1;
    }

    if (!NearlyEqual(oImg.fGetSatValue(), 1048500.0, 1.0))
    {
        std::cerr << "FAIL: miniCBF saturation mismatch: " << oImg.fGetSatValue() << "\n";
        return 1;
    }

    // Verify all pixel values through Cimage's dispatched prfGetPixel
    for (int y = 0; y < kDim1; ++y)
    {
        for (int x = 0; x < kDim0; ++x)
        {
            float got = (oImg.*oImg.prfGetPixel)(x, y);
            float exp = static_cast<float>(pixels[y * kDim0 + x]);
            if (got != exp)
            {
                std::cerr << "FAIL: miniCBF pixel mismatch at (" << x << "," << y
                          << "): got " << got << ", expected " << exp << "\n";
                return 1;
            }
        }
    }

    // Verify d*TREK core geometry objects initialize cleanly from the mapped header
    Cdetector oDet(oImg.m_oHeader);
    Csource oSrc(oImg.m_oHeader);
    Crotation oRot(oImg.m_oHeader);
    std::remove(cbfPath.c_str());

    if (!oDet.bIsAvailable() || !oSrc.bIsAvailable() || !oRot.bIsAvailable())
    {
        std::cerr << "FAIL: d*TREK geometry objects failed to initialize from miniCBF header\n";
        return 1;
    }

    if (!NearlyEqual(oSrc.fGetWavelength(), 0.9794, 1e-4))
    {
        std::cerr << "FAIL: wavelength mismatch: " << oSrc.fGetWavelength() << "\n";
        return 1;
    }
    if (!NearlyEqual(oRot.fGetRotStart(), 12.5, 1e-3) ||
        !NearlyEqual(oRot.fGetIncrement(), 0.2, 1e-3))
    {
        std::cerr << "FAIL: rotation mismatch: start=" << oRot.fGetRotStart()
                  << " inc=" << oRot.fGetIncrement() << "\n";
        return 1;
    }

    std::cout << "PASS: miniCBF byte-offset codec, Cimage reader, and header geometry verified.\n";
    return 0;
}
