#include "minicbf.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "Cimage_header.h"
#include "dtrekdefs.h"
#include "dtreksys.h"

namespace {

constexpr uint8_t kCbfBinaryMarker[4] = {0x0c, 0x1a, 0x04, 0xd5};

inline int16_t ReadLE16(const uint8_t* p)
{
    uint16_t u = static_cast<uint16_t>(p[0]) |
                 (static_cast<uint16_t>(p[1]) << 8);
    return static_cast<int16_t>(u);
}

inline int32_t ReadLE32(const uint8_t* p)
{
    uint32_t u = static_cast<uint32_t>(p[0]) |
                 (static_cast<uint32_t>(p[1]) << 8) |
                 (static_cast<uint32_t>(p[2]) << 16) |
                 (static_cast<uint32_t>(p[3]) << 24);
    return static_cast<int32_t>(u);
}

inline void WriteLE16(std::vector<uint8_t>& out, int16_t v)
{
    uint16_t u = static_cast<uint16_t>(v);
    out.push_back(static_cast<uint8_t>(u & 0xFF));
    out.push_back(static_cast<uint8_t>((u >> 8) & 0xFF));
}

inline void WriteLE32(std::vector<uint8_t>& out, int32_t v)
{
    uint32_t u = static_cast<uint32_t>(v);
    out.push_back(static_cast<uint8_t>(u & 0xFF));
    out.push_back(static_cast<uint8_t>((u >> 8) & 0xFF));
    out.push_back(static_cast<uint8_t>((u >> 16) & 0xFF));
    out.push_back(static_cast<uint8_t>((u >> 24) & 0xFF));
}

std::string Trim(const std::string& s)
{
    size_t start = 0;
    while (start < s.size() && std::isspace(static_cast<unsigned char>(s[start])))
        ++start;
    size_t end = s.size();
    while (end > start && std::isspace(static_cast<unsigned char>(s[end - 1])))
        --end;
    return s.substr(start, end - start);
}

std::string ToLower(std::string s)
{
    for (char& c : s)
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

struct MiniCBFInfo
{
    int nSize1 = 0;
    int nSize2 = 0;
    size_t nElements = 0;
    size_t nBinarySize = 0;
    size_t nBinaryOffset = 0;
    int nElementBytes = 4;
    bool bElementSigned = true;
    bool bByteOffset = false;
    bool bUncompressed = false;

    double dPixSize0_mm = 0.172;
    double dPixSize1_mm = 0.172;
    double dExpTime = 1.0;
    double dWavelength = 1.0;
    double dDetDist_mm = 100.0;
    double dDet2Theta = 0.0;
    double dBeam0 = 0.0;
    double dBeam1 = 0.0;
    bool bBeamFound = false;
    double dRotStart = 0.0;
    double dRotInc = 1.0;
    double dOmega = 0.0;
    double dChi = 0.0;
    double dKappa = 0.0;
    double dPhi = 0.0;
    double dPolarz = 0.99;
    double dSatVal = 1048512.0;
    std::string sSensorThickness;
    std::string sOscAxis = "Omega";
    std::string sDetectorDesc = "PILATUS miniCBF";
    int nSerialNumber = 0;
    bool bHasSerial = false;
};

// Locate binary marker (0x0c 0x1a 0x04 0xd5) in file and read ASCII header before it.
bool ReadHeaderTextAndOffset(const std::string& path,
                             std::string& headerText,
                             size_t& binaryOffset)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        return false;

    // Read in chunks up to 4 MiB looking for the 4-byte CBF binary marker
    constexpr size_t kMaxHeaderScan = 4 * 1024 * 1024;
    constexpr size_t kChunk = 8192;
    std::string buf;
    buf.reserve(16384);

    char chunk[kChunk];
    while (buf.size() < kMaxHeaderScan && in)
    {
        in.read(chunk, static_cast<std::streamsize>(kChunk));
        std::streamsize got = in.gcount();
        if (got <= 0)
            break;
        size_t searchFrom = buf.size() >= 3 ? buf.size() - 3 : 0;
        buf.append(chunk, static_cast<size_t>(got));

        for (size_t pos = searchFrom; pos + 4 <= buf.size(); ++pos)
        {
            if (static_cast<uint8_t>(buf[pos]) == kCbfBinaryMarker[0] &&
                static_cast<uint8_t>(buf[pos + 1]) == kCbfBinaryMarker[1] &&
                static_cast<uint8_t>(buf[pos + 2]) == kCbfBinaryMarker[2] &&
                static_cast<uint8_t>(buf[pos + 3]) == kCbfBinaryMarker[3])
            {
                headerText.assign(buf.data(), pos);
                binaryOffset = pos + 4;
                return true;
            }
        }
    }

    return false;
}

std::vector<std::string> SplitTokens(const std::string& line)
{
    std::vector<std::string> tokens;
    std::string cur;
    for (char c : line)
    {
        if (c == '#' || c == ' ' || c == '\t' || c == '\r' || c == '\n' ||
            c == ',' || c == ';' || c == '=' || c == '(' || c == ')')
        {
            if (!cur.empty())
            {
                tokens.push_back(cur);
                cur.clear();
            }
        }
        else
        {
            cur.push_back(c);
        }
    }
    if (!cur.empty())
        tokens.push_back(cur);
    return tokens;
}

bool ParseDouble(const std::string& s, double& out)
{
    char* end = nullptr;
    out = std::strtod(s.c_str(), &end);
    return end != s.c_str();
}

int ParseSerialNumber(const std::string& sn)
{
    size_t dash = sn.find('-');
    if (dash != std::string::npos)
    {
        int before = std::atoi(sn.substr(0, dash).c_str()) * 100;
        std::string after = sn.substr(dash + 1);
        size_t dash2 = after.find('-');
        if (dash2 != std::string::npos)
            after = after.substr(0, dash2);
        if (after.empty())
            after = "0000";
        std::string combined = std::to_string(before) + after;
        return std::atoi(combined.c_str());
    }
    return std::atoi(sn.c_str());
}

bool ParseMiniCBFHeaderText(const std::string& headerText,
                            size_t binaryOffset,
                            MiniCBFInfo& info)
{
    if (headerText.compare(0, 7, "###CBF:") != 0)
        return false;

    info.nBinaryOffset = binaryOffset;

    std::istringstream iss(headerText);
    std::string line;
    bool bSawBinarySection = false;

    while (std::getline(iss, line))
    {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        std::string trimmed = Trim(line);
        if (trimmed.empty())
            continue;

        if (trimmed.find("--CIF-BINARY-FORMAT-SECTION--") != std::string::npos)
        {
            bSawBinarySection = true;
            continue;
        }

        // Check MIME binary header lines
        std::string lower = ToLower(trimmed);
        if (lower.find("content-type:") == 0)
        {
            if (lower.find("x-cbf_byte_offset") != std::string::npos)
                info.bByteOffset = true;
            else if (lower.find("x-cbf_none") != std::string::npos ||
                     lower.find("conversions=\"none\"") != std::string::npos)
                info.bUncompressed = true;
            continue;
        }
        if (lower.find("x-binary-size:") == 0)
        {
            info.nBinarySize = static_cast<size_t>(std::strtoull(Trim(trimmed.substr(14)).c_str(), nullptr, 10));
            continue;
        }
        if (lower.find("x-binary-number-of-elements:") == 0)
        {
            info.nElements = static_cast<size_t>(std::strtoull(Trim(trimmed.substr(28)).c_str(), nullptr, 10));
            continue;
        }
        if (lower.find("x-binary-size-fastest-dimension:") == 0)
        {
            info.nSize1 = std::atoi(Trim(trimmed.substr(32)).c_str());
            continue;
        }
        if (lower.find("x-binary-size-second-dimension:") == 0)
        {
            info.nSize2 = std::atoi(Trim(trimmed.substr(31)).c_str());
            continue;
        }
        if (lower.find("x-binary-element-type:") == 0)
        {
            if (lower.find("unsigned") != std::string::npos)
                info.bElementSigned = false;
            else
                info.bElementSigned = true;
            if (lower.find("16-bit") != std::string::npos)
                info.nElementBytes = 2;
            else if (lower.find("32-bit") != std::string::npos)
                info.nElementBytes = 4;
            continue;
        }

        // Parse Dectris header_contents lines (typically prefixed with '#')
        auto toks = SplitTokens(trimmed);
        if (toks.empty())
            continue;

        for (size_t i = 0; i < toks.size(); ++i)
        {
            const std::string& t = toks[i];
            if ((t == "Exposure_time" || t == "time:") && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dExpTime);
                break;
            }
            else if (t == "Pixel_size" && i + 1 < toks.size())
            {
                double px0 = 0.0, px1 = 0.0;
                if (ParseDouble(toks[i + 1], px0))
                {
                    info.dPixSize0_mm = (px0 < 0.01) ? px0 * 1000.0 : px0;
                    // Look for second dimension after 'x'
                    if (i + 4 < toks.size() && toks[i + 3] == "x" && ParseDouble(toks[i + 4], px1))
                        info.dPixSize1_mm = (px1 < 0.01) ? px1 * 1000.0 : px1;
                    else if (i + 3 < toks.size() && toks[i + 2] == "x" && ParseDouble(toks[i + 3], px1))
                        info.dPixSize1_mm = (px1 < 0.01) ? px1 * 1000.0 : px1;
                    else
                        info.dPixSize1_mm = info.dPixSize0_mm;
                }
                break;
            }
            else if (t == "Wavelength" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dWavelength);
                break;
            }
            else if (t == "Polarization" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dPolarz);
                break;
            }
            else if (t == "Detector_2theta" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dDet2Theta);
                break;
            }
            else if (t == "Beam_xy" && i + 2 < toks.size())
            {
                if (ParseDouble(toks[i + 1], info.dBeam0) &&
                    ParseDouble(toks[i + 2], info.dBeam1))
                {
                    info.bBeamFound = true;
                }
                break;
            }
            else if (t == "Detector_distance" && i + 1 < toks.size())
            {
                double dist = 0.0;
                if (ParseDouble(toks[i + 1], dist))
                {
                    if ((i + 2 < toks.size() && toks[i + 2] == "m") || dist < 2.0)
                        dist *= 1000.0;
                    info.dDetDist_mm = dist;
                }
                break;
            }
            else if (t == "Start_angle" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dRotStart);
                break;
            }
            else if (t == "Angle_increment" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dRotInc);
                break;
            }
            else if (t == "Oscillation_axis" && i + 1 < toks.size())
            {
                std::string ax = ToLower(toks[i + 1]);
                if (ax.find("phi") != std::string::npos)
                    info.sOscAxis = "Phi";
                else
                    info.sOscAxis = "Omega";
                break;
            }
            else if (t == "Phi" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dPhi);
                break;
            }
            else if (t == "Chi" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dChi);
                break;
            }
            else if (t == "Kappa" && i + 1 < toks.size())
            {
                ParseDouble(toks[i + 1], info.dKappa);
                break;
            }
            else if (t == "Count_cutoff" && i + 1 < toks.size())
            {
                double sat = 0.0;
                if (ParseDouble(toks[i + 1], sat) && sat > 0.0)
                    info.dSatVal = sat;
                break;
            }
            else if (t == "Silicon" && i + 4 < toks.size() &&
                     toks[i + 2] == "thickness" && toks[i + 4] == "m")
            {
                info.sSensorThickness = toks[i + 3];
                break;
            }
            else if (t == "Detector:" && i + 1 < toks.size())
            {
                size_t colon = trimmed.find("Detector:");
                if (colon != std::string::npos)
                    info.sDetectorDesc = Trim(trimmed.substr(colon + 9));
                for (size_t j = i + 1; j + 1 < toks.size(); ++j)
                {
                    if (toks[j] == "S/N")
                    {
                        info.nSerialNumber = ParseSerialNumber(toks[j + 1]);
                        info.bHasSerial = true;
                        break;
                    }
                }
                break;
            }
        }
    }

    if (!bSawBinarySection || info.nSize1 <= 0 || info.nSize2 <= 0)
        return false;

    if (info.nElements == 0)
        info.nElements = static_cast<size_t>(info.nSize1) * static_cast<size_t>(info.nSize2);

    // If neither explicit byte_offset nor none was parsed, default to byte_offset
    // only if X-Binary-Size differs from raw size.
    if (!info.bByteOffset && !info.bUncompressed)
    {
        size_t rawSize = info.nElements * static_cast<size_t>(info.nElementBytes);
        if (info.nBinarySize == rawSize)
            info.bUncompressed = true;
        else
            info.bByteOffset = true;
    }

    if (!info.bBeamFound)
    {
        info.dBeam0 = 0.5 * static_cast<double>(info.nSize1);
        info.dBeam1 = 0.5 * static_cast<double>(info.nSize2);
    }

    return true;
}

} // namespace

int nMiniCBFDecodeByteOffset(const uint8_t* pSrc, size_t nSrcSize,
                             int32_t* pnDst, size_t nElements)
{
    if (!pSrc || !pnDst)
        return 1;

    size_t pos = 0;
    int32_t val = 0;

    for (size_t i = 0; i < nElements; ++i)
    {
        if (pos >= nSrcSize)
            return 2; // truncated input

        int8_t d1 = static_cast<int8_t>(pSrc[pos++]);
        if (d1 != -128)
        {
            val += static_cast<int32_t>(d1);
        }
        else
        {
            if (pos + 2 > nSrcSize)
                return 2;
            int16_t d2 = ReadLE16(pSrc + pos);
            pos += 2;
            if (d2 != -32768)
            {
                val += static_cast<int32_t>(d2);
            }
            else
            {
                if (pos + 4 > nSrcSize)
                    return 2;
                int32_t d4 = ReadLE32(pSrc + pos);
                pos += 4;
                val += d4;
            }
        }
        pnDst[i] = val;
    }

    return 0;
}

std::vector<uint8_t> vecMiniCBFEncodeByteOffset(const int32_t* pnSrc,
                                                size_t nElements)
{
    std::vector<uint8_t> out;
    out.reserve(nElements + 64);

    int32_t prev = 0;
    for (size_t i = 0; i < nElements; ++i)
    {
        int64_t diff = static_cast<int64_t>(pnSrc[i]) - static_cast<int64_t>(prev);
        prev = pnSrc[i];

        if (diff >= -127 && diff <= 127)
        {
            out.push_back(static_cast<uint8_t>(static_cast<int8_t>(diff)));
        }
        else if (diff >= -32767 && diff <= 32767)
        {
            out.push_back(0x80u);
            WriteLE16(out, static_cast<int16_t>(diff));
        }
        else
        {
            out.push_back(0x80u);
            WriteLE16(out, static_cast<int16_t>(-32768));
            WriteLE32(out, static_cast<int32_t>(diff));
        }
    }

    return out;
}

bool bIsMiniCBFFile(const Cstring& rsFilename)
{
    std::string headerText;
    size_t binOffset = 0;
    if (!ReadHeaderTextAndOffset(rsFilename.string(), headerText, binOffset))
        return false;
    MiniCBFInfo info;
    return ParseMiniCBFHeaderText(headerText, binOffset, info);
}

int nReadMiniCBFHeader(const int* /*pnFile*/, const Cstring& rsFilename,
                       const char* /*pcInitialBuffer*/, Cimage_header* poHeader)
{
    if (!poHeader)
        return 1;

    std::string headerText;
    size_t binOffset = 0;
    if (!ReadHeaderTextAndOffset(rsFilename.string(), headerText, binOffset))
        return 1;

    MiniCBFInfo info;
    if (!ParseMiniCBFHeaderText(headerText, binOffset, info))
        return 1;

    const Cstring sPrefix = "PILT_";
    int a2nDims[2] = {info.nSize1, info.nSize2};
    float a10fTemp[10];

    poHeader->nReplaceValue(D_K_OriginalImageFormat,
                            Cimage_header::sGetFormatTypeName(enImage_format_CBFDTREK));
    poHeader->nReplaceValue(Cstring(D_K_Type), Cstring("mad"));
    poHeader->nReplaceValue(Cstring(D_K_Dim), Cstring("2"));
    poHeader->nReplaceValue(Cstring(D_K_Size1), a2nDims[0]);
    poHeader->nReplaceValue(Cstring(D_K_Size2), a2nDims[1]);

    if (2 == atoi(sGetEnv(D_K_DtrekCBFPixDataType).string()))
        poHeader->nReplaceValue(Cstring(D_K_DataType), Cstring(D_K_UnsignedShortInt));
    else
        poHeader->nReplaceValue(Cstring(D_K_DataType), Cstring(D_K_LongInt));

    poHeader->nReplaceValue(Cstring(D_K_DtdisplayOrientation), Cstring("-X+Y"));
    poHeader->nReplaceValue(Cstring(D_K_ByteOrder), sGetByteOrderCPU());
    poHeader->nReplaceValue(Cstring(D_K_Compression), Cstring("CBF"));

    poHeader->nReplaceValue(Cstring(D_K_DetectorNumber), 1);
    poHeader->nReplaceValue(Cstring(D_K_DetectorNames), sPrefix);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorDimensions, 2, a2nDims);

    a10fTemp[0] = static_cast<float>(info.nSize1 * info.dPixSize0_mm);
    a10fTemp[1] = static_cast<float>(info.nSize2 * info.dPixSize1_mm);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorSize, 2, a10fTemp, 5);
    poHeader->nReplaceValue(sPrefix + D_K_DetectorDescription, Cstring(info.sDetectorDesc.c_str()));
    poHeader->nReplaceValue(sPrefix + D_K_DetectorVectors, Cstring("1 0 0 0 1 0"));

    if (info.bHasSerial)
        poHeader->nReplaceValue("DETECTOR_SN", info.nSerialNumber);
    if (!info.sSensorThickness.empty())
        poHeader->nReplaceValue("PILT_SENSOR_THICKNESS", Cstring(info.sSensorThickness.c_str()));

    poHeader->nReplaceValue(sPrefix + D_K_GonioNumValues, 6);
    poHeader->nReplaceValue(sPrefix + D_K_GonioUnits, Cstring("deg deg deg mm mm mm"));
    poHeader->nReplaceValue(sPrefix + D_K_GonioNames,
                            Cstring("RotZ RotX/Swing RotY TransX TransY TransZ/Dist"));
    poHeader->nReplaceValue(sPrefix + D_K_GonioVectors,
                            Cstring("0 0 1 1 0 0 0 1 0 1 0 0 0 1 0 0 0 -1"));

    a10fTemp[0] = 0.0f;
    a10fTemp[1] = static_cast<float>(info.dDet2Theta);
    a10fTemp[2] = 0.0f;
    a10fTemp[3] = 0.0f;
    a10fTemp[4] = 0.0f;
    a10fTemp[5] = static_cast<float>(info.dDetDist_mm);
    poHeader->nReplaceValue(sPrefix + D_K_GonioValues, 6, a10fTemp, 3);

    poHeader->nReplaceValue(sPrefix + D_K_NonunfType, Cstring(D_K_NonunfStateSimpleMask));
    poHeader->nReplaceValue(sPrefix + D_K_NonunfInfo, Cstring("$(FirstScanImage)"));

    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionType, Cstring(D_K_SpatialTypeSimple));
    a10fTemp[0] = static_cast<float>(info.dBeam0);
    a10fTemp[1] = static_cast<float>(info.dBeam1);
    a10fTemp[2] = static_cast<float>(info.dPixSize0_mm);
    a10fTemp[3] = static_cast<float>(info.dPixSize1_mm);
    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionInfo, 4, a10fTemp, 5);
    poHeader->nReplaceValue(sPrefix + D_K_SpatialDistortionVectors, Cstring("1 0 0 -1"));

    poHeader->nReplaceValue(Cstring(D_K_SaturatedValue), static_cast<INT4>(info.dSatVal));
    poHeader->nReplaceValue(Cstring(D_K_MinRawPixOKValue), 0);

    a10fTemp[0] = 1.0f;
    a10fTemp[1] = static_cast<float>(info.dWavelength);
    poHeader->nReplaceValue(Cstring(D_K_SourcePrefix) + D_K_Wavelength, 2, a10fTemp);

    a10fTemp[0] = static_cast<float>(info.dPolarz);
    a10fTemp[1] = 0.0f;
    a10fTemp[2] = 1.0f;
    a10fTemp[3] = 0.0f;
    poHeader->nReplaceValue(Cstring(D_K_SourcePolarz), 4, a10fTemp);
    poHeader->nReplaceValue(Cstring(D_K_SourceSpectralDispersion), Cstring("0.0002 0.0002"));
    poHeader->nReplaceValue(Cstring(D_K_SourceCrossfire), Cstring("0.0002 0.0002 0.0 0.0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceSize), Cstring("0.0 0.0 0.0 0.0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceVectors), Cstring("0 0 1 0 1 0 1 0 0"));
    poHeader->nReplaceValue(Cstring(D_K_SourceValues), Cstring("0 0"));

    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioNumValues, 3);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioNames, Cstring("Omega Chi Phi"));
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioUnits, Cstring("deg deg deg"));
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioVectors, Cstring("1 0 0 0 0 1 1 0 0"));

    a10fTemp[0] = static_cast<float>(info.dOmega);
    a10fTemp[1] = static_cast<float>(info.dChi);
    a10fTemp[2] = static_cast<float>(info.dPhi);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioValues, 3, a10fTemp, 3);
    poHeader->nReplaceValue(Cstring(D_K_CrystalPrefix) + D_K_GonioDescription, Cstring("Pilatus 3-circle"));

    a10fTemp[0] = static_cast<float>(info.dRotStart);
    a10fTemp[1] = static_cast<float>(info.dRotStart + info.dRotInc);
    a10fTemp[2] = static_cast<float>(info.dRotInc);
    a10fTemp[3] = static_cast<float>(info.dExpTime);
    a10fTemp[4] = 1.0f;
    a10fTemp[5] = 0.0f;
    a10fTemp[6] = 0.0f;
    a10fTemp[7] = 0.0f;
    a10fTemp[8] = 0.0f;
    a10fTemp[9] = 0.0f;
    poHeader->nReplaceValue(Cstring(D_K_Rotation), 10, a10fTemp, 3);
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_Rotation, 10, a10fTemp, 3);
    poHeader->nReplaceValue(Cstring(D_K_RotAxisName), Cstring(info.sOscAxis.c_str()));
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_RotAxisName, Cstring(info.sOscAxis.c_str()));

    a10fTemp[0] = 1.0f;
    a10fTemp[1] = 0.0f;
    a10fTemp[2] = 0.0f;
    poHeader->nReplaceValue(Cstring(D_K_RotVector), 3, a10fTemp, 4);
    poHeader->nReplaceValue(Cstring(D_K_ScanPrefix) + D_K_RotVector, 3, a10fTemp, 4);

    int a3nSeqInfo[3] = {0, 1, 0};
    Cstring sTemplate = sBuildScanTemplate(rsFilename, 4, a3nSeqInfo);
    poHeader->nReplaceValue(Cstring(D_K_ScanTemplate), sTemplate);
    poHeader->nReplaceValue(Cstring(D_K_ScanSeqInfo), 3, a3nSeqInfo);

    return 0;
}

int nReadMiniCBFData(const Cstring& rsFilename, void* pvData,
                     Cimage_header* poHeader)
{
    if (!pvData || !poHeader)
        return 1;

    std::string headerText;
    size_t binOffset = 0;
    if (!ReadHeaderTextAndOffset(rsFilename.string(), headerText, binOffset))
        return 1;

    MiniCBFInfo info;
    if (!ParseMiniCBFHeaderText(headerText, binOffset, info))
        return 1;

    int nDim0 = 0, nDim1 = 0;
    poHeader->nGetDimensions(&nDim0, &nDim1);
    if (nDim0 != info.nSize1 || nDim1 != info.nSize2)
        return 2;

    const size_t nElements = static_cast<size_t>(nDim0) * static_cast<size_t>(nDim1);

    std::ifstream in(rsFilename.string(), std::ios::binary);
    if (!in)
        return 1;

    in.seekg(0, std::ios::end);
    std::streamoff fileSize = in.tellg();
    if (fileSize < 0 || static_cast<size_t>(fileSize) <= info.nBinaryOffset)
        return 2;

    size_t availBytes = static_cast<size_t>(fileSize) - info.nBinaryOffset;
    size_t toRead = (info.nBinarySize > 0 && info.nBinarySize <= availBytes)
                        ? info.nBinarySize
                        : availBytes;

    std::vector<uint8_t> rawBuf(toRead);
    in.seekg(static_cast<std::streamoff>(info.nBinaryOffset), std::ios::beg);
    in.read(reinterpret_cast<char*>(rawBuf.data()), static_cast<std::streamsize>(toRead));
    if (static_cast<size_t>(in.gcount()) < toRead)
        return 2;

    Cstring sDataType = Cstring(D_K_UnsignedShortInt);
    poHeader->nGetValue(Cstring(D_K_DataType), &sDataType);
    const bool bIsI4 = (Cstring(D_K_LongInt) == sDataType);

    std::vector<int32_t> tmpPixels;
    int32_t* pnDst = nullptr;
    if (bIsI4)
    {
        pnDst = reinterpret_cast<int32_t*>(pvData);
    }
    else
    {
        tmpPixels.resize(nElements);
        pnDst = tmpPixels.data();
    }

    if (info.bByteOffset)
    {
        int nStat = nMiniCBFDecodeByteOffset(rawBuf.data(), rawBuf.size(), pnDst, nElements);
        if (0 != nStat)
            return nStat;
    }
    else if (info.bUncompressed)
    {
        size_t need = nElements * static_cast<size_t>(info.nElementBytes);
        if (rawBuf.size() < need)
            return 2;
        if (info.nElementBytes == 4)
        {
            for (size_t i = 0; i < nElements; ++i)
                pnDst[i] = ReadLE32(rawBuf.data() + i * 4);
        }
        else if (info.nElementBytes == 2)
        {
            for (size_t i = 0; i < nElements; ++i)
            {
                if (info.bElementSigned)
                    pnDst[i] = static_cast<int32_t>(ReadLE16(rawBuf.data() + i * 2));
                else
                    pnDst[i] = static_cast<int32_t>(static_cast<uint16_t>(ReadLE16(rawBuf.data() + i * 2)));
            }
        }
        else
        {
            return 3;
        }
    }
    else
    {
        return 3; // unsupported compression; caller may fall back to CBFlib
    }

    if (!bIsI4)
    {
        auto* pui = reinterpret_cast<unsigned short int*>(pvData);
        const int32_t nSat = static_cast<int32_t>(info.dSatVal);
        for (size_t i = 0; i < nElements; ++i)
        {
            int32_t v = pnDst[i];
            if (v < 0)
                v = 0;
            else if (v > nSat)
                v = nSat;
            if (v > 32767)
                pui[i] = static_cast<unsigned short int>(((v + 32) / 32) + 32767);
            else
                pui[i] = static_cast<unsigned short int>(v);
        }
    }

    return 0;
}
