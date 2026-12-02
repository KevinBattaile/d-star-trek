#include "EigerHdf5.h"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <mutex>
#include <string>
#include <vector>

#include "Cimage.h"
#include "Cimage_header.h"
#include "EigerCodec.h"

#ifdef DTREK_HAS_HDF5
#include <hdf5.h>
#endif

namespace dtrek {
namespace eiger {

namespace {

bool EndsWithCaseInsensitive(const std::string& s, const std::string& suffix)
{
    if (s.size() < suffix.size())
        return false;
    size_t offset = s.size() - suffix.size();
    for (size_t i = 0; i < suffix.size(); ++i)
    {
        if (std::tolower(static_cast<unsigned char>(s[offset + i])) !=
            std::tolower(static_cast<unsigned char>(suffix[i])))
            return false;
    }
    return true;
}

std::mutex g_oHdf5CacheMutex;
std::string g_sCachedMasterPath;
std::unique_ptr<CEigerHdf5Reader> g_poCachedReader;

#ifdef DTREK_HAS_HDF5

constexpr H5Z_filter_t kFilterBitshuffle = 32008;
constexpr H5Z_filter_t kFilterLz4 = 32004;

bool H5PathExists(hid_t loc, const char* path)
{
    return H5Lexists(loc, path, H5P_DEFAULT) > 0;
}

bool H5ReadDoubleScalar(hid_t file, const char* path, double& out)
{
    if (!H5PathExists(file, path))
        return false;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    if (dset < 0)
        return false;
    hid_t space = H5Dget_space(dset);
    hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : 0;
    bool ok = false;
    if (npts >= 1)
    {
        std::vector<double> vals(static_cast<size_t>(npts), 0.0);
        if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, vals.data()) >= 0)
        {
            out = vals[0];
            ok = true;
        }
    }
    if (space >= 0)
        H5Sclose(space);
    H5Dclose(dset);
    return ok;
}

bool H5ReadDoubleArray(hid_t file, const char* path, std::vector<double>& out)
{
    out.clear();
    if (!H5PathExists(file, path))
        return false;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    if (dset < 0)
        return false;
    hid_t space = H5Dget_space(dset);
    hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : 0;
    bool ok = false;
    if (npts >= 1)
    {
        out.resize(static_cast<size_t>(npts));
        if (H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()) >= 0)
            ok = true;
        else
            out.clear();
    }
    if (space >= 0)
        H5Sclose(space);
    H5Dclose(dset);
    return ok;
}

bool H5ReadInt64Scalar(hid_t file, const char* path, int64_t& out)
{
    if (!H5PathExists(file, path))
        return false;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    if (dset < 0)
        return false;
    hid_t space = H5Dget_space(dset);
    hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : 0;
    bool ok = false;
    if (npts >= 1)
    {
        std::vector<int64_t> vals(static_cast<size_t>(npts), 0);
        if (H5Dread(dset, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, vals.data()) >= 0)
        {
            out = vals[0];
            ok = true;
        }
    }
    if (space >= 0)
        H5Sclose(space);
    H5Dclose(dset);
    return ok;
}

bool H5ReadStringScalar(hid_t file, const char* path, std::string& out)
{
    if (!H5PathExists(file, path))
        return false;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    if (dset < 0)
        return false;
    hid_t dtype = H5Dget_type(dset);
    bool ok = false;
    if (dtype >= 0 && H5Tget_class(dtype) == H5T_STRING)
    {
        if (H5Tis_variable_str(dtype) > 0)
        {
            char* strPtr = nullptr;
            hid_t memType = H5Tcopy(H5T_C_S1);
            H5Tset_size(memType, H5T_VARIABLE);
            if (H5Dread(dset, memType, H5S_ALL, H5S_ALL, H5P_DEFAULT, &strPtr) >= 0 && strPtr)
            {
                out = strPtr;
                ok = true;
            }
            if (strPtr)
                H5free_memory(strPtr);
            H5Tclose(memType);
        }
        else
        {
            size_t sz = H5Tget_size(dtype);
            std::vector<char> buf(sz + 1, '\0');
            if (H5Dread(dset, dtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) >= 0)
            {
                out = std::string(buf.data());
                ok = true;
            }
        }
    }
    if (dtype >= 0)
        H5Tclose(dtype);
    H5Dclose(dset);
    return ok;
}

bool H5ReadUint32Array(hid_t file, const char* path, std::vector<uint32_t>& out)
{
    out.clear();
    if (!H5PathExists(file, path))
        return false;
    hid_t dset = H5Dopen2(file, path, H5P_DEFAULT);
    if (dset < 0)
        return false;
    hid_t space = H5Dget_space(dset);
    hssize_t npts = (space >= 0) ? H5Sget_simple_extent_npoints(space) : 0;
    bool ok = false;
    if (npts > 0)
    {
        out.resize(static_cast<size_t>(npts));
        if (H5Dread(dset, H5T_NATIVE_UINT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data()) >= 0)
            ok = true;
        else
            out.clear();
    }
    if (space >= 0)
        H5Sclose(space);
    H5Dclose(dset);
    return ok;
}

struct DataDatasetEntry
{
    std::string sLinkName;
    hid_t hDataset = -1;
    size_t nStartFrame = 0;
    size_t nNumFrames = 0;
    size_t nHeight = 0;
    size_t nWidth = 0;
    size_t nElemSize = 2;
    bool bSigned = false;
    bool bIsChunked = false;
    bool bHasBitshuffle = false;
    bool bHasLz4 = false;
    bool bHasOtherFilter = false;
};

#endif // DTREK_HAS_HDF5

} // namespace

bool bParseEigerFrameSpec(const std::string& sPathSpec,
                          std::string& sMasterPath,
                          size_t& nFrameIndex)
{
    sMasterPath = sPathSpec;
    nFrameIndex = 0;

    // Look for trailing ":<digits>"
    size_t colon = sPathSpec.rfind(':');
    if (colon != std::string::npos && colon + 1 < sPathSpec.size())
    {
        bool allDigits = true;
        for (size_t i = colon + 1; i < sPathSpec.size(); ++i)
        {
            if (!std::isdigit(static_cast<unsigned char>(sPathSpec[i])))
            {
                allDigits = false;
                break;
            }
        }
        if (allDigits)
        {
            sMasterPath = sPathSpec.substr(0, colon);
            nFrameIndex = static_cast<size_t>(
                std::strtoull(sPathSpec.substr(colon + 1).c_str(), nullptr, 10));
        }
    }

    return EndsWithCaseInsensitive(sMasterPath, ".h5") ||
           EndsWithCaseInsensitive(sMasterPath, ".nxs");
}

bool bIsEigerHdf5Path(const std::string& sPathSpec)
{
    std::string master;
    size_t idx = 0;
    return bParseEigerFrameSpec(sPathSpec, master, idx);
}

struct CEigerHdf5Reader::Impl
{
#ifdef DTREK_HAS_HDF5
    hid_t hFile = -1;
    std::vector<DataDatasetEntry> vecDatasets;
    size_t nTotalFrames = 0;

    void closeAll()
    {
        H5E_auto2_t origFunc = nullptr;
        void* origClientData = nullptr;
        H5Eget_auto2(H5E_DEFAULT, &origFunc, &origClientData);
        H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

        for (auto& entry : vecDatasets)
        {
            if (entry.hDataset >= 0)
            {
                if (H5Iis_valid(entry.hDataset) > 0)
                    H5Dclose(entry.hDataset);
                entry.hDataset = -1;
            }
        }
        vecDatasets.clear();
        nTotalFrames = 0;
        if (hFile >= 0)
        {
            if (H5Iis_valid(hFile) > 0)
                H5Fclose(hFile);
            hFile = -1;
        }

        H5Eset_auto2(H5E_DEFAULT, origFunc, origClientData);
    }

    ~Impl() { closeAll(); }
#else
    bool bDummy = false;
#endif
};

CEigerHdf5Reader::CEigerHdf5Reader()
    : m_poImpl(std::make_unique<Impl>())
{
}

CEigerHdf5Reader::~CEigerHdf5Reader()
{
    vClose();
}

bool CEigerHdf5Reader::bIsCompiledWithHdf5()
{
#ifdef DTREK_HAS_HDF5
    return true;
#else
    return false;
#endif
}

bool CEigerHdf5Reader::bIsOpen() const
{
#ifdef DTREK_HAS_HDF5
    return m_poImpl && m_poImpl->hFile >= 0;
#else
    return false;
#endif
}

size_t CEigerHdf5Reader::nGetNumFrames() const
{
#ifdef DTREK_HAS_HDF5
    return m_poImpl ? m_poImpl->nTotalFrames : 0;
#else
    return 0;
#endif
}

void CEigerHdf5Reader::vClose()
{
#ifdef DTREK_HAS_HDF5
    if (m_poImpl)
        m_poImpl->closeAll();
#endif
}

bool CEigerHdf5Reader::bOpen(const std::string& sMasterPath)
{
    vClose();
    m_sLastError.clear();
    m_oMeta = CEigerMetadata();
    m_oMeta.sMasterFilename = sMasterPath;

#ifndef DTREK_HAS_HDF5
    m_sLastError = "HDF5 support is not enabled (reconfigure with -DENABLE_HDF5=ON)";
    return false;
#else
    // Silence noisy default HDF5 stderr traces for optional missing metadata paths
    H5E_auto2_t origFunc = nullptr;
    void* origClientData = nullptr;
    H5Eget_auto2(H5E_DEFAULT, &origFunc, &origClientData);
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

    auto restoreErr = [&]() {
        H5Eset_auto2(H5E_DEFAULT, origFunc, origClientData);
    };

    hid_t hFile = H5Fopen(sMasterPath.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (hFile < 0)
    {
        restoreErr();
        m_sLastError = "Failed to open HDF5 file: " + sMasterPath;
        return false;
    }
    m_poImpl->hFile = hFile;

    // Register cache teardown AFTER HDF5 has initialized its own atexit handler
    // so LIFO atexit order closes cached HDF5 handles before libhdf5 tears down.
    static std::once_flag s_oAtexitOnce;
    std::call_once(s_oAtexitOnce, []() {
        std::atexit(vClearEigerHdf5Cache);
    });

    // 1. Read detector & experiment metadata from standard NeXus / Eiger paths
    int64_t iVal = 0;
    double dVal = 0.0;
    std::string sVal;

    if (H5ReadInt64Scalar(hFile, "/entry/instrument/detector/detectorSpecific/x_pixels_in_detector", iVal))
        m_oMeta.nDim0 = static_cast<int>(iVal);
    if (H5ReadInt64Scalar(hFile, "/entry/instrument/detector/detectorSpecific/y_pixels_in_detector", iVal))
        m_oMeta.nDim1 = static_cast<int>(iVal);

    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/x_pixel_size", dVal))
        m_oMeta.dPixSize0_mm = (dVal < 0.01) ? dVal * 1000.0 : dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/y_pixel_size", dVal))
        m_oMeta.dPixSize1_mm = (dVal < 0.01) ? dVal * 1000.0 : dVal;

    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/beam_center_x", dVal))
    {
        m_oMeta.dBeam0_px = dVal;
        m_oMeta.bHasBeamCenter = true;
    }
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/beam_center_y", dVal))
    {
        m_oMeta.dBeam1_px = dVal;
        m_oMeta.bHasBeamCenter = true;
    }

    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/detector_distance", dVal) ||
        H5ReadDoubleScalar(hFile, "/entry/instrument/detector/distance", dVal))
        m_oMeta.dDistance_mm = (dVal < 5.0) ? dVal * 1000.0 : dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/goniometer/two_theta", dVal) ||
        H5ReadDoubleScalar(hFile, "/entry/instrument/detector/transformations/two_theta", dVal))
        m_oMeta.dTwoTheta_deg = dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/sensor_thickness", dVal))
        m_oMeta.dSensorThickness_m = dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/count_time", dVal))
        m_oMeta.dExposureTime_s = dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/instrument/detector/frame_time", dVal))
        m_oMeta.dFrameTime_s = dVal;

    if ((H5ReadInt64Scalar(hFile, "/entry/instrument/detector/detectorSpecific/countrate_correction_count_cutoff", iVal) ||
         H5ReadInt64Scalar(hFile, "/entry/instrument/detector/saturation_value", iVal)) && iVal > 0)
        m_oMeta.dSaturationValue = static_cast<double>(iVal);
    if (H5ReadInt64Scalar(hFile, "/entry/instrument/detector/detectorSpecific/nimages", iVal) && iVal > 0)
        m_oMeta.nTotalImages = static_cast<size_t>(iVal);
    if (H5ReadInt64Scalar(hFile, "/entry/instrument/detector/detectorSpecific/ntrigger", iVal) && iVal > 0)
        m_oMeta.nTrigger = static_cast<size_t>(iVal);

    if (H5ReadStringScalar(hFile, "/entry/instrument/detector/description", sVal))
        m_oMeta.sDetectorDescription = sVal;
    if (H5ReadStringScalar(hFile, "/entry/instrument/detector/detector_number", sVal))
        m_oMeta.sDetectorNumber = sVal;

    if (H5ReadDoubleScalar(hFile, "/entry/instrument/beam/incident_wavelength", dVal))
        m_oMeta.dWavelength_A = dVal;

    std::vector<double> omegas;
    if (H5ReadDoubleArray(hFile, "/entry/sample/goniometer/omega", omegas) && !omegas.empty())
    {
        m_oMeta.dOmegaStart_deg = omegas[0];
        m_oMeta.vecOmegaValues_deg = std::move(omegas);
    }
    if (H5ReadDoubleScalar(hFile, "/entry/sample/goniometer/omega_range_average", dVal))
        m_oMeta.dOmegaIncrement_deg = dVal;
    else if (m_oMeta.vecOmegaValues_deg.size() >= 2)
        m_oMeta.dOmegaIncrement_deg = m_oMeta.vecOmegaValues_deg[1] - m_oMeta.vecOmegaValues_deg[0];

    if (H5ReadDoubleScalar(hFile, "/entry/sample/goniometer/chi", dVal))
        m_oMeta.dChi_deg = dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/sample/goniometer/phi", dVal))
        m_oMeta.dPhi_deg = dVal;
    if (H5ReadDoubleScalar(hFile, "/entry/sample/goniometer/kappa", dVal))
        m_oMeta.dKappa_deg = dVal;

    H5ReadUint32Array(hFile, "/entry/instrument/detector/detectorSpecific/pixel_mask",
                      m_oMeta.vecPixelMask);

    // 2. Discover and cache /entry/data/data_* datasets (resolving external links if present).
    // Header-only extraction from *_master.h5 is still allowed even if external *_data_*.h5
    // files are missing or not yet transferred, provided detector metadata was read above.
    size_t frameCursor = 0;
    if (H5PathExists(hFile, "/entry/data"))
    {
        hid_t grp = H5Gopen2(hFile, "/entry/data", H5P_DEFAULT);
        if (grp >= 0)
        {
            H5G_info_t ginfo;
            std::vector<std::string> linkNames;
            if (H5Gget_info(grp, &ginfo) >= 0)
            {
                for (hsize_t idx = 0; idx < ginfo.nlinks; ++idx)
                {
                    ssize_t nameLen = H5Lget_name_by_idx(grp, ".", H5_INDEX_NAME, H5_ITER_INC,
                                                         idx, nullptr, 0, H5P_DEFAULT);
                    if (nameLen <= 0)
                        continue;
                    std::string name(static_cast<size_t>(nameLen), '\0');
                    H5Lget_name_by_idx(grp, ".", H5_INDEX_NAME, H5_ITER_INC,
                                       idx, &name[0], static_cast<size_t>(nameLen) + 1, H5P_DEFAULT);
                    if (name.compare(0, 5, "data_") == 0 || name == "data")
                        linkNames.push_back(std::move(name));
                }
            }
            std::sort(linkNames.begin(), linkNames.end());

            for (const auto& linkName : linkNames)
            {
                hid_t dset = H5Dopen2(grp, linkName.c_str(), H5P_DEFAULT);
                if (dset < 0)
                    continue; // External link target may not exist yet or be missing

                hid_t space = H5Dget_space(dset);
                int ndims = (space >= 0) ? H5Sget_simple_extent_ndims(space) : 0;
                if (ndims != 3)
                {
                    if (space >= 0)
                        H5Sclose(space);
                    H5Dclose(dset);
                    continue;
                }

                hsize_t dims[3] = {0, 0, 0};
                H5Sget_simple_extent_dims(space, dims, nullptr);
                H5Sclose(space);

                hid_t dtype = H5Dget_type(dset);
                DataDatasetEntry entry;
                entry.sLinkName = linkName;
                entry.hDataset = dset;
                entry.nStartFrame = frameCursor;
                entry.nNumFrames = static_cast<size_t>(dims[0]);
                entry.nHeight = static_cast<size_t>(dims[1]);
                entry.nWidth = static_cast<size_t>(dims[2]);
                entry.nElemSize = (dtype >= 0) ? H5Tget_size(dtype) : 2;
                entry.bSigned = (dtype >= 0 && H5Tget_sign(dtype) == H5T_SGN_2);
                if (dtype >= 0)
                    H5Tclose(dtype);

                hid_t dcpl = H5Dget_create_plist(dset);
                if (dcpl >= 0)
                {
                    entry.bIsChunked = (H5Pget_layout(dcpl) == H5D_CHUNKED);
                    int nfilters = H5Pget_nfilters(dcpl);
                    for (int f = 0; f < nfilters; ++f)
                    {
                        unsigned flags = 0;
                        size_t cdNelmts = 0;
                        char fname[64] = {0};
                        H5Z_filter_t fid = H5Pget_filter2(dcpl, static_cast<unsigned>(f),
                                                          &flags, &cdNelmts, nullptr,
                                                          sizeof(fname), fname, nullptr);
                        if (fid == kFilterBitshuffle)
                            entry.bHasBitshuffle = true;
                        else if (fid == kFilterLz4)
                            entry.bHasLz4 = true;
                        else if (fid != H5Z_FILTER_ERROR)
                            entry.bHasOtherFilter = true;
                    }
                    H5Pclose(dcpl);
                }

                if (m_oMeta.nDim0 <= 0)
                    m_oMeta.nDim0 = static_cast<int>(entry.nWidth);
                if (m_oMeta.nDim1 <= 0)
                    m_oMeta.nDim1 = static_cast<int>(entry.nHeight);

                frameCursor += entry.nNumFrames;
                m_poImpl->vecDatasets.push_back(std::move(entry));
            }

            H5Gclose(grp);
        }
    }
    restoreErr();

    if (frameCursor > 0)
    {
        m_poImpl->nTotalFrames = frameCursor;
        if (m_oMeta.nTotalImages == 0)
            m_oMeta.nTotalImages = frameCursor;
    }
    else
    {
        const size_t nMetaFrames = std::max(
            m_oMeta.nTotalImages * std::max<size_t>(1, m_oMeta.nTrigger),
            m_oMeta.vecOmegaValues_deg.size());
        m_poImpl->nTotalFrames = (nMetaFrames > 0) ? nMetaFrames : 1;
        if (m_oMeta.nTotalImages == 0)
            m_oMeta.nTotalImages = m_poImpl->nTotalFrames;
    }

    if (m_poImpl->vecDatasets.empty() && (m_oMeta.nDim0 <= 0 || m_oMeta.nDim1 <= 0))
    {
        vClose();
        m_sLastError = "No readable 3D data datasets or Eiger detector metadata found in HDF5 file";
        return false;
    }

    return true;
#endif
}

int CEigerHdf5Reader::nReadHeader(size_t nFrameIndex, Cimage_header& oHeader) const
{
    if (!bIsOpen())
        return 1;
    if (nFrameIndex >= nGetNumFrames())
        return 2;
    return nPopulateEigerHeader(m_oMeta, &oHeader, nFrameIndex);
}

int CEigerHdf5Reader::nReadFrame(size_t nFrameIndex, Cimage& oImage)
{
#ifndef DTREK_HAS_HDF5
    m_sLastError = "HDF5 support is not enabled (reconfigure with -DENABLE_HDF5=ON)";
    return 1;
#else
    if (!bIsOpen())
    {
        m_sLastError = "HDF5 master file is not open";
        return 1;
    }
    if (nFrameIndex >= m_poImpl->nTotalFrames)
    {
        m_sLastError = "Frame index out of range";
        return 2;
    }

    const DataDatasetEntry* pEntry = nullptr;
    for (const auto& e : m_poImpl->vecDatasets)
    {
        if (nFrameIndex >= e.nStartFrame && nFrameIndex < e.nStartFrame + e.nNumFrames)
        {
            pEntry = &e;
            break;
        }
    }
    if (!pEntry)
    {
        m_sLastError = "Could not map frame index to dataset chunk";
        return 2;
    }

    const size_t localIdx = nFrameIndex - pEntry->nStartFrame;
    const size_t nElements = pEntry->nWidth * pEntry->nHeight;
    std::string sDtype = (pEntry->nElemSize == 2)
                             ? "uint16"
                             : (pEntry->bSigned ? "int32" : "uint32");
    std::vector<int32_t> pixels;

    // Direct chunk read for Bitshuffle-LZ4 / LZ4 so it works WITHOUT external HDF5 plugins
    if (pEntry->bIsChunked && (pEntry->bHasBitshuffle || pEntry->bHasLz4) && !pEntry->bHasOtherFilter)
    {
        hsize_t offset[3] = {static_cast<hsize_t>(localIdx), 0, 0};
        hsize_t chunkBytes = 0;
        if (H5Dget_chunk_storage_size(pEntry->hDataset, offset, &chunkBytes) < 0 || chunkBytes == 0)
        {
            m_sLastError = "H5Dget_chunk_storage_size failed";
            return 3;
        }

        std::vector<uint8_t> chunkBuf(static_cast<size_t>(chunkBytes));
        uint32_t filterMask = 0;
        if (H5Dread_chunk(pEntry->hDataset, H5P_DEFAULT, offset, &filterMask, chunkBuf.data()) < 0)
        {
            m_sLastError = "H5Dread_chunk failed";
            return 3;
        }

        std::string encoding;
        if (pEntry->bHasBitshuffle)
            encoding = (pEntry->nElemSize == 2) ? "bs16-lz4<" : "bs32-lz4<";
        else
            encoding = "lz4<";

        if (!bDecodeEigerPayload(encoding, sDtype, chunkBuf.data(), chunkBuf.size(),
                                 nElements, pixels,
                                 m_oMeta.vecPixelMask.empty() ? nullptr : &m_oMeta.vecPixelMask,
                                 &m_sLastError))
        {
            return 4;
        }
    }
    else
    {
        // Standard hyperslab read (uncompressed or filter handled by HDF5)
        hid_t fspace = H5Dget_space(pEntry->hDataset);
        if (fspace < 0)
        {
            m_sLastError = "H5Dget_space failed";
            return 3;
        }

        hsize_t start[3] = {static_cast<hsize_t>(localIdx), 0, 0};
        hsize_t count[3] = {1, static_cast<hsize_t>(pEntry->nHeight),
                            static_cast<hsize_t>(pEntry->nWidth)};
        H5Sselect_hyperslab(fspace, H5S_SELECT_SET, start, nullptr, count, nullptr);

        hsize_t memDims[2] = {static_cast<hsize_t>(pEntry->nHeight),
                              static_cast<hsize_t>(pEntry->nWidth)};
        hid_t mspace = H5Screate_simple(2, memDims, nullptr);

        std::vector<uint8_t> raw(nElements * pEntry->nElemSize);
        hid_t memType = (pEntry->nElemSize == 2)
                            ? H5T_NATIVE_UINT16
                            : (pEntry->bSigned ? H5T_NATIVE_INT32 : H5T_NATIVE_UINT32);

        herr_t rc = H5Dread(pEntry->hDataset, memType, mspace, fspace, H5P_DEFAULT, raw.data());
        H5Sclose(mspace);
        H5Sclose(fspace);
        if (rc < 0)
        {
            m_sLastError = "H5Dread failed on frame " + std::to_string(nFrameIndex);
            return 3;
        }

        if (!bDecodeEigerPayload("raw", sDtype, raw.data(), raw.size(),
                                 nElements, pixels,
                                 m_oMeta.vecPixelMask.empty() ? nullptr : &m_oMeta.vecPixelMask,
                                 &m_sLastError))
        {
            return 4;
        }
    }

    return nLoadEigerFrameIntoImage(m_oMeta, nFrameIndex, pixels.data(), pixels.size(), oImage);
#endif
}

int nReadEigerHdf5Header(const std::string& sPathSpec, Cimage_header& oHeader)
{
    std::string masterPath;
    size_t frameIdx = 0;
    if (!bParseEigerFrameSpec(sPathSpec, masterPath, frameIdx))
        return 1;

    std::lock_guard<std::mutex> lock(g_oHdf5CacheMutex);
    if (!g_poCachedReader || g_sCachedMasterPath != masterPath || !g_poCachedReader->bIsOpen())
    {
        auto reader = std::make_unique<CEigerHdf5Reader>();
        if (!reader->bOpen(masterPath))
        {
            if (!reader->sGetLastError().empty())
                std::cerr << "ERROR (Eiger HDF5): " << reader->sGetLastError() << "\n";
            return 2;
        }
        g_poCachedReader = std::move(reader);
        g_sCachedMasterPath = masterPath;
    }

    return g_poCachedReader->nReadHeader(frameIdx, oHeader);
}

int nReadEigerHdf5Frame(const std::string& sPathSpec, Cimage& oImage)
{
    std::string masterPath;
    size_t frameIdx = 0;
    if (!bParseEigerFrameSpec(sPathSpec, masterPath, frameIdx))
        return 1;

    std::lock_guard<std::mutex> lock(g_oHdf5CacheMutex);
    if (!g_poCachedReader || g_sCachedMasterPath != masterPath || !g_poCachedReader->bIsOpen())
    {
        auto reader = std::make_unique<CEigerHdf5Reader>();
        if (!reader->bOpen(masterPath))
        {
            if (!reader->sGetLastError().empty())
                std::cerr << "ERROR (Eiger HDF5): " << reader->sGetLastError() << "\n";
            return 2;
        }
        g_poCachedReader = std::move(reader);
        g_sCachedMasterPath = masterPath;
    }

    int nStat = g_poCachedReader->nReadFrame(frameIdx, oImage);
    if (nStat != 0)
    {
        // Re-open once in case external *_data_*.h5 files appeared after an earlier header-only open
        auto reader = std::make_unique<CEigerHdf5Reader>();
        if (reader->bOpen(masterPath))
        {
            g_poCachedReader = std::move(reader);
            g_sCachedMasterPath = masterPath;
            nStat = g_poCachedReader->nReadFrame(frameIdx, oImage);
        }
    }
    return nStat;
}

void vClearEigerHdf5Cache()
{
    std::lock_guard<std::mutex> lock(g_oHdf5CacheMutex);
    g_poCachedReader.reset();
    g_sCachedMasterPath.clear();
}

} // namespace eiger
} // namespace dtrek
