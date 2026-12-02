#include "Cdetector.h"
#include "Cimage.h"
#include "Crotation.h"
#include "Csource.h"
#include "EigerCodec.h"
#include "EigerHdf5.h"
#include "EigerJson.h"
#include "EigerMetadata.h"
#include "EigerStream.h"

#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#ifdef DTREK_HAS_HDF5
#include <hdf5.h>
#endif

#ifdef DTREK_HAS_ZMQ
#include <zmq.h>
#endif

namespace {

using namespace dtrek::eiger;

bool NearlyEqual(double a, double b, double tol = 1e-3)
{
    return std::fabs(a - b) <= tol;
}

std::vector<uint8_t> ToBytes(const std::string& s)
{
    return std::vector<uint8_t>(s.begin(), s.end());
}

void AppendLE32(std::vector<uint8_t>& out, uint32_t v)
{
    out.push_back(static_cast<uint8_t>(v & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 8) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 16) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 24) & 0xFF));
}

void AppendLE16(std::vector<uint8_t>& out, uint16_t v)
{
    out.push_back(static_cast<uint8_t>(v & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 8) & 0xFF));
}

bool TestCodecs()
{
    // 1. LZ4 block round-trip with repeated runs + literals
    std::vector<uint8_t> lz4Src(4096, 0);
    for (size_t i = 0; i < 500; ++i)
        lz4Src[i] = static_cast<uint8_t>(i & 0xFF);
    for (size_t i = 500; i < 2000; ++i)
        lz4Src[i] = 0x5A; // long run
    for (size_t i = 2000; i < lz4Src.size(); ++i)
        lz4Src[i] = static_cast<uint8_t>((i * 13) & 0xFF);

    std::vector<uint8_t> lz4Comp;
    if (!bCompressLz4Block(lz4Src.data(), lz4Src.size(), lz4Comp))
    {
        std::cerr << "FAIL: bCompressLz4Block failed\n";
        return false;
    }
    std::vector<uint8_t> lz4Out(lz4Src.size(), 0);
    size_t outSize = 0;
    if (!bDecompressLz4Block(lz4Comp.data(), lz4Comp.size(), lz4Out.data(), lz4Out.size(), outSize) ||
        outSize != lz4Src.size() || lz4Out != lz4Src)
    {
        std::cerr << "FAIL: bDecompressLz4Block round-trip failed\n";
        return false;
    }

    // 2. Bitshuffle-LZ4 uint32 (bs32-lz4<) with non-multiple-of-8 length & multi-block
    const size_t n32 = 2503; // > 2048 elements (multiple blocks) + 7 tail elements
    std::vector<uint32_t> u32In(n32);
    for (size_t i = 0; i < n32; ++i)
        u32In[i] = (i % 7 == 0) ? 0u : static_cast<uint32_t>((i * 97) % 100000);
    u32In[13] = 0xFFFFFFFFu; // overflow sentinel

    std::vector<uint8_t> raw32;
    raw32.reserve(n32 * 4);
    for (uint32_t v : u32In)
        AppendLE32(raw32, v);

    std::vector<uint8_t> bs32;
    if (!bCompressBitshuffleLz4(raw32.data(), n32, 4, bs32, 256))
    {
        std::cerr << "FAIL: bCompressBitshuffleLz4 (32-bit) failed\n";
        return false;
    }

    std::vector<uint32_t> mask32(n32, 0);
    mask32[42] = 1; // dead pixel
    std::vector<int32_t> dec32;
    std::string err;
    if (!bDecodeEigerPayload("bs32-lz4<", "uint32", bs32.data(), bs32.size(),
                             n32, dec32, &mask32, &err))
    {
        std::cerr << "FAIL: bDecodeEigerPayload bs32-lz4< failed: " << err << "\n";
        return false;
    }
    for (size_t i = 0; i < n32; ++i)
    {
        int32_t expected = (i == 13 || i == 42) ? -1 : static_cast<int32_t>(u32In[i]);
        if (dec32[i] != expected)
        {
            std::cerr << "FAIL: bs32-lz4< mismatch at " << i
                      << ": got " << dec32[i] << ", expected " << expected << "\n";
            return false;
        }
    }

    // 3. Bitshuffle-LZ4 uint16 (bs16-lz4<)
    const size_t n16 = 517;
    std::vector<uint16_t> u16In(n16);
    for (size_t i = 0; i < n16; ++i)
        u16In[i] = static_cast<uint16_t>((i * 31) % 60000);
    u16In[9] = 0xFFFFu;

    std::vector<uint8_t> raw16;
    raw16.reserve(n16 * 2);
    for (uint16_t v : u16In)
        AppendLE16(raw16, v);

    std::vector<uint8_t> bs16;
    if (!bCompressBitshuffleLz4(raw16.data(), n16, 2, bs16, 128))
    {
        std::cerr << "FAIL: bCompressBitshuffleLz4 (16-bit) failed\n";
        return false;
    }

    std::vector<int32_t> dec16;
    if (!bDecodeEigerPayload("bs16-lz4<", "uint16", bs16.data(), bs16.size(),
                             n16, dec16, nullptr, &err))
    {
        std::cerr << "FAIL: bDecodeEigerPayload bs16-lz4< failed: " << err << "\n";
        return false;
    }
    for (size_t i = 0; i < n16; ++i)
    {
        int32_t expected = (i == 9) ? -1 : static_cast<int32_t>(u16In[i]);
        if (dec16[i] != expected)
        {
            std::cerr << "FAIL: bs16-lz4< mismatch at " << i << "\n";
            return false;
        }
    }

    return true;
}

bool TestHeaderAndStreamDecoder()
{
    constexpr int kDim0 = 16;
    constexpr int kDim1 = 12;
    constexpr size_t kN = kDim0 * kDim1;

    // Verify path spec parser
    std::string master;
    size_t idx = 999;
    if (!bParseEigerFrameSpec("/data/lyso_master.h5:17", master, idx) ||
        master != "/data/lyso_master.h5" || idx != 17)
    {
        std::cerr << "FAIL: bParseEigerFrameSpec failed for indexed master.h5\n";
        return false;
    }
    if (!bParseEigerFrameSpec("lyso_master.h5", master, idx) ||
        master != "lyso_master.h5" || idx != 0)
    {
        std::cerr << "FAIL: bParseEigerFrameSpec failed for bare master.h5\n";
        return false;
    }
    if (bIsEigerHdf5Path("image_0001.cbf"))
    {
        std::cerr << "FAIL: .cbf misclassified as HDF5\n";
        return false;
    }

    CEigerStreamDecoder decoder;

    // 1. dheader-1.0 with header_detail="all" and dpixelmask-1.0
    std::vector<uint8_t> maskBlob;
    maskBlob.reserve(kN * 4);
    for (size_t i = 0; i < kN; ++i)
        AppendLE32(maskBlob, (i == 5 || i == 77) ? 1u : 0u);

    std::vector<std::vector<uint8_t>> headerParts = {
        ToBytes(R"({"htype":"dheader-1.0","header_detail":"all","series":7})"),
        ToBytes(R"({
            "x_pixels_in_detector": 16,
            "y_pixels_in_detector": 12,
            "x_pixel_size": 7.5e-5,
            "y_pixel_size": 7.5e-5,
            "beam_center_x": 8.25,
            "beam_center_y": 6.50,
            "detector_distance": 0.180,
            "wavelength": 0.97625,
            "omega_start": 45.0,
            "omega_increment": 0.1,
            "count_time": 0.005,
            "frame_time": 0.01,
            "countrate_correction_count_cutoff": 450000,
            "sensor_thickness": 0.00045,
            "description": "Dectris EIGER2 XE 16M",
            "detector_number": "E-32-0105",
            "nimages": 100
        })"),
        ToBytes(R"({"htype":"dpixelmask-1.0","shape":[16,12],"type":"uint32"})"),
        maskBlob
    };

    CEigerStreamFrameInfo info;
    if (decoder.eDecodeMultipart(headerParts, nullptr, &info) != eEigerStreamMessageType::Header ||
        !decoder.bHasHeader() || info.nSeries != 7)
    {
        std::cerr << "FAIL: dheader-1.0 decode failed: " << decoder.sGetLastError() << "\n";
        return false;
    }

    // 2. dimage-1.0 frame 0 (bs32-lz4< uint32)
    std::vector<uint8_t> raw32;
    raw32.reserve(kN * 4);
    for (size_t i = 0; i < kN; ++i)
        AppendLE32(raw32, static_cast<uint32_t>(100 + i * 3));
    std::vector<uint8_t> bs32;
    bCompressBitshuffleLz4(raw32.data(), kN, 4, bs32, 64);

    std::vector<std::vector<uint8_t>> img0Parts = {
        ToBytes(R"({"htype":"dimage-1.0","series":7,"frame":0})"),
        ToBytes(R"({"htype":"dimage_d-1.0","shape":[16,12],"type":"uint32","encoding":"bs32-lz4<"})"),
        bs32,
        ToBytes(R"({"htype":"dconfig-1.0","start_time":1000,"stop_time":6000,"real_time":5000})")
    };

    Cimage oImg0;
    if (decoder.eDecodeMultipart(img0Parts, &oImg0, &info) != eEigerStreamMessageType::Image ||
        !oImg0.bIsAvailable() || info.nFrame != 0 || info.nRealTimeNs != 5000)
    {
        std::cerr << "FAIL: dimage-1.0 frame 0 decode failed: " << decoder.sGetLastError() << "\n";
        return false;
    }

    // Verify masked pixel (index 5 -> x=5,y=0) is -1 and normal pixel (x=2,y=1 -> idx=18) is 154
    if ((oImg0.*oImg0.prfGetPixel)(5, 0) != -1.0f ||
        (oImg0.*oImg0.prfGetPixel)(2, 1) != 154.0f)
    {
        std::cerr << "FAIL: decoded Eiger stream frame 0 pixel mismatch\n";
        return false;
    }

    // Verify d*TREK geometry objects initialize from Eiger Cimage_header
    Cdetector oDet(oImg0.m_oHeader);
    Csource oSrc(oImg0.m_oHeader);
    Crotation oRot0(oImg0.m_oHeader);
    if (!oDet.bIsAvailable() || !oSrc.bIsAvailable() || !oRot0.bIsAvailable())
    {
        std::cerr << "FAIL: d*TREK geometry failed on Eiger header\n";
        return false;
    }
    if (!NearlyEqual(oSrc.fGetWavelength(), 0.97625, 1e-4) ||
        !NearlyEqual(oRot0.fGetRotStart(), 45.0, 1e-3) ||
        !NearlyEqual(oImg0.fGetSatValue(), 450000.0, 1.0))
    {
        std::cerr << "FAIL: Eiger header metadata values mismatch\n";
        return false;
    }

    // 3. dimage-1.0 frame 3 (lz4< uint16) -> omega should be 45.0 + 3 * 0.1 = 45.3
    std::vector<uint8_t> raw16;
    raw16.reserve(kN * 2);
    for (size_t i = 0; i < kN; ++i)
        AppendLE16(raw16, static_cast<uint16_t>(20 + i));
    std::vector<uint8_t> lz4_16;
    bCompressLz4Block(raw16.data(), raw16.size(), lz4_16);

    std::vector<std::vector<uint8_t>> img3Parts = {
        ToBytes(R"({"htype":"dimage-1.0","series":7,"frame":3})"),
        ToBytes(R"({"htype":"dimage_d-1.0","shape":[16,12],"type":"uint16","encoding":"lz4<"})"),
        lz4_16
    };
    Cimage oImg3;
    if (decoder.eDecodeMultipart(img3Parts, &oImg3, &info) != eEigerStreamMessageType::Image ||
        !oImg3.bIsAvailable())
    {
        std::cerr << "FAIL: dimage-1.0 frame 3 (lz4<) decode failed: " << decoder.sGetLastError() << "\n";
        return false;
    }
    Crotation oRot3(oImg3.m_oHeader);
    if (!NearlyEqual(oRot3.fGetRotStart(), 45.3, 1e-3) ||
        (oImg3.*oImg3.prfGetPixel)(4, 0) != 24.0f ||
        (oImg3.*oImg3.prfGetPixel)(5, 0) != -1.0f)
    {
        std::cerr << "FAIL: Eiger stream frame 3 omega/pixel mismatch\n";
        return false;
    }

    // 4. dseries_end-1.0
    std::vector<std::vector<uint8_t>> endParts = {
        ToBytes(R"({"htype":"dseries_end-1.0","series":7})")
    };
    if (decoder.eDecodeMultipart(endParts, nullptr, &info) != eEigerStreamMessageType::SeriesEnd ||
        !decoder.bIsSeriesEnded() || decoder.nFramesReceived() != 2)
    {
        std::cerr << "FAIL: dseries_end-1.0 handling failed\n";
        return false;
    }

    return true;
}

#ifdef DTREK_HAS_HDF5
bool TestHdf5MasterReader()
{
    const std::string masterPath = "test_eiger_master.h5";
    const std::string dataPath = "test_eiger_data_000001.h5";
    constexpr hsize_t kFrames = 3;
    constexpr hsize_t kH = 12;
    constexpr hsize_t kW = 16;

    // Create external data file with 3 frames of uint16 data
    {
        hid_t fData = H5Fcreate(dataPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (fData < 0)
            return false;
        hid_t gEntry = H5Gcreate2(fData, "/entry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gData = H5Gcreate2(gEntry, "data", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        hsize_t dims[3] = {kFrames, kH, kW};
        hid_t space = H5Screate_simple(3, dims, nullptr);
        hid_t dset = H5Dcreate2(gData, "data", H5T_STD_U16LE, space,
                                H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        std::vector<uint16_t> buf(kFrames * kH * kW, 0);
        for (hsize_t f = 0; f < kFrames; ++f)
            for (hsize_t y = 0; y < kH; ++y)
                for (hsize_t x = 0; x < kW; ++x)
                    buf[(f * kH + y) * kW + x] = static_cast<uint16_t>(f * 1000 + y * 20 + x);
        H5Dwrite(dset, H5T_NATIVE_UINT16, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());

        H5Dclose(dset);
        H5Sclose(space);
        H5Gclose(gData);
        H5Gclose(gEntry);
        H5Fclose(fData);
    }

    // Create master file linking externally to data_000001
    {
        hid_t fMaster = H5Fcreate(masterPath.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
        if (fMaster < 0)
            return false;
        hid_t gEntry = H5Gcreate2(fMaster, "/entry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gData = H5Gcreate2(gEntry, "data", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gInst = H5Gcreate2(gEntry, "instrument", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gDet = H5Gcreate2(gInst, "detector", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gDetSpec = H5Gcreate2(gDet, "detectorSpecific", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gBeam = H5Gcreate2(gInst, "beam", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gSample = H5Gcreate2(gEntry, "sample", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        hid_t gGonio = H5Gcreate2(gSample, "goniometer", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

        auto writeDouble = [](hid_t grp, const char* name, double val) {
            hid_t s = H5Screate(H5S_SCALAR);
            hid_t d = H5Dcreate2(grp, name, H5T_IEEE_F64LE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val);
            H5Dclose(d);
            H5Sclose(s);
        };
        auto writeInt = [](hid_t grp, const char* name, int32_t val) {
            hid_t s = H5Screate(H5S_SCALAR);
            hid_t d = H5Dcreate2(grp, name, H5T_STD_I32LE, s, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
            H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val);
            H5Dclose(d);
            H5Sclose(s);
        };

        writeInt(gDetSpec, "x_pixels_in_detector", static_cast<int32_t>(kW));
        writeInt(gDetSpec, "y_pixels_in_detector", static_cast<int32_t>(kH));
        writeInt(gDetSpec, "countrate_correction_count_cutoff", 500000);
        writeDouble(gDet, "x_pixel_size", 7.5e-5);
        writeDouble(gDet, "y_pixel_size", 7.5e-5);
        writeDouble(gDet, "beam_center_x", 8.0);
        writeDouble(gDet, "beam_center_y", 6.0);
        writeDouble(gDet, "detector_distance", 0.150);
        writeDouble(gDet, "count_time", 0.02);
        writeDouble(gBeam, "incident_wavelength", 1.000);
        writeDouble(gGonio, "omega", 10.0);
        writeDouble(gGonio, "omega_range_average", 0.25);

        H5Lcreate_external(dataPath.c_str(), "/entry/data/data",
                           gData, "data_000001", H5P_DEFAULT, H5P_DEFAULT);

        H5Gclose(gGonio);
        H5Gclose(gSample);
        H5Gclose(gBeam);
        H5Gclose(gDetSpec);
        H5Gclose(gDet);
        H5Gclose(gInst);
        H5Gclose(gData);
        H5Gclose(gEntry);
        H5Fclose(fMaster);
    }

    // Read frames 0 and 2 via Cimage::nRead("test_eiger_master.h5:<idx>") (exercises caching)
    Cimage img0(Cstring((masterPath + ":0").c_str()));
    Cimage img2(Cstring((masterPath + ":2").c_str()));

    // Verify standalone *_master.h5 header extraction succeeds even without *_data_*.h5
    vClearEigerHdf5Cache();
    std::remove(dataPath.c_str());
    Cimage_header hdrMasterOnly(Cstring(masterPath.c_str()));
    vClearEigerHdf5Cache();
    std::remove(masterPath.c_str());

    if (!hdrMasterOnly.bIsAvailable())
    {
        std::cerr << "FAIL: Cimage_header failed on standalone Eiger *_master.h5\n";
        return false;
    }
    int anDims[2] = {0, 0};
    double adWavelength[2] = {0.0, 0.0};
    if (hdrMasterOnly.nGetValue(Cstring("EIGER_DETECTOR_DIMENSIONS"), 2, anDims) != 0 ||
        anDims[0] != static_cast<int>(kW) || anDims[1] != static_cast<int>(kH) ||
        hdrMasterOnly.nGetValue(Cstring("SOURCE_WAVELENGTH"), 2, adWavelength) != 0 ||
        !NearlyEqual(adWavelength[1], 1.0, 1e-4))
    {
        std::cerr << "FAIL: standalone Eiger *_master.h5 header metadata mismatch\n";
        return false;
    }
    Crotation rotMaster(hdrMasterOnly);
    if (!NearlyEqual(rotMaster.fGetRotStart(), 10.0, 1e-3) ||
        !NearlyEqual(rotMaster.fGetIncrement(), 0.25, 1e-3))
    {
        std::cerr << "FAIL: standalone Eiger *_master.h5 rotation metadata mismatch\n";
        return false;
    }

    if (!img0.bIsAvailable() || !img2.bIsAvailable())
    {
        std::cerr << "FAIL: Cimage failed to load synthetic Eiger HDF5 frames\n";
        return false;
    }
    if ((img0.*img0.prfGetPixel)(3, 2) != 43.0f ||
        (img2.*img2.prfGetPixel)(3, 2) != 2043.0f)
    {
        std::cerr << "FAIL: Eiger HDF5 pixel mismatch\n";
        return false;
    }
    Crotation rot2(img2.m_oHeader);
    if (!NearlyEqual(rot2.fGetRotStart(), 10.5, 1e-3))
    {
        std::cerr << "FAIL: Eiger HDF5 frame 2 omega mismatch: " << rot2.fGetRotStart() << "\n";
        return false;
    }
    return true;
}
#endif

#ifdef DTREK_HAS_ZMQ
bool TestLiveZmqLoopback()
{
    void* ctx = zmq_ctx_new();
    void* pushSock = zmq_socket(ctx, ZMQ_PUSH);
    if (zmq_bind(pushSock, "tcp://127.0.0.1:*") != 0)
    {
        zmq_close(pushSock);
        zmq_ctx_term(ctx);
        return false;
    }
    char endpoint[128] = {0};
    size_t epLen = sizeof(endpoint);
    zmq_getsockopt(pushSock, ZMQ_LAST_ENDPOINT, endpoint, &epLen);

    auto sendMultipart = [&](const std::vector<std::vector<uint8_t>>& parts) {
        for (size_t i = 0; i < parts.size(); ++i)
        {
            int flags = (i + 1 < parts.size()) ? ZMQ_SNDMORE : 0;
            zmq_send(pushSock, parts[i].data(), parts[i].size(), flags);
        }
    };

    CEigerZmqStreamReader reader;
    if (!reader.bConnect(endpoint))
    {
        std::cerr << "FAIL: ZMQ connect failed: " << reader.sGetLastError() << "\n";
        zmq_close(pushSock);
        zmq_ctx_term(ctx);
        return false;
    }

    constexpr size_t kN = 8 * 8;
    std::vector<uint8_t> raw32;
    for (size_t i = 0; i < kN; ++i)
        AppendLE32(raw32, static_cast<uint32_t>(50 + i));
    std::vector<uint8_t> bs32;
    bCompressBitshuffleLz4(raw32.data(), kN, 4, bs32, 32);

    std::thread sender([&]() {
        sendMultipart({
            ToBytes(R"({"htype":"dheader-1.0","header_detail":"basic","series":3})"),
            ToBytes(R"({"x_pixels_in_detector":8,"y_pixels_in_detector":8,"wavelength":1.1,"detector_distance":0.12,"omega_start":0.0,"omega_increment":0.5})")
        });
        sendMultipart({
            ToBytes(R"({"htype":"dimage-1.0","series":3,"frame":0})"),
            ToBytes(R"({"htype":"dimage_d-1.0","shape":[8,8],"type":"uint32","encoding":"bs32-lz4<"})"),
            bs32
        });
        sendMultipart({
            ToBytes(R"({"htype":"dseries_end-1.0","series":3})")
        });
    });

    CEigerStreamFrameInfo info;
    Cimage img;
    bool ok = (reader.eReceiveNext(nullptr, &info, 2000) == eEigerStreamMessageType::Header) &&
              (reader.eReceiveNext(&img, &info, 2000) == eEigerStreamMessageType::Image) &&
              img.bIsAvailable() &&
              ((img.*img.prfGetPixel)(3, 2) == static_cast<float>(50 + 2 * 8 + 3)) &&
              (reader.eReceiveNext(nullptr, &info, 2000) == eEigerStreamMessageType::SeriesEnd);

    sender.join();
    reader.vClose();
    zmq_close(pushSock);
    zmq_ctx_term(ctx);
    return ok;
}
#endif

} // namespace

int main()
{
    if (!TestCodecs())
        return 1;
    if (!TestHeaderAndStreamDecoder())
        return 1;

#ifdef DTREK_HAS_HDF5
    if (!TestHdf5MasterReader())
        return 1;
    std::cout << "PASS: Live HDF5 Eiger *_master.h5 external-link test passed.\n";
#else
    std::cout << "INFO: HDF5 disabled at build time; skipped live HDF5 file I/O subtest.\n";
#endif

#ifdef DTREK_HAS_ZMQ
    if (!TestLiveZmqLoopback())
        return 1;
    std::cout << "PASS: Live ZeroMQ Eiger stream PUSH/PULL loopback test passed.\n";
#else
    std::cout << "INFO: ZMQ disabled at build time; skipped live ZMQ transport subtest.\n";
#endif

    std::cout << "PASS: Eiger codecs, metadata mapping, Cimage ingestion, and stream decoder verified.\n";
    return 0;
}
