#include "EigerStream.h"

#include <cstring>
#include <string>
#include <vector>

#include "Cimage.h"
#include "EigerCodec.h"
#include "EigerJson.h"

#ifdef DTREK_HAS_ZMQ
#include <zmq.h>
#endif

namespace dtrek {
namespace eiger {

namespace {

inline uint32_t ReadLE32(const uint8_t* p)
{
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

bool ParsePartJson(const std::vector<uint8_t>& part,
                   CEigerJsonValue& out,
                   std::string& err)
{
    if (part.empty())
    {
        err = "Empty JSON multipart frame";
        return false;
    }
    return bParseJson(reinterpret_cast<const char*>(part.data()), part.size(), out, &err);
}

} // namespace

void CEigerStreamDecoder::vSetMetadata(const CEigerMetadata& oMeta, int64_t nSeries)
{
    m_oMeta = oMeta;
    m_nCurrentSeries = nSeries;
    m_bHasHeader = true;
    m_bSeriesEnded = false;
    m_sLastError.clear();
    if (m_oMeta.nDim0 > 0 && m_oMeta.nDim1 > 0)
    {
        nPopulateEigerHeader(m_oMeta, &m_oTemplateHeader, 0);
    }
}

void CEigerStreamDecoder::vReset()
{
    m_oMeta = CEigerMetadata();
    m_oTemplateHeader = Cimage_header();
    m_bHasHeader = false;
    m_bSeriesEnded = false;
    m_nCurrentSeries = -1;
    m_nLastFrame = -1;
    m_nFramesReceived = 0;
    m_sLastError.clear();
}

eEigerStreamMessageType CEigerStreamDecoder::eDecodeMultipart(
    const std::vector<std::vector<uint8_t>>& vecParts,
    Cimage* poOutImage,
    CEigerStreamFrameInfo* poOutInfo)
{
    CEigerStreamFrameInfo info;
    m_sLastError.clear();

    if (vecParts.empty())
    {
        m_sLastError = "Empty ZMQ multipart message";
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::Error;
    }

    CEigerJsonValue part0;
    if (!ParsePartJson(vecParts[0], part0, m_sLastError) || !part0.bIsObject())
    {
        if (m_sLastError.empty())
            m_sLastError = "Part 0 is not a JSON object";
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::Error;
    }

    std::string htype;
    if (!part0.bGetString("htype", htype))
    {
        m_sLastError = "Missing 'htype' in part 0";
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::Error;
    }

    int64_t series = -1;
    part0.bGetInt64("series", series);
    info.nSeries = series;

    if (htype == "dheader-1.0")
    {
        std::string detail;
        part0.bGetString("header_detail", detail);
        info.sHeaderDetail = detail;
        if (!bHandleHeader(vecParts, series, detail, info))
        {
            if (poOutInfo)
                *poOutInfo = info;
            return eEigerStreamMessageType::Error;
        }
        info.eType = eEigerStreamMessageType::Header;
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::Header;
    }
    else if (htype == "dimage-1.0")
    {
        int64_t frame = 0;
        if (!part0.bGetInt64("frame", frame))
        {
            m_sLastError = "Missing 'frame' in dimage-1.0 part 0";
            if (poOutInfo)
                *poOutInfo = info;
            return eEigerStreamMessageType::Error;
        }
        info.nFrame = frame;
        if (!bHandleImage(vecParts, series, frame, poOutImage, info))
        {
            if (poOutInfo)
                *poOutInfo = info;
            return eEigerStreamMessageType::Error;
        }
        info.eType = eEigerStreamMessageType::Image;
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::Image;
    }
    else if (htype == "dseries_end-1.0")
    {
        m_bSeriesEnded = true;
        if (series >= 0)
            m_nCurrentSeries = series;
        info.eType = eEigerStreamMessageType::SeriesEnd;
        if (poOutInfo)
            *poOutInfo = info;
        return eEigerStreamMessageType::SeriesEnd;
    }

    m_sLastError = "Unsupported Eiger stream htype: " + htype;
    if (poOutInfo)
        *poOutInfo = info;
    return eEigerStreamMessageType::Error;
}

bool CEigerStreamDecoder::bHandleHeader(
    const std::vector<std::vector<uint8_t>>& vecParts,
    int64_t nSeries,
    const std::string& sHeaderDetail,
    CEigerStreamFrameInfo& /*oInfo*/)
{
    m_oMeta = CEigerMetadata();
    m_oMeta.sMasterFilename = "eiger_stream_series_" + std::to_string(nSeries);
    m_bSeriesEnded = false;
    m_nCurrentSeries = nSeries;
    m_nLastFrame = -1;
    m_nFramesReceived = 0;

    if (sHeaderDetail != "none" && vecParts.size() >= 2)
    {
        CEigerJsonValue cfg;
        if (!ParsePartJson(vecParts[1], cfg, m_sLastError) || !cfg.bIsObject())
        {
            if (m_sLastError.empty())
                m_sLastError = "dheader-1.0 part 1 is not a JSON object";
            return false;
        }

        double d = 0.0;
        int64_t iv = 0;
        std::string s;

        if (cfg.bGetInt64("x_pixels_in_detector", iv))
            m_oMeta.nDim0 = static_cast<int>(iv);
        if (cfg.bGetInt64("y_pixels_in_detector", iv))
            m_oMeta.nDim1 = static_cast<int>(iv);

        if (cfg.bGetDouble("x_pixel_size", d))
            m_oMeta.dPixSize0_mm = (d < 0.01) ? d * 1000.0 : d;
        if (cfg.bGetDouble("y_pixel_size", d))
            m_oMeta.dPixSize1_mm = (d < 0.01) ? d * 1000.0 : d;

        if (cfg.bGetDouble("beam_center_x", d))
        {
            m_oMeta.dBeam0_px = d;
            m_oMeta.bHasBeamCenter = true;
        }
        if (cfg.bGetDouble("beam_center_y", d))
        {
            m_oMeta.dBeam1_px = d;
            m_oMeta.bHasBeamCenter = true;
        }

        if (cfg.bGetDouble("detector_distance", d))
            m_oMeta.dDistance_mm = (d < 5.0) ? d * 1000.0 : d;
        if (cfg.bGetDouble("two_theta_start", d))
            m_oMeta.dTwoTheta_deg = d;
        if (cfg.bGetDouble("wavelength", d))
            m_oMeta.dWavelength_A = d;
        if (cfg.bGetDouble("omega_start", d))
            m_oMeta.dOmegaStart_deg = d;
        if (cfg.bGetDouble("omega_increment", d))
            m_oMeta.dOmegaIncrement_deg = d;
        if (cfg.bGetDouble("chi_start", d))
            m_oMeta.dChi_deg = d;
        if (cfg.bGetDouble("phi_start", d))
            m_oMeta.dPhi_deg = d;
        if (cfg.bGetDouble("kappa_start", d))
            m_oMeta.dKappa_deg = d;
        if (cfg.bGetDouble("count_time", d))
            m_oMeta.dExposureTime_s = d;
        if (cfg.bGetDouble("frame_time", d))
            m_oMeta.dFrameTime_s = d;
        if (cfg.bGetDouble("countrate_correction_count_cutoff", d) && d > 0.0)
            m_oMeta.dSaturationValue = d;
        if (cfg.bGetDouble("sensor_thickness", d))
            m_oMeta.dSensorThickness_m = d;

        if (cfg.bGetInt64("nimages", iv) && iv > 0)
            m_oMeta.nTotalImages = static_cast<size_t>(iv);
        if (cfg.bGetInt64("ntrigger", iv) && iv > 0)
            m_oMeta.nTrigger = static_cast<size_t>(iv);

        if (cfg.bGetString("description", s))
            m_oMeta.sDetectorDescription = s;
        if (cfg.bGetString("detector_number", s))
            m_oMeta.sDetectorNumber = s;
    }

    // Optional "all" header_detail binary parts: pairs of (descriptor JSON, binary blob)
    for (size_t idx = 2; idx + 1 < vecParts.size(); idx += 2)
    {
        CEigerJsonValue desc;
        std::string ignoreErr;
        if (!ParsePartJson(vecParts[idx], desc, ignoreErr) || !desc.bIsObject())
            continue;
        std::string subHtype;
        if (desc.bGetString("htype", subHtype) && subHtype == "dpixelmask-1.0")
        {
            const auto& blob = vecParts[idx + 1];
            const size_t nPix = blob.size() / 4;
            m_oMeta.vecPixelMask.resize(nPix);
            for (size_t p = 0; p < nPix; ++p)
                m_oMeta.vecPixelMask[p] = ReadLE32(blob.data() + p * 4);
        }
    }

    if (m_oMeta.nDim0 > 0 && m_oMeta.nDim1 > 0)
    {
        nPopulateEigerHeader(m_oMeta, &m_oTemplateHeader, 0);
    }

    m_bHasHeader = true;
    return true;
}

bool CEigerStreamDecoder::bHandleImage(
    const std::vector<std::vector<uint8_t>>& vecParts,
    int64_t nSeries,
    int64_t nFrame,
    Cimage* poOutImage,
    CEigerStreamFrameInfo& oInfo)
{
    if (vecParts.size() < 3)
    {
        m_sLastError = "dimage-1.0 requires at least 3 multipart frames";
        return false;
    }

    CEigerJsonValue desc;
    if (!ParsePartJson(vecParts[1], desc, m_sLastError) || !desc.bIsObject())
    {
        if (m_sLastError.empty())
            m_sLastError = "dimage-1.0 part 1 is not a JSON object";
        return false;
    }

    const auto* shapeVal = desc.pGet("shape");
    if (!shapeVal || !shapeVal->bIsArray() || shapeVal->vecAsArray().size() < 2)
    {
        m_sLastError = "Missing or invalid 'shape' array in dimage-1.0 part 1";
        return false;
    }
    const int nDim0 = static_cast<int>(shapeVal->vecAsArray()[0].nAsInt64());
    const int nDim1 = static_cast<int>(shapeVal->vecAsArray()[1].nAsInt64());
    if (nDim0 <= 0 || nDim1 <= 0)
    {
        m_sLastError = "Invalid image dimensions in dimage-1.0";
        return false;
    }

    std::string sType = "uint32";
    std::string sEncoding = "<";
    desc.bGetString("type", sType);
    desc.bGetString("encoding", sEncoding);
    oInfo.sDtype = sType;
    oInfo.sEncoding = sEncoding;

    // Optional part 3: timing config JSON
    if (vecParts.size() >= 4)
    {
        CEigerJsonValue timing;
        std::string ignoreErr;
        if (ParsePartJson(vecParts[3], timing, ignoreErr) && timing.bIsObject())
        {
            timing.bGetInt64("start_time", oInfo.nStartTimeNs);
            timing.bGetInt64("stop_time", oInfo.nStopTimeNs);
            timing.bGetInt64("real_time", oInfo.nRealTimeNs);
        }
    }

    // Ensure metadata dimensions match incoming frame
    CEigerMetadata frameMeta = m_oMeta;
    if (frameMeta.nDim0 <= 0)
        frameMeta.nDim0 = nDim0;
    if (frameMeta.nDim1 <= 0)
        frameMeta.nDim1 = nDim1;
    if (frameMeta.sMasterFilename.empty())
        frameMeta.sMasterFilename = "eiger_stream_series_" + std::to_string(nSeries);

    const size_t nElements = static_cast<size_t>(nDim0) * static_cast<size_t>(nDim1);
    std::vector<int32_t> pixels;
    if (!bDecodeEigerPayload(sEncoding, sType,
                             vecParts[2].data(), vecParts[2].size(),
                             nElements, pixels,
                             frameMeta.vecPixelMask.empty() ? nullptr : &frameMeta.vecPixelMask,
                             &m_sLastError))
    {
        return false;
    }

    if (poOutImage)
    {
        std::string label = "eiger_stream_s" + std::to_string(nSeries) +
                            "_f" + std::to_string(nFrame);
        int rc = nLoadEigerFrameIntoImage(frameMeta,
                                          nFrame >= 0 ? static_cast<size_t>(nFrame) : 0,
                                          pixels.data(), pixels.size(),
                                          *poOutImage, label);
        if (rc != 0)
        {
            m_sLastError = "Failed to load decoded Eiger stream frame into Cimage";
            return false;
        }
    }

    m_nCurrentSeries = nSeries;
    m_nLastFrame = nFrame;
    ++m_nFramesReceived;
    return true;
}

// ============================================================================
// CEigerZmqStreamReader
// ============================================================================

struct CEigerZmqStreamReader::Impl
{
#ifdef DTREK_HAS_ZMQ
    void* pContext = nullptr;
    void* pSocket = nullptr;

    void closeAll()
    {
        if (pSocket)
        {
            zmq_close(pSocket);
            pSocket = nullptr;
        }
        if (pContext)
        {
            zmq_ctx_term(pContext);
            pContext = nullptr;
        }
    }

    ~Impl() { closeAll(); }
#else
    bool bDummy = false;
#endif
};

CEigerZmqStreamReader::CEigerZmqStreamReader()
    : m_poImpl(std::make_unique<Impl>())
{
}

CEigerZmqStreamReader::~CEigerZmqStreamReader()
{
    vClose();
}

bool CEigerZmqStreamReader::bIsCompiledWithZmq()
{
#ifdef DTREK_HAS_ZMQ
    return true;
#else
    return false;
#endif
}

bool CEigerZmqStreamReader::bIsConnected() const
{
#ifdef DTREK_HAS_ZMQ
    return m_poImpl && m_poImpl->pSocket != nullptr;
#else
    return false;
#endif
}

void CEigerZmqStreamReader::vClose()
{
#ifdef DTREK_HAS_ZMQ
    if (m_poImpl)
        m_poImpl->closeAll();
#endif
}

bool CEigerZmqStreamReader::bConnect(const std::string& sEndpoint, int nRcvHwm)
{
    vClose();
    m_sLastError.clear();
    m_oDecoder.vReset();

#ifndef DTREK_HAS_ZMQ
    (void)sEndpoint;
    (void)nRcvHwm;
    m_sLastError = "Eiger ZeroMQ stream support is not enabled (reconfigure with -DENABLE_EIGER_STREAM=ON)";
    return false;
#else
    void* ctx = zmq_ctx_new();
    if (!ctx)
    {
        m_sLastError = "zmq_ctx_new failed";
        return false;
    }

    void* sock = zmq_socket(ctx, ZMQ_PULL);
    if (!sock)
    {
        m_sLastError = std::string("zmq_socket failed: ") + zmq_strerror(zmq_errno());
        zmq_ctx_term(ctx);
        return false;
    }

    int linger = 0;
    zmq_setsockopt(sock, ZMQ_LINGER, &linger, sizeof(linger));
    if (nRcvHwm > 0)
        zmq_setsockopt(sock, ZMQ_RCVHWM, &nRcvHwm, sizeof(nRcvHwm));

    if (zmq_connect(sock, sEndpoint.c_str()) != 0)
    {
        m_sLastError = std::string("zmq_connect failed for ") + sEndpoint + ": " +
                       zmq_strerror(zmq_errno());
        zmq_close(sock);
        zmq_ctx_term(ctx);
        return false;
    }

    m_poImpl->pContext = ctx;
    m_poImpl->pSocket = sock;
    return true;
#endif
}

int CEigerZmqStreamReader::nReceiveRawMultipart(
    std::vector<std::vector<uint8_t>>& vecParts,
    int nTimeoutMs)
{
    vecParts.clear();
    m_sLastError.clear();

#ifndef DTREK_HAS_ZMQ
    (void)nTimeoutMs;
    m_sLastError = "Eiger ZeroMQ stream support is not enabled (reconfigure with -DENABLE_EIGER_STREAM=ON)";
    return -1;
#else
    if (!bIsConnected())
    {
        m_sLastError = "ZMQ stream reader is not connected";
        return -1;
    }

    zmq_pollitem_t item;
    item.socket = m_poImpl->pSocket;
    item.fd = 0;
    item.events = ZMQ_POLLIN;
    item.revents = 0;

    int prc = zmq_poll(&item, 1, nTimeoutMs);
    if (prc == 0)
        return 0;
    if (prc < 0)
    {
        m_sLastError = std::string("zmq_poll failed: ") + zmq_strerror(zmq_errno());
        return -1;
    }

    for (;;)
    {
        zmq_msg_t msg;
        zmq_msg_init(&msg);
        int rc = zmq_msg_recv(&msg, m_poImpl->pSocket, 0);
        if (rc < 0)
        {
            zmq_msg_close(&msg);
            m_sLastError = std::string("zmq_msg_recv failed: ") + zmq_strerror(zmq_errno());
            return -1;
        }
        const auto* data = static_cast<const uint8_t*>(zmq_msg_data(&msg));
        const size_t sz = zmq_msg_size(&msg);
        vecParts.emplace_back(data, data + sz);
        zmq_msg_close(&msg);

        int more = 0;
        size_t moreSize = sizeof(more);
        if (zmq_getsockopt(m_poImpl->pSocket, ZMQ_RCVMORE, &more, &moreSize) != 0 || !more)
            break;
    }
    return 1;
#endif
}

eEigerStreamMessageType CEigerZmqStreamReader::eReceiveNext(
    Cimage* poOutImage,
    CEigerStreamFrameInfo* poOutInfo,
    int nTimeoutMs)
{
    std::vector<std::vector<uint8_t>> parts;
    int nRecv = nReceiveRawMultipart(parts, nTimeoutMs);
    if (nRecv == 0)
    {
        if (poOutInfo)
        {
            *poOutInfo = CEigerStreamFrameInfo();
            poOutInfo->eType = eEigerStreamMessageType::Timeout;
        }
        return eEigerStreamMessageType::Timeout;
    }
    if (nRecv < 0)
    {
        return eEigerStreamMessageType::Error;
    }

    eEigerStreamMessageType res = m_oDecoder.eDecodeMultipart(parts, poOutImage, poOutInfo);
    if (res == eEigerStreamMessageType::Error)
        m_sLastError = m_oDecoder.sGetLastError();
    return res;
}

} // namespace eiger
} // namespace dtrek
