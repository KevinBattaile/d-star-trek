#ifndef DT_EIGER_STREAM_H
#define DT_EIGER_STREAM_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "Cimage_header.h"
#include "EigerMetadata.h"

class Cimage;

namespace dtrek {
namespace eiger {

enum class eEigerStreamMessageType
{
    Error = -1,
    Timeout = 0,
    Header = 1,      // dheader-1.0
    Image = 2,       // dimage-1.0
    SeriesEnd = 3    // dseries_end-1.0
};

struct CEigerStreamFrameInfo
{
    eEigerStreamMessageType eType = eEigerStreamMessageType::Error;
    int64_t nSeries = -1;
    int64_t nFrame = -1;
    std::string sHeaderDetail;
    std::string sEncoding;
    std::string sDtype;
    int64_t nStartTimeNs = 0;
    int64_t nStopTimeNs = 0;
    int64_t nRealTimeNs = 0;
};

// Transport-independent Eiger Simplon ZMQ multipart message decoder.
// Handles dheader-1.0, dimage-1.0 (bs32-lz4<, bs16-lz4<, lz4<, raw), and dseries_end-1.0.
class CEigerStreamDecoder
{
public:
    CEigerStreamDecoder() = default;

    // Decode a multipart ZMQ message (each element of vecParts is one ZMQ frame).
    // For Image messages, populates poOutImage (if non-null) directly in memory.
    eEigerStreamMessageType eDecodeMultipart(
        const std::vector<std::vector<uint8_t>>& vecParts,
        Cimage* poOutImage,
        CEigerStreamFrameInfo* poOutInfo = nullptr);

    bool bHasHeader() const { return m_bHasHeader; }
    bool bIsSeriesEnded() const { return m_bSeriesEnded; }
    int64_t nCurrentSeries() const { return m_nCurrentSeries; }
    int64_t nLastFrame() const { return m_nLastFrame; }
    size_t nFramesReceived() const { return m_nFramesReceived; }

    const CEigerMetadata& oGetMetadata() const { return m_oMeta; }
    const Cimage_header& oGetTemplateHeader() const { return m_oTemplateHeader; }
    const std::string& sGetLastError() const { return m_sLastError; }

    // Seed metadata directly from a previously decoded dheader-1.0 snapshot
    // (enables stateless parallel worker threads to decode dimage-1.0 packets).
    void vSetMetadata(const CEigerMetadata& oMeta, int64_t nSeries = 0);

    void vReset();

private:
    bool bHandleHeader(const std::vector<std::vector<uint8_t>>& vecParts,
                       int64_t nSeries,
                       const std::string& sHeaderDetail,
                       CEigerStreamFrameInfo& oInfo);

    bool bHandleImage(const std::vector<std::vector<uint8_t>>& vecParts,
                      int64_t nSeries,
                      int64_t nFrame,
                      Cimage* poOutImage,
                      CEigerStreamFrameInfo& oInfo);

    CEigerMetadata m_oMeta;
    Cimage_header m_oTemplateHeader;
    bool m_bHasHeader = false;
    bool m_bSeriesEnded = false;
    int64_t m_nCurrentSeries = -1;
    int64_t m_nLastFrame = -1;
    size_t m_nFramesReceived = 0;
    std::string m_sLastError;
};

// Live ZeroMQ PULL stream consumer wrapping CEigerStreamDecoder.
// Enabled when compiled with DTREK_HAS_ZMQ (CMake ENABLE_EIGER_STREAM=ON).
class CEigerZmqStreamReader
{
public:
    CEigerZmqStreamReader();
    ~CEigerZmqStreamReader();

    CEigerZmqStreamReader(const CEigerZmqStreamReader&) = delete;
    CEigerZmqStreamReader& operator=(const CEigerZmqStreamReader&) = delete;

    static bool bIsCompiledWithZmq();

    // Connect a ZMQ_PULL socket to an Eiger Simplon stream endpoint (e.g. "tcp://host:9999").
    bool bConnect(const std::string& sEndpoint, int nRcvHwm = 100);
    void vClose();
    bool bIsConnected() const;

    // Receive the next raw multipart message without decoding (returns 1=message, 0=timeout, -1=error).
    int nReceiveRawMultipart(std::vector<std::vector<uint8_t>>& vecParts,
                             int nTimeoutMs = 1000);

    // Receive and decode the next multipart message (blocks up to nTimeoutMs; -1 = infinite).
    eEigerStreamMessageType eReceiveNext(Cimage* poOutImage,
                                         CEigerStreamFrameInfo* poOutInfo = nullptr,
                                         int nTimeoutMs = 1000);

    const CEigerStreamDecoder& oGetDecoder() const { return m_oDecoder; }
    const std::string& sGetLastError() const { return m_sLastError; }

private:
    struct Impl;
    std::unique_ptr<Impl> m_poImpl;
    CEigerStreamDecoder m_oDecoder;
    std::string m_sLastError;
};

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_STREAM_H
