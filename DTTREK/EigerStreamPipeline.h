#ifndef DT_EIGER_STREAM_PIPELINE_H
#define DT_EIGER_STREAM_PIPELINE_H

#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "EigerMetadata.h"
#include "EigerStream.h"

class Cimage;

namespace dtrek {
namespace eiger {

enum class eQueueOverflowPolicy
{
    Block = 0,       // Backpressure: block producer until space is available
    DropOldest = 1,  // Drop oldest queued frame to keep latency bounded
    DropNewest = 2   // Drop incoming frame if queue is full
};

// Thread-safe bounded FIFO queue decoupling bursty ZMQ network reception from worker threads.
template <typename T>
class CBoundedQueue
{
public:
    explicit CBoundedQueue(size_t nCapacity = 64,
                           eQueueOverflowPolicy ePolicy = eQueueOverflowPolicy::Block)
        : m_nCapacity(nCapacity > 0 ? nCapacity : 1),
          m_ePolicy(ePolicy)
    {
    }

    bool bPush(T&& oItem)
    {
        std::unique_lock<std::mutex> oLock(m_oMutex);
        if (m_bClosed)
            return false;

        if (m_oDeque.size() >= m_nCapacity)
        {
            if (m_ePolicy == eQueueOverflowPolicy::Block)
            {
                m_cvNotFull.wait(oLock, [this]() {
                    return m_bClosed || m_oDeque.size() < m_nCapacity;
                });
                if (m_bClosed)
                    return false;
            }
            else if (m_ePolicy == eQueueOverflowPolicy::DropOldest)
            {
                if (!m_oDeque.empty())
                    m_oDeque.pop_front();
                ++m_nDropped;
            }
            else // DropNewest
            {
                ++m_nDropped;
                return false;
            }
        }

        m_oDeque.push_back(std::move(oItem));
        oLock.unlock();
        m_cvNotEmpty.notify_one();
        return true;
    }

    bool bPop(T& oOut)
    {
        std::unique_lock<std::mutex> oLock(m_oMutex);
        m_cvNotEmpty.wait(oLock, [this]() {
            return m_bClosed || !m_oDeque.empty();
        });
        if (m_oDeque.empty())
            return false;

        oOut = std::move(m_oDeque.front());
        m_oDeque.pop_front();
        oLock.unlock();
        m_cvNotFull.notify_one();
        return true;
    }

    void vClose()
    {
        {
            std::lock_guard<std::mutex> oLock(m_oMutex);
            m_bClosed = true;
        }
        m_cvNotEmpty.notify_all();
        m_cvNotFull.notify_all();
    }

    bool bIsClosed() const
    {
        std::lock_guard<std::mutex> oLock(m_oMutex);
        return m_bClosed;
    }

    size_t nSize() const
    {
        std::lock_guard<std::mutex> oLock(m_oMutex);
        return m_oDeque.size();
    }

    size_t nCapacity() const { return m_nCapacity; }

    size_t nDroppedCount() const
    {
        std::lock_guard<std::mutex> oLock(m_oMutex);
        return m_nDropped;
    }

private:
    size_t m_nCapacity;
    eQueueOverflowPolicy m_ePolicy;
    mutable std::mutex m_oMutex;
    std::condition_variable m_cvNotEmpty;
    std::condition_variable m_cvNotFull;
    std::deque<T> m_oDeque;
    bool m_bClosed = false;
    size_t m_nDropped = 0;
};

enum class eStreamAnalysisMode
{
    SpotOnly = 0, // Fast per-frame spot count + estimated resolution
    Rank = 1      // Spot-finding + dtrank/dtranker quality scoring
};

enum class eStreamOutputFormat
{
    JsonLines = 0,
    Tsv = 1,
    Csv = 2
};

struct CStreamAnalysisConfig
{
    eStreamAnalysisMode eMode = eStreamAnalysisMode::Rank;
    int nNumWorkers = 0; // 0 = auto-detect hardware concurrency
    size_t nQueueCapacity = 64;
    eQueueOverflowPolicy eOverflowPolicy = eQueueOverflowPolicy::Block;

    // Spot-finding (Cfind) parameters
    float fSigma = 3.0f;
    float fMinIntensity = 50.0f;
    int nPeakFilter = 6;

    // Resolution binning and ranking parameters
    int nResoBins = 10;
    int nMinReflnsPerBin = 5;
    double dResoMin_A = 999.0;  // Low-res limit (Angstrom)
    double dResoMax_A = 0.0;    // High-res limit (<= 0 means auto detector edge)
    bool bExcludeRefineRules = true; // Exclude indexing/refinement rules 6-12 for single-frame streaming rank
    std::vector<std::string> vsExtraRankParams; // Optional additional "-param R P V" tokens

    // ZMQ stream control
    int nZmqRcvHwm = 200;
    int nReceiveTimeoutMs = 200;
    int nIdleTimeoutMs = 0;       // 0 = wait indefinitely until dseries_end-1.0 or stop flag
    bool bStopOnSeriesEnd = true; // Stop ZMQ loop after dseries_end-1.0
};

struct CStreamFrameResult
{
    int64_t nSeries = -1;
    int64_t nFrame = -1;
    double dOmegaStart_deg = 0.0;
    double dOmegaEnd_deg = 0.0;

    int nSpotCount = 0;
    int nStrongSpotCount = 0;
    double dMeanIOverSig = 0.0;
    double dMaxIOverSig = 0.0;
    double dEstimatedReso_A = 0.0; // Estimated diffraction limit (90th percentile of found spots, 0 if none)
    double dBestSpotReso_A = 0.0;  // Highest-resolution single spot (0 if none)
    double dEdgeReso_A = 0.0;      // Detector edge resolution limit

    int nRankScore = 0;
    bool bRanked = false;
    bool bSuccess = false;

    double dDecodeMs = 0.0;
    double dAnalyzeMs = 0.0;
    std::string sError;

    std::string sFormatJsonLine() const;
    std::string sFormatDelimited(char cDelim) const;
    static std::string sDelimitedHeader(char cDelim);
};

struct CStreamPipelineStats
{
    size_t nSeriesHeaders = 0;
    size_t nFramesSubmitted = 0;
    size_t nFramesProcessed = 0;
    size_t nFramesDropped = 0;
    size_t nErrors = 0;
    bool bSeriesEnded = false;
};

// Analyze a single in-memory Cimage with Cfind (+ optional in-memory CDTMainRank).
// Thread-safe and performs zero disk image I/O.
int nAnalyzeInMemoryFrame(Cimage& oImage,
                          const CStreamAnalysisConfig& oConfig,
                          CStreamFrameResult& oResult);

// Parallel producer-consumer pipeline for Eiger ZMQ streams and in-memory frames.
class CEigerStreamPipeline
{
public:
    using ResultCallback = std::function<void(const CStreamFrameResult&)>;

    CEigerStreamPipeline();
    ~CEigerStreamPipeline();

    CEigerStreamPipeline(const CEigerStreamPipeline&) = delete;
    CEigerStreamPipeline& operator=(const CEigerStreamPipeline&) = delete;

    // Start worker threads with bounded queue.
    bool bStart(const CStreamAnalysisConfig& oConfig, ResultCallback fnCallback);

    // Submit a raw Eiger ZMQ multipart message (dheader-1.0 / dimage-1.0 / dseries_end-1.0).
    // Decompression of dimage-1.0 happens on worker threads, not the caller thread.
    eEigerStreamMessageType eSubmitMultipart(std::vector<std::vector<uint8_t>> vecParts);

    // Submit an already-decoded in-memory Cimage for parallel spot-finding / ranking.
    bool bSubmitImage(std::unique_ptr<Cimage> poImage, int64_t nSeries, int64_t nFrame);

    // Signal no more frames will arrive and wait for all queued frames to finish.
    void vFinishAndJoin();

    CStreamPipelineStats oGetStats() const;

    // Connect a ZMQ_PULL socket to sEndpoint, stream frames into the bounded queue,
    // score them concurrently across worker threads, and invoke fnCallback per frame.
    static bool bRunZmqEndpoint(const std::string& sEndpoint,
                                const CStreamAnalysisConfig& oConfig,
                                ResultCallback fnCallback,
                                std::atomic<bool>* pbStopFlag = nullptr,
                                CStreamPipelineStats* poOutStats = nullptr,
                                std::string* psError = nullptr);

private:
    struct CWorkItem
    {
        std::shared_ptr<const CEigerMetadata> pMeta;
        int64_t nSeries = -1;
        int64_t nFrame = -1;
        std::vector<std::vector<uint8_t>> vecRawParts;
        std::unique_ptr<Cimage> poPredecodedImage;
    };

    void vWorkerLoop();

    CStreamAnalysisConfig m_oConfig;
    ResultCallback m_fnCallback;
    std::unique_ptr<CBoundedQueue<CWorkItem>> m_poQueue;
    std::vector<std::thread> m_vecWorkers;
    std::mutex m_oCallbackMutex;

    CEigerStreamDecoder m_oHeaderDecoder;
    std::shared_ptr<const CEigerMetadata> m_pActiveMeta;

    std::atomic<bool> m_bRunning{false};
    std::atomic<size_t> m_nSeriesHeaders{0};
    std::atomic<size_t> m_nFramesSubmitted{0};
    std::atomic<size_t> m_nFramesProcessed{0};
    std::atomic<size_t> m_nErrors{0};
    std::atomic<bool> m_bSeriesEnded{false};
};

// Shared CLI helper for `dtstream`, `dtfind --stream-zmq`, and `dtranker --stream-zmq`.
int nRunStreamCli(int argc, char* argv[], eStreamAnalysisMode eDefaultMode);

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_STREAM_PIPELINE_H
