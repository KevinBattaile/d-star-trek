#include "EigerStreamPipeline.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

#include "Cdetector.h"
#include "Cfind.h"
#include "Cimage.h"
#include "Cimage_header.h"
#include "Crefln.h"
#include "Creflnlist.h"
#include "Csource.h"
#include "DTMainRank.h"
#include "EigerJson.h"
#include "dtrekdefs.h"
#include "dtreksys.h"

namespace dtrek {
namespace eiger {

namespace {

using SteadyClock = std::chrono::steady_clock;

std::string EscapeJsonString(const std::string& s)
{
    std::string out;
    out.reserve(s.size() + 4);
    for (char c : s)
    {
        switch (c)
        {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default: out.push_back(c); break;
        }
    }
    return out;
}

double ComputePixelResolutionA(double px0,
                               double px1,
                               double beam0,
                               double beam1,
                               double pix0_mm,
                               double pix1_mm,
                               double dist_mm,
                               double wavelength_A)
{
    if (dist_mm <= 0.0 || wavelength_A <= 0.0)
        return 0.0;
    const double dx = (px0 - beam0) * pix0_mm;
    const double dy = (px1 - beam1) * pix1_mm;
    const double r = std::sqrt(dx * dx + dy * dy);
    if (r <= 1e-6)
        return 999.0;
    const double twoTheta = std::atan2(r, dist_mm);
    const double sinTheta = std::sin(0.5 * twoTheta);
    if (sinTheta <= 1e-9)
        return 999.0;
    return wavelength_A / (2.0 * sinTheta);
}

std::vector<std::string> BuildDefaultSingleFrameRankArgs(const CStreamAnalysisConfig& oConfig)
{
    std::vector<std::string> args;

    // Match dtranker's resolution bin and minimum peak count parameters for Rules 1 & 2
    auto addParam = [&args](int rule, int param, double val) {
        args.push_back("-param");
        args.push_back(std::to_string(rule));
        args.push_back(std::to_string(param));
        std::ostringstream oss;
        oss << val;
        args.push_back(oss.str());
    };

    if (oConfig.nResoBins > 0)
    {
        addParam(1, 1, oConfig.nResoBins);
        addParam(2, 1, oConfig.nResoBins);
    }
    if (oConfig.nMinReflnsPerBin > 0)
    {
        addParam(1, 4, oConfig.nMinReflnsPerBin);
        addParam(2, 4, oConfig.nMinReflnsPerBin);
    }

    // Single-frame streaming has no multi-angle rotation anisotropy (aniso=0) or strategy (rule 12=0)
    addParam(2, 6, 0);
    addParam(11, 6, 0);
    addParam(12, 1, 0);

    if (oConfig.bExcludeRefineRules)
    {
        // Same rule-exclusion parameters used by CDTMainRanker for rules_exclude="refine"
        addParam(6, 2, 0);
        addParam(6, 4, 0);
        addParam(7, 2, 0);
        addParam(8, 2, 0);
        addParam(9, 2, 0);
        addParam(9, 4, 0);
        addParam(10, 5, 0);
        addParam(10, 6, 0);
        addParam(11, 5, 0);
        addParam(11, 6, 0);
    }

    for (const std::string& tok : oConfig.vsExtraRankParams)
    {
        args.push_back(tok);
    }
    return args;
}

std::atomic<bool> g_bCliSignalStop{false};

void StreamSignalHandler(int)
{
    g_bCliSignalStop.store(true);
}

void PrintStreamCliUsage(const char* progName, eStreamAnalysisMode eDefaultMode)
{
    const char* modeStr = (eDefaultMode == eStreamAnalysisMode::SpotOnly) ? "spot" : "rank";
    std::cout
        << "\n" << progName << " - Live Dectris Eiger Simplon ZeroMQ Stream Consumer\n\n"
        << "Usage:\n"
        << "  " << progName << " --endpoint <tcp://host:port> [options]\n"
        << "  dtfind   --stream-zmq <tcp://host:port> [options]\n"
        << "  dtranker --stream-zmq <tcp://host:port> [options]\n\n"
        << "Options:\n"
        << "  --endpoint, --stream-zmq <uri>  ZMQ_PULL endpoint (e.g. tcp://127.0.0.1:9999)\n"
        << "  --mode <spot|rank>              Analysis mode (default: " << modeStr << ")\n"
        << "  --threads <N>                   Worker threads (default: auto hardware concurrency)\n"
        << "  --queue-size <N>                Bounded frame queue depth (default: 64)\n"
        << "  --overflow <block|drop-oldest|drop-newest>  Queue overflow policy (default: block)\n"
        << "  --sigma <F>                     Cfind I/sigma threshold (default: 3.0)\n"
        << "  --min <F>                       Cfind minimum peak threshold (default: 50.0)\n"
        << "  --filter <N>                    Cfind 3x3 peak pixel filter (default: 6)\n"
        << "  --resobins <N>                  Number of resolution bins for ranking (default: 10)\n"
        << "  --minpeakcount <N>              Min spots per bin for ranking (default: 5)\n"
        << "  --reso <min> <max>              Resolution limits in Angstrom (default: auto edge)\n"
        << "  --include-refine-penalties      Include indexing/refinement rules 6-12 in rank score\n"
        << "  --format <jsonl|tsv|csv>        Output format (default: jsonl)\n"
        << "  --output <path>                 Write results to file instead of stdout\n"
        << "  --continuous                    Keep listening across multiple series\n"
        << "  --idle-timeout-ms <N>           Stop if no frames arrive for N ms (0 = infinite)\n"
        << "  -h, -help, --help               Show this help message\n\n";
}

} // namespace

std::string CStreamFrameResult::sFormatJsonLine() const
{
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(4)
        << "{\"series\":" << nSeries
        << ",\"frame\":" << nFrame
        << ",\"omega_start\":" << dOmegaStart_deg
        << ",\"omega_end\":" << dOmegaEnd_deg
        << ",\"spots\":" << nSpotCount
        << ",\"strong_spots\":" << nStrongSpotCount
        << ",\"mean_i_over_sig\":" << std::setprecision(2) << dMeanIOverSig
        << ",\"max_i_over_sig\":" << dMaxIOverSig
        << ",\"est_reso_A\":" << std::setprecision(3) << dEstimatedReso_A
        << ",\"best_reso_A\":" << dBestSpotReso_A
        << ",\"edge_reso_A\":" << dEdgeReso_A
        << ",\"ranked\":" << (bRanked ? "true" : "false")
        << ",\"rank_score\":" << nRankScore
        << ",\"decode_ms\":" << std::setprecision(2) << dDecodeMs
        << ",\"analyze_ms\":" << dAnalyzeMs
        << ",\"ok\":" << (bSuccess ? "true" : "false");
    if (!sError.empty())
        oss << ",\"error\":\"" << EscapeJsonString(sError) << "\"";
    oss << "}";
    return oss.str();
}

std::string CStreamFrameResult::sDelimitedHeader(char cDelim)
{
    std::ostringstream oss;
    oss << "series" << cDelim
        << "frame" << cDelim
        << "omega_start" << cDelim
        << "omega_end" << cDelim
        << "spots" << cDelim
        << "strong_spots" << cDelim
        << "mean_i_over_sig" << cDelim
        << "max_i_over_sig" << cDelim
        << "est_reso_A" << cDelim
        << "best_reso_A" << cDelim
        << "edge_reso_A" << cDelim
        << "rank_score" << cDelim
        << "decode_ms" << cDelim
        << "analyze_ms" << cDelim
        << "ok";
    return oss.str();
}

std::string CStreamFrameResult::sFormatDelimited(char cDelim) const
{
    std::ostringstream oss;
    oss << nSeries << cDelim
        << nFrame << cDelim
        << std::fixed << std::setprecision(4) << dOmegaStart_deg << cDelim
        << dOmegaEnd_deg << cDelim
        << nSpotCount << cDelim
        << nStrongSpotCount << cDelim
        << std::setprecision(2) << dMeanIOverSig << cDelim
        << dMaxIOverSig << cDelim
        << std::setprecision(3) << dEstimatedReso_A << cDelim
        << dBestSpotReso_A << cDelim
        << dEdgeReso_A << cDelim
        << nRankScore << cDelim
        << std::setprecision(2) << dDecodeMs << cDelim
        << dAnalyzeMs << cDelim
        << (bSuccess ? 1 : 0);
    return oss.str();
}

int nAnalyzeInMemoryFrame(Cimage& oImage,
                          const CStreamAnalysisConfig& oConfig,
                          CStreamFrameResult& oResult)
{
    const auto t0 = SteadyClock::now();

    if (!oImage.bIsAvailable())
    {
        oResult.bSuccess = false;
        oResult.sError = "Input Cimage is not available";
        return 1;
    }

    // Ensure thread-local module name is "dtfind" so Creflnlist::vRank writes DTFIND_RANK_* keys
    vDtrekSetModuleName("dtfind");

    // Extract rotation start/end
    float afRot[10] = {0.0f};
    if (0 == oImage.m_oHeader.nGetValue(Cstring(D_K_Rotation), 10, afRot))
    {
        oResult.dOmegaStart_deg = afRot[0];
        oResult.dOmegaEnd_deg = afRot[1];
    }
    const float fRotMid = static_cast<float>(0.5 * (oResult.dOmegaStart_deg + oResult.dOmegaEnd_deg));

    // Identify detector prefix from header
    Cstring sDetPrefix("EIGER_");
    oImage.m_oHeader.nGetValue(Cstring(D_K_DetectorNames), &sDetPrefix);
    // If multiple names, take the first token
    if (sDetPrefix.contains(' '))
        sDetPrefix = sDetPrefix.before(' ');

    // Build detector & source geometry objects in memory (zero disk I/O)
    Cdetector oDetector(oImage.m_oHeader, sDetPrefix);
    Csource oSource(oImage.m_oHeader);

    // Fallback geometry parameters from header for resolution computation
    int nDim0 = 0, nDim1 = 0;
    oImage.nGetDimensions(&nDim0, &nDim1);
    float afSpatial[4] = {0.5f * nDim0, 0.5f * nDim1, 0.075f, 0.075f};
    oImage.m_oHeader.nGetValue(sDetPrefix + D_K_SpatialDistortionInfo, 4, afSpatial);
    float afGonio[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 100.0f};
    oImage.m_oHeader.nGetValue(sDetPrefix + D_K_GonioValues, 6, afGonio);
    float afWave[2] = {1.0f, 1.0f};
    oImage.m_oHeader.nGetValue(Cstring(D_K_SourcePrefix) + D_K_Wavelength, 2, afWave);

    // Determine detector edge resolution limit
    double dEdgeResoA = 0.0;
    if (oDetector.bIsAvailable() && oSource.bIsAvailable())
    {
        float fS0[3] = {0.0f, 0.0f, 0.0f};
        oSource.vCalcGetS0(fS0);
        float fMinR = 0.0f, fMaxR = 0.0f;
        if (0 == oDetector.nGetResolution(fS0, &fMinR, &fMaxR) && fMaxR > 0.0f)
        {
            dEdgeResoA = fMaxR;
        }
    }
    if (dEdgeResoA <= 0.0)
    {
        // Compute nearest detector edge resolution geometrically
        const double dEdgeX = std::min(static_cast<double>(afSpatial[0]),
                                       static_cast<double>(nDim0) - afSpatial[0]);
        const double dEdgeY = std::min(static_cast<double>(afSpatial[1]),
                                       static_cast<double>(nDim1) - afSpatial[1]);
        const double dMinEdgePx = std::max(1.0, std::min(dEdgeX, dEdgeY));
        dEdgeResoA = ComputePixelResolutionA(afSpatial[0] + dMinEdgePx,
                                             afSpatial[1],
                                             afSpatial[0],
                                             afSpatial[1],
                                             afSpatial[2],
                                             afSpatial[3],
                                             afGonio[5],
                                             afWave[1]);
    }
    oResult.dEdgeReso_A = dEdgeResoA;

    const double dResoMin = (oConfig.dResoMin_A > 0.0) ? oConfig.dResoMin_A : 999.0;
    const double dResoMax = (oConfig.dResoMax_A > 0.0) ? oConfig.dResoMax_A : std::max(0.5, dEdgeResoA);

    // Configure Cfind in-memory 2D spot finding (matching dtfind -2D -rank)
    Creflnlist oReflnlist;
    Cfind oFind(oImage.m_oHeader, &oReflnlist);
    oFind.m_eMethod = eFind_2D_method;
    oFind.m_fSigma = oConfig.fSigma;
    oFind.m_fMinimum = oConfig.fMinIntensity;
    oFind.m_nPeakFilter = oConfig.nPeakFilter;
    oFind.m_bRank = (oConfig.eMode == eStreamAnalysisMode::Rank);
    oFind.m_bIncludeBackground = (oConfig.eMode == eStreamAnalysisMode::Rank);
    oFind.vSetResolution(static_cast<float>(dResoMin), static_cast<float>(dResoMax));

    // Make sure Cfind's internal Cscan has non-zero rotation increment
    if (oFind.m_poScan && oFind.m_poScan->m_poRotation &&
        oFind.m_poScan->m_poRotation->fGetIncrement() == 0.0f)
    {
        oFind.m_poScan->m_poRotation->vSetIncrement(0.1f);
    }

    int nFindStat = oFind.nFind2D(oImage,
                                  fRotMid,
                                  oDetector.bIsAvailable() ? &oDetector : nullptr,
                                  oSource.bIsAvailable() ? &oSource : nullptr,
                                  false);
    if (nFindStat != 0)
    {
        oResult.bSuccess = false;
        oResult.sError = "Cfind::nFind2D failed with code " + std::to_string(nFindStat);
        const auto t1 = SteadyClock::now();
        oResult.dAnalyzeMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
        return nFindStat;
    }

    // Refine 2D centroids and compute peak area/sharpness metrics (matching Cfind::nFindList)
    const DTREK_WORD wCentroidCtrl =
        (oConfig.eMode == eStreamAnalysisMode::Rank) ? DTREK_DTFIND_FC2D_GET_PEAK_AREA_INFO : 0U;
    if (oDetector.bIsAvailable())
    {
        for (int iRef = 0; iRef < oReflnlist.nGetNumReflns(); ++iRef)
        {
            Crefln* poRef = oReflnlist.poGetRefln(iRef);
            if (!poRef)
                continue;
            if (0 != oFind.nFindCentroid2D(oImage, poRef, &oDetector, wCentroidCtrl))
            {
                poRef->vSetIntensity(-999.0f);
            }
        }
        for (int iRef = oReflnlist.nGetNumReflns() - 1; iRef >= 0; --iRef)
        {
            Crefln* poRef = oReflnlist.poGetRefln(iRef);
            if (poRef && poRef->fGetIntensity() < 0.0f)
            {
                oReflnlist.nDelete(iRef);
            }
        }
    }

    // Collect spot counts, I/sigma stats, and per-spot d-spacing estimates
    const int nNumSpots = oReflnlist.nGetNumReflns();
    oResult.nSpotCount = nNumSpots;

    int nStrong = 0;
    double dSumISig = 0.0;
    int nValidISig = 0;
    double dMaxISig = 0.0;
    std::vector<double> vecSpotResoA;
    vecSpotResoA.reserve(static_cast<size_t>(std::max(0, nNumSpots)));

    const int nFI_Reso = (oReflnlist.m_nFI_fDetResolution >= 0)
                             ? oReflnlist.m_nFI_fDetResolution
                             : oReflnlist.m_nFI_fResolution;

    for (int i = 0; i < nNumSpots; ++i)
    {
        Crefln* poRef = oReflnlist.poGetRefln(i);
        if (!poRef)
            continue;

        const double dInt = poRef->fGetIntensity();
        const double dSig = poRef->fGetSigmaI();
        double dISig = 0.0;
        if (dSig > 1e-6)
        {
            dISig = dInt / dSig;
            dSumISig += dISig;
            ++nValidISig;
            if (dISig > dMaxISig)
                dMaxISig = dISig;
            if (dISig >= static_cast<double>(oConfig.fSigma))
                ++nStrong;
        }

        double dReso = 0.0;
        if (nFI_Reso >= 0)
        {
            dReso = poRef->fGetField(nFI_Reso);
        }
        if (dReso <= 0.0 && oReflnlist.m_nFI_fObsPx0 >= 0 && oReflnlist.m_nFI_fObsPx1 >= 0)
        {
            const double px0 = poRef->fGetField(oReflnlist.m_nFI_fObsPx0);
            const double px1 = poRef->fGetField(oReflnlist.m_nFI_fObsPx1);
            dReso = ComputePixelResolutionA(px0, px1,
                                            afSpatial[0], afSpatial[1],
                                            afSpatial[2], afSpatial[3],
                                            afGonio[5], afWave[1]);
        }
        if (dReso > 0.0 && dReso < 900.0)
        {
            vecSpotResoA.push_back(dReso);
        }
    }

    oResult.nStrongSpotCount = nStrong;
    oResult.dMeanIOverSig = (nValidISig > 0) ? (dSumISig / nValidISig) : 0.0;
    oResult.dMaxIOverSig = dMaxISig;

    if (!vecSpotResoA.empty())
    {
        // Sort ascending in d-spacing (smallest d = highest resolution first)
        std::sort(vecSpotResoA.begin(), vecSpotResoA.end());
        oResult.dBestSpotReso_A = vecSpotResoA.front();
        // 90th-percentile resolution limit (10% from highest-res end) avoids single-outlier noise
        const size_t nIdx = std::min(vecSpotResoA.size() - 1,
                                     static_cast<size_t>(vecSpotResoA.size() * 0.10));
        oResult.dEstimatedReso_A = vecSpotResoA[nIdx];
    }

    // Optional in-memory dtrank scoring (zero disk files!)
    if (oConfig.eMode == eStreamAnalysisMode::Rank)
    {
        vDtrekSetModuleName("dtfind");
        oReflnlist.vRank(&oImage.m_oHeader,
                         dResoMin,
                         dResoMax,
                         oConfig.nResoBins,
                         oConfig.nMinReflnsPerBin,
                         false);

        CDTMainRank oRank;
        std::ostringstream ossSample;
        ossSample << "s" << oResult.nSeries << "_f" << oResult.nFrame;
        Cstring sSample(ossSample.str().c_str());
        oRank.vSetSampleNameForReport(sSample);

        const std::vector<std::string> vsRankArgs = BuildDefaultSingleFrameRankArgs(oConfig);
        if (0 == oRank.nRankHeaderInMemory(oImage.m_oHeader, vsRankArgs, true, false))
        {
            oResult.nRankScore = oRank.nGetCumulativePointCount();
            oResult.bRanked = true;
        }
    }

    oResult.bSuccess = true;
    const auto t1 = SteadyClock::now();
    oResult.dAnalyzeMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return 0;
}

CEigerStreamPipeline::CEigerStreamPipeline() = default;

CEigerStreamPipeline::~CEigerStreamPipeline()
{
    vFinishAndJoin();
}

bool CEigerStreamPipeline::bStart(const CStreamAnalysisConfig& oConfig,
                                  ResultCallback fnCallback)
{
    if (m_bRunning.load())
        return false;

    m_oConfig = oConfig;
    m_fnCallback = std::move(fnCallback);
    m_oHeaderDecoder.vReset();
    m_pActiveMeta.reset();
    m_nSeriesHeaders.store(0);
    m_nFramesSubmitted.store(0);
    m_nFramesProcessed.store(0);
    m_nErrors.store(0);
    m_bSeriesEnded.store(false);

    int nWorkers = oConfig.nNumWorkers;
    if (nWorkers <= 0)
    {
        unsigned int hw = std::thread::hardware_concurrency();
        nWorkers = (hw > 0) ? static_cast<int>(std::min<unsigned int>(hw, 16u)) : 4;
    }

    m_poQueue = std::make_unique<CBoundedQueue<CWorkItem>>(
        oConfig.nQueueCapacity, oConfig.eOverflowPolicy);

    m_bRunning.store(true);
    m_vecWorkers.clear();
    m_vecWorkers.reserve(static_cast<size_t>(nWorkers));
    for (int i = 0; i < nWorkers; ++i)
    {
        m_vecWorkers.emplace_back(&CEigerStreamPipeline::vWorkerLoop, this);
    }
    return true;
}

eEigerStreamMessageType CEigerStreamPipeline::eSubmitMultipart(
    std::vector<std::vector<uint8_t>> vecParts)
{
    if (!m_bRunning.load() || vecParts.empty())
        return eEigerStreamMessageType::Error;

    // Peek part 0 JSON to distinguish dheader-1.0 / dimage-1.0 / dseries_end-1.0
    std::string sPart0(reinterpret_cast<const char*>(vecParts[0].data()), vecParts[0].size());
    CEigerJsonValue oRoot;
    std::string sErr;
    if (!bParseJson(sPart0.data(), sPart0.size(), oRoot, &sErr) || !oRoot.bIsObject())
    {
        ++m_nErrors;
        return eEigerStreamMessageType::Error;
    }

    std::string sHtype;
    if (!oRoot.bGetString("htype", sHtype))
    {
        ++m_nErrors;
        return eEigerStreamMessageType::Error;
    }

    if (sHtype == "dheader-1.0")
    {
        CEigerStreamFrameInfo oInfo;
        eEigerStreamMessageType eType = m_oHeaderDecoder.eDecodeMultipart(vecParts, nullptr, &oInfo);
        if (eType != eEigerStreamMessageType::Header)
        {
            ++m_nErrors;
            return eEigerStreamMessageType::Error;
        }
        m_pActiveMeta = std::make_shared<CEigerMetadata>(m_oHeaderDecoder.oGetMetadata());
        ++m_nSeriesHeaders;
        m_bSeriesEnded.store(false);
        return eEigerStreamMessageType::Header;
    }

    if (sHtype == "dseries_end-1.0")
    {
        m_oHeaderDecoder.eDecodeMultipart(vecParts, nullptr, nullptr);
        m_bSeriesEnded.store(true);
        return eEigerStreamMessageType::SeriesEnd;
    }

    if (sHtype == "dimage-1.0")
    {
        int64_t nSeries = m_oHeaderDecoder.nCurrentSeries();
        int64_t nFrame = -1;
        oRoot.bGetInt64("series", nSeries);
        oRoot.bGetInt64("frame", nFrame);

        CWorkItem oItem;
        oItem.pMeta = m_pActiveMeta;
        oItem.nSeries = nSeries;
        oItem.nFrame = nFrame;
        oItem.vecRawParts = std::move(vecParts);

        ++m_nFramesSubmitted;
        m_poQueue->bPush(std::move(oItem));
        return eEigerStreamMessageType::Image;
    }

    ++m_nErrors;
    return eEigerStreamMessageType::Error;
}

bool CEigerStreamPipeline::bSubmitImage(std::unique_ptr<Cimage> poImage,
                                        int64_t nSeries,
                                        int64_t nFrame)
{
    if (!m_bRunning.load() || !poImage)
        return false;

    CWorkItem oItem;
    oItem.nSeries = nSeries;
    oItem.nFrame = nFrame;
    oItem.poPredecodedImage = std::move(poImage);
    ++m_nFramesSubmitted;
    return m_poQueue->bPush(std::move(oItem));
}

void CEigerStreamPipeline::vFinishAndJoin()
{
    if (!m_bRunning.exchange(false))
        return;

    if (m_poQueue)
        m_poQueue->vClose();

    for (auto& th : m_vecWorkers)
    {
        if (th.joinable())
            th.join();
    }
    m_vecWorkers.clear();
}

CStreamPipelineStats CEigerStreamPipeline::oGetStats() const
{
    CStreamPipelineStats s;
    s.nSeriesHeaders = m_nSeriesHeaders.load();
    s.nFramesSubmitted = m_nFramesSubmitted.load();
    s.nFramesProcessed = m_nFramesProcessed.load();
    s.nFramesDropped = m_poQueue ? m_poQueue->nDroppedCount() : 0;
    s.nErrors = m_nErrors.load();
    s.bSeriesEnded = m_bSeriesEnded.load();
    return s;
}

void CEigerStreamPipeline::vWorkerLoop()
{
    CWorkItem oItem;
    while (m_poQueue->bPop(oItem))
    {
        CStreamFrameResult oRes;
        oRes.nSeries = oItem.nSeries;
        oRes.nFrame = oItem.nFrame;

        Cimage oDecodedImage;
        Cimage* poTargetImage = nullptr;

        if (oItem.poPredecodedImage)
        {
            poTargetImage = oItem.poPredecodedImage.get();
        }
        else
        {
            const auto tDec0 = SteadyClock::now();
            CEigerStreamDecoder oLocalDecoder;
            if (oItem.pMeta)
            {
                oLocalDecoder.vSetMetadata(*oItem.pMeta, oItem.nSeries);
            }
            CEigerStreamFrameInfo oInfo;
            eEigerStreamMessageType eType =
                oLocalDecoder.eDecodeMultipart(oItem.vecRawParts, &oDecodedImage, &oInfo);
            const auto tDec1 = SteadyClock::now();
            oRes.dDecodeMs = std::chrono::duration<double, std::milli>(tDec1 - tDec0).count();

            if (eType != eEigerStreamMessageType::Image)
            {
                oRes.bSuccess = false;
                oRes.sError = oLocalDecoder.sGetLastError();
                ++m_nErrors;
            }
            else
            {
                oRes.nSeries = oInfo.nSeries;
                oRes.nFrame = oInfo.nFrame;
                poTargetImage = &oDecodedImage;
            }
        }

        if (poTargetImage)
        {
            if (0 != nAnalyzeInMemoryFrame(*poTargetImage, m_oConfig, oRes))
            {
                ++m_nErrors;
            }
        }

        ++m_nFramesProcessed;

        if (m_fnCallback)
        {
            std::lock_guard<std::mutex> oCbLock(m_oCallbackMutex);
            m_fnCallback(oRes);
        }

        // Release memory before blocking on next pop
        oItem = CWorkItem();
    }
}

bool CEigerStreamPipeline::bRunZmqEndpoint(const std::string& sEndpoint,
                                           const CStreamAnalysisConfig& oConfig,
                                           ResultCallback fnCallback,
                                           std::atomic<bool>* pbStopFlag,
                                           CStreamPipelineStats* poOutStats,
                                           std::string* psError)
{
    CEigerZmqStreamReader oReader;
    if (!oReader.bConnect(sEndpoint, oConfig.nZmqRcvHwm))
    {
        if (psError)
            *psError = oReader.sGetLastError();
        return false;
    }

    CEigerStreamPipeline oPipeline;
    if (!oPipeline.bStart(oConfig, std::move(fnCallback)))
    {
        if (psError)
            *psError = "Failed to start stream worker pipeline";
        return false;
    }

    auto tLastActivity = SteadyClock::now();
    bool bFatalError = false;

    while (!pbStopFlag || !pbStopFlag->load())
    {
        std::vector<std::vector<uint8_t>> vecParts;
        int nRecv = oReader.nReceiveRawMultipart(vecParts, oConfig.nReceiveTimeoutMs);
        if (nRecv == 0)
        {
            if (oConfig.nIdleTimeoutMs > 0)
            {
                const auto nIdleMs = std::chrono::duration_cast<std::chrono::milliseconds>(
                    SteadyClock::now() - tLastActivity).count();
                if (nIdleMs >= oConfig.nIdleTimeoutMs)
                    break;
            }
            continue;
        }
        if (nRecv < 0)
        {
            if (psError)
                *psError = oReader.sGetLastError();
            bFatalError = true;
            break;
        }

        tLastActivity = SteadyClock::now();
        eEigerStreamMessageType eType = oPipeline.eSubmitMultipart(std::move(vecParts));
        if (eType == eEigerStreamMessageType::SeriesEnd && oConfig.bStopOnSeriesEnd)
        {
            break;
        }
    }

    oPipeline.vFinishAndJoin();
    oReader.vClose();

    if (poOutStats)
        *poOutStats = oPipeline.oGetStats();

    return !bFatalError;
}

int nRunStreamCli(int argc, char* argv[], eStreamAnalysisMode eDefaultMode)
{
    CStreamAnalysisConfig oConfig;
    oConfig.eMode = eDefaultMode;

    std::string sEndpoint;
    std::string sOutputPath;
    eStreamOutputFormat eFormat = eStreamOutputFormat::JsonLines;
    bool bHelp = false;

    for (int i = 1; i < argc; ++i)
    {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "-help" || arg == "--help")
        {
            bHelp = true;
        }
        else if ((arg == "--endpoint" || arg == "--stream-zmq") && i + 1 < argc)
        {
            sEndpoint = argv[++i];
        }
        else if (arg == "--mode" && i + 1 < argc)
        {
            std::string m = argv[++i];
            if (m == "spot" || m == "find")
                oConfig.eMode = eStreamAnalysisMode::SpotOnly;
            else if (m == "rank" || m == "ranker")
                oConfig.eMode = eStreamAnalysisMode::Rank;
            else
            {
                std::cerr << "ERROR: Unknown --mode '" << m << "' (expected spot or rank)\n";
                return 2;
            }
        }
        else if (arg == "--threads" && i + 1 < argc)
        {
            oConfig.nNumWorkers = std::atoi(argv[++i]);
        }
        else if (arg == "--queue-size" && i + 1 < argc)
        {
            int q = std::atoi(argv[++i]);
            if (q > 0)
                oConfig.nQueueCapacity = static_cast<size_t>(q);
        }
        else if (arg == "--overflow" && i + 1 < argc)
        {
            std::string pol = argv[++i];
            if (pol == "block")
                oConfig.eOverflowPolicy = eQueueOverflowPolicy::Block;
            else if (pol == "drop-oldest")
                oConfig.eOverflowPolicy = eQueueOverflowPolicy::DropOldest;
            else if (pol == "drop-newest")
                oConfig.eOverflowPolicy = eQueueOverflowPolicy::DropNewest;
            else
            {
                std::cerr << "ERROR: Unknown --overflow policy '" << pol << "'\n";
                return 2;
            }
        }
        else if ((arg == "--sigma" || arg == "-sigma") && i + 1 < argc)
        {
            oConfig.fSigma = static_cast<float>(std::atof(argv[++i]));
        }
        else if ((arg == "--min" || arg == "-min") && i + 1 < argc)
        {
            oConfig.fMinIntensity = static_cast<float>(std::atof(argv[++i]));
        }
        else if ((arg == "--filter" || arg == "-filter") && i + 1 < argc)
        {
            oConfig.nPeakFilter = std::atoi(argv[++i]);
        }
        else if ((arg == "--resobins" || arg == "-resobins") && i + 1 < argc)
        {
            oConfig.nResoBins = std::atoi(argv[++i]);
        }
        else if (arg == "--minpeakcount" && i + 1 < argc)
        {
            oConfig.nMinReflnsPerBin = std::atoi(argv[++i]);
        }
        else if ((arg == "--reso" || arg == "-reso") && i + 2 < argc)
        {
            oConfig.dResoMin_A = std::atof(argv[++i]);
            oConfig.dResoMax_A = std::atof(argv[++i]);
        }
        else if (arg == "--include-refine-penalties")
        {
            oConfig.bExcludeRefineRules = false;
        }
        else if (arg == "--format" && i + 1 < argc)
        {
            std::string f = argv[++i];
            if (f == "jsonl" || f == "json")
                eFormat = eStreamOutputFormat::JsonLines;
            else if (f == "tsv")
                eFormat = eStreamOutputFormat::Tsv;
            else if (f == "csv")
                eFormat = eStreamOutputFormat::Csv;
            else
            {
                std::cerr << "ERROR: Unknown --format '" << f << "' (expected jsonl, tsv, or csv)\n";
                return 2;
            }
        }
        else if ((arg == "--output" || arg == "-o") && i + 1 < argc)
        {
            sOutputPath = argv[++i];
        }
        else if (arg == "--continuous")
        {
            oConfig.bStopOnSeriesEnd = false;
        }
        else if (arg == "--idle-timeout-ms" && i + 1 < argc)
        {
            oConfig.nIdleTimeoutMs = std::atoi(argv[++i]);
        }
    }

    if (bHelp || sEndpoint.empty())
    {
        PrintStreamCliUsage((argc > 0 && argv[0]) ? argv[0] : "dtstream", eDefaultMode);
        return bHelp ? 0 : 1;
    }

    if (!CEigerZmqStreamReader::bIsCompiledWithZmq())
    {
        std::cerr << "ERROR: Built without ZeroMQ support (reconfigure with -DENABLE_EIGER_STREAM=ON)\n";
        return 1;
    }

    std::ofstream ofs;
    std::ostream* pOut = &std::cout;
    if (!sOutputPath.empty())
    {
        ofs.open(sOutputPath, std::ios::out | std::ios::trunc);
        if (!ofs.is_open())
        {
            std::cerr << "ERROR: Could not open output file '" << sOutputPath << "'\n";
            return 1;
        }
        pOut = &ofs;
    }

    if (eFormat == eStreamOutputFormat::Tsv)
        *pOut << CStreamFrameResult::sDelimitedHeader('\t') << "\n" << std::flush;
    else if (eFormat == eStreamOutputFormat::Csv)
        *pOut << CStreamFrameResult::sDelimitedHeader(',') << "\n" << std::flush;

    g_bCliSignalStop.store(false);
    std::signal(SIGINT, StreamSignalHandler);
    std::signal(SIGTERM, StreamSignalHandler);

    CStreamPipelineStats oStats;
    std::string sErr;
    bool bOk = CEigerStreamPipeline::bRunZmqEndpoint(
        sEndpoint,
        oConfig,
        [pOut, eFormat](const CStreamFrameResult& r) {
            if (eFormat == eStreamOutputFormat::JsonLines)
                *pOut << r.sFormatJsonLine() << "\n";
            else if (eFormat == eStreamOutputFormat::Tsv)
                *pOut << r.sFormatDelimited('\t') << "\n";
            else
                *pOut << r.sFormatDelimited(',') << "\n";
            pOut->flush();
        },
        &g_bCliSignalStop,
        &oStats,
        &sErr);

    if (!bOk)
    {
        std::cerr << "ERROR: Stream pipeline failed: " << sErr << "\n";
        return 1;
    }

    std::cerr << "dtstream: processed " << oStats.nFramesProcessed
              << " frames (dropped=" << oStats.nFramesDropped
              << ", errors=" << oStats.nErrors << ")\n";
    return 0;
}

} // namespace eiger
} // namespace dtrek
