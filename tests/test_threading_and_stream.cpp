#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "Cimage.h"
#include "DTMainRanker.h"
#include "EigerCodec.h"
#include "EigerMetadata.h"
#include "EigerStream.h"
#include "EigerStreamPipeline.h"
#include "dtreksys.h"

#ifdef DTREK_HAS_ZMQ
#include <zmq.h>
#endif

namespace {

using namespace dtrek::eiger;

int g_nFailures = 0;

void Check(bool cond, const std::string& msg)
{
    if (!cond)
    {
        std::cerr << "FAIL: " << msg << "\n";
        ++g_nFailures;
    }
}

std::vector<uint8_t> ToBytes(const std::string& s)
{
    return std::vector<uint8_t>(s.begin(), s.end());
}

// Generate a synthetic 512x512 diffraction image with smooth background + deterministic
// Gaussian Bragg spots spread across multiple resolution rings.
void GenerateSyntheticDiffractionPixels(int nDim0,
                                        int nDim1,
                                        int nRings,
                                        int nSpotsPerRing,
                                        double dPeakHeight,
                                        std::vector<int32_t>& vecPixels)
{
    vecPixels.assign(static_cast<size_t>(nDim0) * static_cast<size_t>(nDim1), 20);

    // Deterministic slight background ripple (18..22) so local sigma is small and positive
    for (int y = 0; y < nDim1; ++y)
    {
        for (int x = 0; x < nDim0; ++x)
        {
            int noise = ((x * 37 + y * 91 + (x ^ y) * 13) % 5) - 2;
            vecPixels[static_cast<size_t>(y) * nDim0 + x] = 20 + noise;
        }
    }

    const double cx = 0.5 * nDim0;
    const double cy = 0.5 * nDim1;
    const double maxR = 0.43 * std::min(nDim0, nDim1);
    const double minR = 32.0;

    for (int ring = 0; ring < nRings; ++ring)
    {
        const double frac = (nRings > 1)
                                ? static_cast<double>(ring) / static_cast<double>(nRings - 1)
                                : 0.5;
        const double r = minR + frac * (maxR - minR);
        const double ringHeight = dPeakHeight * (1.0 - 0.35 * frac);

        for (int s = 0; s < nSpotsPerRing; ++s)
        {
            const double angle = (2.0 * 3.14159265358979323846 * s) / nSpotsPerRing + 0.19 * ring;
            const double px = cx + r * std::cos(angle);
            const double py = cy + r * std::sin(angle);

            const int ix0 = std::max(4, static_cast<int>(std::floor(px)) - 4);
            const int ix1 = std::min(nDim0 - 5, static_cast<int>(std::ceil(px)) + 4);
            const int iy0 = std::max(4, static_cast<int>(std::floor(py)) - 4);
            const int iy1 = std::min(nDim1 - 5, static_cast<int>(std::ceil(py)) + 4);

            for (int y = iy0; y <= iy1; ++y)
            {
                for (int x = ix0; x <= ix1; ++x)
                {
                    const double dx = x - px;
                    const double dy = y - py;
                    const double val = ringHeight * std::exp(-(dx * dx + dy * dy) / (2.0 * 1.15 * 1.15));
                    vecPixels[static_cast<size_t>(y) * nDim0 + x] += static_cast<int32_t>(std::lround(val));
                }
            }
        }
    }
}

CEigerMetadata MakeTestEigerMeta(int nDim0, int nDim1)
{
    CEigerMetadata meta;
    meta.nDim0 = nDim0;
    meta.nDim1 = nDim1;
    meta.dPixSize0_mm = 0.075;
    meta.dPixSize1_mm = 0.075;
    meta.dBeam0_px = 0.5 * nDim0;
    meta.dBeam1_px = 0.5 * nDim1;
    meta.bHasBeamCenter = true;
    meta.dDistance_mm = 45.0;
    meta.dTwoTheta_deg = 0.0;
    meta.dWavelength_A = 1.0;
    meta.dOmegaStart_deg = 0.0;
    meta.dOmegaIncrement_deg = 0.2;
    meta.dExposureTime_s = 0.01;
    meta.dFrameTime_s = 0.01;
    meta.dSaturationValue = 1000000.0;
    meta.sDetectorDescription = "Dectris Eiger Synthetic";
    meta.sDetectorNumber = "E-32-9999";
    return meta;
}

std::vector<std::vector<uint8_t>> MakeDHeaderParts(int64_t nSeries, int nDim0, int nDim1)
{
    std::ostringstream p0;
    p0 << "{\"htype\":\"dheader-1.0\",\"series\":" << nSeries << ",\"header_detail\":\"basic\"}";

    std::ostringstream p1;
    p1 << "{"
       << "\"x_pixels_in_detector\":" << nDim0 << ","
       << "\"y_pixels_in_detector\":" << nDim1 << ","
       << "\"x_pixel_size\":0.000075,"
       << "\"y_pixel_size\":0.000075,"
       << "\"beam_center_x\":" << (0.5 * nDim0) << ","
       << "\"beam_center_y\":" << (0.5 * nDim1) << ","
       << "\"detector_distance\":0.045,"
       << "\"wavelength\":1.0,"
       << "\"omega_start\":0.0,"
       << "\"omega_increment\":0.2,"
       << "\"count_time\":0.01,"
       << "\"frame_time\":0.01,"
       << "\"countrate_correction_count_cutoff\":1000000,"
       << "\"description\":\"Dectris Eiger Synthetic\""
       << "}";

    return {ToBytes(p0.str()), ToBytes(p1.str())};
}

std::vector<std::vector<uint8_t>> MakeDImagePartsBs32Lz4(int64_t nSeries,
                                                         int64_t nFrame,
                                                         int nDim0,
                                                         int nDim1,
                                                         const std::vector<int32_t>& vecPixels)
{
    std::vector<uint8_t> raw(vecPixels.size() * 4);
    for (size_t i = 0; i < vecPixels.size(); ++i)
    {
        uint32_t u = static_cast<uint32_t>(vecPixels[i]);
        raw[i * 4 + 0] = static_cast<uint8_t>(u & 0xFF);
        raw[i * 4 + 1] = static_cast<uint8_t>((u >> 8) & 0xFF);
        raw[i * 4 + 2] = static_cast<uint8_t>((u >> 16) & 0xFF);
        raw[i * 4 + 3] = static_cast<uint8_t>((u >> 24) & 0xFF);
    }

    std::vector<uint8_t> compressed;
    bool bCompOk = bCompressBitshuffleLz4(raw.data(), vecPixels.size(), 4, compressed);
    Check(bCompOk, "Bitshuffle-LZ4 compression for synthetic stream frame");

    std::ostringstream p0;
    p0 << "{\"htype\":\"dimage-1.0\",\"series\":" << nSeries << ",\"frame\":" << nFrame << "}";

    std::ostringstream p1;
    p1 << "{\"htype\":\"dimage_d-1.0\",\"shape\":[" << nDim0 << "," << nDim1
       << "],\"type\":\"uint32\",\"encoding\":\"bs32-lz4<\"}";

    std::string p3 = "{\"htype\":\"dconfig-1.0\",\"start_time\":100,\"stop_time\":200,\"real_time\":100}";

    return {ToBytes(p0.str()), ToBytes(p1.str()), std::move(compressed), ToBytes(p3)};
}

std::vector<std::vector<uint8_t>> MakeDSeriesEndParts(int64_t nSeries)
{
    std::ostringstream p0;
    p0 << "{\"htype\":\"dseries_end-1.0\",\"series\":" << nSeries << "}";
    return {ToBytes(p0.str())};
}

// Test 1: Thread-local env overrides isolate concurrent threads cleanly
void TestScopedThreadEnvIsolation()
{
    std::atomic<int> nMismatches{0};
    std::vector<std::thread> threads;

    for (int t = 0; t < 4; ++t)
    {
        threads.emplace_back([t, &nMismatches]() {
            const std::string pfx = "/tmp/thread_" + std::to_string(t) + "_";
            const std::string nonunf = "Mode_" + std::to_string(t);
            {
                CScopedThreadEnv envPfx("DTREK_PREFIX", pfx);
                CScopedThreadEnv envNon("CCD_NONUNF_TYPE", nonunf);
                for (int iter = 0; iter < 500; ++iter)
                {
                    if (std::string(sDtrekGetPrefix().string()) != pfx)
                        ++nMismatches;
                    if (std::string(sGetEnv("CCD_NONUNF_TYPE").string()) != nonunf)
                        ++nMismatches;
                    if (iter % 50 == 0)
                        std::this_thread::yield();
                }
            }
            // After scope exit, override must be cleared
            std::string after;
            if (bGetThreadEnvOverride("DTREK_PREFIX", after))
                ++nMismatches;
        });
    }

    for (auto& th : threads)
        th.join();

    Check(nMismatches.load() == 0, "CScopedThreadEnv had zero cross-thread leaks");
}

// Test 2: Bounded queue backpressure & drop policies
void TestBoundedQueue()
{
    // Block policy: push 100 items through capacity-4 queue across producer/consumer threads
    {
        CBoundedQueue<int> q(4, eQueueOverflowPolicy::Block);
        std::vector<int> consumed;
        std::thread consumer([&]() {
            int v = 0;
            while (q.bPop(v))
                consumed.push_back(v);
        });
        for (int i = 0; i < 100; ++i)
            Check(q.bPush(int(i)), "CBoundedQueue Block push succeeds");
        q.vClose();
        consumer.join();

        Check(consumed.size() == 100, "CBoundedQueue Block delivered all 100 items");
        Check(q.nDroppedCount() == 0, "CBoundedQueue Block dropped 0 items");
        bool bOrdered = true;
        for (int i = 0; i < 100; ++i)
            if (consumed[i] != i)
                bOrdered = false;
        Check(bOrdered, "CBoundedQueue Block preserved FIFO ordering");
    }

    // DropOldest policy
    {
        CBoundedQueue<int> q(2, eQueueOverflowPolicy::DropOldest);
        q.bPush(1);
        q.bPush(2);
        q.bPush(3); // drops 1
        q.vClose();
        int a = -1, b = -1;
        Check(q.bPop(a) && a == 2, "DropOldest retained item 2");
        Check(q.bPop(b) && b == 3, "DropOldest retained item 3");
        Check(q.nDroppedCount() == 1, "DropOldest recorded 1 dropped item");
    }

    // DropNewest policy
    {
        CBoundedQueue<int> q(2, eQueueOverflowPolicy::DropNewest);
        Check(q.bPush(10), "DropNewest push 10");
        Check(q.bPush(20), "DropNewest push 20");
        Check(!q.bPush(30), "DropNewest rejects 30 when full");
        q.vClose();
        int a = -1, b = -1;
        Check(q.bPop(a) && a == 10, "DropNewest retained item 10");
        Check(q.bPop(b) && b == 20, "DropNewest retained item 20");
        Check(q.nDroppedCount() == 1, "DropNewest recorded 1 dropped item");
    }
}

// Test 3: Concurrent isolated CDTMainRanker runs with per-run workdir & prefix
void TestConcurrentIsolatedRanker()
{
    namespace fs = std::filesystem;
    const fs::path baseDir = fs::temp_directory_path() / "dtrek_phase3_concurrent_ranker";
    std::error_code ec;
    fs::remove_all(baseDir, ec);
    fs::create_directories(baseDir, ec);

    const int nDim = 512;
    const int nThreads = 4;
    std::vector<std::string> vecImgPaths(nThreads);
    std::vector<fs::path> vecWorkDirs(nThreads);

    // Prepare 4 synthetic diffraction image files: thread 0 = blank, threads 1..3 = increasing diffraction
    const int aRings[4] = {0, 3, 6, 8};
    const int aSpotsPerRing[4] = {0, 6, 10, 14};
    const double aHeights[4] = {0.0, 900.0, 1800.0, 3200.0};

    for (int t = 0; t < nThreads; ++t)
    {
        CEigerMetadata meta = MakeTestEigerMeta(nDim, nDim);
        std::vector<int32_t> pixels;
        GenerateSyntheticDiffractionPixels(nDim, nDim, aRings[t], aSpotsPerRing[t], aHeights[t], pixels);

        Cimage oImg;
        int nLoad = nLoadEigerFrameIntoImage(meta, 0, pixels.data(), pixels.size(), oImg);
        Check(nLoad == 0, "Loaded synthetic frame " + std::to_string(t) + " into Cimage");

        fs::path imgPath = baseDir / ("grid_" + std::to_string(t) + "_0001.img");
        std::string sTmpl = (baseDir / ("grid_" + std::to_string(t) + "_????.img")).string();
        oImg.m_oHeader.nReplaceValue(Cstring(D_K_ScanTemplate), Cstring(sTmpl.c_str()));
        int nW = oImg.nWrite(Cstring(imgPath.string().c_str()));
        Check(nW == 0, "Wrote synthetic d*TREK image " + imgPath.string());

        vecImgPaths[t] = imgPath.string();
        vecWorkDirs[t] = baseDir / ("work_" + std::to_string(t));
    }

    std::vector<int> vecRc(nThreads, -1);
    std::vector<int> vecRanks(nThreads, -9999);
    std::vector<std::thread> workers;

    for (int t = 0; t < nThreads; ++t)
    {
        workers.emplace_back([&, t]() {
            CDTMainRanker oRanker;
            std::string sArg0 = "dtranker";
            std::string sArgImg = "image=" + vecImgPaths[t];
            std::string sArgWork = "workdir=" + vecWorkDirs[t].string();
            std::string sArgPfx = "prefix=run" + std::to_string(t) + "_";
            std::string sArgIdx = "index=NO";
            std::string sArgRef = "refine=NO";
            std::string sArgExcl = "rules_exclude=refine";
            std::string sArgMin = "minpeakcount=3";

            std::vector<char*> argv = {
                &sArg0[0], &sArgImg[0], &sArgWork[0], &sArgPfx[0],
                &sArgIdx[0], &sArgRef[0], &sArgExcl[0], &sArgMin[0]
            };

            vecRc[t] = oRanker.nExecute(static_cast<unsigned int>(argv.size()), argv.data());
            vecRanks[t] = oRanker.nGetLastCumulativeRank();
        });
    }

    for (auto& th : workers)
        th.join();

    for (int t = 0; t < nThreads; ++t)
    {
        Check(vecRc[t] == 0, "Concurrent CDTMainRanker thread " + std::to_string(t) + " succeeded");
        const std::string pfx = "run" + std::to_string(t) + "_";
        Check(fs::exists(vecWorkDirs[t] / (pfx + "dtranker_find.head")),
              "Isolated dtranker_find.head created for thread " + std::to_string(t));
        Check(fs::exists(vecWorkDirs[t] / (pfx + "dtranker.head")),
              "Isolated dtranker.head created for thread " + std::to_string(t));
        Check(fs::exists(vecWorkDirs[t] / (pfx + "RankSummary.txt")),
              "Isolated RankSummary.txt created for thread " + std::to_string(t));
    }

    std::cout << "Concurrent CDTMainRanker scores: blank=" << vecRanks[0]
              << ", weak=" << vecRanks[1]
              << ", medium=" << vecRanks[2]
              << ", strong=" << vecRanks[3] << "\n";

    Check(vecRanks[3] > vecRanks[0],
          "Strong synthetic crystal frame ranked strictly higher than blank frame");
    Check(vecRanks[2] > vecRanks[0],
          "Medium synthetic crystal frame ranked strictly higher than blank frame");

    fs::remove_all(baseDir, ec);
}

// Test 4: Bounded producer-consumer CEigerStreamPipeline without any disk image files
void TestInMemoryStreamPipeline()
{
    const int nDim = 512;
    const int nFrames = 8;

    CStreamAnalysisConfig cfg;
    cfg.eMode = eStreamAnalysisMode::Rank;
    cfg.nNumWorkers = 4;
    cfg.nQueueCapacity = 3; // Intentionally smaller than nFrames to exercise backpressure
    cfg.eOverflowPolicy = eQueueOverflowPolicy::Block;
    cfg.fSigma = 3.0f;
    cfg.fMinIntensity = 50.0f;
    cfg.nPeakFilter = 6;
    cfg.nResoBins = 8;
    cfg.nMinReflnsPerBin = 3;
    cfg.bExcludeRefineRules = true;

    std::map<int64_t, CStreamFrameResult> mapResults;
    std::mutex mtx;

    CEigerStreamPipeline pipeline;
    Check(pipeline.bStart(cfg, [&](const CStreamFrameResult& r) {
              std::lock_guard<std::mutex> lock(mtx);
              mapResults[r.nFrame] = r;
          }),
          "CEigerStreamPipeline started with 4 workers");

    // 1) Push dheader-1.0
    eEigerStreamMessageType tHdr = pipeline.eSubmitMultipart(MakeDHeaderParts(42, nDim, nDim));
    Check(tHdr == eEigerStreamMessageType::Header, "Pipeline accepted dheader-1.0");

    // 2) Push 8 compressed dimage-1.0 (bs32-lz4<) frames:
    //    even frames 0,2 = blank; frames 1,3 = moderate; frames 4,5,6,7 = strong diffracting crystals
    for (int f = 0; f < nFrames; ++f)
    {
        int nRings = 0;
        int nSpots = 0;
        double dHeight = 0.0;
        if (f == 0 || f == 2)
        {
            nRings = 0; nSpots = 0; dHeight = 0.0;
        }
        else if (f == 1 || f == 3)
        {
            nRings = 4; nSpots = 8; dHeight = 1200.0;
        }
        else
        {
            nRings = 7; nSpots = 12; dHeight = 3000.0;
        }
        std::vector<int32_t> pixels;
        GenerateSyntheticDiffractionPixels(nDim, nDim, nRings, nSpots, dHeight, pixels);
        eEigerStreamMessageType tImg =
            pipeline.eSubmitMultipart(MakeDImagePartsBs32Lz4(42, f, nDim, nDim, pixels));
        Check(tImg == eEigerStreamMessageType::Image,
              "Pipeline accepted compressed dimage-1.0 frame " + std::to_string(f));
    }

    // 3) Push dseries_end-1.0 and drain workers
    eEigerStreamMessageType tEnd = pipeline.eSubmitMultipart(MakeDSeriesEndParts(42));
    Check(tEnd == eEigerStreamMessageType::SeriesEnd, "Pipeline accepted dseries_end-1.0");

    pipeline.vFinishAndJoin();

    CStreamPipelineStats stats = pipeline.oGetStats();
    Check(stats.nSeriesHeaders == 1, "Pipeline stats recorded 1 header");
    Check(stats.nFramesSubmitted == nFrames, "Pipeline stats submitted 8 frames");
    Check(stats.nFramesProcessed == nFrames, "Pipeline stats processed 8 frames");
    Check(stats.nFramesDropped == 0, "Pipeline stats dropped 0 frames under Block policy");
    Check(stats.nErrors == 0, "Pipeline stats recorded 0 errors");
    Check(stats.bSeriesEnded, "Pipeline stats recorded series end");
    Check(mapResults.size() == static_cast<size_t>(nFrames), "All 8 frame results received");

    for (int f = 0; f < nFrames; ++f)
    {
        const auto& r = mapResults[f];
        Check(r.bSuccess, "Frame " + std::to_string(f) + " analyzed cleanly");
        Check(r.bRanked, "Frame " + std::to_string(f) + " ranked in memory");
        Check(r.nSeries == 42 && r.nFrame == f, "Frame series/index preserved");
        Check(r.dEdgeReso_A > 1.0 && r.dEdgeReso_A < 10.0, "Valid detector edge resolution");

        std::string js = r.sFormatJsonLine();
        Check(js.find("\"series\":42") != std::string::npos &&
                  js.find("\"rank_score\":") != std::string::npos &&
                  js.find("\"est_reso_A\":") != std::string::npos,
              "JSONL formatting includes series, rank_score, est_reso_A");

        std::string tsv = r.sFormatDelimited('\t');
        Check(!tsv.empty(), "TSV formatting non-empty");
    }

    std::cout << "In-memory stream results: "
              << "blank(f0) spots=" << mapResults[0].nSpotCount
              << " rank=" << mapResults[0].nRankScore
              << " | moderate(f1) spots=" << mapResults[1].nSpotCount
              << " reso=" << mapResults[1].dEstimatedReso_A
              << " rank=" << mapResults[1].nRankScore
              << " | strong(f4) spots=" << mapResults[4].nSpotCount
              << " reso=" << mapResults[4].dEstimatedReso_A
              << " rank=" << mapResults[4].nRankScore << "\n";

    Check(mapResults[0].nSpotCount == 0, "Blank frame 0 found 0 spots");
    Check(mapResults[4].nSpotCount >= 30, "Strong crystal frame 4 found >= 30 spots");
    Check(mapResults[4].dEstimatedReso_A > 0.5 && mapResults[4].dEstimatedReso_A < 6.0,
          "Strong crystal frame 4 has realistic estimated resolution");
    Check(mapResults[4].nRankScore > mapResults[0].nRankScore,
          "Strong crystal frame 4 outranked blank frame 0 in memory");
}

#ifdef DTREK_HAS_ZMQ
void SendMultipartZmq(void* sock, const std::vector<std::vector<uint8_t>>& parts)
{
    for (size_t i = 0; i < parts.size(); ++i)
    {
        zmq_msg_t msg;
        zmq_msg_init_size(&msg, parts[i].size());
        if (!parts[i].empty())
            std::memcpy(zmq_msg_data(&msg), parts[i].data(), parts[i].size());
        int flags = (i + 1 < parts.size()) ? ZMQ_SNDMORE : 0;
        int rc = zmq_msg_send(&msg, sock, flags);
        zmq_msg_close(&msg);
        Check(rc >= 0, "ZMQ_PUSH sent multipart frame");
    }
}

// Test 5: Live ZMQ_PUSH -> ZMQ_PULL CEigerStreamPipeline::bRunZmqEndpoint
void TestLiveZmqStreamPipeline()
{
    const int nDim = 512;
    void* ctx = zmq_ctx_new();
    void* pushSock = zmq_socket(ctx, ZMQ_PUSH);
    int linger = 500;
    zmq_setsockopt(pushSock, ZMQ_LINGER, &linger, sizeof(linger));

    int bindRc = zmq_bind(pushSock, "tcp://127.0.0.1:*");
    Check(bindRc == 0, "ZMQ_PUSH bound to ephemeral localhost port");

    char endpointBuf[128] = {0};
    size_t epLen = sizeof(endpointBuf);
    zmq_getsockopt(pushSock, ZMQ_LAST_ENDPOINT, endpointBuf, &epLen);
    std::string endpoint(endpointBuf);

    // Pre-build messages before starting sender thread
    auto hdrParts = MakeDHeaderParts(77, nDim, nDim);
    std::vector<std::vector<std::vector<uint8_t>>> framePackets;
    for (int f = 0; f < 4; ++f)
    {
        std::vector<int32_t> pixels;
        if (f == 0)
            GenerateSyntheticDiffractionPixels(nDim, nDim, 0, 0, 0.0, pixels);
        else
            GenerateSyntheticDiffractionPixels(nDim, nDim, 6, 10, 2500.0, pixels);
        framePackets.push_back(MakeDImagePartsBs32Lz4(77, f, nDim, nDim, pixels));
    }
    auto endParts = MakeDSeriesEndParts(77);

    std::thread sender([&]() {
        SendMultipartZmq(pushSock, hdrParts);
        for (const auto& pkt : framePackets)
            SendMultipartZmq(pushSock, pkt);
        SendMultipartZmq(pushSock, endParts);
    });

    CStreamAnalysisConfig cfg;
    cfg.eMode = eStreamAnalysisMode::Rank;
    cfg.nNumWorkers = 4;
    cfg.nQueueCapacity = 4;
    cfg.nResoBins = 8;
    cfg.nMinReflnsPerBin = 3;
    cfg.nReceiveTimeoutMs = 100;
    cfg.nIdleTimeoutMs = 5000;
    cfg.bStopOnSeriesEnd = true;

    std::map<int64_t, CStreamFrameResult> results;
    std::mutex mtx;
    CStreamPipelineStats stats;
    std::string err;

    bool bOk = CEigerStreamPipeline::bRunZmqEndpoint(
        endpoint,
        cfg,
        [&](const CStreamFrameResult& r) {
            std::lock_guard<std::mutex> lock(mtx);
            results[r.nFrame] = r;
        },
        nullptr,
        &stats,
        &err);

    sender.join();
    zmq_close(pushSock);
    zmq_ctx_term(ctx);

    Check(bOk, "Live ZMQ bRunZmqEndpoint succeeded: " + err);
    Check(stats.nFramesProcessed == 4, "Live ZMQ processed all 4 frames");
    Check(stats.bSeriesEnded, "Live ZMQ terminated cleanly on dseries_end-1.0");
    Check(results.size() == 4, "Live ZMQ delivered all 4 frame results");
    Check(results[0].nSpotCount == 0, "Live ZMQ blank frame 0 had 0 spots");
    Check(results[1].nSpotCount >= 20, "Live ZMQ crystal frame 1 found >= 20 spots");
    Check(results[1].nRankScore > results[0].nRankScore,
          "Live ZMQ crystal frame 1 outranked blank frame 0");
    std::cout << "Live ZMQ stream test passed (" << endpoint
              << "): blank rank=" << results[0].nRankScore
              << ", crystal rank=" << results[1].nRankScore
              << ", est_reso=" << results[1].dEstimatedReso_A << " A\n";
}
#endif

} // namespace

int main()
{
    TestScopedThreadEnvIsolation();
    TestBoundedQueue();
    TestConcurrentIsolatedRanker();
    TestInMemoryStreamPipeline();
#ifdef DTREK_HAS_ZMQ
    TestLiveZmqStreamPipeline();
#else
    std::cout << "Live ZMQ stream test skipped (DTREK_HAS_ZMQ not enabled)\n";
#endif

    if (g_nFailures != 0)
    {
        std::cerr << "Total failures: " << g_nFailures << "\n";
        return 1;
    }
    std::cout << "ALL Phase 3 threading, isolation, and streaming tests PASSED.\n";
    return 0;
}
