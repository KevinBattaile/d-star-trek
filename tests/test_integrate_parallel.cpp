#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

#include "Ccrystal.h"
#include "Cdetector.h"
#include "Cgoniometer.h"
#include "Cimage.h"
#include "Cimage_header.h"
#include "Cpredict.h"
#include "Crefln.h"
#include "Creflnlist.h"
#include "Crotation.h"
#include "Cscan.h"
#include "Csource.h"
#include "EigerMetadata.h"
#include "IntegrateParallel.h"

namespace fs = std::filesystem;

namespace {

using namespace dtrek::integrate;

int g_nFailures = 0;

void Check(bool bCond, const std::string& sMsg)
{
    if (!bCond)
    {
        std::cerr << "FAIL: " << sMsg << "\n";
        ++g_nFailures;
    }
}

Cimage_header MakeSyntheticSweepHeader(int nDim0,
                                       int nDim1,
                                       int nNumFrames,
                                       double dRotIncDeg,
                                       const std::string& sTemplate)
{
    dtrek::eiger::CEigerMetadata meta;
    meta.nDim0 = nDim0;
    meta.nDim1 = nDim1;
    meta.dPixSize0_mm = 0.15;
    meta.dPixSize1_mm = 0.15;
    meta.dBeam0_px = 0.5 * nDim0;
    meta.dBeam1_px = 0.5 * nDim1;
    meta.bHasBeamCenter = true;
    meta.dDistance_mm = 90.0;
    meta.dTwoTheta_deg = 0.0;
    meta.dWavelength_A = 1.0;
    meta.dOmegaStart_deg = 0.0;
    meta.dOmegaIncrement_deg = dRotIncDeg;
    meta.dExposureTime_s = 0.1;
    meta.dFrameTime_s = 0.1;
    meta.dSaturationValue = 65000.0;
    meta.nTotalImages = static_cast<size_t>(nNumFrames);
    meta.sDetectorDescription = "Synthetic Test Detector";
    meta.sDetectorNumber = "SYN-01";

    Cimage_header oHeader;
    dtrek::eiger::nPopulateEigerHeader(meta, &oHeader, 0, sTemplate);

    // Configure 1-based scan sequence [1 .. nNumFrames]
    int a3nSeq[3] = {1, 1, nNumFrames};
    oHeader.nReplaceValue(Cscan::ms_sScanSeqInfo, 3, a3nSeq);
    oHeader.nReplaceValue(Cscan::ms_sScanTemplate, Cstring(sTemplate.c_str()));

    float a10fRot[10] = {
        0.0f,
        static_cast<float>(nNumFrames * dRotIncDeg),
        static_cast<float>(dRotIncDeg),
        0.1f,
        1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f
    };
    oHeader.nReplaceValue(Cstring("SCAN_ROTATION"), 10, a10fRot, 4);
    oHeader.nReplaceValue(Cstring("ROTATION"), 10, a10fRot, 4);
    oHeader.nReplaceValue(Cstring("Data_type"), Cstring("unsigned short int"));

    // Populate orthorhombic P212121 crystal model (a=52, b=58, c=44 A, mos=0.35 deg)
    Ccrystal oCrystal;
    oCrystal.vSetCell(52.0, 58.0, 44.0, 90.0, 90.0, 90.0);
    oCrystal.vSetOrientAngles(12.0, -18.0, 27.0);
    oCrystal.vSetMosaicity(0.35);
    oCrystal.m_poSpacegroup->vSet(19); // P212121
    oCrystal.nCalcRotMatrix();
    oCrystal.nUpdateHeader(&oHeader);

    // Provide initial spot size hint for dtintegrate windowing
    float a2fSpotSize[2] = {5.0f, 5.0f};
    oHeader.nReplaceValue(Cstring("DTFIND_SPOTSIZE"), 2, a2fSpotSize, 2);

    return oHeader;
}

void TestChunkPartitionAndHalo()
{
    Cimage_header oHeader = MakeSyntheticSweepHeader(512, 512, 60, 0.5, "../frames/sweep_????.img");
    Cscan oScan(oHeader);
    Check(oScan.bIsAvailable(), "Cscan available for chunk unit test");

    const int nDefaultHalo = nComputeDefaultHalo(oHeader, oScan, 2, 1.0f, 0.0f, -1.0f, 60);
    Check(nDefaultHalo == 8, "default halo is 8 for 0.35 deg mos / 0.5 deg step / pad 2");

    // Fine-sliced sweep: 0.1 deg/frame, 0.6 deg mosaicity -> ceil(1.2/0.1) + 2 + 2 = 16
    Cimage_header oFineHeader = MakeSyntheticSweepHeader(512, 512, 200, 0.1, "../frames/fine_????.img");
    float fFineMos = 0.6f;
    oFineHeader.nReplaceValue(Ccrystal::ms_sCrystalXMosaicity, fFineMos);
    Cscan oFineScan(oFineHeader);
    const int nFineHalo = nComputeDefaultHalo(oFineHeader, oFineScan, 2, 1.0f, 0.0f, -1.0f, 200);
    Check(nFineHalo == 16, "fine-sliced halo scales with mosaicity/rot_inc + pad");

    auto vecChunks = vecBuildSweepChunks(oScan, 1, 60, 4, 8);
    Check(vecChunks.size() == 4, "4 chunks built for 60 images with jobs=4");
    if (vecChunks.size() == 4)
    {
        Check(vecChunks[0].nCoreSeqStart == 1 && vecChunks[0].nCoreSeqEnd == 15, "chunk 0 core [1..15]");
        Check(vecChunks[0].nRunSeqStart == 1 && vecChunks[0].nRunSeqEnd == 23, "chunk 0 run [1..23]");
        Check(vecChunks[1].nCoreSeqStart == 16 && vecChunks[1].nCoreSeqEnd == 30, "chunk 1 core [16..30]");
        Check(vecChunks[1].nRunSeqStart == 8 && vecChunks[1].nRunSeqEnd == 38, "chunk 1 run [8..38]");
        Check(vecChunks[2].nCoreSeqStart == 31 && vecChunks[2].nCoreSeqEnd == 45, "chunk 2 core [31..45]");
        Check(vecChunks[2].nRunSeqStart == 23 && vecChunks[2].nRunSeqEnd == 53, "chunk 2 run [23..53]");
        Check(vecChunks[3].nCoreSeqStart == 46 && vecChunks[3].nCoreSeqEnd == 60, "chunk 3 core [46..60]");
        Check(vecChunks[3].nRunSeqStart == 38 && vecChunks[3].nRunSeqEnd == 60, "chunk 3 run [38..60]");

        // Every rotation angle in [-5 .. 35] including exact boundaries belongs to exactly 1 chunk
        const std::vector<double> vecTestAngles = {
            -1.0, 0.0, 3.25, 7.4999, 7.5, 7.5001, 14.9999, 15.0, 15.0001,
            22.4999, 22.5, 22.5001, 29.9999, 30.0, 31.5
        };
        for (double dAng : vecTestAngles)
        {
            int nOwners = 0;
            for (const auto& ch : vecChunks)
            {
                if (bChunkOwnsRotation(ch, dAng))
                    ++nOwners;
            }
            Check(nOwners == 1, "rotation angle owned by exactly one chunk");
        }
    }
}

void TestAbsolutizeHeaderPaths()
{
    Cimage_header oH1;
    oH1.nReplaceValue(Cscan::ms_sScanTemplate, Cstring("../frames/sweep_????.img"));
    oH1.nReplaceValue(Cimage_header::ms_sFilename, Cstring("../frames/sweep_0001.img"));
    vAbsolutizeHeaderPaths(oH1, "/tmp/proj/work");

    Cstring sTmpl, sFile;
    oH1.nGetValue(Cscan::ms_sScanTemplate, &sTmpl);
    oH1.nGetValue(Cimage_header::ms_sFilename, &sFile);
    Check(std::string(sTmpl.string()) == "/tmp/proj/frames/sweep_????.img",
          "absolutized relative image template");
    Check(std::string(sFile.string()) == "/tmp/proj/frames/sweep_0001.img",
          "absolutized relative image filename");

    Cimage_header oH2;
    oH2.nReplaceValue(Cscan::ms_sScanTemplate, Cstring("../0_6471_master.h5:????"));
    oH2.nReplaceValue(Cimage_header::ms_sFilename, Cstring("../0_6471_master.h5:0"));
    vAbsolutizeHeaderPaths(oH2, "/tmp/proj/dtrek");

    oH2.nGetValue(Cscan::ms_sScanTemplate, &sTmpl);
    oH2.nGetValue(Cimage_header::ms_sFilename, &sFile);
    Check(std::string(sTmpl.string()) == "/tmp/proj/0_6471_master.h5:????",
          "absolutized Eiger master.h5:???? template");
    Check(std::string(sFile.string()) == "/tmp/proj/0_6471_master.h5:0",
          "absolutized Eiger master.h5:0 filename");
}

int nRunSubprocess(const std::string& sExe,
                   const std::vector<std::string>& vecArgs,
                   const fs::path& oWorkDir,
                   const fs::path& oStdoutFile,
                   const fs::path& oStderrFile,
                   double& dWallSec)
{
#ifdef _WIN32
    return 1;
#else
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();

    std::vector<std::string> vecFull;
    vecFull.push_back(sExe);
    for (const auto& s : vecArgs)
        vecFull.push_back(s);

    std::vector<char*> vecArgv;
    vecArgv.reserve(vecFull.size() + 1);
    for (auto& s : vecFull)
        vecArgv.push_back(&s[0]);
    vecArgv.push_back(nullptr);

    pid_t nPid = fork();
    if (nPid < 0)
        return -1;
    if (nPid == 0)
    {
        if (chdir(oWorkDir.string().c_str()) != 0)
            _exit(126);
        int fdOut = open(oStdoutFile.string().c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (fdOut >= 0)
        {
            dup2(fdOut, STDOUT_FILENO);
            close(fdOut);
        }
        int fdErr = open(oStderrFile.string().c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (fdErr >= 0)
        {
            dup2(fdErr, STDERR_FILENO);
            close(fdErr);
        }
        execv(sExe.c_str(), vecArgv.data());
        _exit(127);
    }

    int nStatus = 0;
    waitpid(nPid, &nStatus, 0);
    dWallSec = std::chrono::duration<double>(Clock::now() - t0).count();

    if (WIFEXITED(nStatus))
        return WEXITSTATUS(nStatus);
    return 128 + WTERMSIG(nStatus);
#endif
}

std::string ReadWholeFile(const fs::path& oPath)
{
    std::ifstream ifs(oPath);
    if (!ifs)
        return {};
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

std::vector<int> ReadDiagTsvSeqs(const fs::path& oPath)
{
    std::vector<int> vecSeqs;
    std::ifstream ifs(oPath);
    if (!ifs)
        return vecSeqs;
    std::string sLine;
    bool bFirst = true;
    while (std::getline(ifs, sLine))
    {
        if (bFirst)
        {
            bFirst = false;
            continue;
        }
        int nSeq = 0;
        if (std::sscanf(sLine.c_str(), "%d", &nSeq) == 1)
            vecSeqs.push_back(nSeq);
    }
    return vecSeqs;
}

void PrintTimingSectionFromLog(const fs::path& oLogPath)
{
    std::ifstream ifs(oLogPath);
    if (!ifs)
        return;
    std::string sLine;
    bool bInTiming = false;
    while (std::getline(ifs, sLine))
    {
        if (sLine.find("Stage timing summary") != std::string::npos)
            bInTiming = true;
        if (bInTiming)
        {
            std::cout << sLine << "\n";
            if (sLine.find("Total nIntegrate") != std::string::npos)
                bInTiming = false;
        }
    }
}

struct SRefSummary
{
    int   nH = 0, nK = 0, nL = 0;
    float fRotMid = 0.0f;
    float fIntensity = 0.0f;
    float fSigmaI = 0.0f;
};

std::vector<SRefSummary> LoadReflnFile(const fs::path& oPath)
{
    std::vector<SRefSummary> vecOut;
    Creflnlist oList(Cstring(oPath.string().c_str()));
    if (!oList.bIsAvailable())
        return vecOut;

    int nRotField = oList.m_nFI_fObsRotMid;
    if (nRotField < 0)
        nRotField = oList.m_nFI_fCalcRotMid;

    vecOut.reserve(static_cast<size_t>(oList.nGetNumReflns()));
    for (int i = 0; i < oList.nGetNumReflns(); ++i)
    {
        Crefln* poRef = oList.poGetRefln(i);
        SRefSummary s;
        s.nH = poRef->nGetH();
        s.nK = poRef->nGetK();
        s.nL = poRef->nGetL();
        s.fRotMid = (nRotField >= 0) ? poRef->fGetField(nRotField) : 0.0f;
        s.fIntensity = poRef->fGetIntensity();
        s.fSigmaI = poRef->fGetSigmaI();
        vecOut.push_back(s);
    }
    return vecOut;
}

void TestParallelVsSerialSweep(const std::string& sDtintegrateExe)
{
    const int nDim0 = 512;
    const int nDim1 = 512;
    const int nNumFrames = 80;
    const double dRotInc = 0.5; // 0..40 deg

    std::error_code ec;
    const fs::path oWorkRoot = fs::current_path(ec) / ("tmp_test_intpar_" + std::to_string(getpid()));
    const fs::path oFramesDir = oWorkRoot / "frames";
    const fs::path oSerialDir = oWorkRoot / "run_j1";
    const fs::path oParDir    = oWorkRoot / "run_j4";

    fs::create_directories(oFramesDir, ec);
    fs::create_directories(oSerialDir, ec);
    fs::create_directories(oParDir, ec);

    // 1. Build sweep header and predict exact Bragg spots across all 80 frames
    Cimage_header oSweepHeader = MakeSyntheticSweepHeader(
        nDim0, nDim1, nNumFrames, dRotInc, "../frames/sweep_????.img");

    // Write master dtrefine.head into oWorkRoot
    const fs::path oRefineHeadPath = oWorkRoot / "dtrefine.head";
    Check(oSweepHeader.nWrite(Cstring(oRefineHeadPath.string().c_str())) == 0,
          "write synthetic dtrefine.head");

    Cdetector oDet(oSweepHeader);
    Csource oSrc(oSweepHeader);
    Ccrystal oCrys(oSweepHeader);
    Cgoniometer oGonio(oSweepHeader, Ccrystal::ms_sCrystalPrefix);
    Cscan oScan(oSweepHeader);
    Check(oDet.bIsAvailable() && oSrc.bIsAvailable() && oCrys.bIsAvailable() && oScan.bIsAvailable(),
          "synthetic detector/source/crystal/scan initialized");

    Cpredict oPredict(&oSrc, &oDet, &oCrys, &oGonio);
    Creflnlist oPredList;
    oPredict.nExpandReflnlist(&oPredList);

    Crotation oFullRot(*oScan.m_poRotation);
    oFullRot.vSetRotStart(0.0f);
    oFullRot.vSetRotEnd(static_cast<float>(nNumFrames * dRotInc));
    oPredict.nPredict(&oFullRot, &oPredList);

    struct SSynthSpot
    {
        float fPx0, fPx1, fRotMid, fRotSigma, fTotalCounts;
    };
    std::vector<SSynthSpot> vecSpots;
    vecSpots.reserve(static_cast<size_t>(oPredList.nGetNumReflns()));
    for (int i = 0; i < oPredList.nGetNumReflns(); ++i)
    {
        Crefln* poR = oPredList.poGetRefln(i);
        const float fPx0 = poR->fGetField(oPredList.m_nFI_fCalcPx0);
        const float fPx1 = poR->fGetField(oPredList.m_nFI_fCalcPx1);
        const float fRotMid = poR->fGetField(oPredList.m_nFI_fCalcRotMid);
        const float fRotWidth = std::max(0.15f, poR->fGetField(oPredList.m_nFI_fCalcRotWidth));

        if (fPx0 < 16.0f || fPx0 > nDim0 - 17.0f || fPx1 < 16.0f || fPx1 > nDim1 - 17.0f)
            continue;

        // Deterministic positive structure-factor-like intensity per (h,k,l)
        const int h = poR->nGetH();
        const int k = poR->nGetK();
        const int l = poR->nGetL();
        const unsigned int uHash = static_cast<unsigned int>((h * 73856093) ^ (k * 19349663) ^ (l * 83492791));
        const float fScale = 0.25f + 0.75f * static_cast<float>(uHash % 1000u) / 1000.0f;
        const float fTotalCounts = 12000.0f * fScale;

        SSynthSpot sp;
        sp.fPx0 = fPx0;
        sp.fPx1 = fPx1;
        sp.fRotMid = fRotMid;
        sp.fRotSigma = std::max(0.12f, fRotWidth / 2.6f);
        sp.fTotalCounts = fTotalCounts;
        vecSpots.push_back(sp);
    }

    std::cout << "Synthesizing " << nNumFrames << " diffraction frames (" << nDim0 << "x" << nDim1
              << ") with " << vecSpots.size() << " Bragg reflections...\n";
    Check(vecSpots.size() > 200, "synthetic sweep has > 200 predicted Bragg reflections");

    // 2. Render each frame as 16-bit d*TREK .img
    const double dPixSigma = 1.25;
    const double dInv2PixSig2 = 1.0 / (2.0 * dPixSigma * dPixSigma);
    const double dNorm2D = 1.0 / (2.0 * 3.14159265358979323846 * dPixSigma * dPixSigma);
    std::vector<uint16_t> vecBuf(static_cast<size_t>(nDim0) * static_cast<size_t>(nDim1));

    for (int f = 0; f < nNumFrames; ++f)
    {
        const double dFrameStart = f * dRotInc;
        const double dFrameEnd   = (f + 1) * dRotInc;

        // Smooth deterministic background (28..32 counts)
        for (int y = 0; y < nDim1; ++y)
        {
            for (int x = 0; x < nDim0; ++x)
            {
                const int nNoise = ((x * 37 + y * 91 + f * 17 + (x ^ y) * 13) % 5) - 2;
                vecBuf[static_cast<size_t>(y) * nDim0 + x] = static_cast<uint16_t>(30 + nNoise);
            }
        }

        for (const auto& sp : vecSpots)
        {
            if (dFrameEnd < sp.fRotMid - 3.5 * sp.fRotSigma ||
                dFrameStart > sp.fRotMid + 3.5 * sp.fRotSigma)
                continue;

            // Exact Gaussian fraction falling inside [dFrameStart, dFrameEnd]
            const double dInvSqrt2Sig = 1.0 / (std::sqrt(2.0) * sp.fRotSigma);
            const double dSliceFrac = 0.5 * (std::erf((dFrameEnd - sp.fRotMid) * dInvSqrt2Sig) -
                                             std::erf((dFrameStart - sp.fRotMid) * dInvSqrt2Sig));
            if (dSliceFrac <= 1e-4)
                continue;

            const double dSliceAmp = sp.fTotalCounts * dSliceFrac * dNorm2D;
            const int ix0 = std::max(0, static_cast<int>(std::floor(sp.fPx0)) - 5);
            const int ix1 = std::min(nDim0 - 1, static_cast<int>(std::ceil(sp.fPx0)) + 5);
            const int iy0 = std::max(0, static_cast<int>(std::floor(sp.fPx1)) - 5);
            const int iy1 = std::min(nDim1 - 1, static_cast<int>(std::ceil(sp.fPx1)) + 5);

            for (int y = iy0; y <= iy1; ++y)
            {
                const double dy = y - sp.fPx1;
                for (int x = ix0; x <= ix1; ++x)
                {
                    const double dx = x - sp.fPx0;
                    const double dAdd = dSliceAmp * std::exp(-(dx * dx + dy * dy) * dInv2PixSig2);
                    uint32_t uVal = vecBuf[static_cast<size_t>(y) * nDim0 + x]
                                  + static_cast<uint32_t>(std::lround(dAdd));
                    if (uVal > 64000u)
                        uVal = 64000u;
                    vecBuf[static_cast<size_t>(y) * nDim0 + x] = static_cast<uint16_t>(uVal);
                }
            }
        }

        Cimage oImg(nDim0, nDim1, eImage_uI2, vecBuf.data());
        oImg.m_oHeader = oSweepHeader;
        oImg.m_oHeader.nReplaceValue(Cimage_header::ms_sSize1, nDim0);
        oImg.m_oHeader.nReplaceValue(Cimage_header::ms_sSize2, nDim1);
        float a10fFrameRot[10] = {
            static_cast<float>(dFrameStart),
            static_cast<float>(dFrameEnd),
            static_cast<float>(dRotInc),
            0.1f,
            1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f
        };
        oImg.m_oHeader.nReplaceValue(Cstring("ROTATION"), 10, a10fFrameRot, 4);

        char aName[64];
        std::snprintf(aName, sizeof(aName), "sweep_%04d.img", f + 1);
        const fs::path oImgPath = oFramesDir / aName;
        if (oImg.nWrite(Cstring(oImgPath.string().c_str())) != 0)
        {
            Check(false, "failed writing synthetic frame " + oImgPath.string());
            break;
        }
    }

    // 3. Run single-threaded dtintegrate (--jobs 1) with --diag-tsv
    double dWallSerial = 0.0;
    const fs::path oSerialOut = oSerialDir / "serial.stdout.log";
    const fs::path oSerialErr = oSerialDir / "serial.stderr.log";
    const fs::path oSerialDiag = oSerialDir / "diag_j1.tsv";
    const int nStatSerial = nRunSubprocess(
        sDtintegrateExe,
        {"../dtrefine.head", "-profit", "50", "7", "-pad", "2", "-batch", "1", "4",
         "-out", "dtintegrate.head", "-ref", "dtintegrate.ref", "-ref_profit", "dtprofit.ref",
         "--diag-tsv", "diag_j1.tsv", "--jobs", "1"},
        oSerialDir,
        oSerialOut,
        oSerialErr,
        dWallSerial);
    Check(nStatSerial == 0, "dtintegrate --jobs 1 exited cleanly (code=" + std::to_string(nStatSerial) + ")");
    PrintTimingSectionFromLog(oSerialOut);

    // 4. Run chunk-parallel dtintegrate (--jobs 4) with ordered log replay + --diag-tsv
    double dWallPar4 = 0.0;
    const fs::path oParOut  = oParDir / "par4.stdout.log";
    const fs::path oParErr  = oParDir / "par4.stderr.log";
    const fs::path oParDiag = oParDir / "diag_j4.tsv";
    const int nStatPar4 = nRunSubprocess(
        sDtintegrateExe,
        {"../dtrefine.head", "-profit", "50", "7", "-pad", "2", "-batch", "1", "4",
         "-out", "dtintegrate.head", "-ref", "dtintegrate.ref", "-ref_profit", "dtprofit.ref",
         "--diag-tsv", "diag_j4.tsv", "--jobs", "4"},
        oParDir,
        oParOut,
        oParErr,
        dWallPar4);
    Check(nStatPar4 == 0, "dtintegrate --jobs 4 exited cleanly (code=" + std::to_string(nStatPar4) + ")");

    // Verify clean ordered replay on stdout, live progress on stderr, halo-free diag TSV, and aggregated timing
    {
        const std::string sParStdout = ReadWholeFile(oParOut);
        const std::string sParStderr = ReadWholeFile(oParErr);

        // Live progress lines on stderr for all 4 chunks
        for (int c = 1; c <= 4; ++c)
        {
            const std::string sProg = "[dtintegrate --jobs 4] chunk " + std::to_string(c) + "/4 finished (";
            Check(sParStderr.find(sProg) != std::string::npos,
                  "stderr contains live progress line: " + sProg);
        }

        // Ordered, non-interleaved chunk log replay banners on stdout (0 < 1 < 2 < 3)
        size_t nPrevPos = 0;
        for (int c = 0; c < 4; ++c)
        {
            const std::string sBanner = "[dtintegrate parallel] Chunk " + std::to_string(c) + "/4 log";
            const size_t nPos = sParStdout.find(sBanner);
            Check(nPos != std::string::npos && nPos >= nPrevPos,
                  "stdout replays chunk " + std::to_string(c) + " in order");
            if (nPos != std::string::npos)
            {
                const size_t nTiming = sParStdout.find("Stage timing summary", nPos);
                Check(nTiming != std::string::npos, "replayed chunk " + std::to_string(c) + " includes stage timing");
                nPrevPos = nPos + sBanner.size();
            }
        }

        // Halo-filtered combined summary & aggregated timing appear AFTER chunk replays
        const size_t nCombPos = sParStdout.find("Summary of crystal refinement results during integration (halo-filtered, combined)");
        const size_t nAggPos  = sParStdout.find("Aggregated stage timing across 4 chunks");
        Check(nCombPos != std::string::npos && nCombPos > nPrevPos,
              "stdout prints halo-filtered combined crystal refinement table after chunk logs");
        Check(nAggPos != std::string::npos && nAggPos > nCombPos,
              "stdout prints aggregated stage timing breakdown after combined tables");
        Check(sParStdout.find("Sum of worker times") != std::string::npos &&
              sParStdout.find("Total wall-clock time") != std::string::npos,
              "aggregated timing reports worker CPU sum and wall-clock time");

        // Verify --diag-tsv is monotonic & halo-filtered for both --jobs 1 and --jobs 4
        auto vecSeqJ1 = ReadDiagTsvSeqs(oSerialDiag);
        auto vecSeqJ4 = ReadDiagTsvSeqs(oParDiag);
        Check(vecSeqJ1.size() >= 10, "diag_j1.tsv has >= 10 refinement batches");
        Check(vecSeqJ4.size() >= 10, "diag_j4.tsv has >= 10 halo-filtered refinement batches");
        bool bMono = true;
        for (size_t k = 1; k < vecSeqJ4.size(); ++k)
        {
            if (vecSeqJ4[k] <= vecSeqJ4[k - 1])
                bMono = false;
        }
        Check(bMono, "diag_j4.tsv Seq column is strictly monotonic (halo-filtered)");
    }

    // 4b. Verify --quiet-chunks suppresses chunk log replay while keeping summary & aggregated timing
    {
        const fs::path oQuietDir = oWorkRoot / "run_j4_quiet";
        fs::create_directories(oQuietDir, ec);
        double dWallQuiet = 0.0;
        const fs::path oQuietOut = oQuietDir / "quiet.stdout.log";
        const fs::path oQuietErr = oQuietDir / "quiet.stderr.log";
        const int nStatQuiet = nRunSubprocess(
            sDtintegrateExe,
            {"../dtrefine.head", "-profit", "50", "7", "-pad", "2", "-batch", "1", "4",
             "-out", "dtintegrate.head", "-ref", "dtintegrate.ref", "-ref_profit", "dtprofit.ref",
             "--jobs", "4", "--quiet-chunks", "--diag-tsv", "diag_quiet.tsv"},
            oQuietDir,
            oQuietOut,
            oQuietErr,
            dWallQuiet);
        Check(nStatQuiet == 0, "dtintegrate --jobs 4 --quiet-chunks exited cleanly");
        const std::string sQuietOut = ReadWholeFile(oQuietOut);
        Check(sQuietOut.find("[dtintegrate parallel] Chunk 0/4 log") == std::string::npos,
              "--quiet-chunks suppresses per-chunk log replay");
        Check(sQuietOut.find("(halo-filtered, combined)") != std::string::npos,
              "--quiet-chunks still prints halo-filtered summary table");
        Check(sQuietOut.find("Aggregated stage timing across 4 chunks") != std::string::npos,
              "--quiet-chunks still prints aggregated stage timing");
        Check(ReadDiagTsvSeqs(oQuietDir / "diag_quiet.tsv").size() >= 10,
              "--quiet-chunks writes --diag-tsv cleanly");
    }

    // 5. Verify outputs exist and compare dtprofit.ref, dtintegrate.ref, and dtintegrate.head
    const fs::path oSerProfit = oSerialDir / "dtprofit.ref";
    const fs::path oParProfit = oParDir / "dtprofit.ref";
    const fs::path oSerInt    = oSerialDir / "dtintegrate.ref";
    const fs::path oParInt    = oParDir / "dtintegrate.ref";
    const fs::path oParHead   = oParDir / "dtintegrate.head";

    Check(fs::exists(oSerProfit) && fs::exists(oParProfit), "both serial and parallel dtprofit.ref exist");
    Check(fs::exists(oSerInt) && fs::exists(oParInt), "both serial and parallel dtintegrate.ref exist");
    Check(fs::exists(oParHead), "combined parallel dtintegrate.head exists");

    // Check combined header preserved relative SCAN_TEMPLATE
    {
        Cimage_header oCombH(Cstring(oParHead.string().c_str()));
        Check(oCombH.bIsAvailable(), "combined dtintegrate.head readable");
        Cstring sTmpl;
        Check(oCombH.nGetValue(Cscan::ms_sScanTemplate, &sTmpl) == 0 &&
              std::string(sTmpl.string()) == "../frames/sweep_????.img",
              "combined dtintegrate.head preserved original relative SCAN_TEMPLATE");
    }

    auto vecSer = LoadReflnFile(oSerProfit);
    auto vecPar = LoadReflnFile(oParProfit);
    auto vecSerInt = LoadReflnFile(oSerInt);
    auto vecParInt = LoadReflnFile(oParInt);

    std::cout << "dtprofit.ref counts    : serial=" << vecSer.size()
              << ", jobs4=" << vecPar.size() << "\n";
    std::cout << "dtintegrate.ref counts : serial=" << vecSerInt.size()
              << ", jobs4=" << vecParInt.size() << "\n";

    Check(vecSer.size() > 100 && vecPar.size() > 100, "integrated > 100 reflections in dtprofit.ref");

    if (!vecSer.empty() && !vecPar.empty())
    {
        const double dCountRelDiff = std::abs(static_cast<double>(vecPar.size()) - static_cast<double>(vecSer.size()))
                                   / static_cast<double>(vecSer.size());
        Check(dCountRelDiff <= 0.05,
              "dtprofit.ref reflection count within 5% (diff=" + std::to_string(dCountRelDiff * 100.0) + "%)");

        // Index parallel reflections by (h, k, l) to match against serial reflections
        using HKL = std::tuple<int, int, int>;
        std::map<HKL, std::vector<size_t>> mapPar;
        for (size_t i = 0; i < vecPar.size(); ++i)
            mapPar[{vecPar[i].nH, vecPar[i].nK, vecPar[i].nL}].push_back(i);

        // Verify no duplicate (h,k,l) at identical rotation midpoint (chunk boundary leak check)
        int nBoundaryDups = 0;
        for (const auto& kv : mapPar)
        {
            const auto& idxs = kv.second;
            for (size_t a = 0; a < idxs.size(); ++a)
            {
                for (size_t b = a + 1; b < idxs.size(); ++b)
                {
                    if (std::abs(vecPar[idxs[a]].fRotMid - vecPar[idxs[b]].fRotMid) < 0.25f)
                        ++nBoundaryDups;
                }
            }
        }
        Check(nBoundaryDups == 0,
              "zero duplicate reflections at chunk boundaries (dups=" + std::to_string(nBoundaryDups) + ")");

        std::vector<double> vecISer, vecIPar, vecRelErr;
        for (const auto& rSer : vecSer)
        {
            if (rSer.fIntensity <= 0.0f)
                continue;
            auto it = mapPar.find({rSer.nH, rSer.nK, rSer.nL});
            if (it == mapPar.end())
                continue;
            double dBestRotDiff = 1e9;
            size_t nBestIdx = 0;
            for (size_t idx : it->second)
            {
                const double dDiff = std::abs(vecPar[idx].fRotMid - rSer.fRotMid);
                if (dDiff < dBestRotDiff)
                {
                    dBestRotDiff = dDiff;
                    nBestIdx = idx;
                }
            }
            if (dBestRotDiff < 0.5 && vecPar[nBestIdx].fIntensity > 0.0f)
            {
                const double a = rSer.fIntensity;
                const double b = vecPar[nBestIdx].fIntensity;
                vecISer.push_back(a);
                vecIPar.push_back(b);
                vecRelErr.push_back(std::abs(b - a) / std::max(1.0, std::abs(a)));
            }
        }

        Check(vecISer.size() > 100, "matched > 100 positive-intensity reflections between jobs=1 and jobs=4");
        if (vecISer.size() >= 10)
        {
            double dMeanA = 0.0, dMeanB = 0.0;
            for (size_t i = 0; i < vecISer.size(); ++i)
            {
                dMeanA += vecISer[i];
                dMeanB += vecIPar[i];
            }
            dMeanA /= static_cast<double>(vecISer.size());
            dMeanB /= static_cast<double>(vecIPar.size());

            double dCov = 0.0, dVarA = 0.0, dVarB = 0.0;
            for (size_t i = 0; i < vecISer.size(); ++i)
            {
                const double da = vecISer[i] - dMeanA;
                const double db = vecIPar[i] - dMeanB;
                dCov  += da * db;
                dVarA += da * da;
                dVarB += db * db;
            }
            const double dCorr = (dVarA > 0.0 && dVarB > 0.0) ? (dCov / std::sqrt(dVarA * dVarB)) : 0.0;

            std::sort(vecRelErr.begin(), vecRelErr.end());
            const double dMedianRel = vecRelErr[vecRelErr.size() / 2];

            const double dSpeedup = (dWallPar4 > 0.0) ? (dWallSerial / dWallPar4) : 0.0;

            std::cout << std::fixed << std::setprecision(4)
                      << "Matched reflections    : " << vecISer.size() << "\n"
                      << "Intensity Pearson r    : " << dCorr << "\n"
                      << "Median |dI|/I          : " << (dMedianRel * 100.0) << "%\n"
                      << std::setprecision(3)
                      << "Wall time (--jobs 1)   : " << dWallSerial << " s\n"
                      << "Wall time (--jobs 4)   : " << dWallPar4 << " s\n"
                      << "Wall-clock speedup     : " << dSpeedup << "x\n";

            Check(dCorr > 0.99, "Pearson correlation between --jobs 1 and --jobs 4 intensities > 0.99");
            Check(dMedianRel < 0.03, "Median relative intensity difference < 3%");
        }
    }

    // Clean up temporary directory on success
    if (g_nFailures == 0)
    {
        fs::remove_all(oWorkRoot, ec);
    }
    else
    {
        std::cerr << "Preserved failing test workspace at: " << oWorkRoot.string() << "\n";
    }
}

} // namespace

int main(int argc, char* argv[])
{
    std::string sDtintegrateExe = "./DTTREK/dtintegrate";
    if (argc > 1 && argv[1] != nullptr)
        sDtintegrateExe = argv[1];

    TestChunkPartitionAndHalo();
    TestAbsolutizeHeaderPaths();
    TestParallelVsSerialSweep(sDtintegrateExe);

    if (g_nFailures != 0)
    {
        std::cerr << "\nFAILED with " << g_nFailures << " error(s).\n";
        return 1;
    }

    std::cout << "\nPASS: test_integrate_parallel\n";
    return 0;
}
