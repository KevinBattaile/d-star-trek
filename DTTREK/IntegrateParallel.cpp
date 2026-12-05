#include "IntegrateParallel.h"

#include "Ccrystal.h"
#include "Cdetector.h"
#include "Cimage_header.h"
#include "Crefln.h"
#include "Creflnlist.h"
#include "Cscan.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#ifndef _WIN32
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace fs = std::filesystem;

namespace dtrek {
namespace integrate {

namespace {

std::string sResolveExecutablePath(const std::string& sArgv0)
{
#ifndef _WIN32
    char aBuf[PATH_MAX];
    ssize_t nLen = readlink("/proc/self/exe", aBuf, sizeof(aBuf) - 1);
    if (nLen > 0)
    {
        aBuf[nLen] = '\0';
        return std::string(aBuf);
    }
#endif
    if (!sArgv0.empty())
    {
        std::error_code ec;
        fs::path oPath(sArgv0);
        if (oPath.has_parent_path())
        {
            fs::path oAbs = fs::absolute(oPath, ec);
            if (!ec)
                return oAbs.lexically_normal().string();
        }
#ifndef _WIN32
        else
        {
            // Fallback for bare argv[0] invoked via PATH when /proc/self/exe is unavailable
            const char* pcPathEnv = std::getenv("PATH");
            if (pcPathEnv != nullptr)
            {
                std::istringstream iss(pcPathEnv);
                std::string sDir;
                while (std::getline(iss, sDir, ':'))
                {
                    if (sDir.empty())
                        sDir = ".";
                    fs::path oCand = fs::path(sDir) / oPath;
                    if (access(oCand.string().c_str(), X_OK) == 0)
                    {
                        fs::path oAbs = fs::absolute(oCand, ec);
                        if (!ec)
                            return oAbs.lexically_normal().string();
                        return oCand.string();
                    }
                }
            }
        }
#endif
    }
    return sArgv0;
}

// Absolutize a path that may carry a ":<frame_or_wildcards>" suffix for HDF5 master files.
std::string sAbsolutizePathSpec(const std::string& sSpec, const fs::path& oBaseDir)
{
    if (sSpec.empty())
        return sSpec;

    std::string sPathPart = sSpec;
    std::string sSuffix;

    const size_t nLastSlash = sSpec.find_last_of('/');
    const size_t nColon = sSpec.rfind(':');
    if (nColon != std::string::npos && (nLastSlash == std::string::npos || nColon > nLastSlash))
    {
        const std::string sLeft = sSpec.substr(0, nColon);
        const auto bEndsWithH5 = [](const std::string& s) {
            if (s.size() >= 3 && s.compare(s.size() - 3, 3, ".h5") == 0)
                return true;
            if (s.size() >= 5 && s.compare(s.size() - 5, 5, ".hdf5") == 0)
                return true;
            return false;
        };
        if (bEndsWithH5(sLeft))
        {
            sPathPart = sLeft;
            sSuffix = sSpec.substr(nColon);
        }
    }

    fs::path oPath(sPathPart);
    if (oPath.is_absolute())
        return sSpec;

    fs::path oCombined = (oBaseDir / oPath).lexically_normal();
    return oCombined.string() + sSuffix;
}

void vDumpFileTail(const std::string& sPath, size_t nMaxLines = 30)
{
    std::ifstream ifs(sPath);
    if (!ifs)
        return;
    std::vector<std::string> vecLines;
    std::string sLine;
    while (std::getline(ifs, sLine))
    {
        vecLines.push_back(sLine);
        if (vecLines.size() > nMaxLines)
            vecLines.erase(vecLines.begin());
    }
    for (const auto& s : vecLines)
        std::cerr << "  " << s << "\n";
}

} // namespace

int nComputeDefaultHalo(const Cimage_header& oHeader,
                        const Cscan& oScan,
                        int nPad3D,
                        float fMosMul,
                        float fMosAdd,
                        float fFixedMosaicity,
                        int nNumImages)
{
    int nHalo = 8;

    double dRotInc = 0.0;
    if (oScan.m_poRotation != nullptr)
        dRotInc = std::abs(static_cast<double>(oScan.m_poRotation->fGetIncrement()));

    double dMos = 0.0;
    if (fFixedMosaicity > 0.0f)
    {
        dMos = static_cast<double>(fFixedMosaicity);
    }
    else
    {
        // Ccrystal constructor takes non-const Cimage_header&
        Cimage_header oCopy(oHeader);
        Ccrystal oCrystal(oCopy);
        if (oCrystal.bIsAvailable())
        {
            double a3dMos[3] = {0.0, 0.0, 0.0};
            oCrystal.vGetMosaicity(a3dMos);
            dMos = std::max(0.0, a3dMos[0]);
        }
        if (fMosMul == 0.0f && fMosAdd > 0.0f)
            dMos = static_cast<double>(fMosAdd);
        else if (dMos > 0.0)
            dMos = std::max(0.0, dMos * static_cast<double>(fMosMul) + static_cast<double>(fMosAdd));
    }

    if (dRotInc > 1e-6 && dMos > 0.0)
    {
        const int nDerived = static_cast<int>(std::ceil((2.0 * dMos) / dRotInc))
                           + std::max(0, nPad3D) + 2;
        if (nDerived > nHalo)
            nHalo = nDerived;
    }
    else if (nPad3D > 0)
    {
        nHalo = std::max(nHalo, nPad3D + 4);
    }

    // Keep halo bounded relative to total sweep length
    const int nMaxHalo = std::max(1, nNumImages / 2);
    if (nHalo > nMaxHalo)
        nHalo = nMaxHalo;

    return nHalo;
}

std::vector<SIntegrateChunk> vecBuildSweepChunks(const Cscan& oScan,
                                                 int nSeqStart,
                                                 int nNumImages,
                                                 int nJobs,
                                                 int nHalo)
{
    std::vector<SIntegrateChunk> vecChunks;
    if (nNumImages <= 0)
        return vecChunks;

    const int nNumChunks = std::max(1, std::min(nJobs, nNumImages));
    const int nStep = (oScan.m_nFileStepNum != 0) ? oScan.m_nFileStepNum : 1;
    const int nEffHalo = std::max(0, nHalo);

    // Cscan::fCalcGetRotStart/End are non-const methods in legacy d*TREK
    Cscan& oMutScan = const_cast<Cscan&>(oScan);
    const double dRotInc = (oScan.m_poRotation != nullptr)
                         ? static_cast<double>(oScan.m_poRotation->fGetIncrement())
                         : 1.0;
    const bool bDesc = (dRotInc < 0.0);

    vecChunks.reserve(static_cast<size_t>(nNumChunks));
    for (int c = 0; c < nNumChunks; ++c)
    {
        SIntegrateChunk oChunk;
        oChunk.nChunkIndex = c;
        oChunk.nCoreImgStart = (c * nNumImages) / nNumChunks;
        oChunk.nCoreImgEnd   = ((c + 1) * nNumImages) / nNumChunks - 1;
        oChunk.nRunImgStart  = std::max(0, oChunk.nCoreImgStart - nEffHalo);
        oChunk.nRunImgEnd    = std::min(nNumImages - 1, oChunk.nCoreImgEnd + nEffHalo);

        oChunk.nCoreSeqStart = nSeqStart + oChunk.nCoreImgStart * nStep;
        oChunk.nCoreSeqEnd   = nSeqStart + oChunk.nCoreImgEnd * nStep;
        oChunk.nRunSeqStart  = nSeqStart + oChunk.nRunImgStart * nStep;
        oChunk.nRunSeqEnd    = nSeqStart + oChunk.nRunImgEnd * nStep;

        oChunk.dCoreRotStart  = static_cast<double>(oMutScan.fCalcGetRotStart(oChunk.nCoreSeqStart));
        oChunk.dCoreRotEnd    = static_cast<double>(oMutScan.fCalcGetRotEnd(oChunk.nCoreSeqEnd));
        oChunk.bIsFirst       = (c == 0);
        oChunk.bIsLast        = (c == nNumChunks - 1);
        oChunk.bRotDescending = bDesc;

        vecChunks.push_back(oChunk);
    }

    return vecChunks;
}

bool bChunkOwnsRotation(const SIntegrateChunk& oChunk, double dRotMid)
{
    if (oChunk.bIsFirst && oChunk.bIsLast)
        return true;

    if (!oChunk.bRotDescending)
    {
        if (oChunk.bIsFirst)
            return dRotMid < oChunk.dCoreRotEnd;
        if (oChunk.bIsLast)
            return dRotMid >= oChunk.dCoreRotStart;
        return (dRotMid >= oChunk.dCoreRotStart) && (dRotMid < oChunk.dCoreRotEnd);
    }
    else
    {
        // Descending rotation angle (negative increment): dCoreRotStart > dCoreRotEnd
        if (oChunk.bIsFirst)
            return dRotMid > oChunk.dCoreRotEnd;
        if (oChunk.bIsLast)
            return dRotMid <= oChunk.dCoreRotStart;
        return (dRotMid <= oChunk.dCoreRotStart) && (dRotMid > oChunk.dCoreRotEnd);
    }
}

bool bChunkOwnsSeqMid(const SIntegrateChunk& oChunk, int nSeqStep, double dSeqMid)
{
    if (oChunk.bIsFirst && oChunk.bIsLast)
        return true;

    const int nStep = (nSeqStep != 0) ? nSeqStep : 1;
    const double dCoreStart = static_cast<double>(oChunk.nCoreSeqStart);
    const double dCoreEndExcl = static_cast<double>(oChunk.nCoreSeqEnd + nStep);

    if (nStep > 0)
    {
        if (oChunk.bIsFirst)
            return dSeqMid < dCoreEndExcl;
        if (oChunk.bIsLast)
            return dSeqMid >= dCoreStart;
        return (dSeqMid >= dCoreStart) && (dSeqMid < dCoreEndExcl);
    }
    else
    {
        if (oChunk.bIsFirst)
            return dSeqMid > dCoreEndExcl;
        if (oChunk.bIsLast)
            return dSeqMid <= dCoreStart;
        return (dSeqMid <= dCoreStart) && (dSeqMid > dCoreEndExcl);
    }
}

namespace {

bool bIsDashedSeparator(const std::string& sLine)
{
    size_t nDashes = 0;
    for (char ch : sLine)
    {
        if (ch == '-' || ch == '=')
            ++nDashes;
        else if (ch != ' ' && ch != '\t' && ch != '\r')
            return false;
    }
    return nDashes >= 20;
}

void vReplayFileToStdout(const std::string& sPath)
{
    std::ifstream ifs(sPath, std::ios::binary);
    if (!ifs)
        return;
    std::cout << ifs.rdbuf();
}

void vPrintCombinedDiagTables(const std::vector<SBatchRefineDiag>& vecDiags)
{
    if (vecDiags.empty())
        return;

    std::printf(
        "\nSummary of crystal refinement results during integration (halo-filtered, combined)\n"
        "------------------------------------------------------------------------------------\n"
        "  Seq    a      b      c     alp    bet    gam    Rot1    Rot2    Rot3   Mos  MosMod\n"
        "------------------------------------------------------------------------------------\n");

    double dSumA = 0.0, dSumB = 0.0, dSumC = 0.0;
    double dSumAlp = 0.0, dSumBet = 0.0, dSumGam = 0.0;
    double dSumR1 = 0.0, dSumR2 = 0.0, dSumR3 = 0.0;
    double dSumMos = 0.0, dSumMosMod = 0.0;

    for (const auto& r : vecDiags)
    {
        std::printf(" %4d %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f %7.2f %7.2f %7.2f %5.2f %5.2f\n",
                    r.nSeq, r.dA, r.dB, r.dC, r.dAlp, r.dBet, r.dGam,
                    r.dRot1, r.dRot2, r.dRot3, r.dMos, r.dMosMod);
        dSumA += r.dA; dSumB += r.dB; dSumC += r.dC;
        dSumAlp += r.dAlp; dSumBet += r.dBet; dSumGam += r.dGam;
        dSumR1 += r.dRot1; dSumR2 += r.dRot2; dSumR3 += r.dRot3;
        dSumMos += r.dMos; dSumMosMod += r.dMosMod;
    }
    const double dN = static_cast<double>(vecDiags.size());
    std::printf(
        "------------------------------------------------------------------------------------\n"
        " Avg: %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f %7.2f %7.2f %7.2f %5.2f %5.2f\n\n",
        dSumA / dN, dSumB / dN, dSumC / dN,
        dSumAlp / dN, dSumBet / dN, dSumGam / dN,
        dSumR1 / dN, dSumR2 / dN, dSumR3 / dN,
        dSumMos / dN, dSumMosMod / dN);

    bool bAnyDet = false;
    for (const auto& r : vecDiags)
    {
        if (r.bHasDetector)
        {
            bAnyDet = true;
            break;
        }
    }
    if (bAnyDet)
    {
        std::printf(
            "Summary of detector and source refinement results during integration (halo-filtered, combined)\n"
            "------------------------------------------------------------------------------\n"
            "  Seq  TransX TransY  Dist   RotZ   RotX   RotY  SrcRot1 SrcRot2  rmsMM rmsDeg\n"
            "------------------------------------------------------------------------------\n");
        for (const auto& r : vecDiags)
        {
            if (!r.bHasDetector)
                continue;
            std::printf(" %4d %6.2f %6.2f %6.2f %6.2f %6.2f %6.2f %7.2f %7.2f %7.3f %6.3f\n",
                        r.nSeq, r.dTransX, r.dTransY, r.dDist,
                        r.dDetRotZ, r.dDetRotX, r.dDetRotY,
                        r.dSrcRot1, r.dSrcRot2, r.dRmsMM, r.dRmsDeg);
        }
        std::printf(
            "------------------------------------------------------------------------------\n\n");
    }
    std::fflush(stdout);
}

} // namespace

std::vector<SBatchRefineDiag> vecParseWorkerRefineDiags(const std::string& sLogPath,
                                                        int nChunkIndex,
                                                        int nRunSeqStart,
                                                        int nSeqStep,
                                                        int nImagesPerRefineBatch)
{
    std::vector<SBatchRefineDiag> vecOut;
    std::ifstream ifs(sLogPath);
    if (!ifs)
        return vecOut;

    const int nStep = (nSeqStep != 0) ? nSeqStep : 1;
    const int nBatchSpan = std::max(1, nImagesPerRefineBatch);

    std::string sLine;
    std::vector<std::string> vecLines;
    while (std::getline(ifs, sLine))
        vecLines.push_back(sLine);

    size_t i = 0;
    const size_t n = vecLines.size();

    // Parse crystal refinement table
    while (i < n)
    {
        if (vecLines[i].find("Summary of crystal refinement results during integration") != std::string::npos)
        {
            ++i;
            int nDashes = 0;
            while (i < n && nDashes < 2)
            {
                if (bIsDashedSeparator(vecLines[i]))
                    ++nDashes;
                ++i;
            }
            int nPrevSeqEnd = nRunSeqStart - nStep;
            while (i < n)
            {
                const std::string& s = vecLines[i];
                if (s.empty() || bIsDashedSeparator(s) || s.find("Avg:") != std::string::npos)
                    break;
                SBatchRefineDiag d;
                d.nChunkIndex = nChunkIndex;
                if (std::sscanf(s.c_str(),
                                "%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                                &d.nSeq, &d.dA, &d.dB, &d.dC, &d.dAlp, &d.dBet, &d.dGam,
                                &d.dRot1, &d.dRot2, &d.dRot3, &d.dMos, &d.dMosMod) == 12)
                {
                    int nBatchStart = nPrevSeqEnd + nStep;
                    if (vecOut.empty())
                    {
                        const int nSpanStart = d.nSeq - (nBatchSpan - 1) * nStep;
                        nBatchStart = (nStep > 0)
                                    ? std::max(nRunSeqStart, nSpanStart)
                                    : std::min(nRunSeqStart, nSpanStart);
                    }
                    d.dSeqMid = 0.5 * (static_cast<double>(nBatchStart) + static_cast<double>(d.nSeq));
                    nPrevSeqEnd = d.nSeq;
                    vecOut.push_back(d);
                }
                ++i;
            }
        }
        else if (vecLines[i].find("Summary of detector and source refinement results during integration") != std::string::npos)
        {
            ++i;
            int nDashes = 0;
            while (i < n && nDashes < 2)
            {
                if (bIsDashedSeparator(vecLines[i]))
                    ++nDashes;
                ++i;
            }
            size_t nDetIdx = 0;
            while (i < n)
            {
                const std::string& s = vecLines[i];
                if (s.empty() || bIsDashedSeparator(s))
                    break;
                int nSeq = 0;
                double dT1 = 0, dT2 = 0, dDist = 0, dRZ = 0, dRX = 0, dRY = 0;
                double dSR1 = 0, dSR2 = 0, dRmsMM = 0, dRmsDeg = 0;
                if (std::sscanf(s.c_str(),
                                "%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                                &nSeq, &dT1, &dT2, &dDist, &dRZ, &dRX, &dRY,
                                &dSR1, &dSR2, &dRmsMM, &dRmsDeg) == 11)
                {
                    // Match by index first, then fallback to sequence number search
                    SBatchRefineDiag* poTarget = nullptr;
                    if (nDetIdx < vecOut.size() && vecOut[nDetIdx].nSeq == nSeq)
                    {
                        poTarget = &vecOut[nDetIdx];
                    }
                    else
                    {
                        for (auto& cand : vecOut)
                        {
                            if (cand.nSeq == nSeq && !cand.bHasDetector)
                            {
                                poTarget = &cand;
                                break;
                            }
                        }
                    }
                    if (poTarget != nullptr)
                    {
                        poTarget->dTransX = dT1;
                        poTarget->dTransY = dT2;
                        poTarget->dDist = dDist;
                        poTarget->dDetRotZ = dRZ;
                        poTarget->dDetRotX = dRX;
                        poTarget->dDetRotY = dRY;
                        poTarget->dSrcRot1 = dSR1;
                        poTarget->dSrcRot2 = dSR2;
                        poTarget->dRmsMM = dRmsMM;
                        poTarget->dRmsDeg = dRmsDeg;
                        poTarget->bHasDetector = true;
                    }
                    ++nDetIdx;
                }
                ++i;
            }
        }
        else
        {
            ++i;
        }
    }

    return vecOut;
}

SWorkerStageTiming oParseWorkerStageTiming(const std::string& sLogPath)
{
    SWorkerStageTiming t;
    std::ifstream ifs(sLogPath);
    if (!ifs)
        return t;

    std::string sLine;
    bool bInBlock = false;
    while (std::getline(ifs, sLine))
    {
        if (sLine.find("Stage timing summary") != std::string::npos)
        {
            bInBlock = true;
            int nFrames = 0, nBatches = 0;
            const size_t nParen = sLine.find('(');
            if (nParen != std::string::npos &&
                std::sscanf(sLine.c_str() + nParen, "(%d frame reads, %d refine batches)",
                            &nFrames, &nBatches) == 2)
            {
                t.nFramesRead = nFrames;
                t.nRefineBatches = nBatches;
            }
            continue;
        }
        if (!bInBlock)
            continue;

        const size_t nColon = sLine.find(':');
        if (nColon == std::string::npos)
        {
            bInBlock = false;
            continue;
        }
        double dSec = 0.0;
        if (std::sscanf(sLine.c_str() + nColon + 1, "%lf", &dSec) != 1)
            continue;

        if (sLine.find("Image read/decompress") != std::string::npos)
            t.dImageReadSec = dSec;
        else if (sLine.find("Predict & sort") != std::string::npos)
            t.dPredictSortSec = dSec;
        else if (sLine.find("Shoebox build/integ") != std::string::npos)
            t.dShoeboxSec = dSec;
        else if (sLine.find("Refinement batches") != std::string::npos)
            t.dRefineSec = dSec;
        else if (sLine.find("Profile fitting") != std::string::npos)
            t.dProfitSec = dSec;
        else if (sLine.find("Setup / summary") != std::string::npos)
            t.dSetupOtherSec = dSec;
        else if (sLine.find("Total nIntegrate") != std::string::npos)
        {
            t.dTotalSec = dSec;
            t.bParsed = true;
            bInBlock = false;
        }
    }

    return t;
}

int nWriteDiagTsv(const std::string& sPath, const std::vector<SBatchRefineDiag>& vecDiags)
{
    std::error_code ec;
    fs::path oOutPath(sPath);
    if (oOutPath.has_parent_path())
        fs::create_directories(oOutPath.parent_path(), ec);

    std::ofstream ofs(sPath);
    if (!ofs)
    {
        std::cerr << "ERROR (dtintegrate): failed to open diagnostic TSV for writing: "
                  << sPath << "\n";
        return 1;
    }

    ofs << "Seq\tSeqMid\tChunk\ta\tb\tc\talp\tbet\tgam\tRot1\tRot2\tRot3\tMos\tMosMod"
        << "\tTransX\tTransY\tDist\tRotZ\tRotX\tRotY\tSrcRot1\tSrcRot2\trmsMM\trmsDeg\n";
    ofs << std::fixed;
    for (const auto& r : vecDiags)
    {
        ofs << r.nSeq << '\t'
            << std::setprecision(2) << r.dSeqMid << '\t'
            << r.nChunkIndex << '\t'
            << std::setprecision(3) << r.dA << '\t' << r.dB << '\t' << r.dC << '\t'
            << r.dAlp << '\t' << r.dBet << '\t' << r.dGam << '\t'
            << r.dRot1 << '\t' << r.dRot2 << '\t' << r.dRot3 << '\t'
            << r.dMos << '\t' << r.dMosMod << '\t'
            << r.dTransX << '\t' << r.dTransY << '\t' << r.dDist << '\t'
            << r.dDetRotZ << '\t' << r.dDetRotX << '\t' << r.dDetRotY << '\t'
            << r.dSrcRot1 << '\t' << r.dSrcRot2 << '\t'
            << std::setprecision(4) << r.dRmsMM << '\t' << r.dRmsDeg << '\n';
    }
    return ofs.good() ? 0 : 1;
}

void vAbsolutizeHeaderPaths(Cimage_header& oHeader, const std::string& sBaseDir)
{
    std::error_code ec;
    fs::path oBase = fs::absolute(fs::path(sBaseDir), ec).lexically_normal();
    if (ec)
        oBase = fs::path(sBaseDir);

    Cstring sVal;
    if (oHeader.nGetValue(Cscan::ms_sScanTemplate, &sVal) == 0 && sVal.length() > 0)
    {
        std::string sAbs = sAbsolutizePathSpec(sVal.string(), oBase);
        oHeader.nReplaceValue(Cscan::ms_sScanTemplate, Cstring(sAbs.c_str()));
    }

    if (oHeader.nGetValue(Cimage_header::ms_sFilename, &sVal) == 0 && sVal.length() > 0)
    {
        std::string sAbs = sAbsolutizePathSpec(sVal.string(), oBase);
        oHeader.nReplaceValue(Cimage_header::ms_sFilename, Cstring(sAbs.c_str()));
    }

    int nDetNum = 0;
    if (oHeader.nGetValue(Cdetector::ms_sDetectorNumber, &nDetNum) == 0 && nDetNum > 0)
    {
        std::vector<Cstring> vecNames(static_cast<size_t>(nDetNum));
        if (oHeader.nGetValue(Cdetector::ms_sDetectorNames, nDetNum, vecNames.data()) == 0)
        {
            for (int i = 0; i < nDetNum; ++i)
            {
                Cstring sKey = vecNames[i] + "NONUNF_INFO";
                Cstring sInfo;
                if (oHeader.nGetValue(sKey, &sInfo) == 0 && sInfo.length() > 0)
                {
                    std::string sStr = sInfo.string();
                    if (sStr != "None" && sStr != "none")
                    {
                        fs::path oCandidate(sStr);
                        if (!oCandidate.is_absolute())
                        {
                            fs::path oResolved = (oBase / oCandidate).lexically_normal();
                            if (fs::exists(oResolved, ec))
                            {
                                oHeader.nReplaceValue(sKey, Cstring(oResolved.string().c_str()));
                            }
                        }
                    }
                }
            }
        }
    }
}

int nMergeChunkReflnFiles(const std::vector<std::string>& vecChunkFiles,
                          const std::vector<SIntegrateChunk>& vecChunks,
                          const std::string& sOutFile,
                          Cimage_header* poCombinedHeader,
                          int* pnTotalReflnsOut)
{
    if (vecChunkFiles.size() != vecChunks.size())
    {
        std::cerr << "ERROR (dtintegrate parallel): chunk file/metadata count mismatch\n";
        return 1;
    }

    std::unique_ptr<Creflnlist> poMerged;
    int nTotalKept = 0;

    using HKLKey = std::tuple<int, int, int>;
    std::map<HKLKey, std::vector<double>> mapPrevBoundaryHKL;
    constexpr double kBoundaryBandDeg = 2.0;
    constexpr double kDupRotTolDeg    = 1.0;

    for (size_t i = 0; i < vecChunkFiles.size(); ++i)
    {
        const std::string& sFile = vecChunkFiles[i];
        std::error_code ec;
        if (!fs::exists(sFile, ec))
        {
            std::cerr << "ERROR (dtintegrate parallel): missing chunk reflection file: "
                      << sFile << "\n";
            return 1;
        }

        Creflnlist oChunkList(Cstring(sFile.c_str()));
        if (!oChunkList.bIsAvailable())
        {
            std::cerr << "ERROR (dtintegrate parallel): failed to read chunk reflection file: "
                      << sFile << "\n";
            return 1;
        }

        if (!poMerged)
        {
            poMerged = std::make_unique<Creflnlist>(oChunkList, false);
            if (!poMerged->bIsAvailable())
            {
                std::cerr << "ERROR (dtintegrate parallel): failed to initialize merged Creflnlist\n";
                return 1;
            }
            poMerged->eSetWriteBinary(eReflnoutput_default);
            poMerged->vSetOverwrite(true);
            if (poCombinedHeader != nullptr)
                poMerged->nPutCrystal(*poCombinedHeader);
        }

        int nRotField = oChunkList.m_nFI_fObsRotMid;
        if (nRotField < 0)
            nRotField = oChunkList.m_nFI_fCalcRotMid;

        std::map<HKLKey, std::vector<double>> mapCurrBoundaryHKL;

        const int nChunkCount = oChunkList.nGetNumReflns();
        int nChunkKept = 0;
        for (int r = 0; r < nChunkCount; ++r)
        {
            Crefln* poRef = oChunkList.poGetRefln(r);
            bool bKeep = true;
            double dRot = 0.0;
            if (nRotField >= 0)
            {
                dRot = static_cast<double>(poRef->fGetField(nRotField));
                bKeep = bChunkOwnsRotation(vecChunks[i], dRot);

                // Deduplicate boundary reflections whose local fObsRotMid shifted slightly
                // across the shared chunk boundary between adjacent chunks.
                if (bKeep && i > 0 &&
                    std::abs(dRot - vecChunks[i].dCoreRotStart) <= kBoundaryBandDeg)
                {
                    const HKLKey oKey(poRef->nGetH(), poRef->nGetK(), poRef->nGetL());
                    auto it = mapPrevBoundaryHKL.find(oKey);
                    if (it != mapPrevBoundaryHKL.end())
                    {
                        for (double dPrevRot : it->second)
                        {
                            if (std::abs(dPrevRot - dRot) <= kDupRotTolDeg)
                            {
                                bKeep = false;
                                break;
                            }
                        }
                    }
                }

                if (bKeep && !vecChunks[i].bIsLast &&
                    std::abs(dRot - vecChunks[i].dCoreRotEnd) <= kBoundaryBandDeg)
                {
                    const HKLKey oKey(poRef->nGetH(), poRef->nGetK(), poRef->nGetL());
                    mapCurrBoundaryHKL[oKey].push_back(dRot);
                }
            }
            poRef->m_nSelect = bKeep ? 0 : 1;
            if (bKeep)
                ++nChunkKept;
        }

        mapPrevBoundaryHKL = std::move(mapCurrBoundaryHKL);

        if (nChunkKept > 0)
        {
            std::vector<char> vecSelect(static_cast<size_t>(oChunkList.m_nTotalFieldsPlus1), 0);
            int nInsStat = poMerged->nInsertListFrom(oChunkList, vecSelect.data());
            if (nInsStat != 0)
            {
                std::cerr << "ERROR (dtintegrate parallel): nInsertListFrom failed on chunk "
                          << i << " (status=" << nInsStat << ")\n";
                return nInsStat;
            }
            nTotalKept += nChunkKept;
        }
    }

    if (!poMerged)
    {
        std::cerr << "ERROR (dtintegrate parallel): no chunk reflection files were available\n";
        return 1;
    }

    if (poCombinedHeader != nullptr)
        poMerged->nPutCrystal(*poCombinedHeader);

    poMerged->vSetOverwrite(true);
    int nWriteStat = poMerged->nWrite(Cstring(sOutFile.c_str()));
    if (nWriteStat != 0)
    {
        std::cerr << "ERROR (dtintegrate parallel): failed to write merged reflection file: "
                  << sOutFile << " (status=" << nWriteStat << ")\n";
        return nWriteStat;
    }

    if (pnTotalReflnsOut != nullptr)
        *pnTotalReflnsOut = nTotalKept;
    return 0;
}

int nCombineChunkHeaders(const Cimage_header& oOriginalHeader,
                         const std::vector<std::string>& vecChunkHeadFiles,
                         const std::vector<SIntegrateChunk>& vecChunks,
                         Cimage_header& oOutHeader)
{
    oOutHeader = oOriginalHeader;

    double a6dCellSum[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double a3dRotSum[3]  = {0.0, 0.0, 0.0};
    double dMosSum       = 0.0;
    double dCellWeight   = 0.0;
    double dRotWeight    = 0.0;
    double dMosWeight    = 0.0;
    bool   bLoadedBase   = false;

    for (size_t i = 0; i < vecChunkHeadFiles.size(); ++i)
    {
        std::error_code ec;
        if (!fs::exists(vecChunkHeadFiles[i], ec))
            continue;

        Cimage_header oChunkHead(Cstring(vecChunkHeadFiles[i].c_str()));
        if (!oChunkHead.bIsAvailable())
            continue;

        if (!bLoadedBase)
        {
            oOutHeader = oChunkHead;
            bLoadedBase = true;
        }

        const double dW = (i < vecChunks.size())
                        ? static_cast<double>(std::max(1, vecChunks[i].nCoreImgEnd - vecChunks[i].nCoreImgStart + 1))
                        : 1.0;

        float a6fCell[6] = {0};
        if (oChunkHead.nGetValue(Ccrystal::ms_sCrystalXUnitCell, 6, a6fCell) == 0 && a6fCell[0] > 0.0f)
        {
            for (int k = 0; k < 6; ++k)
                a6dCellSum[k] += dW * static_cast<double>(a6fCell[k]);
            dCellWeight += dW;
        }

        float a3fRot[3] = {0};
        if (oChunkHead.nGetValue(Ccrystal::ms_sCrystalXOrientAngles, 3, a3fRot) == 0)
        {
            for (int k = 0; k < 3; ++k)
                a3dRotSum[k] += dW * static_cast<double>(a3fRot[k]);
            dRotWeight += dW;
        }

        float fMos = 0.0f;
        if (oChunkHead.nGetValue(Ccrystal::ms_sCrystalXMosaicity, &fMos) == 0 && fMos > 0.0f)
        {
            dMosSum += dW * static_cast<double>(fMos);
            dMosWeight += dW;
        }
    }

    if (dCellWeight > 0.0)
    {
        float a6fCellAvg[6];
        for (int k = 0; k < 6; ++k)
            a6fCellAvg[k] = static_cast<float>(a6dCellSum[k] / dCellWeight);
        oOutHeader.nReplaceValue(Ccrystal::ms_sCrystalXUnitCell, 6, a6fCellAvg);
    }

    if (dRotWeight > 0.0)
    {
        float a3fRotAvg[3];
        for (int k = 0; k < 3; ++k)
            a3fRotAvg[k] = static_cast<float>(a3dRotSum[k] / dRotWeight);
        oOutHeader.nReplaceValue(Ccrystal::ms_sCrystalXOrientAngles, 3, a3fRotAvg);
    }

    if (dMosWeight > 0.0)
    {
        const float fMosAvg = static_cast<float>(dMosSum / dMosWeight);
        oOutHeader.nReplaceValue(Ccrystal::ms_sCrystalXMosaicity, fMosAvg);
    }

    // Remove single-chunk DTPROFIT_CUTPOINTS (invalid for merged reflection list)
    oOutHeader.nDelete(Cstring("DTPROFIT_CUTPOINTS"));

    // Restore original relative/user paths for SCAN_TEMPLATE, FILENAME, and *_NONUNF_INFO
    Cstring sVal;
    Cimage_header& oMutOrig = const_cast<Cimage_header&>(oOriginalHeader);
    if (oMutOrig.nGetValue(Cscan::ms_sScanTemplate, &sVal) == 0)
        oOutHeader.nReplaceValue(Cscan::ms_sScanTemplate, sVal);
    if (oMutOrig.nGetValue(Cimage_header::ms_sFilename, &sVal) == 0)
        oOutHeader.nReplaceValue(Cimage_header::ms_sFilename, sVal);

    int nDetNum = 0;
    if (oMutOrig.nGetValue(Cdetector::ms_sDetectorNumber, &nDetNum) == 0 && nDetNum > 0)
    {
        std::vector<Cstring> vecNames(static_cast<size_t>(nDetNum));
        if (oMutOrig.nGetValue(Cdetector::ms_sDetectorNames, nDetNum, vecNames.data()) == 0)
        {
            for (int i = 0; i < nDetNum; ++i)
            {
                Cstring sKey = vecNames[i] + "NONUNF_INFO";
                Cstring sInfo;
                if (oMutOrig.nGetValue(sKey, &sInfo) == 0)
                    oOutHeader.nReplaceValue(sKey, sInfo);
            }
        }
    }

    return 0;
}

int nRunParallelIntegrate(const SParallelIntegrateConfig& oConfig,
                          SParallelIntegrateResult* poResult)
{
#ifdef _WIN32
    std::cerr << "ERROR (dtintegrate parallel): subprocess parallel driver is currently implemented for POSIX/Linux.\n";
    return 1;
#else
    using SteadyClock = std::chrono::steady_clock;
    const auto oWallStart = SteadyClock::now();

    SParallelIntegrateResult oRes;
    if (oConfig.poPreparedHeader == nullptr || oConfig.poScan == nullptr)
    {
        std::cerr << "ERROR (dtintegrate parallel): missing prepared header or scan\n";
        return 1;
    }

    const int nHalo = (oConfig.nHalo >= 0)
                    ? oConfig.nHalo
                    : nComputeDefaultHalo(*oConfig.poPreparedHeader, *oConfig.poScan,
                                          oConfig.nPad3D, oConfig.fMosMul, oConfig.fMosAdd,
                                          oConfig.fFixedMosaicity, oConfig.nNumImages);

    const std::vector<SIntegrateChunk> vecChunks = vecBuildSweepChunks(
        *oConfig.poScan, oConfig.nSeqStart, oConfig.nNumImages, oConfig.nJobs, nHalo);

    if (vecChunks.empty())
    {
        std::cerr << "ERROR (dtintegrate parallel): empty sweep chunk partition\n";
        return 1;
    }

    const std::string sExeAbs = sResolveExecutablePath(oConfig.sExecutablePath);
    if (sExeAbs.empty())
    {
        std::cerr << "ERROR (dtintegrate parallel): unable to resolve dtintegrate executable path\n";
        return 1;
    }

    std::error_code ec;
    const fs::path oOrigCwd = fs::current_path(ec);
    if (ec)
    {
        std::cerr << "ERROR (dtintegrate parallel): failed to query current working directory\n";
        return 1;
    }

    // Create isolated parent scratch directory in the output directory (or CWD)
    static std::atomic<unsigned long> s_ulRunCounter{0};
    const unsigned long ulTag = ++s_ulRunCounter;
    fs::path oParentDir = fs::path(oConfig.sOutputHeader).parent_path();
    if (oParentDir.empty())
        oParentDir = oOrigCwd;
    else if (!oParentDir.is_absolute())
        oParentDir = (oOrigCwd / oParentDir).lexically_normal();

    std::ostringstream ossDir;
    ossDir << ".dtintegrate_par_" << static_cast<long>(getpid()) << "_" << ulTag;
    const fs::path oWorkRoot = oParentDir / ossDir.str();

    fs::create_directories(oWorkRoot, ec);
    if (ec)
    {
        std::cerr << "ERROR (dtintegrate parallel): failed to create scratch directory "
                  << oWorkRoot.string() << ": " << ec.message() << "\n";
        return 1;
    }

    oRes.sWorkDir = oWorkRoot.string();
    oRes.nChunksRun = static_cast<int>(vecChunks.size());
    oRes.nHaloUsed = nHalo;

    std::cout << "\ndtintegrate (parallel): jobs=" << oConfig.nJobs
              << ", chunks=" << vecChunks.size()
              << ", images=" << oConfig.nNumImages
              << " (seq " << oConfig.nSeqStart << ".." << oConfig.nSeqEnd
              << ", step=" << oConfig.poScan->m_nFileStepNum << ")"
              << ", halo=" << nHalo << " frames\n";
    for (const auto& ch : vecChunks)
    {
        std::cout << "  chunk " << ch.nChunkIndex
                  << ": run seq [" << ch.nRunSeqStart << ".." << ch.nRunSeqEnd << "]"
                  << ", core seq [" << ch.nCoreSeqStart << ".." << ch.nCoreSeqEnd << "]"
                  << " (rot [" << std::fixed << std::setprecision(3)
                  << ch.dCoreRotStart << ", " << ch.dCoreRotEnd << ") deg)\n";
    }
    std::cout << std::flush;

    // Prepare chunk input header once (with absolutized paths)
    Cimage_header oAbsHeader(*oConfig.poPreparedHeader);
    vAbsolutizeHeaderPaths(oAbsHeader, oOrigCwd.string());

    std::vector<fs::path> vecChunkDirs(vecChunks.size());
    std::vector<std::string> vecChunkHeads(vecChunks.size());
    std::vector<std::string> vecChunkIntRefs(vecChunks.size());
    std::vector<std::string> vecChunkProfitRefs(vecChunks.size());
    std::vector<std::string> vecChunkLogs(vecChunks.size());

    for (size_t c = 0; c < vecChunks.size(); ++c)
    {
        std::ostringstream ossSub;
        ossSub << "chunk_" << std::setw(2) << std::setfill('0') << c;
        vecChunkDirs[c] = oWorkRoot / ossSub.str();
        fs::create_directories(vecChunkDirs[c], ec);
        if (ec)
        {
            std::cerr << "ERROR (dtintegrate parallel): failed to create chunk dir "
                      << vecChunkDirs[c].string() << "\n";
            return 1;
        }

        const fs::path oChunkInHead = vecChunkDirs[c] / "chunk_input.head";
        if (oAbsHeader.nWrite(Cstring(oChunkInHead.string().c_str())) != 0)
        {
            std::cerr << "ERROR (dtintegrate parallel): failed to write "
                      << oChunkInHead.string() << "\n";
            return 1;
        }

        vecChunkHeads[c]      = (vecChunkDirs[c] / "chunk_dtintegrate.head").string();
        vecChunkIntRefs[c]    = (vecChunkDirs[c] / "chunk_dtintegrate.ref").string();
        vecChunkProfitRefs[c] = (vecChunkDirs[c] / "chunk_dtprofit.ref").string();
        vecChunkLogs[c]       = (vecChunkDirs[c] / "worker.log").string();
    }

    // Launch up to nJobs concurrent worker subprocesses
    struct SActiveWorker
    {
        pid_t                   nPid = -1;
        size_t                  nChunkIdx = 0;
        SteadyClock::time_point oStartTime;
    };

    const size_t nMaxConcurrent = static_cast<size_t>(std::max(1, oConfig.nJobs));
    std::vector<SActiveWorker> vecActive;
    std::vector<int> vecExitCodes(vecChunks.size(), -1);
    std::vector<double> vecWorkerWallSec(vecChunks.size(), 0.0);
    size_t nNextToLaunch = 0;
    int nFailedChunk = -1;

    auto fnWaitOne = [&]() -> bool {
        if (vecActive.empty())
            return false;
        int nWStatus = 0;
        pid_t nDone = -1;
        do
        {
            nDone = waitpid(-1, &nWStatus, 0);
        } while (nDone == -1 && errno == EINTR);

        if (nDone <= 0)
            return false;

        for (size_t k = 0; k < vecActive.size(); ++k)
        {
            if (vecActive[k].nPid == nDone)
            {
                const size_t nIdx = vecActive[k].nChunkIdx;
                const double dElapsed = std::chrono::duration<double>(
                    SteadyClock::now() - vecActive[k].oStartTime).count();
                vecWorkerWallSec[nIdx] = dElapsed;

                int nCode = 1;
                if (WIFEXITED(nWStatus))
                    nCode = WEXITSTATUS(nWStatus);
                else if (WIFSIGNALED(nWStatus))
                    nCode = 128 + WTERMSIG(nWStatus);
                vecExitCodes[nIdx] = nCode;

                std::cerr << "[dtintegrate --jobs " << oConfig.nJobs << "] chunk "
                          << (nIdx + 1) << "/" << vecChunks.size()
                          << (nCode == 0 ? " finished (" : " FAILED (")
                          << std::fixed << std::setprecision(1) << dElapsed << "s)"
                          << std::endl;

                if (nCode != 0 && nFailedChunk < 0)
                    nFailedChunk = static_cast<int>(nIdx);
                vecActive.erase(vecActive.begin() + static_cast<std::ptrdiff_t>(k));
                break;
            }
        }
        return true;
    };

    while (nNextToLaunch < vecChunks.size() || !vecActive.empty())
    {
        while (nNextToLaunch < vecChunks.size() && vecActive.size() < nMaxConcurrent && nFailedChunk < 0)
        {
            const size_t c = nNextToLaunch++;
            const SIntegrateChunk& ch = vecChunks[c];

            std::vector<std::string> vecArgs;
            vecArgs.push_back(sExeAbs);
            vecArgs.push_back("chunk_input.head");
            vecArgs.push_back("-seq");
            vecArgs.push_back(std::to_string(ch.nRunSeqStart));
            vecArgs.push_back(std::to_string(ch.nRunSeqEnd));
            vecArgs.push_back("--jobs");
            vecArgs.push_back("1");
            vecArgs.push_back("-out");
            vecArgs.push_back("chunk_dtintegrate.head");
            vecArgs.push_back("-ref");
            vecArgs.push_back("chunk_dtintegrate.ref");
            vecArgs.push_back("-ref_profit");
            vecArgs.push_back("chunk_dtprofit.ref");
            for (const auto& sArg : oConfig.vecForwardedArgs)
                vecArgs.push_back(sArg);

            std::vector<char*> vecExecArgv;
            vecExecArgv.reserve(vecArgs.size() + 1);
            for (auto& s : vecArgs)
                vecExecArgv.push_back(&s[0]);
            vecExecArgv.push_back(nullptr);

            std::cout.flush();
            std::cerr.flush();
            pid_t nPid = fork();
            if (nPid < 0)
            {
                std::cerr << "ERROR (dtintegrate parallel): fork() failed for chunk " << c << "\n";
                nFailedChunk = static_cast<int>(c);
                break;
            }
            if (nPid == 0)
            {
                // Child process: chdir into isolated chunk directory & redirect stdout/stderr
                if (chdir(vecChunkDirs[c].string().c_str()) != 0)
                    _exit(126);

                int nLogFd = open("worker.log", O_WRONLY | O_CREAT | O_TRUNC, 0644);
                if (nLogFd >= 0)
                {
                    dup2(nLogFd, STDOUT_FILENO);
                    dup2(nLogFd, STDERR_FILENO);
                    close(nLogFd);
                }

                execvp(sExeAbs.c_str(), vecExecArgv.data());
                _exit(127);
            }

            vecActive.push_back({nPid, c, SteadyClock::now()});
        }

        if (!vecActive.empty())
        {
            if (!fnWaitOne())
                break;
        }
    }

    if (nFailedChunk >= 0)
    {
        std::cerr << "ERROR (dtintegrate parallel): chunk " << nFailedChunk
                  << " failed with exit code " << vecExitCodes[static_cast<size_t>(nFailedChunk)]
                  << ". Tail of " << vecChunkLogs[static_cast<size_t>(nFailedChunk)] << ":\n";
        vDumpFileTail(vecChunkLogs[static_cast<size_t>(nFailedChunk)]);
        oRes.nStatus = vecExitCodes[static_cast<size_t>(nFailedChunk)];
        if (poResult != nullptr)
            *poResult = oRes;
        return oRes.nStatus;
    }

    // Replay per-chunk logs in chunk order (unless --quiet-chunks) before scratch cleanup
    if (!oConfig.bQuietChunks)
    {
        for (size_t c = 0; c < vecChunks.size(); ++c)
        {
            const SIntegrateChunk& ch = vecChunks[c];
            std::cout << "\n==============================================================================\n"
                      << "[dtintegrate parallel] Chunk " << c << "/" << vecChunks.size()
                      << " log (core seq " << ch.nCoreSeqStart << ".." << ch.nCoreSeqEnd
                      << ", run seq " << ch.nRunSeqStart << ".." << ch.nRunSeqEnd
                      << ", wall " << std::fixed << std::setprecision(2) << vecWorkerWallSec[c] << "s)\n"
                      << "==============================================================================\n";
            vReplayFileToStdout(vecChunkLogs[c]);
            std::cout << std::flush;
        }
    }

    // Parse per-chunk refinement diagnostics (halo-filtered) and stage timing
    const int nSeqStep = (oConfig.poScan->m_nFileStepNum != 0) ? oConfig.poScan->m_nFileStepNum : 1;
    std::vector<SBatchRefineDiag> vecCombinedDiags;
    SWorkerStageTiming oAggTiming;
    double dMinWorkerSec = 1e30;
    double dMaxWorkerSec = 0.0;
    int nTimingParsedCount = 0;

    for (size_t c = 0; c < vecChunks.size(); ++c)
    {
        const SIntegrateChunk& ch = vecChunks[c];
        auto vecChunkDiags = vecParseWorkerRefineDiags(
            vecChunkLogs[c], static_cast<int>(c), ch.nRunSeqStart, nSeqStep,
            oConfig.nImagesPerRefineBatch);
        for (const auto& d : vecChunkDiags)
        {
            if (bChunkOwnsSeqMid(ch, nSeqStep, d.dSeqMid))
                vecCombinedDiags.push_back(d);
        }

        const SWorkerStageTiming oWT = oParseWorkerStageTiming(vecChunkLogs[c]);
        if (oWT.bParsed)
        {
            oAggTiming.nFramesRead     += oWT.nFramesRead;
            oAggTiming.nRefineBatches  += oWT.nRefineBatches;
            oAggTiming.dImageReadSec   += oWT.dImageReadSec;
            oAggTiming.dPredictSortSec += oWT.dPredictSortSec;
            oAggTiming.dShoeboxSec     += oWT.dShoeboxSec;
            oAggTiming.dRefineSec      += oWT.dRefineSec;
            oAggTiming.dProfitSec      += oWT.dProfitSec;
            oAggTiming.dSetupOtherSec  += oWT.dSetupOtherSec;
            oAggTiming.dTotalSec       += oWT.dTotalSec;
            oAggTiming.bParsed          = true;
            dMinWorkerSec = std::min(dMinWorkerSec, oWT.dTotalSec);
            dMaxWorkerSec = std::max(dMaxWorkerSec, oWT.dTotalSec);
            ++nTimingParsedCount;
        }
    }

    std::sort(vecCombinedDiags.begin(), vecCombinedDiags.end(),
              [nSeqStep](const SBatchRefineDiag& a, const SBatchRefineDiag& b) {
                  if (nSeqStep >= 0)
                  {
                      if (a.nSeq != b.nSeq)
                          return a.nSeq < b.nSeq;
                      return a.nChunkIndex < b.nChunkIndex;
                  }
                  if (a.nSeq != b.nSeq)
                      return a.nSeq > b.nSeq;
                  return a.nChunkIndex < b.nChunkIndex;
              });
    vecCombinedDiags.erase(
        std::unique(vecCombinedDiags.begin(), vecCombinedDiags.end(),
                    [](const SBatchRefineDiag& a, const SBatchRefineDiag& b) {
                        return a.nSeq == b.nSeq;
                    }),
        vecCombinedDiags.end());

    oRes.nCombinedDiagRows = static_cast<int>(vecCombinedDiags.size());
    oRes.oAggTiming = oAggTiming;

    // Merge headers and filtered reflection lists
    const auto oMergeStart = SteadyClock::now();

    Cimage_header oCombinedHeader;
    int nStat = nCombineChunkHeaders(*oConfig.poPreparedHeader, vecChunkHeads, vecChunks, oCombinedHeader);
    if (nStat != 0)
    {
        oRes.nStatus = nStat;
        if (poResult != nullptr)
            *poResult = oRes;
        return nStat;
    }

    nStat = nMergeChunkReflnFiles(vecChunkIntRefs, vecChunks, oConfig.sOutputRef,
                                  &oCombinedHeader, &oRes.nMergedIntReflns);
    if (nStat != 0)
    {
        oRes.nStatus = nStat;
        if (poResult != nullptr)
            *poResult = oRes;
        return nStat;
    }

    nStat = nMergeChunkReflnFiles(vecChunkProfitRefs, vecChunks, oConfig.sOutputProfitRef,
                                  &oCombinedHeader, &oRes.nMergedProfitReflns);
    if (nStat != 0)
    {
        oRes.nStatus = nStat;
        if (poResult != nullptr)
            *poResult = oRes;
        return nStat;
    }

    if (oCombinedHeader.nWrite(Cstring(oConfig.sOutputHeader.c_str())) != 0)
    {
        std::cerr << "ERROR (dtintegrate parallel): failed to write combined header "
                  << oConfig.sOutputHeader << "\n";
        oRes.nStatus = 1;
        if (poResult != nullptr)
            *poResult = oRes;
        return 1;
    }

    if (!oConfig.sDiagTsvPath.empty())
    {
        nStat = nWriteDiagTsv(oConfig.sDiagTsvPath, vecCombinedDiags);
        if (nStat != 0)
        {
            oRes.nStatus = nStat;
            if (poResult != nullptr)
                *poResult = oRes;
            return nStat;
        }
    }

    oRes.dMergeSeconds = std::chrono::duration<double>(SteadyClock::now() - oMergeStart).count();

    if (oConfig.bDeleteScratch)
    {
        fs::remove_all(oWorkRoot, ec);
    }
    else
    {
        std::cout << "INFO (dtintegrate parallel): preserved chunk scratch directory: "
                  << oWorkRoot.string() << "\n";
    }

    oRes.dWallSeconds = std::chrono::duration<double>(SteadyClock::now() - oWallStart).count();
    oRes.nStatus = 0;

    // Print halo-free monotonic diagnostic tables for plotting/inspection
    vPrintCombinedDiagTables(vecCombinedDiags);

    // Print aggregated worker-CPU vs wall-clock stage timing breakdown
    if (oAggTiming.bParsed && nTimingParsedCount > 0)
    {
        const double dWorkerSum = (oAggTiming.dTotalSec > 0.0) ? oAggTiming.dTotalSec : 1e-9;
        const double dAvgWorker = oAggTiming.dTotalSec / static_cast<double>(nTimingParsedCount);
        const double dEffConc   = (oRes.dWallSeconds > 0.0) ? (oAggTiming.dTotalSec / oRes.dWallSeconds) : 0.0;
        std::printf(
            "Aggregated stage timing across %d chunks (total worker CPU time vs wall clock):\n"
            "  Total frame reads (incl. halo/prerefine) : %d\n"
            "  Total refine batches                     : %d\n"
            "  Image read/decompress : %8.3f s (%5.1f%% of worker time)\n"
            "  Predict & sort        : %8.3f s (%5.1f%% of worker time)\n"
            "  Shoebox build/integ   : %8.3f s (%5.1f%% of worker time)\n"
            "  Refinement batches    : %8.3f s (%5.1f%% of worker time)\n"
            "  Profile fitting       : %8.3f s (%5.1f%% of worker time)\n"
            "  Setup / summary       : %8.3f s (%5.1f%% of worker time)\n"
            "  Sum of worker times   : %8.3f s (min %.3f s, avg %.3f s, max %.3f s)\n"
            "  Filter & merge time   : %8.3f s\n"
            "  Total wall-clock time : %8.3f s (effective concurrency %.2fx)\n\n",
            nTimingParsedCount,
            oAggTiming.nFramesRead,
            oAggTiming.nRefineBatches,
            oAggTiming.dImageReadSec,   100.0 * oAggTiming.dImageReadSec   / dWorkerSum,
            oAggTiming.dPredictSortSec, 100.0 * oAggTiming.dPredictSortSec / dWorkerSum,
            oAggTiming.dShoeboxSec,     100.0 * oAggTiming.dShoeboxSec     / dWorkerSum,
            oAggTiming.dRefineSec,      100.0 * oAggTiming.dRefineSec      / dWorkerSum,
            oAggTiming.dProfitSec,      100.0 * oAggTiming.dProfitSec      / dWorkerSum,
            oAggTiming.dSetupOtherSec,  100.0 * oAggTiming.dSetupOtherSec  / dWorkerSum,
            oAggTiming.dTotalSec, dMinWorkerSec, dAvgWorker, dMaxWorkerSec,
            oRes.dMergeSeconds,
            oRes.dWallSeconds, dEffConc);
        std::fflush(stdout);
    }

    std::cout << "\ndtintegrate (parallel) summary:\n"
              << "  Chunks completed      : " << oRes.nChunksRun << " (jobs=" << oConfig.nJobs
              << ", halo=" << oRes.nHaloUsed << ")\n"
              << "  Halo-free diag batches: " << oRes.nCombinedDiagRows
              << (!oConfig.sDiagTsvPath.empty() ? (" -> " + oConfig.sDiagTsvPath) : "") << "\n"
              << "  Merged dtintegrate.ref: " << oRes.nMergedIntReflns << " reflections -> "
              << oConfig.sOutputRef << "\n"
              << "  Merged dtprofit.ref   : " << oRes.nMergedProfitReflns << " reflections -> "
              << oConfig.sOutputProfitRef << "\n"
              << "  Combined header       : " << oConfig.sOutputHeader << "\n"
              << "  Filter & merge time   : " << std::fixed << std::setprecision(3)
              << oRes.dMergeSeconds << " s\n"
              << "  Total wall time       : " << std::fixed << std::setprecision(3)
              << oRes.dWallSeconds << " s\n"
              << std::flush;

    if (poResult != nullptr)
        *poResult = oRes;
    return 0;
#endif
}

} // namespace integrate
} // namespace dtrek
