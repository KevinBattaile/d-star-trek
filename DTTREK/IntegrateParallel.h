#ifndef DT_INTEGRATE_PARALLEL_H
#define DT_INTEGRATE_PARALLEL_H

#include <string>
#include <vector>

class Cimage_header;
class Cscan;

namespace dtrek {
namespace integrate {

struct SIntegrateChunk
{
    int    nChunkIndex    = 0;
    int    nCoreImgStart  = 0;   // 0-based inclusive offset into requested sweep
    int    nCoreImgEnd    = 0;   // 0-based inclusive offset into requested sweep
    int    nRunImgStart   = 0;   // 0-based inclusive offset with halo
    int    nRunImgEnd     = 0;   // 0-based inclusive offset with halo
    int    nCoreSeqStart  = 0;
    int    nCoreSeqEnd    = 0;
    int    nRunSeqStart   = 0;
    int    nRunSeqEnd     = 0;
    double dCoreRotStart  = 0.0;
    double dCoreRotEnd    = 0.0;
    bool   bIsFirst       = false;
    bool   bIsLast        = false;
    bool   bRotDescending = false;
};

struct SParallelIntegrateConfig
{
    std::string              sExecutablePath;     // Path to dtintegrate executable
    std::string              sOriginalHeaderPath; // Input header path (for logging)
    const Cimage_header*     poPreparedHeader = nullptr; // Header after optional -mergeheaders*
    const Cscan*             poScan           = nullptr; // Scan constructed from prepared header
    int                      nSeqStart        = 0;
    int                      nSeqEnd          = 0;
    int                      nNumImages       = 0;
    int                      nJobs            = 1;
    int                      nHalo            = -1; // <0 => auto-derive (default >= 8)
    int                      nPad3D           = 0;
    float                    fMosMul          = 1.0f;
    float                    fMosAdd          = 0.0f;
    float                    fFixedMosaicity  = -1.0f;
    bool                     bDeleteScratch   = true;
    bool                     bQuietChunks     = false; // Skip replaying worker logs to stdout
    int                      nImagesPerRefineBatch = 4;
    std::string              sOutputHeader;       // Final combined dtintegrate.head
    std::string              sOutputRef;          // Final merged dtintegrate.ref
    std::string              sOutputProfitRef;    // Final merged dtprofit.ref
    std::string              sDiagTsvPath;        // Optional halo-free batch diagnostic TSV output
    std::vector<std::string> vecForwardedArgs;    // Extra CLI options forwarded to each worker
};

struct SBatchRefineDiag
{
    int    nChunkIndex = 0;
    int    nSeq        = 0;
    double dSeqMid     = 0.0;
    double dA          = 0.0;
    double dB          = 0.0;
    double dC          = 0.0;
    double dAlp        = 0.0;
    double dBet        = 0.0;
    double dGam        = 0.0;
    double dRot1       = 0.0;
    double dRot2       = 0.0;
    double dRot3       = 0.0;
    double dMos        = 0.0;
    double dMosMod     = 0.0;
    double dTransX     = 0.0;
    double dTransY     = 0.0;
    double dDist       = 0.0;
    double dDetRotZ    = 0.0;
    double dDetRotX    = 0.0;
    double dDetRotY    = 0.0;
    double dSrcRot1    = 0.0;
    double dSrcRot2    = 0.0;
    double dRmsMM      = 0.0;
    double dRmsDeg     = 0.0;
    bool   bHasDetector = false;
};

struct SWorkerStageTiming
{
    int    nFramesRead     = 0;
    int    nRefineBatches  = 0;
    double dImageReadSec   = 0.0;
    double dPredictSortSec = 0.0;
    double dShoeboxSec     = 0.0;
    double dRefineSec      = 0.0;
    double dProfitSec      = 0.0;
    double dSetupOtherSec  = 0.0;
    double dTotalSec       = 0.0;
    bool   bParsed         = false;
};

struct SParallelIntegrateResult
{
    int    nStatus             = 0;
    int    nChunksRun          = 0;
    int    nHaloUsed           = 0;
    int    nMergedIntReflns    = 0;
    int    nMergedProfitReflns = 0;
    int    nCombinedDiagRows   = 0;
    double dWallSeconds        = 0.0;
    double dMergeSeconds       = 0.0;
    SWorkerStageTiming oAggTiming;
    std::string sWorkDir;
};

// Compute default overlap halo in frames (>= 8, or larger if mosaicity/pad demand it).
int nComputeDefaultHalo(const Cimage_header& oHeader,
                        const Cscan& oScan,
                        int nPad3D,
                        float fMosMul,
                        float fMosAdd,
                        float fFixedMosaicity,
                        int nNumImages);

// Partition [nSeqStart .. nSeqStart + (nNumImages - 1) * step] into <= nJobs chunks with nHalo overlap.
std::vector<SIntegrateChunk> vecBuildSweepChunks(const Cscan& oScan,
                                                 int nSeqStart,
                                                 int nNumImages,
                                                 int nJobs,
                                                 int nHalo);

// Return true if reflection rotation midpoint belongs to this chunk's core range [core_start, core_end).
// First chunk accepts <= core_end (no lower drop); last chunk accepts >= core_start (no upper drop).
bool bChunkOwnsRotation(const SIntegrateChunk& oChunk, double dRotMid);

// Return true if a refinement batch midpoint sequence falls inside this chunk's core range [core_start, core_end).
bool bChunkOwnsSeqMid(const SIntegrateChunk& oChunk, int nSeqStep, double dSeqMid);

// Parse crystal + detector/source refinement summary rows from a worker log.
std::vector<SBatchRefineDiag> vecParseWorkerRefineDiags(const std::string& sLogPath,
                                                        int nChunkIndex,
                                                        int nRunSeqStart,
                                                        int nSeqStep,
                                                        int nImagesPerRefineBatch);

// Parse stage timing summary block from a worker log.
SWorkerStageTiming oParseWorkerStageTiming(const std::string& sLogPath);

// Write halo-free batch diagnostics to a tab-separated file for plotting.
int nWriteDiagTsv(const std::string& sPath, const std::vector<SBatchRefineDiag>& vecDiags);

// Rewrite relative SCAN_TEMPLATE, FILENAME, and *_NONUNF_INFO paths against sBaseDir.
void vAbsolutizeHeaderPaths(Cimage_header& oHeader, const std::string& sBaseDir);

// Filter each chunk's reflection file by core fObsRotMid and merge in chunk order into sOutFile.
int nMergeChunkReflnFiles(const std::vector<std::string>& vecChunkFiles,
                          const std::vector<SIntegrateChunk>& vecChunks,
                          const std::string& sOutFile,
                          Cimage_header* poCombinedHeader,
                          int* pnTotalReflnsOut = nullptr);

// Combine refined crystal/detector metadata from chunk headers while preserving original scan paths.
int nCombineChunkHeaders(const Cimage_header& oOriginalHeader,
                         const std::vector<std::string>& vecChunkHeadFiles,
                         const std::vector<SIntegrateChunk>& vecChunks,
                         Cimage_header& oOutHeader);

// Execute chunk-parallel integration across up to nJobs concurrent worker processes.
int nRunParallelIntegrate(const SParallelIntegrateConfig& oConfig,
                          SParallelIntegrateResult* poResult = nullptr);

} // namespace integrate
} // namespace dtrek

#endif // DT_INTEGRATE_PARALLEL_H
