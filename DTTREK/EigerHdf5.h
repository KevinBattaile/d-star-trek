#ifndef DT_EIGER_HDF5_H
#define DT_EIGER_HDF5_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "EigerMetadata.h"

class Cimage;
class Cimage_header;

namespace dtrek {
namespace eiger {

// Returns true if path looks like an Eiger HDF5 master file or "master.h5:frame" spec
bool bIsEigerHdf5Path(const std::string& sPathSpec);

// Parse "path/to/foo_master.h5:42" into masterPath="path/to/foo_master.h5", frameIndex=42.
// If no ":<index>" suffix is present, frameIndex defaults to 0.
bool bParseEigerFrameSpec(const std::string& sPathSpec,
                          std::string& sMasterPath,
                          size_t& nFrameIndex);

// Reader for Dectris Eiger *_master.h5 datasets.
// Caches open HDF5 file and external data_* dataset handles across sequential frame reads.
class CEigerHdf5Reader
{
public:
    CEigerHdf5Reader();
    ~CEigerHdf5Reader();

    CEigerHdf5Reader(const CEigerHdf5Reader&) = delete;
    CEigerHdf5Reader& operator=(const CEigerHdf5Reader&) = delete;

    static bool bIsCompiledWithHdf5();

    bool bOpen(const std::string& sMasterPath);
    void vClose();

    bool bIsOpen() const;
    size_t nGetNumFrames() const;
    const CEigerMetadata& oGetMetadata() const { return m_oMeta; }
    const std::string& sGetLastError() const { return m_sLastError; }

    // Populate a Cimage_header for the given 0-based frame index without reading pixels.
    int nReadHeader(size_t nFrameIndex, Cimage_header& oHeader) const;

    // Read and decompress a 0-based frame index into Cimage (int32_t eImage_I4).
    int nReadFrame(size_t nFrameIndex, Cimage& oImage);

private:
    struct Impl;
    std::unique_ptr<Impl> m_poImpl;
    CEigerMetadata m_oMeta;
    std::string m_sLastError;
};

// Convenience cached reader for Cimage::nRead("..._master.h5[:frame]") so
// sequential frame reads reuse the open HDF5 master + data_* handles.
int nReadEigerHdf5Header(const std::string& sPathSpec, Cimage_header& oHeader);
int nReadEigerHdf5Frame(const std::string& sPathSpec, Cimage& oImage);
void vClearEigerHdf5Cache();

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_HDF5_H
