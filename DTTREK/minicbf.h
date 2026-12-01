#ifndef DT_MINICBF_H
#define DT_MINICBF_H

#include <cstddef>
#include <cstdint>
#include <vector>
#include "Cstring.h"

class Cimage_header;

// Pure in-memory byte-offset (x-CBF_BYTE_OFFSET) codec helpers
int nMiniCBFDecodeByteOffset(const uint8_t* pSrc, size_t nSrcSize,
                             int32_t* pnDst, size_t nElements);

std::vector<uint8_t> vecMiniCBFEncodeByteOffset(const int32_t* pnSrc,
                                                size_t nElements);

// Detect whether a buffer / file is a Dectris miniCBF image
bool bIsMiniCBFFile(const Cstring& rsFilename);

// Read miniCBF header (from already-opened dskio LUN or directly via rsFilename)
// and populate a d*TREK Cimage_header. Returns 0 on success.
int nReadMiniCBFHeader(const int* pnFile, const Cstring& rsFilename,
                       const char* pcInitialBuffer, Cimage_header* poHeader);

// Read and decompress miniCBF pixel data into pvData (int32_t when DATA_TYPE is
// "long int", or RAXIS-encoded uint16_t when DATA_TYPE is "unsigned short int").
// Returns 0 on success.
int nReadMiniCBFData(const Cstring& rsFilename, void* pvData,
                     Cimage_header* poHeader);

#endif // DT_MINICBF_H
