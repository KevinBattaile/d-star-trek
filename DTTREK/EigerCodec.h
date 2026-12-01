#ifndef DT_EIGER_CODEC_H
#define DT_EIGER_CODEC_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace dtrek {
namespace eiger {

// Decompress a single raw LZ4 block. Uses liblz4 if DTREK_HAS_LZ4 is defined,
// otherwise falls back to a built-in bounds-checked C++17 LZ4 block decoder.
bool bDecompressLz4Block(const uint8_t* pSrc, size_t nSrcSize,
                         uint8_t* pDst, size_t nDstCapacity,
                         size_t& nOutSize);

// Compress a single raw LZ4 block (uses liblz4 if DTREK_HAS_LZ4, else a valid
// literal/RLE LZ4 block encoder suitable for tests and serialization).
bool bCompressLz4Block(const uint8_t* pSrc, size_t nSrcSize,
                       std::vector<uint8_t>& vecOut);

// Bitshuffle bit-transposition (elemSize must be 2 or 4).
// Handles arbitrary nElements (trailing nElements % 8 elements are copied verbatim).
bool bBitUnshuffle(const uint8_t* pSrc, uint8_t* pDst,
                   size_t nElements, size_t nElemSize);
bool bBitShuffle(const uint8_t* pSrc, uint8_t* pDst,
                 size_t nElements, size_t nElemSize);

// HDF5 filter 32008 / Eiger Simplon Bitshuffle-LZ4 (bs16-lz4<, bs32-lz4<)
// Wire format: [8B BE total_bytes][4B BE block_bytes]([4B BE comp_len][lz4_block])*[tail]
bool bDecompressBitshuffleLz4(const uint8_t* pSrc, size_t nSrcSize,
                              uint8_t* pDst, size_t nElements,
                              size_t nElemSize);

bool bCompressBitshuffleLz4(const uint8_t* pSrc, size_t nElements,
                            size_t nElemSize,
                            std::vector<uint8_t>& vecOut,
                            size_t nBlockElems = 0);

// HDF5 filter 32004 framed LZ4:
// Wire format: [8B BE total_bytes][4B BE block_bytes]([4B BE comp_len][lz4_block])*
bool bDecompressHdf5Lz4(const uint8_t* pSrc, size_t nSrcSize,
                        uint8_t* pDst, size_t nDstSize);

// Decode an Eiger frame payload ("bs32-lz4<", "bs16-lz4<", "lz4<", "<", "none", "")
// with dtype ("uint16", "uint32", "int32") into d*TREK int32_t pixels, applying
// overflow sentinel masking (0xFFFF / 0xFFFFFFFF) and optional pixel_mask.
bool bDecodeEigerPayload(const std::string& sEncoding,
                         const std::string& sDtype,
                         const uint8_t* pPayload, size_t nPayloadSize,
                         size_t nElements,
                         std::vector<int32_t>& vecOutPixels,
                         const std::vector<uint32_t>* pvecPixelMask = nullptr,
                         std::string* psError = nullptr);

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_CODEC_H
