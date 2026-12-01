#include "EigerCodec.h"

#include <algorithm>
#include <cstring>

#ifdef DTREK_HAS_LZ4
#include <lz4.h>
#endif

namespace dtrek {
namespace eiger {

namespace {

inline uint16_t ReadLE16(const uint8_t* p)
{
    return static_cast<uint16_t>(p[0]) |
           (static_cast<uint16_t>(p[1]) << 8);
}

inline uint32_t ReadLE32(const uint8_t* p)
{
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

inline uint32_t ReadBE32(const uint8_t* p)
{
    return (static_cast<uint32_t>(p[0]) << 24) |
           (static_cast<uint32_t>(p[1]) << 16) |
           (static_cast<uint32_t>(p[2]) << 8) |
           static_cast<uint32_t>(p[3]);
}

inline uint64_t ReadBE64(const uint8_t* p)
{
    return (static_cast<uint64_t>(ReadBE32(p)) << 32) |
           static_cast<uint64_t>(ReadBE32(p + 4));
}

inline void WriteBE32(std::vector<uint8_t>& out, uint32_t v)
{
    out.push_back(static_cast<uint8_t>((v >> 24) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 16) & 0xFF));
    out.push_back(static_cast<uint8_t>((v >> 8) & 0xFF));
    out.push_back(static_cast<uint8_t>(v & 0xFF));
}

inline void WriteBE64(std::vector<uint8_t>& out, uint64_t v)
{
    WriteBE32(out, static_cast<uint32_t>((v >> 32) & 0xFFFFFFFFu));
    WriteBE32(out, static_cast<uint32_t>(v & 0xFFFFFFFFu));
}

// Built-in bounds-checked LZ4 block decoder (RFC / LZ4 block format spec).
bool DecompressLz4BlockBuiltin(const uint8_t* pSrc, size_t nSrcSize,
                               uint8_t* pDst, size_t nDstCapacity,
                               size_t& nOutSize)
{
    size_t srcPos = 0;
    size_t dstPos = 0;

    while (srcPos < nSrcSize)
    {
        uint8_t token = pSrc[srcPos++];

        // 1. Literals length
        size_t litLen = (token >> 4) & 0x0Fu;
        if (litLen == 15)
        {
            uint8_t extra = 0;
            do
            {
                if (srcPos >= nSrcSize)
                    return false;
                extra = pSrc[srcPos++];
                litLen += extra;
            } while (extra == 255);
        }

        if (srcPos + litLen > nSrcSize || dstPos + litLen > nDstCapacity)
            return false;

        if (litLen > 0)
        {
            std::memcpy(pDst + dstPos, pSrc + srcPos, litLen);
            srcPos += litLen;
            dstPos += litLen;
        }

        // End of block occurs right after the last literal sequence
        if (srcPos == nSrcSize)
            break;

        // 2. Match offset (2 bytes little-endian)
        if (srcPos + 2 > nSrcSize)
            return false;
        size_t offset = static_cast<size_t>(ReadLE16(pSrc + srcPos));
        srcPos += 2;
        if (offset == 0 || offset > dstPos)
            return false;

        // 3. Match length
        size_t matchLen = static_cast<size_t>(token & 0x0Fu) + 4;
        if ((token & 0x0Fu) == 15)
        {
            uint8_t extra = 0;
            do
            {
                if (srcPos >= nSrcSize)
                    return false;
                extra = pSrc[srcPos++];
                matchLen += extra;
            } while (extra == 255);
        }

        if (dstPos + matchLen > nDstCapacity)
            return false;

        // Byte-by-byte copy handles overlapping matches (e.g. offset == 1)
        size_t matchSrc = dstPos - offset;
        for (size_t k = 0; k < matchLen; ++k)
        {
            pDst[dstPos++] = pDst[matchSrc++];
        }
    }

    nOutSize = dstPos;
    return true;
}

// Fast 8x8 bit matrix transpose: given 8 input bytes in[0..7],
// out[bit] has bit r set iff ((in[r] >> bit) & 1) != 0.
inline void Transpose8x8Bits(const uint8_t in[8], uint8_t out[8])
{
    uint64_t x = 0;
    for (int i = 0; i < 8; ++i)
        x |= static_cast<uint64_t>(in[i]) << (8 * i);

    uint64_t t;
    t = (x ^ (x >> 7)) & 0x00AA00AA00AA00AAULL;
    x = x ^ t ^ (t << 7);
    t = (x ^ (x >> 14)) & 0x0000CCCC0000CCCCULL;
    x = x ^ t ^ (t << 14);
    t = (x ^ (x >> 28)) & 0x00000000F0F0F0F0ULL;
    x = x ^ t ^ (t << 28);

    for (int i = 0; i < 8; ++i)
        out[i] = static_cast<uint8_t>((x >> (8 * i)) & 0xFFu);
}

} // namespace

bool bDecompressLz4Block(const uint8_t* pSrc, size_t nSrcSize,
                         uint8_t* pDst, size_t nDstCapacity,
                         size_t& nOutSize)
{
    nOutSize = 0;
    if (!pSrc || !pDst)
        return false;
    if (nSrcSize == 0)
        return nDstCapacity == 0;

#ifdef DTREK_HAS_LZ4
    int rc = LZ4_decompress_safe(reinterpret_cast<const char*>(pSrc),
                                 reinterpret_cast<char*>(pDst),
                                 static_cast<int>(nSrcSize),
                                 static_cast<int>(nDstCapacity));
    if (rc < 0)
        return false;
    nOutSize = static_cast<size_t>(rc);
    return true;
#else
    return DecompressLz4BlockBuiltin(pSrc, nSrcSize, pDst, nDstCapacity, nOutSize);
#endif
}

bool bCompressLz4Block(const uint8_t* pSrc, size_t nSrcSize,
                       std::vector<uint8_t>& vecOut)
{
    vecOut.clear();
    if (!pSrc && nSrcSize > 0)
        return false;
    if (nSrcSize == 0)
        return true;

#ifdef DTREK_HAS_LZ4
    int bound = LZ4_compressBound(static_cast<int>(nSrcSize));
    if (bound <= 0)
        return false;
    vecOut.resize(static_cast<size_t>(bound));
    int rc = LZ4_compress_default(reinterpret_cast<const char*>(pSrc),
                                  reinterpret_cast<char*>(vecOut.data()),
                                  static_cast<int>(nSrcSize),
                                  bound);
    if (rc <= 0)
    {
        vecOut.clear();
        return false;
    }
    vecOut.resize(static_cast<size_t>(rc));
    return true;
#else
    // Valid LZ4 block encoder with simple run-length match finding (offset=1)
    // and literal sequences, ensuring real LZ4 decompression testing without liblz4.
    vecOut.reserve(nSrcSize + nSrcSize / 255 + 16);
    size_t pos = 0;
    size_t litStart = 0;

    while (pos < nSrcSize)
    {
        // Check for a run of identical bytes (match with offset 1) leaving >= 5 literal bytes at end
        size_t runLen = 0;
        if (pos > 0 && pos + 5 < nSrcSize)
        {
            uint8_t prev = pSrc[pos - 1];
            while (pos + runLen + 5 < nSrcSize && pSrc[pos + runLen] == prev)
                ++runLen;
        }

        if (runLen >= 4)
        {
            size_t litLen = pos - litStart;
            size_t matchExtra = runLen - 4;
            uint8_t token = static_cast<uint8_t>(
                (std::min<size_t>(litLen, 15) << 4) |
                std::min<size_t>(matchExtra, 15));
            vecOut.push_back(token);

            if (litLen >= 15)
            {
                size_t rem = litLen - 15;
                while (rem >= 255)
                {
                    vecOut.push_back(255);
                    rem -= 255;
                }
                vecOut.push_back(static_cast<uint8_t>(rem));
            }
            if (litLen > 0)
                vecOut.insert(vecOut.end(), pSrc + litStart, pSrc + litStart + litLen);

            // Offset = 1 (little-endian)
            vecOut.push_back(1);
            vecOut.push_back(0);

            if (matchExtra >= 15)
            {
                size_t rem = matchExtra - 15;
                while (rem >= 255)
                {
                    vecOut.push_back(255);
                    rem -= 255;
                }
                vecOut.push_back(static_cast<uint8_t>(rem));
            }

            pos += runLen;
            litStart = pos;
        }
        else
        {
            ++pos;
        }
    }

    // Final literal-only sequence
    size_t litLen = nSrcSize - litStart;
    uint8_t token = static_cast<uint8_t>(std::min<size_t>(litLen, 15) << 4);
    vecOut.push_back(token);
    if (litLen >= 15)
    {
        size_t rem = litLen - 15;
        while (rem >= 255)
        {
            vecOut.push_back(255);
            rem -= 255;
        }
        vecOut.push_back(static_cast<uint8_t>(rem));
    }
    if (litLen > 0)
        vecOut.insert(vecOut.end(), pSrc + litStart, pSrc + nSrcSize);

    return true;
#endif
}

bool bBitShuffle(const uint8_t* pSrc, uint8_t* pDst,
                 size_t nElements, size_t nElemSize)
{
    if (!pSrc || !pDst || (nElemSize != 1 && nElemSize != 2 && nElemSize != 4 && nElemSize != 8))
        return false;

    const size_t nGroups = nElements / 8;
    const size_t nAligned = nGroups * 8;
    const size_t nTailBytes = (nElements - nAligned) * nElemSize;

    // For each byte lane k in 0..elemSize-1 and each 8-element group g in 0..nGroups-1:
    // gather byte k of elements [8g .. 8g+7], 8x8 bit-transpose, and scatter into
    // bit-planes [8k .. 8k+7] at byte offset g.
    for (size_t k = 0; k < nElemSize; ++k)
    {
        for (size_t g = 0; g < nGroups; ++g)
        {
            uint8_t in[8];
            const size_t baseElem = g * 8;
            for (size_t r = 0; r < 8; ++r)
                in[r] = pSrc[(baseElem + r) * nElemSize + k];

            uint8_t out[8];
            Transpose8x8Bits(in, out);

            for (size_t bit = 0; bit < 8; ++bit)
            {
                const size_t plane = k * 8 + bit;
                pDst[plane * nGroups + g] = out[bit];
            }
        }
    }

    if (nTailBytes > 0)
        std::memcpy(pDst + nAligned * nElemSize, pSrc + nAligned * nElemSize, nTailBytes);

    return true;
}

bool bBitUnshuffle(const uint8_t* pSrc, uint8_t* pDst,
                   size_t nElements, size_t nElemSize)
{
    if (!pSrc || !pDst || (nElemSize != 1 && nElemSize != 2 && nElemSize != 4 && nElemSize != 8))
        return false;

    const size_t nGroups = nElements / 8;
    const size_t nAligned = nGroups * 8;
    const size_t nTailBytes = (nElements - nAligned) * nElemSize;

    for (size_t k = 0; k < nElemSize; ++k)
    {
        for (size_t g = 0; g < nGroups; ++g)
        {
            uint8_t in[8];
            for (size_t bit = 0; bit < 8; ++bit)
            {
                const size_t plane = k * 8 + bit;
                in[bit] = pSrc[plane * nGroups + g];
            }

            uint8_t out[8];
            Transpose8x8Bits(in, out);

            const size_t baseElem = g * 8;
            for (size_t r = 0; r < 8; ++r)
                pDst[(baseElem + r) * nElemSize + k] = out[r];
        }
    }

    if (nTailBytes > 0)
        std::memcpy(pDst + nAligned * nElemSize, pSrc + nAligned * nElemSize, nTailBytes);

    return true;
}

bool bDecompressBitshuffleLz4(const uint8_t* pSrc, size_t nSrcSize,
                              uint8_t* pDst, size_t nElements,
                              size_t nElemSize)
{
    if (!pSrc || !pDst || nSrcSize < 12 || nElemSize == 0)
        return false;

    const uint64_t expectedBytes = static_cast<uint64_t>(nElements) * static_cast<uint64_t>(nElemSize);
    const uint64_t totalBytes = ReadBE64(pSrc);
    uint32_t blockBytes = ReadBE32(pSrc + 8);
    if (totalBytes != expectedBytes)
        return false;

    if (blockBytes == 0)
        blockBytes = 8192;

    size_t blockElems = static_cast<size_t>(blockBytes) / nElemSize;
    blockElems = (blockElems / 8) * 8;
    if (blockElems == 0)
        blockElems = 8;

    size_t srcPos = 12;
    size_t elemPos = 0;
    std::vector<uint8_t> tmpShuffled(blockElems * nElemSize);

    // Full blocks of blockElems elements
    while (elemPos + blockElems <= nElements)
    {
        if (srcPos + 4 > nSrcSize)
            return false;
        uint32_t compLen = ReadBE32(pSrc + srcPos);
        srcPos += 4;
        if (srcPos + compLen > nSrcSize)
            return false;

        const size_t uncompBlockBytes = blockElems * nElemSize;
        size_t got = 0;
        if (!bDecompressLz4Block(pSrc + srcPos, compLen,
                                 tmpShuffled.data(), uncompBlockBytes, got) ||
            got != uncompBlockBytes)
        {
            return false;
        }
        srcPos += compLen;

        if (!bBitUnshuffle(tmpShuffled.data(), pDst + elemPos * nElemSize,
                           blockElems, nElemSize))
        {
            return false;
        }
        elemPos += blockElems;
    }

    // Partial aligned remainder block (multiple of 8 elements)
    const size_t remElems = nElements - elemPos;
    const size_t remAligned = (remElems / 8) * 8;
    if (remAligned > 0)
    {
        if (srcPos + 4 > nSrcSize)
            return false;
        uint32_t compLen = ReadBE32(pSrc + srcPos);
        srcPos += 4;
        if (srcPos + compLen > nSrcSize)
            return false;

        const size_t uncompRemBytes = remAligned * nElemSize;
        tmpShuffled.resize(uncompRemBytes);
        size_t got = 0;
        if (!bDecompressLz4Block(pSrc + srcPos, compLen,
                                 tmpShuffled.data(), uncompRemBytes, got) ||
            got != uncompRemBytes)
        {
            return false;
        }
        srcPos += compLen;

        if (!bBitUnshuffle(tmpShuffled.data(), pDst + elemPos * nElemSize,
                           remAligned, nElemSize))
        {
            return false;
        }
        elemPos += remAligned;
    }

    // Unaligned tail (< 8 elements) stored uncompressed and unshuffled
    const size_t tailBytes = (nElements - elemPos) * nElemSize;
    if (tailBytes > 0)
    {
        if (srcPos + tailBytes > nSrcSize)
            return false;
        std::memcpy(pDst + elemPos * nElemSize, pSrc + srcPos, tailBytes);
        srcPos += tailBytes;
    }

    return true;
}

bool bCompressBitshuffleLz4(const uint8_t* pSrc, size_t nElements,
                            size_t nElemSize,
                            std::vector<uint8_t>& vecOut,
                            size_t nBlockElems)
{
    vecOut.clear();
    if (!pSrc || nElemSize == 0)
        return false;

    if (nBlockElems == 0)
        nBlockElems = 8192 / nElemSize;
    nBlockElems = (nBlockElems / 8) * 8;
    if (nBlockElems == 0)
        nBlockElems = 8;

    const uint64_t totalBytes = static_cast<uint64_t>(nElements) * static_cast<uint64_t>(nElemSize);
    const uint32_t blockBytes = static_cast<uint32_t>(nBlockElems * nElemSize);

    WriteBE64(vecOut, totalBytes);
    WriteBE32(vecOut, blockBytes);

    std::vector<uint8_t> shuffled(blockBytes);
    std::vector<uint8_t> comp;

    size_t elemPos = 0;
    while (elemPos + nBlockElems <= nElements)
    {
        if (!bBitShuffle(pSrc + elemPos * nElemSize, shuffled.data(),
                         nBlockElems, nElemSize))
            return false;
        if (!bCompressLz4Block(shuffled.data(), blockBytes, comp))
            return false;
        WriteBE32(vecOut, static_cast<uint32_t>(comp.size()));
        vecOut.insert(vecOut.end(), comp.begin(), comp.end());
        elemPos += nBlockElems;
    }

    const size_t remElems = nElements - elemPos;
    const size_t remAligned = (remElems / 8) * 8;
    if (remAligned > 0)
    {
        const size_t remBytes = remAligned * nElemSize;
        shuffled.resize(remBytes);
        if (!bBitShuffle(pSrc + elemPos * nElemSize, shuffled.data(),
                         remAligned, nElemSize))
            return false;
        if (!bCompressLz4Block(shuffled.data(), remBytes, comp))
            return false;
        WriteBE32(vecOut, static_cast<uint32_t>(comp.size()));
        vecOut.insert(vecOut.end(), comp.begin(), comp.end());
        elemPos += remAligned;
    }

    const size_t tailBytes = (nElements - elemPos) * nElemSize;
    if (tailBytes > 0)
    {
        vecOut.insert(vecOut.end(),
                      pSrc + elemPos * nElemSize,
                      pSrc + elemPos * nElemSize + tailBytes);
    }

    return true;
}

bool bDecompressHdf5Lz4(const uint8_t* pSrc, size_t nSrcSize,
                        uint8_t* pDst, size_t nDstSize)
{
    if (!pSrc || !pDst || nSrcSize < 12)
        return false;

    const uint64_t totalBytes = ReadBE64(pSrc);
    uint32_t blockBytes = ReadBE32(pSrc + 8);
    if (totalBytes != static_cast<uint64_t>(nDstSize))
        return false;
    if (blockBytes == 0)
        blockBytes = static_cast<uint32_t>(nDstSize);

    size_t srcPos = 12;
    size_t dstPos = 0;

    while (dstPos < nDstSize)
    {
        if (srcPos + 4 > nSrcSize)
            return false;
        uint32_t compLen = ReadBE32(pSrc + srcPos);
        srcPos += 4;
        if (srcPos + compLen > nSrcSize)
            return false;

        const size_t expected = std::min<size_t>(blockBytes, nDstSize - dstPos);
        if (compLen == expected)
        {
            // HDF5 LZ4 filter stores incompressible blocks uncompressed
            std::memcpy(pDst + dstPos, pSrc + srcPos, expected);
        }
        else
        {
            size_t got = 0;
            if (!bDecompressLz4Block(pSrc + srcPos, compLen,
                                     pDst + dstPos, expected, got) ||
                got != expected)
            {
                return false;
            }
        }
        srcPos += compLen;
        dstPos += expected;
    }

    return true;
}

bool bDecodeEigerPayload(const std::string& sEncoding,
                         const std::string& sDtype,
                         const uint8_t* pPayload, size_t nPayloadSize,
                         size_t nElements,
                         std::vector<int32_t>& vecOutPixels,
                         const std::vector<uint32_t>* pvecPixelMask,
                         std::string* psError)
{
    auto setErr = [&](const std::string& msg) {
        if (psError)
            *psError = msg;
        return false;
    };

    if (!pPayload && nPayloadSize > 0)
        return setErr("Null payload pointer");

    size_t elemSize = 0;
    bool isUint16 = false;
    bool isUint32 = false;
    bool isInt32 = false;
    if (sDtype == "uint16" || sDtype == "<u2")
    {
        elemSize = 2;
        isUint16 = true;
    }
    else if (sDtype == "uint32" || sDtype == "<u4")
    {
        elemSize = 4;
        isUint32 = true;
    }
    else if (sDtype == "int32" || sDtype == "<i4")
    {
        elemSize = 4;
        isInt32 = true;
    }
    else
    {
        return setErr("Unsupported Eiger pixel dtype: " + sDtype);
    }

    const size_t rawBytes = nElements * elemSize;
    std::vector<uint8_t> raw(rawBytes);

    if (sEncoding == "bs32-lz4<" || sEncoding == "bs16-lz4<" || sEncoding == "bs-lz4<")
    {
        if (!bDecompressBitshuffleLz4(pPayload, nPayloadSize, raw.data(), nElements, elemSize))
            return setErr("Bitshuffle-LZ4 decompression failed for encoding: " + sEncoding);
    }
    else if (sEncoding == "lz4<")
    {
        // Eiger ZMQ uses raw LZ4 block; also allow HDF5 32004 framed LZ4 as fallback
        size_t got = 0;
        bool ok = bDecompressLz4Block(pPayload, nPayloadSize, raw.data(), rawBytes, got) &&
                  (got == rawBytes);
        if (!ok)
        {
            ok = bDecompressHdf5Lz4(pPayload, nPayloadSize, raw.data(), rawBytes);
        }
        if (!ok)
            return setErr("LZ4 decompression failed");
    }
    else if (sEncoding.empty() || sEncoding == "<" || sEncoding == "none" || sEncoding == "raw")
    {
        if (nPayloadSize < rawBytes)
            return setErr("Raw payload truncated");
        std::memcpy(raw.data(), pPayload, rawBytes);
    }
    else
    {
        return setErr("Unsupported Eiger payload encoding: " + sEncoding);
    }

    vecOutPixels.resize(nElements);
    const bool hasMask = (pvecPixelMask != nullptr && pvecPixelMask->size() == nElements);

    if (isUint16)
    {
        for (size_t i = 0; i < nElements; ++i)
        {
            uint16_t v = ReadLE16(raw.data() + i * 2);
            if ((hasMask && (*pvecPixelMask)[i] != 0) || v == 0xFFFFu)
                vecOutPixels[i] = -1;
            else
                vecOutPixels[i] = static_cast<int32_t>(v);
        }
    }
    else if (isUint32)
    {
        for (size_t i = 0; i < nElements; ++i)
        {
            uint32_t v = ReadLE32(raw.data() + i * 4);
            if ((hasMask && (*pvecPixelMask)[i] != 0) || v == 0xFFFFFFFFu)
                vecOutPixels[i] = -1;
            else if (v > 0x7FFFFFFFu)
                vecOutPixels[i] = 0x7FFFFFFF;
            else
                vecOutPixels[i] = static_cast<int32_t>(v);
        }
    }
    else if (isInt32)
    {
        for (size_t i = 0; i < nElements; ++i)
        {
            int32_t v = static_cast<int32_t>(ReadLE32(raw.data() + i * 4));
            if (hasMask && (*pvecPixelMask)[i] != 0)
                vecOutPixels[i] = -1;
            else
                vecOutPixels[i] = v;
        }
    }

    return true;
}

} // namespace eiger
} // namespace dtrek
