// Portable SIMD-accelerated functions for kd-fastp / fastp.
// Supports native ARM64 NEON, baseline x86-64 SSE2, optional Google Highway
// (-DFASTP_USE_HIGHWAY), and portable scalar fallback with zero x86-only flags.

#include "simd.h"

#ifdef FASTP_USE_HIGHWAY

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "src/simd.cpp"
#include <hwy/foreach_target.h>  // IWYU pragma: keep
#include <hwy/highway.h>

HWY_BEFORE_NAMESPACE();
namespace fastp_simd {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

#if !defined(HWY_MAJOR) || HWY_MAJOR < 1 || (HWY_MAJOR == 1 && HWY_MINOR < 1)
template <class V>
HWY_API hn::VFromD<hn::Repartition<hwy::MakeWide<hn::TFromV<V>>, hn::DFromV<V>>>
SumsOf2Fallback(V v) {
    using T = hn::TFromV<V>;
    using TW = hwy::MakeWide<T>;
    using D = hn::DFromV<V>;
    using DW = hn::Repartition<TW, D>;
    const D d;
    const DW dw;
    const size_t N = hn::Lanes(d);
    HWY_ALIGN T buf[hn::MaxLanes(d)];
    hn::Store(v, d, buf);
    HWY_ALIGN TW wbuf[hn::MaxLanes(dw)];
    for (size_t i = 0; i < N / 2; ++i) {
        wbuf[i] = static_cast<TW>(buf[2 * i]) + static_cast<TW>(buf[2 * i + 1]);
    }
    return hn::Load(dw, wbuf);
}
#define SumsOf2 SumsOf2Fallback
#else
using hn::SumsOf2;
#endif

#if !defined(HWY_MAJOR) || (HWY_MAJOR == 0) || \
    (HWY_MAJOR == 1 && HWY_MINOR == 0 && (!defined(HWY_PATCH) || HWY_PATCH < 5))
template <class D, class V>
HWY_API hn::TFromD<D> ReduceSumFallback(D d, V v) {
    return hn::GetLane(hn::SumOfLanes(d, v));
}
#define ReduceSum ReduceSumFallback
#else
using hn::ReduceSum;
#endif

void CountQualityMetricsImpl(const char* qualstr, const char* seqstr, int len,
                             char qualThreshold, int& lowQualNum, int& nBaseNum,
                             int& totalQual) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);
    const auto vThresh = hn::Set(d, static_cast<uint8_t>(qualThreshold));
    const auto vN = hn::Set(d, static_cast<uint8_t>('N'));
    const auto v33 = hn::Set(d, static_cast<uint8_t>(33));

    int lowQual = 0;
    int nBase = 0;
    int qualSum = 0;
    int i = 0;
    const int blockSize = 255 * N;

    for (int blockStart = 0; blockStart < len; blockStart += blockSize) {
        int blockEnd = blockStart + blockSize;
        if (blockEnd > len) blockEnd = len;

        const hn::ScalableTag<uint16_t> d16;
        auto vQualSum16 = hn::Zero(d16);

        for (i = blockStart; i + N <= blockEnd; i += N) {
            const auto vQual = hn::LoadU(d, reinterpret_cast<const uint8_t*>(qualstr + i));
            const auto vSeq = hn::LoadU(d, reinterpret_cast<const uint8_t*>(seqstr + i));
            lowQual += hn::CountTrue(d, hn::Lt(vQual, vThresh));
            nBase += hn::CountTrue(d, hn::Eq(vSeq, vN));
            vQualSum16 = hn::Add(vQualSum16, SumsOf2(hn::Sub(vQual, v33)));
        }

        const hn::ScalableTag<uint32_t> d32;
        qualSum += static_cast<int>(ReduceSum(d32, SumsOf2(vQualSum16)));
    }

    for (; i < len; i++) {
        uint8_t qual = static_cast<uint8_t>(qualstr[i]);
        qualSum += qual - 33;
        if (qual < static_cast<uint8_t>(qualThreshold)) lowQual++;
        if (seqstr[i] == 'N') nBase++;
    }

    lowQualNum = lowQual;
    nBaseNum = nBase;
    totalQual = qualSum;
}

void ReverseComplementImpl(const char* src, char* dst, int len) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);
    HWY_ALIGN static const uint8_t kComplement[16] = {
        'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
        'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
    };
    const auto table = hn::LoadDup128(d, kComplement);
    const auto vMask = hn::Set(d, static_cast<uint8_t>(0x0F));

    int i = 0;
    for (; i + N <= len; i += N) {
        const auto v = hn::LoadU(d, reinterpret_cast<const uint8_t*>(src + i));
        const auto comp = hn::TableLookupBytes(table, hn::And(v, vMask));
        const auto revComp = hn::Reverse(d, comp);
        hn::StoreU(revComp, d, reinterpret_cast<uint8_t*>(dst + len - i - N));
    }
    for (; i < len; i++) {
        char comp;
        switch (src[i]) {
            case 'A': case 'a': comp = 'T'; break;
            case 'T': case 't': comp = 'A'; break;
            case 'C': case 'c': comp = 'G'; break;
            case 'G': case 'g': comp = 'C'; break;
            default: comp = 'N'; break;
        }
        dst[len - 1 - i] = comp;
    }
}

int CountAdjacentDiffsImpl(const char* data, int len) {
    if (len <= 1) return 0;
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);
    int diff = 0;
    int i = 0;
    for (; i + N < len; i += N) {
        const auto v1 = hn::LoadU(d, reinterpret_cast<const uint8_t*>(data + i));
        const auto v2 = hn::LoadU(d, reinterpret_cast<const uint8_t*>(data + i + 1));
        diff += hn::CountTrue(d, hn::Ne(v1, v2));
    }
    for (; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

int CountMismatchesImpl(const char* a, const char* b, int len) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);
    int diff = 0;
    int i = 0;
    for (; i + N <= len; i += N) {
        const auto va = hn::LoadU(d, reinterpret_cast<const uint8_t*>(a + i));
        const auto vb = hn::LoadU(d, reinterpret_cast<const uint8_t*>(b + i));
        diff += hn::CountTrue(d, hn::Ne(va, vb));
    }
    for (; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

int CountMismatchesBoundedImpl(const char* a, const char* b, int len, int limit) {
    const hn::ScalableTag<uint8_t> d;
    const int N = hn::Lanes(d);
    int diff = 0;
    int i = 0;
    for (; i + N <= len; i += N) {
        const auto va = hn::LoadU(d, reinterpret_cast<const uint8_t*>(a + i));
        const auto vb = hn::LoadU(d, reinterpret_cast<const uint8_t*>(b + i));
        diff += hn::CountTrue(d, hn::Ne(va, vb));
        if (diff > limit) return diff;
    }
    for (; i < len; i++) {
        if (a[i] != b[i]) {
            diff++;
            if (diff > limit) return diff;
        }
    }
    return diff;
}

}  // namespace HWY_NAMESPACE
}  // namespace fastp_simd
HWY_AFTER_NAMESPACE();

#endif  // FASTP_USE_HIGHWAY

#if !defined(FASTP_USE_HIGHWAY) || HWY_ONCE

#include <cstdio>
#include <cstring>
#include <cstdint>

#if !defined(FASTP_USE_HIGHWAY) && (defined(__ARM_NEON) || defined(__aarch64__))
#include <arm_neon.h>
#define KD_FASTP_SIMD_NEON 1
#elif !defined(FASTP_USE_HIGHWAY) && (defined(__SSE2__) || defined(__x86_64__))
#include <emmintrin.h>
#define KD_FASTP_SIMD_SSE2 1
#endif

namespace fastp_simd {

#ifdef FASTP_USE_HIGHWAY

HWY_EXPORT(CountQualityMetricsImpl);
HWY_EXPORT(ReverseComplementImpl);
HWY_EXPORT(CountAdjacentDiffsImpl);
HWY_EXPORT(CountMismatchesImpl);
HWY_EXPORT(CountMismatchesBoundedImpl);

const char* simdBackendName() {
    return "Google Highway";
}

void countQualityMetrics(const char* qualstr, const char* seqstr, int len,
                         char qualThreshold, int& lowQualNum, int& nBaseNum,
                         int& totalQual) {
    HWY_DYNAMIC_DISPATCH(CountQualityMetricsImpl)(qualstr, seqstr, len,
                                                   qualThreshold, lowQualNum,
                                                   nBaseNum, totalQual);
}

void reverseComplement(const char* src, char* dst, int len) {
    HWY_DYNAMIC_DISPATCH(ReverseComplementImpl)(src, dst, len);
}

int countAdjacentDiffs(const char* data, int len) {
    return HWY_DYNAMIC_DISPATCH(CountAdjacentDiffsImpl)(data, len);
}

int countMismatches(const char* a, const char* b, int len) {
    return HWY_DYNAMIC_DISPATCH(CountMismatchesImpl)(a, b, len);
}

int countMismatchesBounded(const char* a, const char* b, int len, int limit) {
    return HWY_DYNAMIC_DISPATCH(CountMismatchesBoundedImpl)(a, b, len, limit);
}

#elif defined(KD_FASTP_SIMD_NEON)

const char* simdBackendName() {
    return "ARM64 NEON";
}

void countQualityMetrics(const char* qualstr, const char* seqstr, int len,
                         char qualThreshold, int& lowQualNum, int& nBaseNum,
                         int& totalQual) {
    const uint8x16_t vThresh = vdupq_n_u8(static_cast<uint8_t>(qualThreshold));
    const uint8x16_t vN = vdupq_n_u8(static_cast<uint8_t>('N'));
    const uint8x16_t v33 = vdupq_n_u8(33);

    int lowQual = 0;
    int nBase = 0;
    int qualSum = 0;
    int i = 0;
    // Up to 255 vectors per block avoids uint8_t lane overflow (low/N counts)
    // and uint16_t lane overflow (pairwise sums of uint8_t <= 255*510? Wait:
    // use 127 vectors per block so pairwise sum <= 127 * 510 = 64770 < 65535).
    const int blockSize = 127 * 16;

    for (int blockStart = 0; blockStart < len; blockStart += blockSize) {
        int blockEnd = blockStart + blockSize;
        if (blockEnd > len) blockEnd = len;

        uint8x16_t vLowAcc = vdupq_n_u8(0);
        uint8x16_t vNAcc = vdupq_n_u8(0);
        uint16x8_t vQualSum16 = vdupq_n_u16(0);

        for (i = blockStart; i + 16 <= blockEnd; i += 16) {
            const uint8x16_t vQual = vld1q_u8(reinterpret_cast<const uint8_t*>(qualstr + i));
            const uint8x16_t vSeq = vld1q_u8(reinterpret_cast<const uint8_t*>(seqstr + i));

            // Mask lanes are 0xFF (-1 in mod-256 arithmetic) when true, so subtracting adds +1.
            vLowAcc = vsubq_u8(vLowAcc, vcltq_u8(vQual, vThresh));
            vNAcc = vsubq_u8(vNAcc, vceqq_u8(vSeq, vN));

            const uint8x16_t vQualAdj = vsubq_u8(vQual, v33);
            vQualSum16 = vpadalq_u8(vQualSum16, vQualAdj);
        }

        lowQual += static_cast<int>(vaddlvq_u8(vLowAcc));
        nBase += static_cast<int>(vaddlvq_u8(vNAcc));
        qualSum += static_cast<int>(vaddlvq_u16(vQualSum16));
    }

    for (; i < len; i++) {
        uint8_t qual = static_cast<uint8_t>(qualstr[i]);
        qualSum += static_cast<int>(qual) - 33;
        if (qual < static_cast<uint8_t>(qualThreshold)) lowQual++;
        if (seqstr[i] == 'N') nBase++;
    }

    lowQualNum = lowQual;
    nBaseNum = nBase;
    totalQual = qualSum;
}

void reverseComplement(const char* src, char* dst, int len) {
    // Complement via single 16-byte NEON table lookup on ASCII low nibble:
    // A/a=1->T, C/c=3->G, T/t=4->A, G/g=7->C, all other nibbles->N.
    alignas(16) static const uint8_t kComplement[16] = {
        'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
        'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
    };
    const uint8x16_t table = vld1q_u8(kComplement);
    const uint8x16_t vMask = vdupq_n_u8(0x0F);

    int i = 0;
    for (; i + 16 <= len; i += 16) {
        const uint8x16_t v = vld1q_u8(reinterpret_cast<const uint8_t*>(src + i));
        const uint8x16_t comp = vqtbl1q_u8(table, vandq_u8(v, vMask));
        const uint8x16_t rev64 = vrev64q_u8(comp);
        const uint8x16_t revComp = vextq_u8(rev64, rev64, 8);
        vst1q_u8(reinterpret_cast<uint8_t*>(dst + len - i - 16), revComp);
    }

    for (; i < len; i++) {
        char comp;
        switch (src[i]) {
            case 'A': case 'a': comp = 'T'; break;
            case 'T': case 't': comp = 'A'; break;
            case 'C': case 'c': comp = 'G'; break;
            case 'G': case 'g': comp = 'C'; break;
            default: comp = 'N'; break;
        }
        dst[len - 1 - i] = comp;
    }
}

int countAdjacentDiffs(const char* data, int len) {
    if (len <= 1) return 0;

    int diff = 0;
    int i = 0;
    const int limit = len - 1;
    const int blockSize = 255 * 16;

    for (int blockStart = 0; blockStart < limit; blockStart += blockSize) {
        int blockEnd = blockStart + blockSize;
        if (blockEnd > limit) blockEnd = limit;

        uint8x16_t vDiffAcc = vdupq_n_u8(0);
        for (i = blockStart; i + 16 <= blockEnd; i += 16) {
            const uint8x16_t v1 = vld1q_u8(reinterpret_cast<const uint8_t*>(data + i));
            const uint8x16_t v2 = vld1q_u8(reinterpret_cast<const uint8_t*>(data + i + 1));
            const uint8x16_t maskNe = vmvnq_u8(vceqq_u8(v1, v2));
            vDiffAcc = vsubq_u8(vDiffAcc, maskNe);
        }
        diff += static_cast<int>(vaddlvq_u8(vDiffAcc));
    }

    for (; i < limit; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

int countMismatches(const char* a, const char* b, int len) {
    int diff = 0;
    int i = 0;
    const int blockSize = 255 * 16;

    for (int blockStart = 0; blockStart < len; blockStart += blockSize) {
        int blockEnd = blockStart + blockSize;
        if (blockEnd > len) blockEnd = len;

        uint8x16_t vDiffAcc = vdupq_n_u8(0);
        for (i = blockStart; i + 16 <= blockEnd; i += 16) {
            const uint8x16_t va = vld1q_u8(reinterpret_cast<const uint8_t*>(a + i));
            const uint8x16_t vb = vld1q_u8(reinterpret_cast<const uint8_t*>(b + i));
            const uint8x16_t maskNe = vmvnq_u8(vceqq_u8(va, vb));
            vDiffAcc = vsubq_u8(vDiffAcc, maskNe);
        }
        diff += static_cast<int>(vaddlvq_u8(vDiffAcc));
    }

    for (; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

int countMismatchesBounded(const char* a, const char* b, int len, int limit) {
    const uint8x16_t vOne = vdupq_n_u8(1);
    int diff = 0;
    int i = 0;

    for (; i + 16 <= len; i += 16) {
        const uint8x16_t va = vld1q_u8(reinterpret_cast<const uint8_t*>(a + i));
        const uint8x16_t vb = vld1q_u8(reinterpret_cast<const uint8_t*>(b + i));
        const uint8x16_t neOne = vandq_u8(vmvnq_u8(vceqq_u8(va, vb)), vOne);
        diff += static_cast<int>(vaddvq_u8(neOne));
        if (diff > limit) return diff;
    }

    for (; i < len; i++) {
        if (a[i] != b[i]) {
            diff++;
            if (diff > limit) return diff;
        }
    }
    return diff;
}

#elif defined(KD_FASTP_SIMD_SSE2)

const char* simdBackendName() {
    return "x86-64 SSE2";
}

void countQualityMetrics(const char* qualstr, const char* seqstr, int len,
                         char qualThreshold, int& lowQualNum, int& nBaseNum,
                         int& totalQual) {
    const __m128i vBias = _mm_set1_epi8(static_cast<char>(0x80));
    const __m128i vThreshBiased = _mm_xor_si128(_mm_set1_epi8(qualThreshold), vBias);
    const __m128i vN = _mm_set1_epi8('N');
    const __m128i v33 = _mm_set1_epi8(33);
    const __m128i vZero = _mm_setzero_si128();

    int lowQual = 0;
    int nBase = 0;
    int qualSum = 0;
    int i = 0;

    for (; i + 16 <= len; i += 16) {
        const __m128i vQual = _mm_loadu_si128(reinterpret_cast<const __m128i*>(qualstr + i));
        const __m128i vSeq = _mm_loadu_si128(reinterpret_cast<const __m128i*>(seqstr + i));

        const __m128i vQualBiased = _mm_xor_si128(vQual, vBias);
        const int maskLow = _mm_movemask_epi8(_mm_cmplt_epi8(vQualBiased, vThreshBiased));
        lowQual += __builtin_popcount(static_cast<unsigned int>(maskLow));

        const int maskN = _mm_movemask_epi8(_mm_cmpeq_epi8(vSeq, vN));
        nBase += __builtin_popcount(static_cast<unsigned int>(maskN));

        const __m128i vQualAdj = _mm_sub_epi8(vQual, v33);
        const __m128i vSad = _mm_sad_epu8(vQualAdj, vZero);
        qualSum += _mm_cvtsi128_si32(vSad) + _mm_cvtsi128_si32(_mm_srli_si128(vSad, 8));
    }

    for (; i < len; i++) {
        uint8_t qual = static_cast<uint8_t>(qualstr[i]);
        qualSum += static_cast<int>(qual) - 33;
        if (qual < static_cast<uint8_t>(qualThreshold)) lowQual++;
        if (seqstr[i] == 'N') nBase++;
    }

    lowQualNum = lowQual;
    nBaseNum = nBase;
    totalQual = qualSum;
}

void reverseComplement(const char* src, char* dst, int len) {
    static const char kComp[16] = {
        'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
        'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
    };
    for (int i = 0; i < len; i++) {
        dst[len - 1 - i] = kComp[static_cast<unsigned char>(src[i]) & 0x0F];
    }
}

int countAdjacentDiffs(const char* data, int len) {
    if (len <= 1) return 0;
    int diff = 0;
    int i = 0;
    for (; i + 16 < len; i += 16) {
        const __m128i v1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + i));
        const __m128i v2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + i + 1));
        const int eqMask = _mm_movemask_epi8(_mm_cmpeq_epi8(v1, v2));
        diff += 16 - __builtin_popcount(static_cast<unsigned int>(eqMask));
    }
    for (; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

int countMismatches(const char* a, const char* b, int len) {
    int diff = 0;
    int i = 0;
    for (; i + 16 <= len; i += 16) {
        const __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + i));
        const __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + i));
        const int eqMask = _mm_movemask_epi8(_mm_cmpeq_epi8(va, vb));
        diff += 16 - __builtin_popcount(static_cast<unsigned int>(eqMask));
    }
    for (; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

int countMismatchesBounded(const char* a, const char* b, int len, int limit) {
    int diff = 0;
    int i = 0;
    for (; i + 16 <= len; i += 16) {
        const __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + i));
        const __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + i));
        const int eqMask = _mm_movemask_epi8(_mm_cmpeq_epi8(va, vb));
        diff += 16 - __builtin_popcount(static_cast<unsigned int>(eqMask));
        if (diff > limit) return diff;
    }
    for (; i < len; i++) {
        if (a[i] != b[i]) {
            diff++;
            if (diff > limit) return diff;
        }
    }
    return diff;
}

#else

const char* simdBackendName() {
    return "Portable Scalar";
}

void countQualityMetrics(const char* qualstr, const char* seqstr, int len,
                         char qualThreshold, int& lowQualNum, int& nBaseNum,
                         int& totalQual) {
    int lowQual = 0;
    int nBase = 0;
    int qualSum = 0;
    for (int i = 0; i < len; i++) {
        uint8_t qual = static_cast<uint8_t>(qualstr[i]);
        qualSum += static_cast<int>(qual) - 33;
        if (qual < static_cast<uint8_t>(qualThreshold)) lowQual++;
        if (seqstr[i] == 'N') nBase++;
    }
    lowQualNum = lowQual;
    nBaseNum = nBase;
    totalQual = qualSum;
}

void reverseComplement(const char* src, char* dst, int len) {
    for (int i = 0; i < len; i++) {
        char comp;
        switch (src[i]) {
            case 'A': case 'a': comp = 'T'; break;
            case 'T': case 't': comp = 'A'; break;
            case 'C': case 'c': comp = 'G'; break;
            case 'G': case 'g': comp = 'C'; break;
            default: comp = 'N'; break;
        }
        dst[len - 1 - i] = comp;
    }
}

int countAdjacentDiffs(const char* data, int len) {
    int diff = 0;
    for (int i = 0; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

int countMismatches(const char* a, const char* b, int len) {
    int diff = 0;
    for (int i = 0; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

int countMismatchesBounded(const char* a, const char* b, int len, int limit) {
    int diff = 0;
    for (int i = 0; i < len; i++) {
        if (a[i] != b[i]) {
            diff++;
            if (diff > limit) return diff;
        }
    }
    return diff;
}

#endif

// ---- Scalar reference implementations for testing ----

static void scalarCountQualityMetrics(const char* qualstr, const char* seqstr,
                                       int len, char qualThreshold,
                                       int& lowQualNum, int& nBaseNum,
                                       int& totalQual) {
    lowQualNum = 0;
    nBaseNum = 0;
    totalQual = 0;
    for (int i = 0; i < len; i++) {
        uint8_t q = static_cast<uint8_t>(qualstr[i]);
        totalQual += static_cast<int>(q) - 33;
        if (q < static_cast<uint8_t>(qualThreshold)) lowQualNum++;
        if (seqstr[i] == 'N') nBaseNum++;
    }
}

static void scalarReverseComplement(const char* src, char* dst, int len) {
    for (int i = 0; i < len; i++) {
        char c;
        switch (src[i]) {
            case 'A': case 'a': c = 'T'; break;
            case 'T': case 't': c = 'A'; break;
            case 'C': case 'c': c = 'G'; break;
            case 'G': case 'g': c = 'C'; break;
            default: c = 'N'; break;
        }
        dst[len - 1 - i] = c;
    }
}

static int scalarCountAdjacentDiffs(const char* data, int len) {
    int diff = 0;
    for (int i = 0; i < len - 1; i++) {
        if (data[i] != data[i + 1]) diff++;
    }
    return diff;
}

static int scalarCountMismatches(const char* a, const char* b, int len) {
    int diff = 0;
    for (int i = 0; i < len; i++) {
        if (a[i] != b[i]) diff++;
    }
    return diff;
}

bool testSimd() {
    bool pass = true;

    // --- reverseComplement ---
    {
        const char* in = "AAAATTTTCCCCGGGG";
        int len = 16;
        char out[16], ref[16];
        reverseComplement(in, out, len);
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement basic\n");
            pass = false;
        }
    }
    {
        const char* in = "AaTtCcGgN";
        int len = 9;
        char out[9], ref[9];
        reverseComplement(in, out, len);
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement mixed case\n");
            pass = false;
        }
    }
    {
        char out[1] = {'X'};
        reverseComplement("", out, 0);
    }
    {
        char out[1];
        reverseComplement("A", out, 1);
        if (out[0] != 'T') {
            fprintf(stderr, "FAIL: reverseComplement len=1\n");
            pass = false;
        }
    }
    {
        const char* in = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        int len = 68;
        char out[68], ref[68];
        reverseComplement(in, out, len);
        scalarReverseComplement(in, ref, len);
        if (memcmp(out, ref, len) != 0) {
            fprintf(stderr, "FAIL: reverseComplement long string\n");
            pass = false;
        }
    }

    // --- countQualityMetrics ---
    {
        const char* qual = "IIIII";
        const char* seq = "ACGTN";
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, 5, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, 5, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics basic\n");
            pass = false;
        }
    }
    {
        const char* qual = "!!!!!!!!!!";
        const char* seq = "AAAAAAAAAA";
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, 10, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, 10, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics all-low\n");
            pass = false;
        }
    }
    {
        const char qual[] = "IIIIII!!!!!IIIII55555NNNNN!!!!!IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
        const char seq[]  = "ACGTNNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACGTNACG";
        int len = 68;
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(qual, seq, len, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(qual, seq, len, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics long\n");
            pass = false;
        }
    }
    // Multi-block stress test (> 255*16 = 4080 bases) to catch accumulator overflow
    {
        const int bigLen = 5000;
        char bigQual[bigLen];
        char bigSeq[bigLen];
        char bigOut[bigLen];
        char bigRef[bigLen];
        const char alphabet[5] = {'A', 'C', 'G', 'T', 'N'};
        for (int k = 0; k < bigLen; k++) {
            bigSeq[k] = alphabet[k % 5];
            bigQual[k] = static_cast<char>(33 + (k % 42));
        }
        int lowQ = 0, nBase = 0, totalQ = 0;
        countQualityMetrics(bigQual, bigSeq, bigLen, '5', lowQ, nBase, totalQ);
        int refLowQ = 0, refNBase = 0, refTotalQ = 0;
        scalarCountQualityMetrics(bigQual, bigSeq, bigLen, '5', refLowQ, refNBase, refTotalQ);
        if (lowQ != refLowQ || nBase != refNBase || totalQ != refTotalQ) {
            fprintf(stderr, "FAIL: countQualityMetrics 5000bp (lowQ=%d/%d nBase=%d/%d totalQ=%d/%d)\n",
                    lowQ, refLowQ, nBase, refNBase, totalQ, refTotalQ);
            pass = false;
        }
        reverseComplement(bigSeq, bigOut, bigLen);
        scalarReverseComplement(bigSeq, bigRef, bigLen);
        if (memcmp(bigOut, bigRef, bigLen) != 0) {
            fprintf(stderr, "FAIL: reverseComplement 5000bp\n");
            pass = false;
        }
        int adj = countAdjacentDiffs(bigSeq, bigLen);
        int adjRef = scalarCountAdjacentDiffs(bigSeq, bigLen);
        if (adj != adjRef) {
            fprintf(stderr, "FAIL: countAdjacentDiffs 5000bp (%d vs %d)\n", adj, adjRef);
            pass = false;
        }
        int mm = countMismatches(bigSeq, bigOut, bigLen);
        int mmRef = scalarCountMismatches(bigSeq, bigOut, bigLen);
        if (mm != mmRef) {
            fprintf(stderr, "FAIL: countMismatches 5000bp (%d vs %d)\n", mm, mmRef);
            pass = false;
        }
    }

    // --- countAdjacentDiffs ---
    {
        if (countAdjacentDiffs("AAAAAAAAAA", 10) != 0) {
            fprintf(stderr, "FAIL: countAdjacentDiffs all-same\n");
            pass = false;
        }
        const char* s = "ACACACACAC";
        if (countAdjacentDiffs(s, 10) != scalarCountAdjacentDiffs(s, 10)) {
            fprintf(stderr, "FAIL: countAdjacentDiffs all-diff\n");
            pass = false;
        }
        if (countAdjacentDiffs("A", 1) != 0 || countAdjacentDiffs("", 0) != 0) {
            fprintf(stderr, "FAIL: countAdjacentDiffs short\n");
            pass = false;
        }
        const char* l = "ATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG";
        if (countAdjacentDiffs(l, 68) != scalarCountAdjacentDiffs(l, 68)) {
            fprintf(stderr, "FAIL: countAdjacentDiffs long\n");
            pass = false;
        }
    }

    // --- countMismatches & countMismatchesBounded ---
    {
        const char* s = "ACGTACGTACGT";
        if (countMismatches(s, s, 12) != 0 || countMismatches("AAAA", "TTTT", 4) != 4 ||
            countMismatches("A", "T", 0) != 0) {
            fprintf(stderr, "FAIL: countMismatches basic\n");
            pass = false;
        }
        const char* a = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        const char* b = "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT";
        if (countMismatches(a, b, 66) != 66) {
            fprintf(stderr, "FAIL: countMismatches long-alldiff\n");
            pass = false;
        }
        if (countMismatchesBounded("ACGTACGT", "ACGTACGT", 8, 2) != 0 ||
            countMismatchesBounded("AACG", "TTCG", 4, 2) != 2 ||
            countMismatchesBounded("AAAA", "TTTT", 4, 1) <= 1 ||
            countMismatchesBounded(a, b, 66, 3) <= 3) {
            fprintf(stderr, "FAIL: countMismatchesBounded\n");
            pass = false;
        }
    }

    return pass;
}

}  // namespace fastp_simd

#endif  // !FASTP_USE_HIGHWAY || HWY_ONCE
