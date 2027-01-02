/* Lossless CSR storage formats shared by the host packer and CUDA kernels. */
#ifndef SPMV_FORMAT_H
#define SPMV_FORMAT_H

#include <stdint.h>
#include <stddef.h>
#include <string.h>

#define SPMV_ROWS_U32 0u
#define SPMV_ROWS_TILE_INDEX 2u
#define SPMV_ROWS_BITS 4u
#define SPMV_TILE_NNZ 512u

/* An optional uint32 row index follows the column indices (word-aligned).
   Entry t identifies the row containing nonzero t * SPMV_TILE_NNZ. */
static inline size_t spmv_tile_row_bytes(uint64_t nnz) {
    return (size_t)((nnz + SPMV_TILE_NNZ - 1) / SPMV_TILE_NNZ) *
           sizeof(uint32_t);
}

static inline void spmv_pack_tile_rows(uint32_t *out, const uint32_t *ptr,
                                      uint32_t rows) {
    uint32_t row = 0;
    for (uint64_t j = 0; j < ptr[rows]; j += SPMV_TILE_NNZ) {
        while (ptr[row + 1] <= j)
            ++row;
        *out++ = row;
    }
}

/* Each row is a run of one bits terminated by a zero. Nonzero j in
   row r is at bit j + r. The sum can exceed uint32_t even though
   both inputs fit. Padding bits are set to one. */
static inline size_t spmv_rowbits_bytes(uint64_t nnz, uint32_t rows) {
    return (size_t)((nnz + rows + 31) / 32) * sizeof(uint32_t);
}

static inline void spmv_pack_rowbits(uint32_t *out, const uint32_t *ptr,
                                    uint32_t rows) {
    memset(out, 0xff, spmv_rowbits_bytes(ptr[rows], rows));
    for (uint32_t r = 0; r < rows; ++r) {
        uint64_t end = (uint64_t)ptr[r + 1] + r;
        out[end / 32] &= ~(1u << (end % 32));
    }
}

#ifdef __CUDACC__
#define SPMV_FORMAT_INLINE __host__ __device__ __forceinline__
#else
#define SPMV_FORMAT_INLINE static inline
#endif

/* Bits per local column index in a block num_cols wide (indices 0..num_cols-1):
   1..31 when every index fits in fewer than 32 bits, 32 when raw uint32 is
   needed (num_cols > 2^31). Blocks with at most 2 columns use 1 bit. */
SPMV_FORMAT_INLINE uint32_t spmv_col_bits(uint32_t num_cols) {
    uint32_t max_idx;
    if (num_cols <= 2u) return 1u;
    max_idx = num_cols - 1u;
#if defined(__CUDA_ARCH__)
    return 32u - (uint32_t)__clz(max_idx);
#elif defined(__GNUC__) || defined(__clang__)
    return 32u - (uint32_t)__builtin_clz(max_idx);
#else
    {
        uint32_t bits = 0;
        while (max_idx != 0) {
            ++bits;
            max_idx >>= 1;
        }
        return bits;
    }
#endif
}

SPMV_FORMAT_INLINE uint32_t spmv_col_mask(uint32_t bits) {
    return (bits >= 32u) ? UINT32_MAX : ((1u << bits) - 1u);
}

/* Words occupied by nnz column indices packed at col_bits each. For 1..31-bit
   widths with nnz > 0, includes one trailing zero word so the branchless
   funnel-shift decoder can unconditionally load data[w + 1] at the end of a
   column allocation (for example when tile_index=0 or at the end of a buffer).
   When tile_rows is present it starts at colidx + spmv_colbits_words(), after
   that padding word. For col_bits >= 32, raw uint32 indices use nnz words. */
static inline size_t spmv_colbits_words(uint64_t nnz, uint32_t col_bits) {
    if (nnz == 0 || col_bits == 0) return 0;
    if (col_bits >= 32u) return (size_t)nnz;
    return (size_t)(((nnz * (uint64_t)col_bits + 31ULL) / 32ULL) + 1ULL);
}

/* Sequential LSB-first bit packer for 1..31-bit column indices (with 32-bit
   passthrough). Flushes any partial final word, explicitly zeros the trailing
   +1 padding word, and records any out-of-range index (col > mask) in
   p->overflow instead of silently truncating high bits. */
typedef struct {
    uint32_t *out;
    uint64_t acc;
    uint32_t fill;
    uint32_t bits;
    uint32_t mask;
    size_t   word;
    int      overflow;
    int      finished;
} spmv_colbits_packer_t;

static inline void spmv_colbits_packer_init(spmv_colbits_packer_t *p,
                                            uint32_t *out, uint32_t bits) {
    p->out      = out;
    p->acc      = 0;
    p->fill     = 0;
    p->bits     = bits;
    p->mask     = spmv_col_mask(bits);
    p->word     = 0;
    p->overflow = (bits == 0);
    p->finished = 0;
}

static inline void spmv_colbits_packer_push(spmv_colbits_packer_t *p,
                                            uint32_t col) {
    if (p->finished || p->overflow)
        return;
    if (p->bits >= 32u) {
        p->out[p->word++] = col;
        return;
    }
    if (col > p->mask) {
        p->overflow = 1;
        return;
    }
    p->acc |= (uint64_t)col << p->fill;
    p->fill += p->bits;
    if (p->fill >= 32u) {
        p->out[p->word++] = (uint32_t)p->acc;
        p->acc >>= 32;
        p->fill -= 32u;
    }
}

/* Finalize packing and return the number of uint32_t words written (0 when
   empty or if p->overflow was triggered). Idempotent if called more than once. */
static inline size_t spmv_colbits_packer_finish(spmv_colbits_packer_t *p) {
    if (p->finished)
        return p->overflow ? 0 : p->word;
    p->finished = 1;
    if (p->overflow || p->bits == 0 || (p->word == 0 && p->fill == 0))
        return 0;
    if (p->bits >= 32u)
        return p->word;
    if (p->fill > 0) {
        p->out[p->word++] = (uint32_t)p->acc;
        p->acc = 0;
        p->fill = 0;
    }
    p->out[p->word++] = 0u;
    return p->word;
}

/* Pack nnz column indices at bits width into out. Returns 0 on success, -1 if
   bits == 0 (with nnz > 0) or any column index exceeds (1 << bits) - 1. */
static inline int spmv_pack_colbits(uint32_t *out, const uint32_t *cols,
                                    uint64_t nnz, uint32_t bits) {
    uint64_t i;
    spmv_colbits_packer_t p;
    if (nnz == 0) return 0;
    if (bits == 0) return -1;
    if (bits >= 32u) {
        memcpy(out, cols, (size_t)nnz * sizeof(uint32_t));
        return 0;
    }
    spmv_colbits_packer_init(&p, out, bits);
    for (i = 0; i < nnz; ++i)
        spmv_colbits_packer_push(&p, cols[i]);
    spmv_colbits_packer_finish(&p);
    return p.overflow ? -1 : 0;
}

/* Decode packed column index on the host (no shift-by-32 UB when shift == 0;
   data must hold spmv_colbits_words(nnz, bits) words). */
static inline uint32_t
spmv_colbits_at_host(const uint32_t *data, uint32_t idx,
                     uint32_t bits, uint32_t mask) {
    uint64_t bit_off, pair;
    size_t   w;
    uint32_t shift;
    if (bits == 0) return 0u;
    if (bits >= 32u) return data[idx];
    bit_off = (uint64_t)idx * bits;
    w       = (size_t)(bit_off >> 5);
    shift   = (uint32_t)bit_off & 31u;
    pair    = (uint64_t)data[w] | ((uint64_t)data[w + 1] << 32);
    return (uint32_t)(pair >> shift) & mask;
}

#ifdef __CUDACC__
/* Branchless 1..31-bit device decoder for SpMV inner loops (requires
   1 <= bits <= 31 and the +1 trailing zero word from spmv_colbits_words).
   Since idx <= UINT32_MAX and bits <= 31, w = (idx * bits) >> 5 <= 0xf7ffffff,
   so w fits in uint32_t; computing w via __funnelshift_r keeps cicc from
   widening (w << 2) back to a 64-bit shift+mask sequence, lowering the whole
   address calculation to IMAD.WIDE.U32 + SHF + IMAD.WIDE.U32. */
__device__ __forceinline__ uint32_t
spmv_colbits_at_packed(const uint32_t * __restrict__ data, uint32_t idx,
                       uint32_t bits, uint32_t mask) {
    uint64_t bit_off = (uint64_t)idx * bits;
    uint32_t lo      = (uint32_t)bit_off;
    uint32_t hi      = (uint32_t)(bit_off >> 32);
    uint32_t w       = __funnelshift_r(lo, hi, 5u);
    const uint32_t * __restrict__ p = data + w;
    return __funnelshift_r(p[0], p[1], lo) & mask;
}

/* General 0..32-bit device decoder (guards bits == 0 and 32-bit passthrough
   without a trailing pad word; SpMV packed-column kernels use
   spmv_colbits_at_packed directly to avoid per-gather branches). */
__device__ __forceinline__ uint32_t
spmv_colbits_at(const uint32_t * __restrict__ data, uint32_t idx,
                uint32_t bits, uint32_t mask) {
    if (bits == 0u) return 0u;
    if (bits >= 32u) return data[idx];
    return spmv_colbits_at_packed(data, idx, bits, mask);
}
#endif

/* word is nonzero. */
SPMV_FORMAT_INLINE uint32_t spmv_first_set(uint32_t word) {
#if defined(__CUDA_ARCH__)
    return (uint32_t)__ffs(word) - 1;
#elif defined(__GNUC__) || defined(__clang__)
    return (uint32_t)__builtin_ctz(word);
#else
    uint32_t bit = 0;
    while (!(word & 1u)) {
        ++bit;
        word >>= 1;
    }
    return bit;
#endif
}

/* Decode the row pointers once for the existing SpMV autotuner. */
static inline void spmv_unpack_rowbits(uint32_t *out, const uint32_t *data,
                                      uint32_t rows) {
    uint32_t word = 0, ends = rows ? ~data[0] : 0;
    out[0] = 0;
    for (uint32_t r = 0; r < rows; ++r) {
        while (!ends)
            ends = ~data[++word];
        const uint64_t bit = (uint64_t)word * 32 + spmv_first_set(ends);
        out[r + 1] = (uint32_t)(bit - r);
        ends &= ends - 1;
    }
}

#ifdef __cplusplus
#ifdef __CUDACC__
#define SPMV_CURSOR_INLINE __host__ __device__ __forceinline__
#else
#define SPMV_CURSOR_INLINE inline
#endif

struct spmv_rowbits_cursor {
    const uint32_t *data;
    uint32_t word, bits, bit, nonzero;

    SPMV_CURSOR_INLINE spmv_rowbits_cursor(const uint32_t *p,
                                           uint32_t row, uint32_t j)
        : data(p), word((uint32_t)(((uint64_t)j + row) / 32)), bits(p[word]),
          bit((j + row) % 32), nonzero(j) {}

    // Locate a nonzero in order, skipping whole words of delimiters.
    SPMV_CURSOR_INLINE uint32_t at(uint32_t target) {
        uint32_t count = target - nonzero;
        if (count != 0) {
            uint32_t remaining = bits & (0xfffffffeu << bit);
            uint32_t available = popcount(remaining);
            while (count > available) {
                count -= available;
                remaining = bits = data[++word];
                available = popcount(remaining);
            }
            bit = select(remaining, count);
            nonzero = target;
        }
        return (uint32_t)((uint64_t)word * 32 + bit - target);
    }

    // End of the current row's nonzeros, capped at the tile end. The
    // cursor is left at the last nonzero so the next seek does not
    // rescan a row that spans many words.
    SPMV_CURSOR_INLINE uint32_t segment_end(uint32_t limit) {
        const uint32_t stop = limit - nonzero;
        uint32_t done = 0;
        uint32_t next = word;
        uint32_t current = bits;
        uint32_t shift = bit;
        while (true) {
            const uint32_t ends = ~current >> shift;
            const uint32_t run = ends ? spmv_first_set(ends) : 32 - shift;
            if (run >= stop - done) {
                word = next;
                bits = current;
                bit = shift + stop - done - 1;
                nonzero = limit - 1;
                return limit;
            }
            done += run;
            if (run > 0) {
                word = next;
                bits = current;
                bit = shift + run - 1;
            }
            if (ends) {
                nonzero += done - 1;
                return nonzero + 1;
            }
            current = data[++next];
            shift = 0;
        }
    }

private:
    SPMV_CURSOR_INLINE static uint32_t popcount(uint32_t value) {
#if defined(__CUDA_ARCH__)
        return (uint32_t)__popc(value);
#else
        uint32_t count = 0;
        for (; value; value &= value - 1)
            ++count;
        return count;
#endif
    }

    SPMV_CURSOR_INLINE static uint32_t select(uint32_t value, uint32_t count) {
#if defined(__CUDA_ARCH__)
        return __fns(value, 0, (int)count);
#else
        while (value && --count)
            value &= value - 1;
        return value ? spmv_first_set(value) : 32;
#endif
    }
};
#undef SPMV_CURSOR_INLINE
#endif

#undef SPMV_FORMAT_INLINE
#endif
