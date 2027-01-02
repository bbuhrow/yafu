/* simple DSO interface for sparse matrix multiply */

#ifndef _SPMV_ENGINE_H_
#define _SPMV_ENGINE_H_

#include <stdlib.h>
#include <cuda.h>
#include "../common/lanczos/gpu/lanczos_gpu_core.h"

#ifdef __cplusplus
extern "C"
{
#endif

typedef struct {
	int num_rows;
	int num_cols;
	uint32_t num_col_entries;
	CUdeviceptr vector_in;    /* v_t */
	CUdeviceptr vector_out;    /* v_t */
	CUdeviceptr col_entries;    /* uint32 */
	CUdeviceptr row_entries;    /* uint32 */
} spmv_data_t;

typedef void * (*spmv_engine_init_func)(int * vbits);

typedef void (*spmv_engine_free_func)(void * e);

typedef void (*spmv_engine_run_func)(void * e,
				spmv_data_t * spmv_data);

/* Legacy byte-width packed CSR signature, retained only so msieve can
   load older external spmvlib= libraries for 32-bit columns (col_bytes=4)
   with tile_index / rowbits. Current engines export spmv_engine_run_bits
   and spmv_engine_run_trans_bits instead. */
typedef void (*spmv_engine_run_csr_func)(void *e, spmv_data_t *data,
				uint32_t col_bytes, uint32_t row_format);

/* Packed CSR entry points with per-block 1..32-bit fixed-width column
   indices (col_bits in 1..31 uses spmv_colbits_words() including its +1
   trailing zero word; col_bits == 32 uses raw uint32 column indices).
   row_format is from spmv_format.h and can include the tile-index flag. */
typedef void (*spmv_engine_run_bits_func)(void *e, spmv_data_t *data,
				uint32_t col_bits, uint32_t row_format);

/* Optional row capabilities (SPMV_ROWS_TILE_INDEX, SPMV_ROWS_BITS).
   Engines that do not export this function get no optional capabilities. */
typedef uint32_t (*spmv_engine_row_flags_func)(void);

/* optional: kernel for the gather products (spmv_engine_run) */
enum {
	SPMV_KERNEL_AUTO = 0,	/* per block, from nonzeros per row */
	SPMV_KERNEL_WARPMERGE = 1,
	SPMV_KERNEL_SEGSCAN = 2
};

/* SPMV_KERNEL_AUTO uses segscan for blocks averaging fewer nonzeros per
   row than this, warpmerge for the rest. On an RTX 5070 segscan was 7-39%
   faster from 7 to 24 nonzeros per row (VBITS 64-512); warpmerge was 2%
   faster on A100 blocks with 29-57 per row (MPI pieces whose forward
   blocks average ~29). 28 sits between the two. msieve logs the split it
   expects from this value; an engine built with another value differs. */
#ifndef SEGSCAN_MAX_ROW_MEAN
#define SEGSCAN_MAX_ROW_MEAN 28
#endif
typedef void (*spmv_engine_set_kernel_func)(void * e, int kernel);

#ifdef __cplusplus
}
#endif

#endif /* !_SPMV_ENGINE_H_ */
