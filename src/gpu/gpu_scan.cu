// Parallel primitives shared by the MAD and electrostatics neighbour-counting
// paths: a reduction and an inclusive scan over per-pair flags.
//
// These used to sit at the top of gpu_exp.cu, where the pdf and the
// electrostatics entry points could launch kernel_multiply_flags directly.
// They no longer share a translation unit, and a <<<>>> launch cannot cross
// one without -rdc=true, so that kernel is now reached through the host
// launcher gpu_multiply_flags -- which computes the same geometry both call
// sites computed inline.
//
// TWO BACKENDS. Under -D_KOKKOS the reduction and the scan are Kokkos
// primitives; otherwise they are the hand-written block reduction and Blelloch
// scan below. The public names are the same either way, so mad_pdf.cu and
// mad_electrostatics.cu do not know which they got.
//
// The two agree EXACTLY, not approximately: both sum ints, and integer
// addition is associative, so no reassociation Kokkos performs can move a
// result. That is the property that makes the bit-exact regression suite a
// real check on this port rather than a tolerance to be tuned. See
// src/gpu/gpu_backend.h.
#include "gpu_backend.h"
#include "gpu_common.h"
#include "gpu_scan.h"

#define tpb 512

#define NUM_BANKS 32    // Define the number of shared memory banks
#define LOG_NUM_BANKS 5 // Logarithm base 2 of NUM_BANKS
#ifdef ZERO_BANK_CONFLICTS
#define CONFLICT_FREE_OFFSET(n) ((n) >> (LOG_NUM_BANKS) + (n) >> (2 * LOG_NUM_BANKS))
#else
#define CONFLICT_FREE_OFFSET(n) ((n) >> LOG_NUM_BANKS)
#endif

#ifdef _KOKKOS

// Kokkos owns the recursion and the block geometry; these are the same two
// primitives, asked for by name.
void recursiveReduce(int* d_in, int* d_out, int n, hipStream_t* stream) {
  tg_reduce_sum_int("turbogap_reduce_flags", d_in, n, d_out, stream);
}

void inclusiveScan(int* d_data_out, int n, hipStream_t* stream) {
  tg_inclusive_scan_int("turbogap_scan_flags", d_data_out, n, stream);
}

// The exclusive form needs out != in here (the callers' case).
void gpu_scan_int(const int* in, int* out, int n, bool exclusive, hipStream_t* stream) {
  if (n <= 0)
    return;
  if (out != in)
    gpuErrchk(hipMemcpyAsync(out, in, (size_t) n * sizeof(int), hipMemcpyDeviceToDevice, stream[0]));
  tg_inclusive_scan_int("turbogap_scan_int", out, n, stream);
  if (exclusive)
    tg_parallel_for("turbogap_scan_exclusive", n, stream, TG_LAMBDA(const int i) { out[i] -= in[i]; }, tpb);
}

#else // the hand-written CUDA/HIP primitives

//------------------------------------------------------------//
//-------------------   Reduction Kernel   -------------------//
//------------------------------------------------------------//
__global__ void blockReduceKernel(int* d_in, int* d_out, int n) {
  // Shared memory for partial results
  __shared__ int sharedData[BLOCK_SIZE];

  // Calculate global thread index
  int tid = threadIdx.x;
  int globalIndex = blockIdx.x * blockDim.x + tid;

  // Load data into shared memory
  sharedData[tid] = (globalIndex < n) ? d_in[globalIndex] : 0;

  // Perform reduction in shared memory
  for (int s = blockDim.x / 2; s > 0; s >>= 1) {
    __syncthreads();
    if (tid < s) {
      sharedData[tid] += sharedData[tid + s];
    }
  }

  // Write the result of the block to global memory
  if (tid == 0) {
    d_out[blockIdx.x] = sharedData[0];
  }
}

// Recursive function to perform reduction
void recursiveReduce(int* d_in, int* d_out, int n, hipStream_t* stream) {
  int numBlocks = (n + BLOCK_SIZE - 1) / BLOCK_SIZE;

  // If only one block remains, no further recursion is needed
  if (numBlocks == 1) {
    blockReduceKernel<<<numBlocks, BLOCK_SIZE, 0, stream[0]>>>(d_in, d_out, n);
    //        hipDeviceSynchronize();
  } else {
    // Allocate memory for intermediate results
    int* d_intermediate;
    //        gpuErrchk(hipMalloc(&d_intermediate, numBlocks * sizeof(int)));
    gpuErrchk(hipMallocAsync((void**) &d_intermediate, numBlocks * sizeof(int), stream[0]));

    // Perform the reduction on the blocks
    blockReduceKernel<<<numBlocks, BLOCK_SIZE, 0, stream[0]>>>(d_in, d_intermediate, n);
    //hipDeviceSynchronize();

    // Recursively reduce the intermediate results
    recursiveReduce(d_intermediate, d_out, numBlocks, stream);

    // Free intermediate memory
    gpuErrchk(hipFreeAsync(d_intermediate, stream[0]));
  }
}


//------------------------------------------------------------//
//---------------------   Scan Kernels   ---------------------//
//------------------------------------------------------------//
// An integer scan in three launches, exact in any order: each block's total, an
// exclusive scan of the totals in one block, then each block's scan offset by its
// total. Raw: cooperating blocks.
#define SCAN_TPB 256
#define SCAN_ITEMS 8
#define SCAN_TILE (SCAN_TPB * SCAN_ITEMS)

__device__ __forceinline__ int scan_block_inclusive(int v, int* sh) {
  const int t = threadIdx.x;
  sh[t] = v;
  __syncthreads();
  for (int off = 1; off < SCAN_TPB; off <<= 1) {
    const int u = (t >= off) ? sh[t - off] : 0;
    __syncthreads();
    sh[t] += u;
    __syncthreads();
  }
  const int r = sh[t];
  __syncthreads();
  return r;
}

__global__ void __launch_bounds__(SCAN_TPB) scan_tile_totals(const int* in, int n, int* totals) {
  __shared__ int sh[SCAN_TPB];
  const long long base = (long long) blockIdx.x * SCAN_TILE + (long long) threadIdx.x * SCAN_ITEMS;
  int s = 0;
  for (int k = 0; k < SCAN_ITEMS; k++)
    if (base + k < n)
      s += in[base + k];
  const int r = scan_block_inclusive(s, sh);
  if (threadIdx.x == SCAN_TPB - 1)
    totals[blockIdx.x] = r;
}

__global__ void __launch_bounds__(SCAN_TPB) scan_totals_exclusive(int* totals, int nb) {
  __shared__ int sh[SCAN_TPB];
  int carry = 0;
  for (int b0 = 0; b0 < nb; b0 += SCAN_TPB) {
    const int i = b0 + threadIdx.x;
    const int v = (i < nb) ? totals[i] : 0;
    const int r = scan_block_inclusive(v, sh);
    if (i < nb)
      totals[i] = carry + r - v;
    // Every thread holds the tile's total in the last lane's r.
    sh[threadIdx.x] = r;
    __syncthreads();
    carry += sh[SCAN_TPB - 1];
    __syncthreads();
  }
}

__global__ void __launch_bounds__(SCAN_TPB) scan_tile_apply(const int* in, int* out, int n, const int* offsets, int exclusive) {
  __shared__ int sh[SCAN_TPB];
  const long long base = (long long) blockIdx.x * SCAN_TILE + (long long) threadIdx.x * SCAN_ITEMS;
  int v[SCAN_ITEMS];
  int s = 0;
  for (int k = 0; k < SCAN_ITEMS; k++) {
    v[k] = (base + k < n) ? in[base + k] : 0;
    s += v[k];
  }
  int run = offsets[blockIdx.x] + scan_block_inclusive(s, sh) - s;
  for (int k = 0; k < SCAN_ITEMS; k++) {
    if (exclusive) {
      if (base + k < n)
        out[base + k] = run;
      run += v[k];
    } else {
      run += v[k];
      if (base + k < n)
        out[base + k] = run;
    }
  }
}

// out(i) = in(0) + ... + in(i) (inclusive) or in(0) + ... + in(i - 1)
// (exclusive); out may be in.
void gpu_scan_int(const int* in, int* out, int n, bool exclusive, hipStream_t* stream) {
  if (n <= 0)
    return;
  const int nb = (int) (((long long) n + SCAN_TILE - 1) / SCAN_TILE);
  int* totals;
  gpuErrchk(hipMallocAsync(&totals, (size_t) nb * sizeof(int), stream[0]));
  scan_tile_totals<<<nb, SCAN_TPB, 0, stream[0]>>>(in, n, totals);
  scan_totals_exclusive<<<1, SCAN_TPB, 0, stream[0]>>>(totals, nb);
  scan_tile_apply<<<nb, SCAN_TPB, 0, stream[0]>>>(in, out, n, totals, exclusive ? 1 : 0);
  gpuErrchk(hipFreeAsync(totals, stream[0]));
}

// Function to perform an inclusive scan on an array, in place
void inclusiveScan(int* d_data_out, int n, hipStream_t* stream) {
  gpu_scan_int(d_data_out, d_data_out, n, false, stream);
}

#endif // _KOKKOS

void gpu_peek_stream_error(hipStream_t* stream) {
  hipError_t code = hipDeviceSynchronize();
  printf("\n %s \n", hipGetErrorString(code));
  gpuErrchk(code);

  gpuErrchk(hipStreamSynchronize(stream[0]));
  gpuErrchk(hipPeekAtLastError());
}

extern "C" void gpu_inclusive_scan_int(int size, int* n_neigh_index_d, hipStream_t* stream) {
  //  printf("doing gpu inclusive scan, size = %d ", size  ) ;
  inclusiveScan(n_neigh_index_d, size, stream);
  //  gpu_peek_stream_error( stream );
}

// See gpu_scan.h: the two callers used to launch kernel_multiply_flags
// directly, with exactly this geometry, when they shared a translation unit
// with it. One body now, dispatched to whichever backend is compiled in.
void gpu_multiply_flags(int n_pairs, int* nk_flags_d, int* nk_sum_flags_d, hipStream_t* stream) {
  tg_parallel_for(
      "turbogap_multiply_flags", n_pairs, stream, TG_LAMBDA(const int tid) { nk_sum_flags_d[tid] *= nk_flags_d[tid]; }, tpb);
}
