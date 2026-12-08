#include "VCFReconstructorGPU.h"
#include "DeviceUtils.cuh"
#include <sstream>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <omp.h>
#include <chrono>
#include <cub/cub.cuh>
#include <nvtx3/nvToolsExt.h>
#include <climits>
#include <stdexcept>
#include <cmath>
#include <numeric>

/*Base ID of a FORMAT column. A declared ID like PS1 stays as it is. A split column (AD0, AD1, ...)
  loses one digit at a time until it matches an ID declared with a fixed Number greater than 1,
  so AF20 gives AF2 and not AF. Without a match all trailing digits are removed*/
static std::string formatBase(const std::string& name, const std::map<std::string, std::string>& numbers){
    if (numbers.count(name)) return name;
    std::string r = name;
    while (!r.empty() && std::isdigit(static_cast<unsigned char>(r.back()))) {
        r.pop_back();
        auto it = numbers.find(r);
        if (it != numbers.end() && std::atoi(it->second.c_str()) > 1) return r;
    }
    return r;
}

// TSA codes written by the parser (Kernels.cu), same table as tsa_names in CPUVersion
static const char* const tsa_names[] = {
    "SNV", "insertion", "deletion", "inversion", "indel",
    "substitution", "sequence_alteration"
};

// Longest text device_itoa / device_ftoa / getGTStringFromChar can write: used to bound the output buffers
static constexpr size_t INT_LEN   = 11; // "-2147483648"
static constexpr size_t FLOAT_LEN = 19; // '-', 11 digits, '.', 6 decimals
static constexpr size_t GT_LEN    = 9;  // "Not found"

//Constructor
VCFReconstructorGPU::VCFReconstructorGPU(const std::string& output_vcf_path,
                                         const std::string& header_text)
    : output_vcf_path(output_vcf_path),
      header_text(header_text)
{}

/**
 * @brief Safely frees device memory and nullifies the pointer.
 * 
 * This templated utility ensures that `cudaFree` is only called on valid 
 * (non-null) pointers. By taking the pointer by reference (`T*&`), it 
 * automatically sets the original pointer to `nullptr` after freeing, 
 * preventing dangling pointer bugs or double-free errors during the 
 * cleanup phase of the GPU pipeline.
 * 
 * @tparam T The data type of the device pointer.
 * @param d_ptr Reference to the device pointer to be freed.
 */
template <typename T>
inline void safe_cuda_free(T*& d_ptr) {
    if (d_ptr != nullptr) {
        gpuErrchk( cudaFree(d_ptr));
        d_ptr = nullptr;
    }
}

/**
 * @brief Destroys a CUDA stream if it was created, and nulls the handle so a
 * later call (e.g. from the destructor's safety net) is a no-op.
 */
inline void safe_stream_destroy(cudaStream_t& s) {
    if (s != nullptr) {
        gpuErrchk(cudaStreamDestroy(s));
        s = nullptr;
    }
}

/**
 * @brief Grows a persistent device buffer in place if it is too small, otherwise
 * leaves it untouched.
 *
 * Replaces the previous per-chunk cudaMalloc/cudaFree pattern for buffers whose
 * required size varies chunk to chunk (ID/REF/ALT/INFO string totals, allele
 * counts): the buffer is only reallocated when a chunk needs more space than is
 * currently allocated, so most chunks pay no allocation cost at all.
 *
 * @tparam T Element type of the buffer.
 * @param d_ptr Reference to the device pointer to grow.
 * @param capacity Reference to the tracked capacity (in elements of T).
 * @param needed_elems Number of elements required for the current chunk.
 */
template <typename T>
inline void ensureDeviceCapacity(T*& d_ptr, size_t& capacity, size_t needed_elems) {
    if (needed_elems > capacity) {
        safe_cuda_free(d_ptr);
        capacity = needed_elems;
        if (capacity > 0) {
            gpuErrchk(cudaMalloc((void**)&d_ptr, capacity * sizeof(T)));
        }
    }
}

/**
 * @brief Frees all device pointers for the current chunk and resets them to nullptr.
 *
 * Iterates through all device pointers (d_*) associated with the sparse output
 * buffer, stream compaction arrays, and the flattened shadow DataFrames (DF1,
 * DF2, DF3). Relies on safe_cuda_free to avoid double-free errors.
 */
void VCFReconstructorGPU::freeDevice(){
    for (int s = 0; s < 2; s++) {
        // --- Sparse Output Buffers ---
        safe_cuda_free(d_output[s]);
        safe_cuda_free(d_line_lens[s]);
        safe_cuda_free(d_line_start[s]);
        safe_cuda_free(d_output_offsets[s]);

        // --- DF1 (Core Variants & INFO) ---
        safe_cuda_free(d_df1[s].var_number);
        safe_cuda_free(d_df1[s].chrom);
        safe_cuda_free(d_df1[s].pos);
        safe_cuda_free(d_df1[s].id_data);
        safe_cuda_free(d_df1[s].id_offsets);
        safe_cuda_free(d_df1[s].ref_data);
        safe_cuda_free(d_df1[s].ref_offsets);
        safe_cuda_free(d_df1[s].qual);
        safe_cuda_free(d_df1[s].filter);
        safe_cuda_free(d_df1[s].in_int);
        safe_cuda_free(d_df1[s].in_float);
        safe_cuda_free(d_df1[s].in_flag);
        safe_cuda_free(d_df1[s].in_string_data);
        safe_cuda_free(d_df1[s].in_string_offsets);

        // --- DF2 (Alternative Alleles & INFO-ALT) ---
        safe_cuda_free(d_df2[s].var_id);
        safe_cuda_free(d_df2[s].alt_data);
        safe_cuda_free(d_df2[s].alt_offsets);
        safe_cuda_free(d_df2[s].alt_start);
        safe_cuda_free(d_df2[s].alt_count);
        safe_cuda_free(d_df2[s].alt_int);
        safe_cuda_free(d_df2[s].alt_float);
        safe_cuda_free(d_df2[s].alt_string_data);
        safe_cuda_free(d_df2[s].alt_string_offsets);

        // --- DF3/DF4 sample columns of the chunk ---
        safe_cuda_free(d_df3[s].gt_codes);
        safe_cuda_free(d_df3[s].int_vals);
        safe_cuda_free(d_df3[s].float_vals);
        safe_cuda_free(d_df3[s].string_data);
        safe_cuda_free(d_df3[s].string_offsets);
        safe_cuda_free(d_df3[s].cell_start);
        safe_cuda_free(d_df3[s].cell_count);
        safe_cuda_free(d_df3[s].alt_int_vals);
        safe_cuda_free(d_df3[s].alt_float_vals);
        safe_cuda_free(d_df3[s].alt_string_data);
        safe_cuda_free(d_df3[s].alt_string_offsets);
        safe_cuda_free(d_df3[s].alt_gt);

        // --- Compaction scratch (persistent across chunks, see writeChunk()) ---
        safe_cuda_free(d_compacted[s]);
        safe_cuda_free(d_temp_storage[s]);
        cap_id_data[s] = cap_ref_data[s] = cap_in_string_data[s] = 0;
        cap_df2_var_id[s] = cap_alt_data[s] = cap_alt_offsets[s] = 0;
        cap_alt_int[s] = cap_alt_float[s] = cap_alt_string_data[s] = cap_alt_string_offsets[s] = 0;
        cap_compacted[s] = cap_temp_storage[s] = cap_output[s] = 0;
        cap_d3_string_data[s] = cap_d4_int[s] = cap_d4_float[s] = cap_d4_gt[s] = 0;
        cap_d4_string_data[s] = cap_d4_string_offsets[s] = 0;
    }
}

// Frees the dataset constants allocated once in run(). d_df1[0]/d_df1[1] (and the matching d_df2/d_df3
// fields) share the same pointer, so each is freed once via slot 0 and nulled in slot 1 to avoid a double free.
void VCFReconstructorGPU::freeConstants(){
    safe_cuda_free(d_df1[0].int_names);         d_df1[1].int_names        = nullptr;
    safe_cuda_free(d_df1[0].float_names);       d_df1[1].float_names      = nullptr;
    safe_cuda_free(d_df1[0].flag_names);        d_df1[1].flag_names       = nullptr;
    safe_cuda_free(d_df1[0].string_names);      d_df1[1].string_names     = nullptr;
    safe_cuda_free(d_df2[0].alt_int_names);     d_df2[1].alt_int_names    = nullptr;
    safe_cuda_free(d_df2[0].alt_float_names);   d_df2[1].alt_float_names  = nullptr;
    safe_cuda_free(d_df2[0].alt_string_names);  d_df2[1].alt_string_names = nullptr;
    safe_cuda_free(d_df3[0].format_str);        d_df3[1].format_str       = nullptr;
    safe_cuda_free(d_df3[0].gt_strings);        d_df3[1].gt_strings       = nullptr;
    safe_cuda_free(d_df3[0].gt_offsets);        d_df3[1].gt_offsets       = nullptr;
    safe_cuda_free(d_df3[0].int_groups);        d_df3[1].int_groups       = nullptr;
    safe_cuda_free(d_df3[0].float_groups);      d_df3[1].float_groups     = nullptr;
    safe_cuda_free(d_df3[0].string_groups);     d_df3[1].string_groups    = nullptr;
    safe_cuda_free(d_df3[0].alt_int_groups);    d_df3[1].alt_int_groups   = nullptr;
    safe_cuda_free(d_df3[0].alt_float_groups);  d_df3[1].alt_float_groups = nullptr;
    safe_cuda_free(d_df3[0].alt_int_ref);       d_df3[1].alt_int_ref      = nullptr;
    safe_cuda_free(d_df3[0].alt_float_ref);     d_df3[1].alt_float_ref    = nullptr;
    safe_cuda_free(d_df3[0].alt_string_ref);    d_df3[1].alt_string_ref   = nullptr;
    safe_cuda_free(d_df1[0].int_is_r);          d_df1[1].int_is_r         = nullptr;
    safe_cuda_free(d_df1[0].float_is_r);        d_df1[1].float_is_r       = nullptr;
    safe_cuda_free(d_df1[0].string_is_r);       d_df1[1].string_is_r      = nullptr;
    safe_cuda_free(d_df2[0].alt_int_ref);       d_df2[1].alt_int_ref      = nullptr;
    safe_cuda_free(d_df2[0].alt_float_ref);     d_df2[1].alt_float_ref    = nullptr;
    safe_cuda_free(d_df2[0].alt_string_ref);    d_df2[1].alt_string_ref   = nullptr;
    safe_cuda_free(d_maps.chrom_strings);
    safe_cuda_free(d_maps.chrom_offsets);
    safe_cuda_free(d_maps.filter_strings);
    safe_cuda_free(d_maps.filter_offsets);
    safe_cuda_free(d_maps.tsa_strings);
    safe_cuda_free(d_maps.tsa_offsets);
}

//Destructor
VCFReconstructorGPU::~VCFReconstructorGPU() {
    // A destructor must not throw (std::terminate), and after a CUDA error the frees below can fail too
    try {
        // If run() was interrupted, make sure the writer thread shuts down cleanly.
        if (writer_thread.joinable()) {
            {
                std::lock_guard<std::mutex> lock(write_mutex);
                writer_should_stop = true;
            }
            cv_job_available.notify_all();
            writer_thread.join();
        }

        freeDevice(); // Clean up VRAM
        freeConstants();

        safe_stream_destroy(streams[0]);
        safe_stream_destroy(streams[1]);

        for (int b = 0; b < NUM_WRITE_BUFFERS; b++) {
            if (h_compacted_pool[b]) cudaFreeHost(h_compacted_pool[b]);
        }
    } catch (...) {}
}

// One-time device allocation for buffers bounded by CHUNK_SIZE and per-dataset
// field counts. Called once before the main chunk loop (see run()). Allocates
// both slots identically so the pipeline can alternate between them.
void VCFReconstructorGPU::initDeviceBuffers(const var_columns_df& df1,
                                             const alt_columns_df& df2,
                                             const sample_columns_df& df3) {
    for (int s = 0; s < 2; s++) {
        // --- Output buffers ---
        // Sized to CHUNK_SIZE, the maximum number of variants any chunk can hold
        // (the final chunk of the dataset may be smaller, never larger).

        // d_output depends on the chunk's line lengths: grown in uploadToDevice()
        gpuErrchk( cudaMalloc((void**)&d_line_start[s], (size_t)(CHUNK_SIZE + 1) * sizeof(unsigned int)));
        gpuErrchk( cudaMalloc((void**)&d_line_lens[s], (size_t)CHUNK_SIZE * sizeof(unsigned int)));
        gpuErrchk(cudaMalloc((void**)&d_output_offsets[s], (size_t)(CHUNK_SIZE + 1) * sizeof(unsigned int)));

        // --- DF1 scalar fields ---
        gpuErrchk( cudaMalloc((void**)&d_df1[s].var_number, (size_t)CHUNK_SIZE * sizeof(unsigned int)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].chrom,      (size_t)CHUNK_SIZE * sizeof(uint16_t)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].pos,        (size_t)CHUNK_SIZE * sizeof(unsigned int)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].qual,       (size_t)CHUNK_SIZE * sizeof(__half)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].filter,     (size_t)CHUNK_SIZE * sizeof(char)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].id_offsets, (size_t)CHUNK_SIZE * sizeof(unsigned int)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].ref_offsets,(size_t)CHUNK_SIZE * sizeof(unsigned int)));

        // --- DF1 INFO fields (field counts are per-dataset constants) ---
        d_df1[s].num_int_fields   = df1.in_int.size();
        d_df1[s].num_float_fields = df1.in_float.size();
        d_df1[s].num_flag_fields  = df1.in_flag.size();
        d_df1[s].num_string_fields = df1.in_string.size();
        gpuErrchk( cudaMalloc((void**)&d_df1[s].in_int,      (size_t)d_df1[s].num_int_fields   * CHUNK_SIZE * sizeof(int)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].in_float,    (size_t)d_df1[s].num_float_fields * CHUNK_SIZE * sizeof(__half)));
        gpuErrchk( cudaMalloc((void**)&d_df1[s].in_flag,     (size_t)d_df1[s].num_flag_fields  * CHUNK_SIZE * sizeof(bool)));
        gpuErrchk(cudaMalloc((void**)&d_df1[s].in_string_offsets, (size_t)d_df1[s].num_string_fields * CHUNK_SIZE * sizeof(unsigned int)));

        // --- DF2 fixed-size fields ---
        d_df2[s].num_alt_int_fields    = df2.alt_int.size();
        d_df2[s].num_alt_float_fields  = df2.alt_float.size();
        d_df2[s].num_alt_string_fields = df2.alt_string.size();
        gpuErrchk(cudaMalloc((void**)&d_df2[s].alt_start, (size_t)CHUNK_SIZE * sizeof(unsigned int)));
        gpuErrchk(cudaMalloc((void**)&d_df2[s].alt_count, (size_t)CHUNK_SIZE * sizeof(unsigned int)));

        // --- DF3/DF4 columns of the sample cells: one entry per cell, at most CHUNK_SIZE * num_samples ---
        // (strings and DF4 rows depend on the chunk's content: grown in allocateDevice())
        d_df3[s].num_samples = df3.numSample;
        const size_t cells = (size_t)CHUNK_SIZE * df3.numSample;
        auto alloc = [](auto*& ptr, size_t elems) {
            if (elems > 0) gpuErrchk(cudaMalloc((void**)&ptr, elems * sizeof(*ptr)));
        };
        if (d_df3[s].gt_mode == 1) alloc(d_df3[s].gt_codes, cells);
        alloc(d_df3[s].int_vals,       (size_t)d_df3[s].num_int    * cells);
        alloc(d_df3[s].float_vals,     (size_t)d_df3[s].num_float  * cells);
        alloc(d_df3[s].string_offsets, (size_t)d_df3[s].num_string * cells);
        alloc(d_df3[s].cell_start, cells);
        alloc(d_df3[s].cell_count, cells);
    }
}

// Per-chunk device preparation: grows the variable-length buffers of the given
// slot (whose required size depends on the current chunk's ID/REF/ALT/INFO
// string content and allele count) only when needed, instead of
// cudaMalloc/cudaFree on every chunk.
void VCFReconstructorGPU::allocateDevice(const HostBuffers& buffers, int slot) {
    const size_t df2_count = buffers.df2_count;
    d_df2[slot].num_entries = buffers.df2_count;

    // DF1 ID, REF and INFO strings
    ensureDeviceCapacity(d_df1[slot].id_data,        cap_id_data[slot],        buffers.id_buffer.size());
    ensureDeviceCapacity(d_df1[slot].ref_data,       cap_ref_data[slot],       buffers.ref_buffer.size());
    ensureDeviceCapacity(d_df1[slot].in_string_data, cap_in_string_data[slot], buffers.in_string_buffer.size());

    // DF2 alleles of the chunk and their INFO-ALT fields
    ensureDeviceCapacity(d_df2[slot].var_id,      cap_df2_var_id[slot],  df2_count);
    ensureDeviceCapacity(d_df2[slot].alt_data,    cap_alt_data[slot],    buffers.alt_data_buffer.size());
    ensureDeviceCapacity(d_df2[slot].alt_offsets, cap_alt_offsets[slot], df2_count);
    ensureDeviceCapacity(d_df2[slot].alt_int,   cap_alt_int[slot],   (size_t)d_df2[slot].num_alt_int_fields   * df2_count);
    ensureDeviceCapacity(d_df2[slot].alt_float, cap_alt_float[slot], (size_t)d_df2[slot].num_alt_float_fields * df2_count);
    ensureDeviceCapacity(d_df2[slot].alt_string_data, cap_alt_string_data[slot], buffers.alt_string_buffer.size());
    ensureDeviceCapacity(d_df2[slot].alt_string_offsets, cap_alt_string_offsets[slot],
                          (size_t)d_df2[slot].num_alt_string_fields * df2_count);

    // DF3 strings and the DF4 rows of the chunk's sample cells
    DeviceSampleColumns& d3 = d_df3[slot];
    const size_t df4_count = buffers.df4_count;
    d3.df4_rows = buffers.df4_count;
    ensureDeviceCapacity(d3.string_data,        cap_d3_string_data[slot],    buffers.d3_string_buf.size());
    ensureDeviceCapacity(d3.alt_int_vals,       cap_d4_int[slot],            (size_t)d3.num_alt_int    * df4_count);
    ensureDeviceCapacity(d3.alt_float_vals,     cap_d4_float[slot],          (size_t)d3.num_alt_float  * df4_count);
    ensureDeviceCapacity(d3.alt_string_offsets, cap_d4_string_offsets[slot], (size_t)d3.num_alt_string * df4_count);
    ensureDeviceCapacity(d3.alt_string_data,    cap_d4_string_data[slot],    buffers.d4_string_buf.size());
    if (d3.gt_mode == 2) ensureDeviceCapacity(d3.alt_gt, cap_d4_gt[slot], df4_count);
}

void VCFReconstructorGPU::uploadToDevice(const HostBuffers& buffers, int slot) {
    int chunk_size  = buffers.chunk_size;
    int df2_count   = buffers.df2_count;
    cudaStream_t stream = streams[slot];

    // Line i is written at line_start[i] (host upper bounds, see prepareHostBuffers()).
    // The slot's previous chunk was fully drained by writeChunk(), so growing d_output here is safe.
    ensureDeviceCapacity(d_output[slot], cap_output[slot], (size_t)buffers.line_start[chunk_size]);
    gpuErrchk(cudaMemcpyAsync(d_line_start[slot], buffers.line_start.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    // All transfers below are issued as cudaMemcpyAsync on this slot's stream.
    // The sources are pinned host memory (HostBuffers uses PinnedAllocator), so
    // these calls genuinely queue asynchronously and, combined with the
    // pipelined run() loop, can execute concurrently with the other slot's
    // in-flight GPU work.

    // --- DF1 fixed-size columns (gathered in prepareHostBuffers()) ---
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].var_number, buffers.var_number_buf.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].chrom, buffers.chrom_buf.data(),
                         chunk_size * sizeof(uint16_t), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].pos, buffers.pos_buf.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].qual, buffers.qual_buf.data(),
                         chunk_size * sizeof(__half), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].filter, buffers.filter_buf.data(),
                         chunk_size * sizeof(char), cudaMemcpyHostToDevice, stream));

    // --- DF1 Staging Copies (Variable-length flattened data) ---
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].id_data, buffers.id_buffer.data(),
                         buffers.id_buffer.size() * sizeof(char), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].id_offsets, buffers.id_offsets.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].ref_data, buffers.ref_buffer.data(),
                         buffers.ref_buffer.size() * sizeof(char), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].ref_offsets, buffers.ref_offsets.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    // --- DF1 INFO Copies ---
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].in_int, buffers.in_int_buffer.data(),
                         d_df1[slot].num_int_fields * chunk_size * sizeof(int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].in_float, buffers.in_float_buffer.data(),
                         d_df1[slot].num_float_fields * chunk_size * sizeof(__half), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].in_flag, buffers.in_flag_buffer.data(),
                         d_df1[slot].num_flag_fields * chunk_size * sizeof(uint8_t), cudaMemcpyHostToDevice, stream));

    // --- DF1 String INFO Copies ---
    if (buffers.in_string_buffer.size() > 0) {
        gpuErrchk(cudaMemcpyAsync(d_df1[slot].in_string_data, buffers.in_string_buffer.data(),
                            buffers.in_string_buffer.size() * sizeof(char), cudaMemcpyHostToDevice, stream));
    }
    gpuErrchk(cudaMemcpyAsync(d_df1[slot].in_string_offsets, buffers.in_string_offsets.data(),
                        d_df1[slot].num_string_fields * chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    // --- DF2 Direct and Staging Copies ---
    gpuErrchk(cudaMemcpyAsync(d_df2[slot].var_id, buffers.df2_var_id_buf.data(),
                         df2_count * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_data, buffers.alt_data_buffer.data(),
                         buffers.alt_data_buffer.size() * sizeof(char), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_offsets, buffers.alt_data_offsets.data(),
                         df2_count * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_start, buffers.alt_start_buf.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_count, buffers.alt_count_buf.data(),
                         chunk_size * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_int, buffers.alt_int_buffer.data(),
                         d_df2[slot].num_alt_int_fields * df2_count * sizeof(int), cudaMemcpyHostToDevice, stream));
    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_float, buffers.alt_float_buffer.data(),
                         d_df2[slot].num_alt_float_fields * df2_count * sizeof(__half), cudaMemcpyHostToDevice, stream));

    // --- DF2 String INFO-ALT Copies ---
    if (buffers.alt_string_buffer.size() > 0) {
        gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_string_data, buffers.alt_string_buffer.data(),
                            buffers.alt_string_buffer.size() * sizeof(char), cudaMemcpyHostToDevice, stream));
    }
    gpuErrchk(cudaMemcpyAsync(d_df2[slot].alt_string_offsets, buffers.alt_string_offsets.data(),
                        d_df2[slot].num_alt_string_fields * df2_count * sizeof(unsigned int), cudaMemcpyHostToDevice, stream));

    // --- DF3/DF4 columns of the sample cells (the kernel builds the cell text) ---
    auto copy = [stream](auto* dst, const auto& src) {
        if (!src.empty())
            gpuErrchk(cudaMemcpyAsync(dst, src.data(), src.size() * sizeof(src[0]), cudaMemcpyHostToDevice, stream));
    };
    DeviceSampleColumns& d3 = d_df3[slot];
    copy(d3.gt_codes,           buffers.gt_buf);
    copy(d3.int_vals,           buffers.d3_int_buf);
    copy(d3.float_vals,         buffers.d3_float_buf);
    copy(d3.string_data,        buffers.d3_string_buf);
    copy(d3.string_offsets,     buffers.d3_string_offsets);
    copy(d3.cell_start,         buffers.d4_cell_start);
    copy(d3.cell_count,         buffers.d4_cell_count);
    copy(d3.alt_int_vals,       buffers.d4_int_buf);
    copy(d3.alt_float_vals,     buffers.d4_float_buf);
    copy(d3.alt_string_data,    buffers.d4_string_buf);
    copy(d3.alt_string_offsets, buffers.d4_string_offsets);
    copy(d3.alt_gt,             buffers.d4_gt_buf);
}

/**
 * @brief Stream compaction kernel to consolidate sparse VCF string buffers.
 * 
 * `reconstructKernel` outputs strings into a sparse 2D buffer (`d_output`) where 
 * each row starts at line_start[i], with room for its longest possible content to prevent data races. 
 * This kernel reads the actual length of each generated string (`line_lens`) and 
 * its designated starting position (`offsets`, calculated via prefix sum) to pack 
 * everything into a contiguous, dense 1D array (`dst`).
 * 
 * @param src         Pointer to the sparse input buffer (d_output).
 * @param line_lens   Array holding the actual string length of each row.
 * @param offsets     Prefix-summed array indicating where each compacted row should start.
 * @param dst         Pointer to the dense destination buffer (d_compacted).
 * @param chunk_size  Total number of variants (rows) processed in this block.
 * @param line_start  Where each row starts in the sparse src buffer (upper-bound prefix sum from the host).
 */
__global__ void compactKernel(
    const char* __restrict__ src,       
    const unsigned int* __restrict__ line_lens,
    const unsigned int* __restrict__ offsets, 
    char* __restrict__ dst,               
    int chunk_size,
    const unsigned int* __restrict__ line_start)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    int stride = gridDim.x * blockDim.x;

    // Grid-stride loop handles chunks larger than the total number of launched threads
    for (int i = tid; i < chunk_size; i += stride) {
        unsigned int len = line_lens[i];
        unsigned int dst_off = offsets[i];
        const char* s = src + line_start[i];
        char* d = dst + dst_off;
        for (unsigned int k = 0; k < len; k++) {
            d[k] = s[k];
        }
    }
}

/**
 * @brief Writes the text of one sample cell (variant r of the chunk, sample s) at dst.
 *
 * Same rules as the CPU version: GT first, then the DF3 integer, float and string fields and the DF4
 * integer, float and string fields, in the order of the FORMAT string. Fields are separated by ':',
 * the values of a field by ','; a missing value is '.', and a field whose values are all missing is a
 * single '.'. Finally the missing fields at the end of the cell are removed (VCF spec): "./.:.:."
 * becomes "./.". The DF4 fields of a cell without DF4 rows are a single '.', so they are always removed
 * by that last step. A Number=R field is a DF4 field that starts with the REF value of its DF3 column.
 *
 * @return Number of characters written (no terminator).
 */
__device__ int write_sample_cell(char* dst, const DeviceSampleColumns& d, int r, int s, int chunk_size){
    const size_t cells = (size_t)chunk_size * d.num_samples;
    const size_t cell  = (size_t)r * d.num_samples + s;
    char* w = dst;
    bool first_field = true;

    // --- GT ---
    if (d.gt_mode != 0){
        first_field = false;
        int code = -1;
        if (d.gt_mode == 1) code = (unsigned char)d.gt_codes[cell];
        else if (d.cell_count[cell] > 0) code = (unsigned char)d.alt_gt[d.cell_start[cell]];
        if (code >= 0){
            w += device_strcpy(w, d.gt_strings + d.gt_offsets[code]);
        } else {    // GT in DF4 and no DF4 row for this sample
            w[0] = '.'; w[1] = '/'; w[2] = '.';
            w += 3;
        }
    }

    // --- DF3 integer fields (a group of split columns, e.g. AB0 AB1 AB2, is one field) ---
    for (int g = 0; g < d.num_int_groups; g++){
        if (!first_field) *w++ = ':';
        first_field = false;
        char* start = w;
        bool any = false;
        for (int c = d.int_groups[2 * g]; c < d.int_groups[2 * g + 1]; c++){
            if (c != d.int_groups[2 * g]) *w++ = ',';
            int v = d.int_vals[c * cells + cell];
            if (v == MISSING_INT) *w++ = '.';
            else { w += device_itoa(v, w); any = true; }
        }
        if (!any){ w = start; *w++ = '.'; }
    }

    // --- DF3 float fields ---
    for (int g = 0; g < d.num_float_groups; g++){
        if (!first_field) *w++ = ':';
        first_field = false;
        char* start = w;
        bool any = false;
        for (int c = d.float_groups[2 * g]; c < d.float_groups[2 * g + 1]; c++){
            if (c != d.float_groups[2 * g]) *w++ = ',';
            float v = __half2float(d.float_vals[c * cells + cell]);
            if (isnan(v)) *w++ = '.';
            else { w += device_ftoa(v, w); any = true; }
        }
        if (!any){ w = start; *w++ = '.'; }
    }

    // --- DF3 string fields ---
    for (int g = 0; g < d.num_string_groups; g++){
        if (!first_field) *w++ = ':';
        first_field = false;
        char* start = w;
        bool any = false;
        for (int c = d.string_groups[2 * g]; c < d.string_groups[2 * g + 1]; c++){
            if (c != d.string_groups[2 * g]) *w++ = ',';
            const char* sv = d.string_data + d.string_offsets[c * cells + cell];
            if (sv[0] == '\0') *w++ = '.';
            else { w += device_strcpy(w, sv); any = true; }
        }
        if (!any){ w = start; *w++ = '.'; }
    }

    // --- DF4 fields: one value per DF4 row of the cell ---
    const unsigned int k0 = (d.num_alt_int_groups + d.num_alt_float_groups + d.num_alt_string > 0) ? d.cell_start[cell] : 0;
    const unsigned int k1 = (d.num_alt_int_groups + d.num_alt_float_groups + d.num_alt_string > 0) ? k0 + d.cell_count[cell] : 0;

    // A Number=R field starts with the REF value from its DF3 column
    for (int g = 0; g < d.num_alt_int_groups; g++){
        if (!first_field) *w++ = ':';
        first_field = false;
        bool any = false;
        const int rc = d.alt_int_ref[g];
        if (rc >= 0){
            int v = d.int_vals[rc * cells + cell];
            if (v == MISSING_INT) *w++ = '.';
            else w += device_itoa(v, w);
            any = true;
        }
        for (unsigned int k = k0; k < k1; k++){
            for (int c = d.alt_int_groups[2 * g]; c < d.alt_int_groups[2 * g + 1]; c++){
                if (any) *w++ = ',';
                int v = d.alt_int_vals[(size_t)c * d.df4_rows + k];
                if (v == MISSING_INT) *w++ = '.';
                else w += device_itoa(v, w);
                any = true;
            }
        }
        if (!any) *w++ = '.';
    }

    for (int g = 0; g < d.num_alt_float_groups; g++){
        if (!first_field) *w++ = ':';
        first_field = false;
        bool any = false;
        const int rc = d.alt_float_ref[g];
        if (rc >= 0){
            float v = __half2float(d.float_vals[rc * cells + cell]);
            if (isnan(v)) *w++ = '.';
            else w += device_ftoa(v, w);
            any = true;
        }
        for (unsigned int k = k0; k < k1; k++){
            for (int c = d.alt_float_groups[2 * g]; c < d.alt_float_groups[2 * g + 1]; c++){
                if (any) *w++ = ',';
                float v = __half2float(d.alt_float_vals[(size_t)c * d.df4_rows + k]);
                if (isnan(v)) *w++ = '.';
                else w += device_ftoa(v, w);
                any = true;
            }
        }
        if (!any) *w++ = '.';
    }

    for (int c = 0; c < d.num_alt_string; c++){
        if (!first_field) *w++ = ':';
        first_field = false;
        bool any = false;
        const int rc = d.alt_string_ref[c];
        if (rc >= 0){
            const char* sv = d.string_data + d.string_offsets[rc * cells + cell];
            if (sv[0] == '\0') *w++ = '.';
            else w += device_strcpy(w, sv);
            any = true;
        }
        for (unsigned int k = k0; k < k1; k++){
            if (any) *w++ = ',';
            const char* sv = d.alt_string_data + d.alt_string_offsets[(size_t)c * d.df4_rows + k];
            if (sv[0] == '\0') *w++ = '.';
            else w += device_strcpy(w, sv);
            any = true;
        }
        if (!any) *w++ = '.';
    }

    // Trailing missing fields can be dropped (VCF spec): "./.:.:." is written as "./."
    while (w - dst >= 2 && w[-2] == ':' && w[-1] == '.') w -= 2;
    return (int)(w - dst);
}

/**
 * @brief Main execution kernel that constructs VCF formatted strings per variant.
 * 
 * This kernel performs the core text reconstruction using a grid-stride loop. 
 * While each iteration processes a single variant row, a single CUDA thread 
 * may process multiple variants if the chunk size exceeds the total number of 
 * launched threads. It reads the raw data from the shadowed DataFrame structures, 
 * translates integer codes back to strings using the mapped dictionaries, handles 
 * multi-allelic expansions, and concatenates the final VCF string into a sparse buffer.
 * 
 * @param maps       Dictionaries for translating codes to strings (Chrom, Filter).
 * @param df1        Device memory view of the core variants DataFrame.
 * @param df2        Device memory view of the alternative alleles DataFrame.
 * @param df3        Device memory view of the chunk's DF3/DF4 sample columns: the cells are built here (write_sample_cell).
 * @param output     The sparse destination buffer for the generated text.
 * @param line_lens  Output array where the thread records the final length of each generated string.
 * @param line_start Where each row starts in output (upper-bound prefix sum from the host).
 * @param chunk_size The total number of variants to process in this execution block.
 */
__global__ void reconstructKernel(
    DeviceMaps maps,
    DeviceVarColumns df1,
    DeviceAltColumns df2,
    DeviceSampleColumns df3,
    char* output, unsigned int* line_lens,
    const unsigned int* __restrict__ line_start,
    int chunk_size
){
    int tid = threadIdx.x + blockIdx.x * blockDim.x;
    int stride = blockDim.x * gridDim.x;

    for (int i = tid; i < chunk_size; i += stride){
        // Pointer to the start of this thread's designated row in the sparse matrix
        char* line = output + line_start[i];
        int pos = 0;

        // --- 1. CHROM ---
        uint16_t chrom_code = df1.chrom[i];
        // A code not in chrom_map has offset 0, which points to "." (as on the CPU)
        unsigned int chrom_off = chrom_code < maps.chrom_count ? maps.chrom_offsets[chrom_code] : 0;
        pos += device_strcpy(line + pos, maps.chrom_strings + chrom_off);
        line[pos++] = '\t';

        // --- 2. POS ---
        pos += device_itoa(df1.pos[i], line + pos);
        line[pos++] = '\t';

        // --- 3. ID ---
        pos += device_strcpy(line + pos, df1.id_data + df1.id_offsets[i]);
        line[pos++] = '\t';

        // --- 4. REF ---
        pos += device_strcpy(line + pos, df1.ref_data + df1.ref_offsets[i]);
        line[pos++] = '\t';

        // --- 5. ALT ---
        // Handle multiple alternative alleles separated by commas
        int alt_begin = df2.alt_start[i];
        int alt_end   = alt_begin + df2.alt_count[i];
        bool first_alt = true;
        for (int j = alt_begin; j < alt_end; j++){
            if (!first_alt) line[pos++] = ',';
            first_alt = false;
            pos += device_strcpy(line + pos, df2.alt_data + df2.alt_offsets[j]);
        }
        if (first_alt) line[pos++] = '.';   // no ALT rows: missing, as on the CPU
        line[pos++] = '\t';

        // --- 6. QUAL ---
        float q = df1.qual[i];
        if(q == -1.0f) line[pos++] = '.'; //missing QUAL stays -1, as in the parser
        else pos += device_ftoa(q, line + pos);
        line[pos++] = '\t';

        // --- 7. FILTER ---
        unsigned char filter_code = df1.filter[i];
        pos += device_strcpy(line + pos, maps.filter_strings + maps.filter_offsets[filter_code]);
        line[pos++] = '\t';

        // --- 8. INFO ---
        bool first_info = true;
        
        // Append variant-level Flag fields (e.g., SOMATIC)
        for (int f = 0; f < df1.num_flag_fields; f++){
            if (df1.in_flag[f * chunk_size + i]){
                if(!first_info){
                    line[pos++] = ';';
                }
                first_info = false;
                pos += device_strcpy(line + pos, df1.flag_names + f * df1.name_stride);
            }
        }

        // Append variant-level Integer fields
        for (int f = 0; f < df1.num_int_fields; f++){
            if (df1.int_is_r[f]) continue;   // REF part of a Number=R field: written with its DF2 column
            int v = df1.in_int[f * chunk_size + i];
            if (v != MISSING_INT && !(f == df1.tsa_field && v == -1)){  //-1: unknown TSA
                if(!first_info){
                    line[pos++] = ';';
                }
                first_info = false;
                pos += device_strcpy(line + pos, df1.int_names + f * df1.name_stride);
                line[pos++] = '=';
                if(f == df1.tsa_field && v>=0 && v < maps.tsa_count)
                    pos += device_strcpy(line + pos, maps.tsa_strings + maps.tsa_offsets[v]);
                else
                    pos += device_itoa(v, line + pos);
            }
        }

        // Append variant-level Float fields
        for (int f = 0; f < df1.num_float_fields; f++){
            if (df1.float_is_r[f]) continue;
            if (!isnan(__half2float(df1.in_float[f * chunk_size + i]))){
                if(!first_info){
                    line[pos++] = ';';
                }
                first_info = false;
                pos += device_strcpy(line + pos, df1.float_names + f * df1.name_stride);
                line[pos++] = '=';
                pos += device_ftoa(__half2float(df1.in_float[f * chunk_size + i]), line + pos);
            }
        }

        // --- Append variant-level String fields ---
        for (int f = 0; f < df1.num_string_fields; f++){
            if (df1.string_is_r[f]) continue;
            int flat_idx = f * chunk_size + i;
            unsigned int offset = df1.in_string_offsets[flat_idx];
            const char* str_val = df1.in_string_data + offset;
            
            // Ensure the string is neither empty nor the missing value sentinel "."
            if (str_val[0] != '\0' && !(str_val[0] == '.' && str_val[1] == '\0')){
                if(!first_info) line[pos++] = ';';
                first_info = false;
                
                pos += device_strcpy(line + pos, df1.string_names + f * df1.name_stride);
                line[pos++] = '=';
                pos += device_strcpy(line + pos, str_val);
            }
        }

        // Append allele-specific Integer fields from DF2 (comma-separated if multi-allelic)
        // A Number=R field starts with the REF value from its DF1 column
        for (int f = 0; f < df2.num_alt_int_fields; f++){
            const int rc = df2.alt_int_ref[f];
            // Validate if the group contains any actual data
            bool any_valid = rc >= 0 && df1.in_int[rc * chunk_size + i] != MISSING_INT;
            for (int j = alt_begin; j < alt_end; j++){
                if (df2.alt_int[f * df2.num_entries + j] != MISSING_INT){
                    any_valid = true;
                    break;
                }
            }
            if (!any_valid) continue;

            if (!first_info) line[pos++] = ';';
            first_info = false;

            pos += device_strcpy(line + pos, df2.alt_int_names + f * df2.name_stride);
            line[pos++] = '=';

            bool first_val = true;
            if (rc >= 0){
                int v = df1.in_int[rc * chunk_size + i];
                if (v == MISSING_INT) line[pos++] = '.';
                else pos += device_itoa(v, line + pos);
                first_val = false;
            }
            for (int j = alt_begin; j < alt_end; j++){
                if (!first_val) line[pos++] = ',';
                first_val = false;
                int v = df2.alt_int[f * df2.num_entries + j];
                if (v == MISSING_INT){
                    line[pos++] = '.';
                } else {
                    pos += device_itoa(v, line + pos);
                }
            }
        }

        // Append allele-specific Float fields from DF2
        for (int f = 0; f < df2.num_alt_float_fields; f++){
            const int rc = df2.alt_float_ref[f];
            bool any_valid = rc >= 0 && !isnan(__half2float(df1.in_float[rc * chunk_size + i]));
            for (int j = alt_begin; j < alt_end; j++){
                if (!isnan(__half2float(df2.alt_float[f * df2.num_entries + j]))){
                    any_valid = true;
                    break;
                }
            }
            if (!any_valid) continue;

            if (!first_info) line[pos++] = ';';
            first_info = false;

            pos += device_strcpy(line + pos, df2.alt_float_names + f * df2.name_stride);
            line[pos++] = '=';

            bool first_val = true;
            if (rc >= 0){
                float v = __half2float(df1.in_float[rc * chunk_size + i]);
                if (isnan(v)) line[pos++] = '.';
                else pos += device_ftoa(v, line + pos);
                first_val = false;
            }
            for (int j = alt_begin; j < alt_end; j++){
                if (!first_val) line[pos++] = ',';
                first_val = false;
                float v = __half2float(df2.alt_float[f * df2.num_entries + j]);
                if (isnan(v)){
                    line[pos++] = '.';
                } else {
                    pos += device_ftoa(v, line + pos);
                }
            }
        }

        // --- Append allele-specific String fields from DF2 ---
        for (int f = 0; f < df2.num_alt_string_fields; f++){
            const int rc = df2.alt_string_ref[f];
            const char* ref_val = rc >= 0 ? df1.in_string_data + df1.in_string_offsets[rc * chunk_size + i] : nullptr;
            const bool ref_present = ref_val && ref_val[0] != '\0' && !(ref_val[0] == '.' && ref_val[1] == '\0');
            bool any_valid = ref_present;
            
            // First pass: check if there is at least one valid data point in the multi-allelic group
            for (int j = alt_begin; j < alt_end; j++){
                int flat_idx = f * df2.num_entries + j;
                const char* str_val = df2.alt_string_data + df2.alt_string_offsets[flat_idx];
                if (str_val[0] != '\0' && !(str_val[0] == '.' && str_val[1] == '\0')){
                    any_valid = true;
                    break;
                }
            }
            if (!any_valid) continue;

            if (!first_info) line[pos++] = ';';
            first_info = false;

            pos += device_strcpy(line + pos, df2.alt_string_names + f * df2.name_stride);
            line[pos++] = '=';

            bool first_val = true;
            if (rc >= 0){
                if (ref_present) pos += device_strcpy(line + pos, ref_val);
                else line[pos++] = '.';
                first_val = false;
            }
            for (int j = alt_begin; j < alt_end; j++){
                if (!first_val) line[pos++] = ',';
                first_val = false;
                
                int flat_idx = f * df2.num_entries + j;
                const char* str_val = df2.alt_string_data + df2.alt_string_offsets[flat_idx];
                
                // Write the missing indicator if the string is empty or already a sentinel
                if (str_val[0] == '\0' || (str_val[0] == '.' && str_val[1] == '\0')){
                    line[pos++] = '.';
                } else {
                    pos += device_strcpy(line + pos, str_val);
                }
            }
        }

        // If no INFO fields were present, write the missing indicator
        if(first_info){
            line[pos++] = '.';
        }

        // --- 9. FORMAT & SAMPLES ---
        if (df3.num_samples > 0) {
            line[pos++] = '\t';
            pos += device_strcpy(line + pos, df3.format_str);

            for (int s = 0; s < df3.num_samples; s++) {
                line[pos++] = '\t';
                // Build the cell of sample s from the DF3/DF4 columns of the chunk
                pos += write_sample_cell(line + pos, df3, i, s, chunk_size);
            }
        }

        // Finalize the row and record its total length
        line[pos++] = '\n';
        line_lens[i] = pos;
    }
}

/**
 * @brief Parses and groups format fields to determine their cardinality.
 * 
 * Groups fields based on their base name (stripping trailing digits) and 
 * cross-references them with the parsed FORMAT numbers from the VCF header.
 * 
 * @tparam FieldVec The type of the vector containing the fields.
 * @param fields The vector of fields to group.
 * @param format_numbers Map associating FORMAT IDs to their 'Number' value.
 * @return std::vector<VCFReconstructorGPU::GroupInfo> A vector describing the grouped fields and their rules.
 */
template <typename FieldVec>
static std::vector<VCFReconstructorGPU::GroupInfo> buildGroups(
    const FieldVec& fields,
    const std::map<std::string, std::string>& format_numbers)
{
    std::vector<VCFReconstructorGPU::GroupInfo> out;
    size_t col = 0;
    while (col < fields.size()) {
        std::string base = formatBase(fields[col].name, format_numbers);
        size_t end = col;
        while (end < fields.size() &&
               formatBase(fields[end].name, format_numbers) == base) {
            end++;
        }
        VCFReconstructorGPU::GroupInfo g;
        g.col_start = col;
        g.col_end   = end;
        auto it = format_numbers.find(base);
        std::string num = (it != format_numbers.end()) ? it->second : "R";
        if      (num == "A") g.number_kind = 1;
        else if (num == "R") g.number_kind = 0;
        else                 g.number_kind = 2;
        out.push_back(g);
        col = end;
    }
    return out;
}

TimingResult VCFReconstructorGPU::run(const var_columns_df& df1,
         const alt_columns_df& df2,
         const sample_columns_df& df3,
         const alt_format_df& df4,
         int num_threads)
{
    // Every variant, in file order
    std::vector<unsigned int> rows(df1.var_number.size());
    std::iota(rows.begin(), rows.end(), 0u);
    return run(df1, df2, df3, df4, num_threads, rows);
}

TimingResult VCFReconstructorGPU::run(const var_columns_df& df1,
         const alt_columns_df& df2,
         const sample_columns_df& df3,
         const alt_format_df& df4,
         int num_threads,
         const std::vector<unsigned int>& rows)
{
    this->num_threads = num_threads < 1 ? 1 : num_threads;
    auto t_setup_start = std::chrono::high_resolution_clock::now();

    // Initialize mappings and formatting rules based on the header
    buildInverseMaps(df1);
    buildSampleNames(df3);
    format_numbers = parseFormatNumbers(header_text);


    df3_int_groups   = buildGroups(df3.samp_int,   format_numbers);
    df3_float_groups = buildGroups(df3.samp_float, format_numbers);
    df3_string_groups = buildGroups(df3.samp_string, format_numbers);
    df4_int_groups   = buildGroups(df4.samp_int,   format_numbers);
    df4_float_groups = buildGroups(df4.samp_float, format_numbers);

    // Open file and write initial VCF headers
    std::ofstream vcf_file(output_vcf_path);
    if (!vcf_file.is_open()) {
        throw std::runtime_error("Error opening output VCF file: " + output_vcf_path);
    }

    vcf_file << header_text;
    vcf_file << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    if (df3.numSample > 0) {
        vcf_file << "\tFORMAT";
        for (const auto& name : ordered_samp_names) {
            vcf_file << "\t" << name;
        }
    }
    vcf_file << "\n";

    writer_out = &vcf_file;
    writer_should_stop = false;
    writer_failed = false;
    writer_thread = std::thread(&VCFReconstructorGPU::writerLoop, this);

    // If anything below throws, stop the writer before leaving run(): it writes to vcf_file, a local of run()
    struct RunGuard {
        VCFReconstructorGPU* self;
        ~RunGuard() {
            try {
                if (self->writer_thread.joinable()) {
                    {
                        std::lock_guard<std::mutex> lock(self->write_mutex);
                        self->writer_should_stop = true;
                    }
                    self->cv_job_available.notify_all();
                    self->writer_thread.join();
                }
            } catch (...) {}
        }
    } guard{this};

    // Number=R fields: the REF column (DF1 / DF3) has the same name as the ALT column (DF2 / DF4).
    // For each ALT column: the index of its REF column, -1 if not Number=R; for each REF column: 1 if R.
    auto pair_r = [](const auto& ref_cols, const auto& alt_cols, std::vector<int>& alt_to_ref, std::vector<uint8_t>& ref_is_r) {
        alt_to_ref.assign(alt_cols.size(), -1);
        ref_is_r.assign(ref_cols.size(), 0);
        for (size_t a = 0; a < alt_cols.size(); a++)
            for (size_t r = 0; r < ref_cols.size(); r++)
                if (ref_cols[r].name == alt_cols[a].name) { alt_to_ref[a] = (int)r; ref_is_r[r] = 1; break; }
    };
    std::vector<int> r_info_int, r_info_float, r_info_string, r_fmt_int, r_fmt_float, r_fmt_string;
    std::vector<uint8_t> df1_int_r, df1_float_r, df1_string_r, df3_int_r, df3_float_r, df3_string_r;
    pair_r(df1.in_int,      df2.alt_int,     r_info_int,    df1_int_r);
    pair_r(df1.in_float,    df2.alt_float,   r_info_float,  df1_float_r);
    pair_r(df1.in_string,   df2.alt_string,  r_info_string, df1_string_r);
    pair_r(df3.samp_int,    df4.samp_int,    r_fmt_int,     df3_int_r);
    pair_r(df3.samp_float,  df4.samp_float,  r_fmt_float,   df3_float_r);
    pair_r(df3.samp_string, df4.samp_string, r_fmt_string,  df3_string_r);

    // Construct the FORMAT string
    gt_in_df3 = !df3.sample_GT.empty();
    gt_in_df4 = !gt_in_df3 && !df4.sample_GT.GT.empty();
    has_gt    = gt_in_df3 || gt_in_df4;

    format_str = "";
    if (df3.numSample > 0) {
        if (has_gt) format_str = "GT";

        // Group DF3 integer fields
        // E.g., if we see AD0, AD1, we only append "AD" to the format string once
        std::string prev_base = "";
        for (size_t i = 0; i < df3.samp_int.size(); i++) {
            if (df3_int_r[i]) continue;   // Number=R: written with its DF4 column
            std::string base = formatBase(df3.samp_int[i].name, format_numbers);
            if (base != prev_base) {
                if (!format_str.empty()) format_str += ":";
                format_str += base;
                prev_base = base;
            }
        }

        // Group DF3 float fields
        prev_base = "";
        for (size_t i = 0; i < df3.samp_float.size(); i++) {
            if (df3_float_r[i]) continue;   // Number=R: written with its DF4 column
            std::string base = formatBase(df3.samp_float[i].name, format_numbers);
            if (base != prev_base) {
                if (!format_str.empty()) format_str += ":";
                format_str += base;
                prev_base = base;
            }
        }

        // Group DF3 string fields (a String with Number=3 is split into X0, X1, X2)
        for (const auto& g : df3_string_groups) {
            if (df3_string_r[g.col_start]) continue;   // Number=R: written with its DF4 column
            if (!format_str.empty()) format_str += ":";
            format_str += formatBase(df3.samp_string[g.col_start].name, format_numbers);
        }

        // Group DF4 integer fields (per-allele format fields)
        prev_base = "";
        for (size_t i = 0; i < df4.samp_int.size(); i++) {
            std::string base = formatBase(df4.samp_int[i].name, format_numbers);
            if (base != prev_base) {
                if (!format_str.empty()) format_str += ":";
                format_str += base;
                prev_base = base;
            }
        }

        // Group DF4 float fields
        prev_base = "";
        for (size_t i = 0; i < df4.samp_float.size(); i++) {
            std::string base = formatBase(df4.samp_float[i].name, format_numbers);
            if (base != prev_base) {
                if (!format_str.empty()) format_str += ":";
                format_str += base;
                prev_base = base;
            }
        }

        // DF4 string fields
        for (size_t i = 0; i < df4.samp_string.size(); i++) {
            if (!format_str.empty()) format_str += ":";
            format_str += df4.samp_string[i].name;
        }
    }

    // Dataset constant: allocated once, the same device pointer is shared by
    // both slots (read-only after this point, so concurrent kernels reading
    // it from either stream is safe). Freed once at the end of run(), see the
    // final cleanup block below.
    {
        char* p_format_str = nullptr;
        gpuErrchk( cudaMalloc(&p_format_str, (format_str.size() + 1) * sizeof(char)));
        gpuErrchk( cudaMemcpy(p_format_str, format_str.c_str(), format_str.size() + 1, cudaMemcpyHostToDevice));
        for (int s = 0; s < 2; s++) {
            d_df3[s].format_str     = p_format_str;
            d_df3[s].format_str_len = format_str.size();
            d_df3[s].num_samples    = df3.numSample;
        }
    }

    // Sample cells: the kernel builds them from the DF3/DF4 columns (see write_sample_cell).
    // Dataset constants, allocated once and shared by both slots: the text of every GT code and
    // the groups of columns written as one field. Freed in freeConstants().
    {
        auto upload = [](auto*& d_ptr, const auto& host) {
            if (host.empty()) return;
            gpuErrchk(cudaMalloc((void**)&d_ptr, host.size() * sizeof(host[0])));
            gpuErrchk(cudaMemcpy(d_ptr, host.data(), host.size() * sizeof(host[0]), cudaMemcpyHostToDevice));
        };
        // Groups as pairs [first, end); the REF columns of Number=R fields are left out (they are written
        // with their DF4 field)
        auto flat = [](const std::vector<GroupInfo>& groups, const std::vector<uint8_t>* skip = nullptr) {
            std::vector<int> pairs;
            for (const auto& g : groups) {
                if (skip && (*skip)[g.col_start]) continue;
                pairs.push_back((int)g.col_start); pairs.push_back((int)g.col_end);
            }
            return pairs;
        };
        // DF3 column with the REF value of each DF4 group (a Number=R field is a group of one column)
        auto group_refs = [](const std::vector<GroupInfo>& groups, const std::vector<int>& col_ref) {
            std::vector<int> refs;
            for (const auto& g : groups) refs.push_back(g.col_end - g.col_start == 1 ? col_ref[g.col_start] : -1);
            return refs;
        };
        const std::vector<int> int_groups_buf    = flat(df3_int_groups, &df3_int_r);
        const std::vector<int> float_groups_buf  = flat(df3_float_groups, &df3_float_r);
        const std::vector<int> string_groups_buf = flat(df3_string_groups, &df3_string_r);

        // GT code (one byte) -> text, as getGTStringFromChar on the host
        std::vector<char> gt_strings_buf;
        std::vector<unsigned int> gt_offsets_buf;
        if (has_gt && df3.numSample > 0) {
            for (int c = 0; c < 256; c++) {
                gt_offsets_buf.push_back((unsigned int)gt_strings_buf.size());
                const std::string gt = df3.getGTStringFromChar(static_cast<char>(c));
                gt_strings_buf.insert(gt_strings_buf.end(), gt.begin(), gt.end());
                gt_strings_buf.push_back('\0');
            }
        }

        // Uploaded into slot 0 (freeConstants() frees them from there, also after an error), then shared with slot 1
        DeviceSampleColumns& c = d_df3[0];
        c.gt_mode = !has_gt ? 0 : (gt_in_df3 ? 1 : 2);
        c.num_int    = df3.samp_int.size();
        c.num_float  = df3.samp_float.size();
        c.num_string = df3.samp_string.size();
        c.num_alt_int    = df4.samp_int.size();
        c.num_alt_float  = df4.samp_float.size();
        c.num_alt_string = df4.samp_string.size();
        c.num_int_groups       = int_groups_buf.size() / 2;
        c.num_float_groups     = float_groups_buf.size() / 2;
        c.num_string_groups    = string_groups_buf.size() / 2;
        c.num_alt_int_groups   = df4_int_groups.size();
        c.num_alt_float_groups = df4_float_groups.size();
        upload(c.gt_strings,       gt_strings_buf);
        upload(c.gt_offsets,       gt_offsets_buf);
        upload(c.int_groups,       int_groups_buf);
        upload(c.float_groups,     float_groups_buf);
        upload(c.string_groups,    string_groups_buf);
        upload(c.alt_int_groups,   flat(df4_int_groups));
        upload(c.alt_float_groups, flat(df4_float_groups));
        upload(c.alt_int_ref,      group_refs(df4_int_groups, r_fmt_int));
        upload(c.alt_float_ref,    group_refs(df4_float_groups, r_fmt_float));
        upload(c.alt_string_ref,   r_fmt_string);

        for (int s = 1; s < 2; s++) {
            DeviceSampleColumns& d = d_df3[s];
            d.gt_mode = c.gt_mode;
            d.gt_strings = c.gt_strings;   d.gt_offsets = c.gt_offsets;
            d.num_int = c.num_int;         d.num_float = c.num_float;         d.num_string = c.num_string;
            d.num_alt_int = c.num_alt_int; d.num_alt_float = c.num_alt_float; d.num_alt_string = c.num_alt_string;
            d.num_int_groups = c.num_int_groups;   d.num_float_groups = c.num_float_groups;
            d.num_string_groups = c.num_string_groups;
            d.num_alt_int_groups = c.num_alt_int_groups; d.num_alt_float_groups = c.num_alt_float_groups;
            d.int_groups = c.int_groups;   d.float_groups = c.float_groups;   d.string_groups = c.string_groups;
            d.alt_int_groups = c.alt_int_groups; d.alt_float_groups = c.alt_float_groups;
            d.alt_int_ref = c.alt_int_ref; d.alt_float_ref = c.alt_float_ref; d.alt_string_ref = c.alt_string_ref;
        }

        // INFO Number=R fields: DF1 flags and DF2 -> DF1 indices, uploaded into slot 0 and shared with slot 1
        upload(d_df1[0].int_is_r,    df1_int_r);
        upload(d_df1[0].float_is_r,  df1_float_r);
        upload(d_df1[0].string_is_r, df1_string_r);
        upload(d_df2[0].alt_int_ref,    r_info_int);
        upload(d_df2[0].alt_float_ref,  r_info_float);
        upload(d_df2[0].alt_string_ref, r_info_string);
        d_df1[1].int_is_r = d_df1[0].int_is_r; d_df1[1].float_is_r = d_df1[0].float_is_r; d_df1[1].string_is_r = d_df1[0].string_is_r;
        d_df2[1].alt_int_ref = d_df2[0].alt_int_ref; d_df2[1].alt_float_ref = d_df2[0].alt_float_ref;
        d_df2[1].alt_string_ref = d_df2[0].alt_string_ref;
    }

    // ====== Dataset Constants (Allocated and copied once) ======
    {
        // --- Helper per allocazione sicura ---
        auto safe_alloc_and_copy = [](void** device_ptr, const std::vector<char>& buffer) {
            if (!buffer.empty()) {
                gpuErrchk(cudaMalloc(device_ptr, buffer.size()));
                gpuErrchk(cudaMemcpy(*device_ptr, buffer.data(), buffer.size(), cudaMemcpyHostToDevice));
            } else {
                *device_ptr = nullptr; // Fondamentale per evitare crash in free
            }
        };

        // One slot per name, as long as the longest INFO key + '\0': no key is truncated
        size_t name_stride = 1;
        for (const auto& c : df1.in_int)     name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df1.in_float)   name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df1.in_flag)    name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df1.in_string)  name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df2.alt_int)    name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df2.alt_float)  name_stride = std::max(name_stride, c.name.size() + 1);
        for (const auto& c : df2.alt_string) name_stride = std::max(name_stride, c.name.size() + 1);

        // Preparazione buffer nomi (DF1)
        std::vector<char> int_names_buf(df1.in_int.size() * name_stride, '\0');
        for (size_t f = 0; f < df1.in_int.size(); f++) strncpy(&int_names_buf[f * name_stride], df1.in_int[f].name.c_str(), name_stride - 1);
        
        std::vector<char> float_names_buf(df1.in_float.size() * name_stride, '\0');
        for (size_t f = 0; f < df1.in_float.size(); f++) strncpy(&float_names_buf[f * name_stride], df1.in_float[f].name.c_str(), name_stride - 1);
        
        std::vector<char> flag_names_buf(df1.in_flag.size() * name_stride, '\0');
        for (size_t f = 0; f < df1.in_flag.size(); f++) strncpy(&flag_names_buf[f * name_stride], df1.in_flag[f].name.c_str(), name_stride - 1);

        std::vector<char> string_names_buf(df1.in_string.size() * name_stride, '\0');
        for (size_t f = 0; f < df1.in_string.size(); f++) strncpy(&string_names_buf[f * name_stride], df1.in_string[f].name.c_str(), name_stride - 1);

        // Preparazione buffer nomi (DF2)
        std::vector<char> alt_int_names_buf(df2.alt_int.size() * name_stride, '\0');
        for (size_t f = 0; f < df2.alt_int.size(); f++) strncpy(&alt_int_names_buf[f * name_stride], df2.alt_int[f].name.c_str(), name_stride - 1);
        
        std::vector<char> alt_float_names_buf(df2.alt_float.size() * name_stride, '\0');
        for (size_t f = 0; f < df2.alt_float.size(); f++) strncpy(&alt_float_names_buf[f * name_stride], df2.alt_float[f].name.c_str(), name_stride - 1);

        std::vector<char> alt_string_names_buf(df2.alt_string.size() * name_stride, '\0');
        for (size_t f = 0; f < df2.alt_string.size(); f++) strncpy(&alt_string_names_buf[f * name_stride], df2.alt_string[f].name.c_str(), name_stride - 1);

        // Esecuzione allocazioni protette (una sola volta; il puntatore
        // risultante e' condiviso da entrambi gli slot, sono buffer costanti
        // e read-only per tutta la durata di run()).
        void *p_int_names = nullptr, *p_float_names = nullptr, *p_flag_names = nullptr, *p_string_names = nullptr;
        void *p_alt_int_names = nullptr, *p_alt_float_names = nullptr, *p_alt_string_names = nullptr;
        safe_alloc_and_copy(&p_int_names,   int_names_buf);
        safe_alloc_and_copy(&p_float_names, float_names_buf);
        safe_alloc_and_copy(&p_flag_names,  flag_names_buf);
        safe_alloc_and_copy(&p_string_names, string_names_buf);

        safe_alloc_and_copy(&p_alt_int_names,   alt_int_names_buf);
        safe_alloc_and_copy(&p_alt_float_names, alt_float_names_buf);
        safe_alloc_and_copy(&p_alt_string_names, alt_string_names_buf);

        for (int s = 0; s < 2; s++) {
            d_df1[s].int_names    = (char*)p_int_names;
            d_df1[s].float_names  = (char*)p_float_names;
            d_df1[s].flag_names   = (char*)p_flag_names;
            d_df1[s].string_names = (char*)p_string_names;

            d_df2[s].alt_int_names    = (char*)p_alt_int_names;
            d_df2[s].alt_float_names  = (char*)p_alt_float_names;
            d_df2[s].alt_string_names = (char*)p_alt_string_names;

            // Update counters
            d_df1[s].num_int_fields    = df1.in_int.size();
            d_df1[s].num_float_fields  = df1.in_float.size();
            d_df1[s].num_flag_fields   = df1.in_flag.size();
            d_df1[s].num_string_fields = df1.in_string.size();
            d_df1[s].name_stride       = (int)name_stride;

            d_df1[s].tsa_field = -1;
            for(size_t f = 0; f < df1.in_int.size(); f++){
                if(df1.in_int[f].name == "TSA") d_df1[s].tsa_field = (int)f;
            }

            d_df2[s].num_alt_int_fields    = df2.alt_int.size();
            d_df2[s].num_alt_float_fields  = df2.alt_float.size();
            d_df2[s].num_alt_string_fields = df2.alt_string.size();
            d_df2[s].name_stride           = (int)name_stride;
        }
    }

    // Inverse maps buffers
{
        auto safe_map_alloc = [](void** str_ptr, void** off_ptr, const std::vector<char>& s_buf, const std::vector<unsigned int>& o_buf) {
            gpuErrchk(cudaMalloc(off_ptr, o_buf.size() * sizeof(unsigned int)));
            gpuErrchk(cudaMemcpy(*off_ptr, o_buf.data(), o_buf.size() * sizeof(unsigned int), cudaMemcpyHostToDevice));

            if (!s_buf.empty()) {
                gpuErrchk(cudaMalloc(str_ptr, s_buf.size()));
                gpuErrchk(cudaMemcpy(*str_ptr, s_buf.data(), s_buf.size(), cudaMemcpyHostToDevice));
            } else {
                *str_ptr = nullptr;
            }
        };

        // CHROM codes are 16 bit: one offset per code up to the largest one in chrom_map
        // Both tables start with ".": codes not in the map keep offset 0 and are written as ".", as on the CPU
        std::vector<char> chrom_strings_buf = {'.', '\0'};
        std::vector<unsigned int> chrom_offsets_buf(inv_chrom_map.empty() ? 1 : inv_chrom_map.rbegin()->first + 1, 0);
        unsigned int offset = 2;
        for (const auto& pair : inv_chrom_map) {
            chrom_offsets_buf[pair.first] = offset;
            for (char c : pair.second) chrom_strings_buf.push_back(c);
            chrom_strings_buf.push_back('\0');
            offset += pair.second.size() + 1;
        }

        std::vector<char> filter_strings_buf = {'.', '\0'};
        std::vector<unsigned int> filter_offsets_buf(256, 0);
        offset = 2;
        for (const auto& pair : inv_filter_map) {
            int idx = static_cast<unsigned char>(pair.first); // codes >= 128 are negative as char
            filter_offsets_buf[idx] = offset;
            for (char c : pair.second) filter_strings_buf.push_back(c);
            filter_strings_buf.push_back('\0');
            offset += pair.second.size() + 1;
        }

        // --- TSA Map (code -> name, same codes as the parser) ---
        std::vector<char> tsa_strings_buf;
        std::vector<unsigned int> tsa_offsets_buf;
        offset = 0;
        for (const char* name : tsa_names) {
            tsa_offsets_buf.push_back(offset);
            for (const char* c = name; *c; c++) tsa_strings_buf.push_back(*c);
            tsa_strings_buf.push_back('\0');
            offset += std::strlen(name) + 1;
        }
        d_maps.tsa_count = (int)tsa_offsets_buf.size();
        d_maps.chrom_count = (int)chrom_offsets_buf.size();

        safe_map_alloc((void**)&d_maps.chrom_strings,  (void**)&d_maps.chrom_offsets,  chrom_strings_buf,  chrom_offsets_buf);
        safe_map_alloc((void**)&d_maps.filter_strings, (void**)&d_maps.filter_offsets, filter_strings_buf, filter_offsets_buf);
        safe_map_alloc((void**)&d_maps.tsa_strings,    (void**)&d_maps.tsa_offsets,    tsa_strings_buf,    tsa_offsets_buf);
}

    // Upper bound of the line parts that do not depend on the content; prepareHostBuffers() adds
    // ID/REF/ALT/INFO strings and the sample strings to get each line's bound
    {
        size_t max_chrom = 1, max_filter = 1, max_tsa = 0;   // at least "." for an unknown code
        for (const auto& p : inv_chrom_map)  max_chrom  = std::max(max_chrom,  p.second.size());
        for (const auto& p : inv_filter_map) max_filter = std::max(max_filter, p.second.size());
        for (const char* name : tsa_names)   max_tsa    = std::max(max_tsa,    std::strlen(name));

        line_fixed_bound = (max_chrom + 1) + (INT_LEN + 1) + 3   // CHROM, POS, and the ID/REF/ALT tabs
                         + (FLOAT_LEN + 1) + (max_filter + 1)    // QUAL, FILTER
                         + 1 + 1 + 1;                            // '.' for an empty ALT and INFO, '\n'
        for (const auto& c : df1.in_flag)    line_fixed_bound += c.name.size() + 1;
        for (const auto& c : df1.in_int)     line_fixed_bound += c.name.size() + 2 + (c.name == "TSA" ? max_tsa : INT_LEN);
        for (const auto& c : df1.in_float)   line_fixed_bound += c.name.size() + 2 + FLOAT_LEN;
        for (const auto& c : df1.in_string)  line_fixed_bound += c.name.size() + 2;
        for (const auto& c : df2.alt_int)    line_fixed_bound += c.name.size() + 2;
        for (const auto& c : df2.alt_float)  line_fixed_bound += c.name.size() + 2;
        for (const auto& c : df2.alt_string) line_fixed_bound += c.name.size() + 2;
        if (df3.numSample > 0) line_fixed_bound += 1 + format_str.size();  // '\t' FORMAT

        alt_fixed_bound = 1                                       // ',' between ALT alleles
                        + df2.alt_int.size()    * (INT_LEN + 1)   // value and ','
                        + df2.alt_float.size()  * (FLOAT_LEN + 1)
                        + df2.alt_string.size() * 2;              // '.' and ','

        // Sample cells (write_sample_cell): ':' before each field, '.' for an empty one, and one byte for the '\t' before the cell
        cell_fixed_bound = (1 + GT_LEN) + 1;
        for (const auto& g : df3_int_groups)   cell_fixed_bound += 1 + (g.col_end - g.col_start) * (INT_LEN + 1);
        for (const auto& g : df3_float_groups) cell_fixed_bound += 1 + (g.col_end - g.col_start) * (FLOAT_LEN + 1);
        cell_fixed_bound += df3.samp_string.size() * 2;
        cell_fixed_bound += (df4_int_groups.size() + df4_float_groups.size() + df4.samp_string.size()) * 2;

        df4_row_bound = 0;  // each DF4 row of the sample adds its values and the ',' before them
        for (const auto& g : df4_int_groups)   df4_row_bound += (g.col_end - g.col_start) * (INT_LEN + 1);
        for (const auto& g : df4_float_groups) df4_row_bound += (g.col_end - g.col_start) * (FLOAT_LEN + 1);
        df4_row_bound += df4.samp_string.size() * 2;
    }

    // Persistent device buffers: allocated once here instead of every chunk.
    initDeviceBuffers(df1, df2, df3);

    // Explicit streams (not attached to any operation yet, see run() loop).
    gpuErrchk(cudaStreamCreate(&streams[0]));
    gpuErrchk(cudaStreamCreate(&streams[1]));

    // Main execution loop: process data in chunks, pipelined across the two
    // buffer slots / streams. Chunk i is prepared and launched into slot
    // i % 2; the chunk that occupied that slot two iterations ago (i - 2) is
    // guaranteed fully finalized already (writeChunk() below fully drains its
    // stream before returning), so reusing the slot needs no extra sync here.
    // Chunk i - 1's compaction/write is finalized only after chunk i has
    // already been uploaded and launched, so chunk i's host prep (typically
    // the most expensive per-chunk step) overlaps chunk i - 1's GPU work.
    TimingResult timing;
    timing.setup_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_setup_start).count();

    auto t_loop_start = std::chrono::high_resolution_clock::now();

    bool   have_pending = false;
    int    pending_slot = -1;
    int    pending_chunk_size = 0;
    double ms_prep_total = 0;

    // Chunks are ranges of positions in rows (the selected DF1 rows, sorted)
    const int total_rows = (int)rows.size();
    for (int chunk_pos = 0; chunk_pos < total_rows; chunk_pos += CHUNK_SIZE){
        int chunk_size = std::min(CHUNK_SIZE, total_rows - chunk_pos);
        int slot = (chunk_pos / CHUNK_SIZE) % 2;

        // DF2 is sorted by var_id: start at the rows of the chunk's first variant
        const unsigned int first_var_id = df1.var_number[rows[chunk_pos]];
        const int df2_start = (int)(std::lower_bound(df2.var_id.begin(), df2.var_id.end(), first_var_id) - df2.var_id.begin());

        host_buffers[slot].chunk_size = chunk_size;
        host_buffers[slot].rows       = rows.data() + chunk_pos;
        host_buffers[slot].df2_start  = df2_start;

        // Host preparation phase: while this CPU work runs, the previous
        // chunk's GPU work (launched at the end of the prior iteration, on
        // the other stream) keeps executing in the background.
        nvtxRangePushA("prep_host");
        auto t0 = std::chrono::high_resolution_clock::now();
        prepareHostBuffers(df1, df2, df3, df4, host_buffers[slot]);
        auto t1 = std::chrono::high_resolution_clock::now();
        ms_prep_total += std::chrono::duration<double, std::milli>(t1 - t0).count();
        nvtxRangePop();

        // Grow this slot's variable-length device buffers to the prepared chunk
        // (typically a no-op after the first couple of chunks). The slot's previous
        // chunk was fully drained by writeChunk(), so reallocating here is safe.
        nvtxRangePushA("allocate");
        allocateDevice(host_buffers[slot], slot);
        nvtxRangePop();

        // Upload + launch this chunk on its own stream (both async, return
        // to the host immediately).
        nvtxRangePushA("upload_H2D");
        uploadToDevice(host_buffers[slot], slot);
        nvtxRangePop();

        nvtxRangePushA("reconstruct_kernel");
        reconstructKernel<<<NUM_BLOCKS, BLOCK_SIZE, 0, streams[slot]>>>(
            d_maps,
            d_df1[slot],
            d_df2[slot],
            d_df3[slot],
            d_output[slot],
            d_line_lens[slot],
            d_line_start[slot],
            chunk_size
        );
        gpuErrchk(cudaPeekAtLastError());
        nvtxRangePop();

        // Finalize the previous chunk now that this one's work is already
        // queued: by this point the host has spent a full chunk's worth of
        // prep+launch time since the previous chunk's kernel was issued, so
        // its GPU work is often already done and this returns quickly.
        if (have_pending) {
            nvtxRangePushA("compact_write");
            writeChunk(pending_chunk_size, pending_slot);
            nvtxRangePop();
        }

        have_pending       = true;
        pending_slot       = slot;
        pending_chunk_size = chunk_size;
    }

    timing.prep_ms = ms_prep_total;
    timing.loop_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_loop_start).count();

    auto t_drain_start = std::chrono::high_resolution_clock::now();

    // Finalize the one chunk still left pending by the loop above.
    if (have_pending) {
        writeChunk(pending_chunk_size, pending_slot);
    }

    // Free the persistent per-chunk device buffers (allocated once in
    // initDeviceBuffers(), grown on demand in allocateDevice()/writeChunk()).
    freeDevice();

    safe_stream_destroy(streams[0]);
    safe_stream_destroy(streams[1]);

    // Dataset constants shared by both slots (field names, FORMAT string, maps)
    freeConstants();

    // Signal the writer thread, wait for it to drain the queue, then close file.
    {
        std::lock_guard<std::mutex> lock(write_mutex);
        writer_should_stop = true;
    }
    cv_job_available.notify_all();
    writer_thread.join();

    vcf_file.close();
    if (writer_failed || !vcf_file)
        throw std::runtime_error("Error writing output VCF file (disk full?): " + output_vcf_path +
                                 " - the output VCF is incomplete");
    timing.drain_ms = std::chrono::duration<double, std::milli>(
        std::chrono::high_resolution_clock::now() - t_drain_start).count();
    return timing;
}

void VCFReconstructorGPU::writeChunk(int num_variants, int slot) {
    cudaStream_t stream = streams[slot];

    // ---- 1. Exclusive prefix scan: line_lens -> output_offsets ----
    // Issued on the same stream as reconstructKernel for this slot, so it is
    // automatically ordered after it, no host-side wait needed here.
    size_t temp_storage_bytes = 0;
    cub::DeviceScan::ExclusiveSum(
        nullptr, temp_storage_bytes,
        d_line_lens[slot], d_output_offsets[slot], num_variants, stream);
    ensureDeviceCapacity(d_temp_storage[slot], cap_temp_storage[slot], temp_storage_bytes);
    cub::DeviceScan::ExclusiveSum(
        d_temp_storage[slot], temp_storage_bytes,
        d_line_lens[slot], d_output_offsets[slot], num_variants, stream);

    // ---- 2. Total bytes = last offset + last length ----
    // Data-dependent sync point: the host needs these two values right away
    // to size d_compacted and the compaction kernel's grid. This is also the
    // point where we actually wait for reconstructKernel + the scan above to
    // finish; by now the caller has already issued the next chunk's prep and
    // launch, so most of that wait is typically already hidden.
    unsigned int last_offset, last_len;
    gpuErrchk(cudaMemcpyAsync(&last_offset, d_output_offsets[slot] + (num_variants - 1),
                         sizeof(unsigned int), cudaMemcpyDeviceToHost, stream));
    gpuErrchk(cudaMemcpyAsync(&last_len, d_line_lens[slot] + (num_variants - 1),
                         sizeof(unsigned int), cudaMemcpyDeviceToHost, stream));
    gpuErrchk(cudaStreamSynchronize(stream));
    size_t total_bytes = last_offset + last_len;

    // ---- 3. Ensure the compacted buffer on device is large enough ----
    ensureDeviceCapacity(d_compacted[slot], cap_compacted[slot], total_bytes);

    // ---- 4. Compaction kernel ----
    compactKernel<<<NUM_BLOCKS, BLOCK_SIZE, 0, stream>>>(
        d_output[slot], d_line_lens[slot], d_output_offsets[slot],
        d_compacted[slot], num_variants, d_line_start[slot]);
    gpuErrchk(cudaPeekAtLastError());

    // ---- 5. Pick a host buffer slot. Wait if both are still being written ----
    int buf_idx;
    {
        std::unique_lock<std::mutex> lock(write_mutex);
        cv_buffer_free.wait(lock, [this, &buf_idx]() {
            for (int b = 0; b < NUM_WRITE_BUFFERS; b++) {
                if (!write_buffer_busy[b]) { buf_idx = b; return true; }
            }
            return false;
        });
        // Reserve the slot before releasing the lock.
        write_buffer_busy[buf_idx] = true;
    }

    // ---- 6. Grow the chosen host buffer if necessary ----
    // Pinned (cudaHostAlloc) rather than plain malloc: this is the buffer the
    // D2H copy lands in, so it needs to be page-locked for that copy to be
    // eligible for cudaMemcpyAsync.
    if (total_bytes > h_compacted_pool_capacity[buf_idx]) {
        if (h_compacted_pool[buf_idx]) gpuErrchk(cudaFreeHost(h_compacted_pool[buf_idx]));
        h_compacted_pool_capacity[buf_idx] = total_bytes + total_bytes / 4;
        gpuErrchk(cudaHostAlloc((void**)&h_compacted_pool[buf_idx], h_compacted_pool_capacity[buf_idx], cudaHostAllocDefault));
    }

    // ---- 7. D2H copy into the reserved slot ----
    // Async, but must be finished before the writer thread can read the
    // buffer, so sync the stream right before handing off the job below.
    gpuErrchk(cudaMemcpyAsync(h_compacted_pool[buf_idx], d_compacted[slot],
                         total_bytes * sizeof(char), cudaMemcpyDeviceToHost, stream));
    gpuErrchk(cudaStreamSynchronize(stream));

    // ---- 8. Hand the job to the writer thread; do NOT write here ----
    {
        std::lock_guard<std::mutex> lock(write_mutex);
        write_queue.push({buf_idx, total_bytes});
    }
    cv_job_available.notify_one();

    // d_temp_storage and d_compacted are persistent class members now (grown
    // on demand above); they are freed once in freeDevice(), not per chunk.
}

void VCFReconstructorGPU::buildSampleNames(const sample_columns_df& df3) {
    ordered_samp_names.resize(df3.sampNames.size());
    for (const auto& pair : df3.sampNames) {
        ordered_samp_names[pair.second] = pair.first;
    }
}

std::map<std::string, std::string> VCFReconstructorGPU::parseFormatNumbers(const std::string& header_text) {
    std::map<std::string, std::string> result;
    std::istringstream stream(header_text);
    std::string line;
    while (std::getline(stream, line)) {
        if (line.substr(0, 8) != "##FORMAT") continue;
        size_t id_pos  = line.find("ID=");
        size_t num_pos = line.find("Number=");
        if (id_pos == std::string::npos || num_pos == std::string::npos) continue;
        size_t id_start = id_pos + 3;
        size_t id_end   = line.find_first_of(",", id_start);
        std::string id  = line.substr(id_start, id_end - id_start);
        size_t num_start = num_pos + 7;
        size_t num_end   = line.find_first_of(",", num_start);
        std::string number = line.substr(num_start, num_end - num_start);
        result[id] = number;
    }
    return result;
}

/**
 * @brief Gathers the DF3 and DF4 columns of the chunk's sample cells; the kernel builds their text.
 *
 * Cell k = r * num_samples + s is sample s of the chunk's variant r. DF3 is dense, so the cells of a
 * variant are a contiguous block of every DF3 column (rows[r] * num_samples). DF4 is sorted by var_id:
 * the rows of each selected variant are found with a forward cursor, as for DF2, and grouped by sample
 * keeping their order (a counting sort), so the kernel finds the rows of a cell as one range.
 *
 * It also computes sample_bound[r], an upper bound of the sample part of line r: for each cell the '\t'
 * before it, GT, a ':' and a '.' for each field, the numbers at their longest text and the strings.
 */
void VCFReconstructorGPU::prepareSampleColumns(const var_columns_df& df1,
                                               const sample_columns_df& df3,
                                               const alt_format_df& df4,
                                               HostBuffers& b) {
    const int chunk_size = b.chunk_size;
    const unsigned int* rows = b.rows;
    const int S = df3.numSample;
    const size_t cells = (size_t)chunk_size * S;

    b.sample_bound.assign(chunk_size, 0);
    b.d4_rows.clear();
    b.df4_count = 0;
    if (S == 0) {
        for (auto* v : {&b.gt_buf, &b.d3_string_buf, &b.d4_string_buf, &b.d4_gt_buf}) v->clear();
        b.d3_int_buf.clear(); b.d3_float_buf.clear(); b.d3_string_offsets.clear();
        b.d4_cell_start.clear(); b.d4_cell_count.clear();
        b.d4_int_buf.clear(); b.d4_float_buf.clear(); b.d4_string_offsets.clear();
        return;
    }

    // --- DF3 GT codes and numeric columns (copies of S contiguous values per variant) ---
    const size_t n_int = df3.samp_int.size(), n_float = df3.samp_float.size(), n_str = df3.samp_string.size();
    b.gt_buf.resize(gt_in_df3 ? cells : 0);
    b.d3_int_buf.resize(n_int * cells);
    b.d3_float_buf.resize(n_float * cells);
    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (int r = 0; r < chunk_size; r++) {
        const size_t src = (size_t)rows[r] * S, dst = (size_t)r * S;
        if (gt_in_df3)
            std::copy_n(df3.sample_GT[0].GT.begin() + src, S, b.gt_buf.begin() + dst);
        for (size_t c = 0; c < n_int; c++)
            std::copy_n(df3.samp_int[c].i_int.begin() + src, S, b.d3_int_buf.begin() + c * cells + dst);
        for (size_t c = 0; c < n_float; c++)
            std::copy_n(df3.samp_float[c].i_float.begin() + src, S, b.d3_float_buf.begin() + c * cells + dst);
    }

    // --- DF3 strings, '\0'-terminated, field by field ---
    b.d3_string_buf.clear();
    b.d3_string_offsets.resize(n_str * cells);
    for (size_t c = 0; c < n_str; c++) {
        for (int r = 0; r < chunk_size; r++) {
            for (int s = 0; s < S; s++) {
                const std::string& v = df3.samp_string[c].i_string[(size_t)rows[r] * S + s];
                if (b.d3_string_buf.size() > UINT_MAX - v.size() - 1)
                    throw std::runtime_error("VCFReconstructorGPU: the FORMAT strings of a chunk exceed 4 GB, lower CHUNK_SIZE");
                b.d3_string_offsets[c * cells + (size_t)r * S + s] = (unsigned int)b.d3_string_buf.size();
                b.d3_string_buf.insert(b.d3_string_buf.end(), v.begin(), v.end());
                b.d3_string_buf.push_back('\0');
            }
        }
    }

    // --- DF4 rows of the chunk, grouped by cell ---
    b.d4_cell_start.assign(cells, 0);
    b.d4_cell_count.assign(cells, 0);
    if (!df4.var_id.empty()) {
        std::vector<unsigned int> next(S);   // where the next row of each sample goes
        size_t k = std::lower_bound(df4.var_id.begin(), df4.var_id.end(), df1.var_number[rows[0]]) - df4.var_id.begin();
        for (int r = 0; r < chunk_size; r++) {
            const unsigned int var = df1.var_number[rows[r]];
            while (k < df4.var_id.size() && df4.var_id[k] < var) k++;
            const size_t first = k;
            while (k < df4.var_id.size() && df4.var_id[k] == var) k++;
            if (first == k) continue;

            unsigned int* count = b.d4_cell_count.data() + (size_t)r * S;
            for (size_t j = first; j < k; j++)
                if (df4.samp_id[j] < S) count[df4.samp_id[j]]++;
            unsigned int pos = (unsigned int)b.d4_rows.size();
            for (int s = 0; s < S; s++) {
                b.d4_cell_start[(size_t)r * S + s] = pos;
                next[s] = pos;
                pos += count[s];
            }
            b.d4_rows.resize(pos);
            for (size_t j = first; j < k; j++)
                if (df4.samp_id[j] < S) b.d4_rows[next[df4.samp_id[j]]++] = (unsigned int)j;
        }
    }
    const size_t R = b.d4_rows.size();
    b.df4_count = (int)R;

    // --- DF4 columns of the gathered rows, field by field ---
    const size_t n4_int = df4.samp_int.size(), n4_float = df4.samp_float.size(), n4_str = df4.samp_string.size();
    b.d4_int_buf.resize(n4_int * R);
    b.d4_float_buf.resize(n4_float * R);
    b.d4_gt_buf.resize(gt_in_df4 ? R : 0);
    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (long long j = 0; j < (long long)R; j++) {
        const unsigned int row = b.d4_rows[j];
        for (size_t c = 0; c < n4_int; c++)   b.d4_int_buf[c * R + j]   = df4.samp_int[c].i_int[row];
        for (size_t c = 0; c < n4_float; c++) b.d4_float_buf[c * R + j] = df4.samp_float[c].i_float[row];
        if (gt_in_df4) b.d4_gt_buf[j] = df4.sample_GT.GT[row];
    }
    b.d4_string_buf.clear();
    b.d4_string_offsets.resize(n4_str * R);
    for (size_t c = 0; c < n4_str; c++) {
        for (size_t j = 0; j < R; j++) {
            const std::string& v = df4.samp_string[c].i_string[b.d4_rows[j]];
            if (b.d4_string_buf.size() > UINT_MAX - v.size() - 1)
                throw std::runtime_error("VCFReconstructorGPU: the FORMAT strings of a chunk exceed 4 GB, lower CHUNK_SIZE");
            b.d4_string_offsets[c * R + j] = (unsigned int)b.d4_string_buf.size();
            b.d4_string_buf.insert(b.d4_string_buf.end(), v.begin(), v.end());
            b.d4_string_buf.push_back('\0');
        }
    }

    // --- Upper bound of the sample part of each line ---
    // cell_fixed_bound includes one byte more than the cell's fixed part: room for the '\t' before it
    #pragma omp parallel for schedule(static) num_threads(num_threads)
    for (int r = 0; r < chunk_size; r++) {
        size_t bound = 0;
        for (int s = 0; s < S; s++) {
            const size_t cell = (size_t)r * S + s;
            bound += cell_fixed_bound;
            for (size_t c = 0; c < n_str; c++) bound += df3.samp_string[c].i_string[(size_t)rows[r] * S + s].size();
            const unsigned int k0 = b.d4_cell_start[cell], k1 = k0 + b.d4_cell_count[cell];
            for (unsigned int k = k0; k < k1; k++) {
                bound += df4_row_bound;
                for (size_t c = 0; c < n4_str; c++) bound += df4.samp_string[c].i_string[b.d4_rows[k]].size();
            }
        }
        b.sample_bound[r] = bound;
    }
}

void VCFReconstructorGPU::prepareHostBuffers(const var_columns_df& df1,
                                              const alt_columns_df& df2,
                                              const sample_columns_df& df3,
                                              const alt_format_df& df4,
                                              HostBuffers& buffers) {
    const int chunk_size = buffers.chunk_size;
    const unsigned int* rows = buffers.rows; // DF1 rows of the chunk, sorted, not necessarily contiguous

    // --- DF1 fixed-size columns, gathered for the selected rows ---
    buffers.var_number_buf.resize(chunk_size);
    buffers.chrom_buf.resize(chunk_size);
    buffers.pos_buf.resize(chunk_size);
    buffers.qual_buf.resize(chunk_size);
    buffers.filter_buf.resize(chunk_size);
    for (int r = 0; r < chunk_size; r++) {
        const unsigned int i = rows[r];
        buffers.var_number_buf[r] = df1.var_number[i];
        buffers.chrom_buf[r]      = df1.chrom[i];
        buffers.pos_buf[r]        = df1.pos[i];
        buffers.qual_buf[r]       = df1.qual[i];
        buffers.filter_buf[r]     = df1.filter[i];
    }

    // --- Prepare DF1 ID buffer ---
    buffers.id_buffer.clear();
    buffers.id_offsets.resize(chunk_size);
    {
        unsigned int offset = 0;
        for (int r = 0; r < chunk_size; r++) {
            const std::string& id = df1.id[rows[r]];
            buffers.id_offsets[r] = offset;
            for (char c : id) buffers.id_buffer.push_back(c);
            buffers.id_buffer.push_back('\0');
            offset += id.size() + 1;
        }
    }

    // --- Prepare DF1 REF buffer ---
    buffers.ref_buffer.clear();
    buffers.ref_offsets.resize(chunk_size);
    {
        unsigned int offset = 0;
        for (int r = 0; r < chunk_size; r++) {
            const std::string& ref = df1.ref[rows[r]];
            buffers.ref_offsets[r] = offset;
            for (char c : ref) buffers.ref_buffer.push_back(c);
            buffers.ref_buffer.push_back('\0');
            offset += ref.size() + 1;
        }
    }

    // --- Prepare DF1 INFO integers, floats and flags ---
    // Field counts are dataset constants, identical in both slots (see
    // initDeviceBuffers()); slot 0 is read here purely as a convenient handle.
    buffers.in_int_buffer.assign(d_df1[0].num_int_fields * chunk_size, 0);
    for (int f = 0; f < d_df1[0].num_int_fields; f++)
        for (int r = 0; r < chunk_size; r++)
            buffers.in_int_buffer[f * chunk_size + r] = df1.in_int[f].i_int[rows[r]];

    buffers.in_float_buffer.assign(d_df1[0].num_float_fields * chunk_size, __half(0));
    for (int f = 0; f < d_df1[0].num_float_fields; f++)
        for (int r = 0; r < chunk_size; r++)
            buffers.in_float_buffer[f * chunk_size + r] = df1.in_float[f].i_float[rows[r]];

    buffers.in_flag_buffer.assign(d_df1[0].num_flag_fields * chunk_size, 0);
    for (int f = 0; f < d_df1[0].num_flag_fields; f++)
        for (int r = 0; r < chunk_size; r++)
            buffers.in_flag_buffer[f * chunk_size + r] = df1.in_flag[f].i_flag[rows[r]];

    // --- Prepare DF1 INFO Strings ---
    buffers.in_string_buffer.clear();
    buffers.in_string_offsets.assign(d_df1[0].num_string_fields * chunk_size, 0);
    unsigned int current_offset = 0;
    for (int f = 0; f < d_df1[0].num_string_fields; f++) {
        for (int r = 0; r < chunk_size; r++) {
            buffers.in_string_offsets[f * chunk_size + r] = current_offset;
            const std::string& val = df1.in_string[f].i_string[rows[r]];
            for (char c : val) buffers.in_string_buffer.push_back(c);
            buffers.in_string_buffer.push_back('\0'); // C-style string terminator
            current_offset += val.size() + 1;
        }
    }

    // --- DF2: the allele rows of each selected variant ---
    // DF2 is sorted by var_id and df2_start is the first row of the chunk's first variant:
    // the rows of the variants left out of the selection are skipped.
    buffers.df2_rows.clear();
    buffers.alt_start_buf.assign(chunk_size, 0);
    buffers.alt_count_buf.assign(chunk_size, 0);
    {
        size_t j = (size_t)buffers.df2_start;
        for (int r = 0; r < chunk_size; r++) {
            const unsigned int var_num = df1.var_number[rows[r]];
            while (j < df2.var_id.size() && df2.var_id[j] < var_num) j++;
            buffers.alt_start_buf[r] = (unsigned int)buffers.df2_rows.size();
            while (j < df2.var_id.size() && df2.var_id[j] == var_num) buffers.df2_rows.push_back((unsigned int)j++);
            buffers.alt_count_buf[r] = (unsigned int)buffers.df2_rows.size() - buffers.alt_start_buf[r];
        }
    }
    const int df2_count = (int)buffers.df2_rows.size();
    buffers.df2_count = df2_count;

    // --- Prepare DF2 var_id and ALT strings ---
    buffers.df2_var_id_buf.resize(df2_count);
    buffers.alt_data_buffer.clear();
    buffers.alt_data_offsets.resize(df2_count);
    {
        unsigned int offset = 0;
        for (int a = 0; a < df2_count; a++) {
            const unsigned int k = buffers.df2_rows[a];
            buffers.df2_var_id_buf[a]   = df2.var_id[k];
            buffers.alt_data_offsets[a] = offset;
            for (char c : df2.alt[k]) buffers.alt_data_buffer.push_back(c);
            buffers.alt_data_buffer.push_back('\0');
            offset += df2.alt[k].size() + 1;
        }
    }

    // --- Prepare DF2 ALT INFO fields ---
    buffers.alt_int_buffer.assign(d_df2[0].num_alt_int_fields * df2_count, 0);
    for (int f = 0; f < d_df2[0].num_alt_int_fields; f++)
        for (int a = 0; a < df2_count; a++)
            buffers.alt_int_buffer[f * df2_count + a] = df2.alt_int[f].i_int[buffers.df2_rows[a]];

    buffers.alt_float_buffer.assign(d_df2[0].num_alt_float_fields * df2_count, __half(0));
    for (int f = 0; f < d_df2[0].num_alt_float_fields; f++)
        for (int a = 0; a < df2_count; a++)
            buffers.alt_float_buffer[f * df2_count + a] = df2.alt_float[f].i_float[buffers.df2_rows[a]];

    // --- Prepare DF2 INFO-ALT Strings ---
    buffers.alt_string_buffer.clear();
    buffers.alt_string_offsets.assign(d_df2[0].num_alt_string_fields * df2_count, 0);
    current_offset = 0;
    for (int f = 0; f < d_df2[0].num_alt_string_fields; f++) {
        for (int a = 0; a < df2_count; a++) {
            buffers.alt_string_offsets[f * df2_count + a] = current_offset;
            const std::string& val = df2.alt_string[f].i_string[buffers.df2_rows[a]];
            for (char c : val) buffers.alt_string_buffer.push_back(c);
            buffers.alt_string_buffer.push_back('\0');
            current_offset += val.size() + 1;
        }
    }

    // --- Sample cells: their DF3/DF4 columns, gathered for the kernel, and their upper bounds ---
    prepareSampleColumns(df1, df3, df4, buffers);

    // --- Upper bound of each output line -> where it starts in d_output ---
    buffers.line_start.resize(chunk_size + 1);
    {
        unsigned long long total = 0;
        for (int r = 0; r < chunk_size; r++) {
            const unsigned int i = rows[r];
            unsigned long long len = line_fixed_bound + df1.id[i].size() + df1.ref[i].size();
            for (int f = 0; f < d_df1[0].num_string_fields; f++) len += df1.in_string[f].i_string[i].size();
            for (unsigned int a = 0; a < buffers.alt_count_buf[r]; a++) {
                const unsigned int k = buffers.df2_rows[buffers.alt_start_buf[r] + a];
                len += alt_fixed_bound + df2.alt[k].size();
                for (int f = 0; f < d_df2[0].num_alt_string_fields; f++) len += df2.alt_string[f].i_string[k].size();
            }
            len += buffers.sample_bound[r];
            buffers.line_start[r] = (unsigned int)total;
            total += len;
        }
        if (total > UINT_MAX)
            throw std::runtime_error("VCFReconstructorGPU: a chunk of output exceeds 4 GB, lower CHUNK_SIZE");
        buffers.line_start[chunk_size] = (unsigned int)total;
    }
}

/**
 * @brief Rebuilds inverse lookup dictionaries from the DF1 forward maps.
 *
 * The parser builds forward dictionaries (String -> char ID) to compress data in
 * RAM. This method flips those dictionaries (char ID -> String) so that the GPU
 * kernel can retrieve the original textual representation during reconstruction.
 *
 * @param df1 The parsed var_columns_df containing the forward dictionaries.
 */
void VCFReconstructorGPU::buildInverseMaps(const var_columns_df& df1) {
    for (const auto& pair : df1.chrom_map) {
        inv_chrom_map[pair.second] = pair.first;
    }
    for (const auto& pair : df1.filter_map) {
        inv_filter_map[pair.second] = pair.first;
    }
}

/**
 * @brief Background thread that consumes compacted output buffers and writes them to disk.
 *
 * Implements a single-consumer queue: blocks on cv_job_available, drains the
 * queue, performs sequential writes, and signals cv_buffer_free so the main
 * thread can reuse a buffer slot. Exits when writer_should_stop is set and
 * the queue is empty.
 */
void VCFReconstructorGPU::writerLoop() {
    while (true) {
        WriteJob job;

        // Wait for a job or for the shutdown signal.
        {
            std::unique_lock<std::mutex> lock(write_mutex);
            cv_job_available.wait(lock, [this]() {
                return !write_queue.empty() || writer_should_stop;
            });
            if (write_queue.empty() && writer_should_stop) return;

            job = write_queue.front();
            write_queue.pop();
        }

        // Disk write happens outside the lock so the main thread is never
        // blocked while we are flushing.
        nvtxRangePushA("Async Disk Write");
        writer_out->write(h_compacted_pool[job.buffer_idx], job.total_bytes);
        nvtxRangePop();
        const bool failed = !*writer_out; // e.g. disk full: ofstream does not throw

        // Mark the slot as free and notify whoever is waiting on it.
        {
            std::lock_guard<std::mutex> lock(write_mutex);
            write_buffer_busy[job.buffer_idx] = false;
            if (failed) writer_failed = true;
        }
        cv_buffer_free.notify_all();
    }
}

