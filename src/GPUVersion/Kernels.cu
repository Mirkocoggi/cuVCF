/**
 * @file Kernels.cu
 * @brief CUDA kernels and device functions for VCF file parsing
 * @date 2025-07-16
 *
 * @details This file implements the GPU-accelerated parsing of VCF files through:
 *  - Line indexing: Identifies newline positions in parallel
 *  - Field parsing: Extracts and processes VCF fields (INFO, FORMAT, etc.)
 *  - Memory optimization: Uses shared and device memory efficiently
 *  - Batch processing: Handles large files in configurable chunks
 *
 * @note Uses __ldg for coalesced memory access to improve performance
 * @warning Requires compute capability 3.0 or higher for __ldg operations
 */

#include "Kernels.h"
#include "Utils.h"
#include "CUDAUtils.cuh"
#include "DataStructures.h"
#include "DataFrames.h"

#include <cuda_runtime.h>     
#include <cuda_fp16.h>  

#include <chrono>
#include <fstream>
#include <filesystem>
#include <unistd.h>
#include <map>
#include <omp.h> 

using namespace std;

/**
 * @brief Resets a temporary string buffer.
 *
 * Sets the temporary index to zero and initializes the buffer with a null terminator.
 *
 * @param tmp Pointer to the temporary character array.
 * @param tmp_idx Reference to the current index in the temporary buffer.
 */
__device__ void reset_tmp(char* tmp, int& tmp_idx) {
    tmp_idx = 0;
    tmp[0] = '\0';
};

/**
 * @brief Appends a character to a temporary string buffer.
 *
 * If there is space in the buffer (less than MAX_TOKEN_LEN-1 characters),
 * the character is appended and the buffer is null-terminated.
 *
 * @param tmp Pointer to the temporary character array.
 * @param tmp_idx Reference to the current index in the temporary buffer.
 * @param c The character to append.
 */
__device__ void append_tmp(char* tmp, int& tmp_idx, char c) {
    if (tmp_idx < MAX_TMP_LEN-1) tmp[tmp_idx++] = c;
    tmp[tmp_idx] = '\0';
};

/**
 * @brief Device function to parse a VCF line
 *
 * @param params [in,out] Kernel parameters containing all data structures
 * @param my_mem [in] Temporary buffer for string operations
 * @param currBatch [in] Current batch index
 * @param batch_size [in] Number of lines per batch
 * @param hasSamp [in] Whether sample data is present
 *
 * @details Processes VCF fields in sequence:
 *  1. Basic fields (CHROM, POS, ID, REF, ALT, QUAL, FILTER)
 *  2. INFO field key-value pairs
 *  3. FORMAT field specifications (if samples present)
 *  4. Sample data according to FORMAT (if samples present)
 *
 * @note Uses temporary buffers in my_mem for string operations
 * @warning Assumes my_mem size >= thID*MAX_TOKEN_LEN*MAX_TOKENS*3
 */
__device__ void get_vcf_line(const KernelParams* params, char* my_mem, int currBatch, int batch_size, bool hasSamp){
    long thID =  threadIdx.x + blockIdx.x * blockDim.x;
    bool find1 = false;
    long iter=0;
    int tmp_idx;
    int num_sample_tokens;
    char tmp[MAX_TMP_LEN]; 
    char* tmp_split = (char*) &my_mem[thID*MAX_TOKEN_LEN*MAX_TOKENS*3];
    char* tmp_values = (char*) &my_mem[thID*MAX_TOKEN_LEN*MAX_TOKENS*3 + MAX_TOKEN_LEN*MAX_TOKENS];
    char* sub_split = (char*) &my_mem[thID*MAX_TOKEN_LEN*MAX_TOKENS*3 + 2*MAX_TOKEN_LEN*MAX_TOKENS];
    char key[MAX_TOKEN_LEN], value[MAX_TOKEN_LEN];

    thID = thID + currBatch*batch_size;

    if(thID>=params->numLines){
        return;
    }
    long start = params->new_lines_index[thID];
    if(__ldg(&params->line[start]) == '\n') start++; // the '\n' that ends the previous record (or blank lines)
    const long end = params->new_lines_index[thID + 1]; // the '\n' that ends this record
    // Reads stop at the end of the record: past it every char is '\n', so a short record ends
    // its fields there instead of reading into the next record (or past the buffer on the last one)
    auto at = [&](long k) -> char { return start + k < end ? __ldg(&params->line[start + k]) : '\n'; };

    
    //Var Number
    params->var_number[thID] = thID;

    //Chromosome - CPU
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        iter++;
    }
    iter++;

    //Position
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        append_tmp(tmp, tmp_idx, at(iter));
        iter++;
    }
    iter++;
    params->pos[thID] = cuda_atol(tmp);

    //ID - CPU
    reset_tmp(tmp, tmp_idx);
    find1=false;
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        iter++;
    }
    iter++;

    //Reference - CPU
    reset_tmp(tmp, tmp_idx);
    find1=false;
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        iter++;
    }
    iter++;

    //Alternative - CPU
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        iter++;
    }
    iter++;

    //Quality
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        append_tmp(tmp, tmp_idx, at(iter));
        ++iter;
    }
    ++iter;
    params->qual[thID] = (cuda_strncmp(tmp, ".", MAX_TMP_LEN) == 0) ? __float2half(-1.0f) : safeStof(tmp);
    
    //Filter
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        iter++;
    }
    iter++;

    // Info field (semicolon-separated key-value pairs)
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        append_tmp(tmp, tmp_idx, at(iter));
        ++iter;
    }
    ++iter;

    int num_info_tokens = split(tmp, ';', tmp_split);
    for (int i = 0; i < num_info_tokens; ++i) {
        char *key_value = &tmp_split[MAX_TOKEN_LEN*i];
        int j = 0;
        while (j < (MAX_TOKEN_LEN - 1) && key_value[j] != '=' && key_value[j] != '\0') {
            key[j] = key_value[j];
            ++j;
        }
        key[j] = '\0';
        while (key_value[j] != '=' && key_value[j] != '\0') ++j;
        if (key_value[j] == '=') {
            cuda_strncpy(value, key_value + j + 1, MAX_TOKEN_LEN);
        } else {
            value[0] = '\0';
        }

        int type = getValueFromKeyMap1(key, false);

        if (type == INT_R || type == FLOAT_R) {
            // Number=R: only the REF value (the first one) goes to the DF1 column; the host stores the
            // ALT values in DF2. A String Number=R is all on the host.
            int c = 0;
            while (c < MAX_TOKEN_LEN - 1 && value[c] != '\0' && value[c] != ',') ++c;
            value[c] = '\0';
            type = (type == INT_R) ? INT : FLOAT;
        }

        if (type == INT) {
            // Process INT type
            int el = 0;
            while (el < params->numInfoInt && cuda_strncmp(&(params->int_name[el*MAX_NAME_SIZE]), key, MAX_NAME_SIZE) != 0) ++el;
            if (el < params->numInfoInt) {
                if(cuda_strncmp(&(params->int_name[el*MAX_NAME_SIZE]), "TSA", MAX_NAME_SIZE)==0){
                    // Same codes as tsa_names in CPUVersion
                    int code = -1; // TSA_UNKNOWN
                    if     (!cuda_strncmp(value, "SNV", MAX_TOKEN_LEN))                 code = 0;
                    else if(!cuda_strncmp(value, "insertion", MAX_TOKEN_LEN) ||
                            !cuda_strncmp(value, "INS", MAX_TOKEN_LEN))                 code = 1;
                    else if(!cuda_strncmp(value, "deletion", MAX_TOKEN_LEN) ||
                            !cuda_strncmp(value, "DEL", MAX_TOKEN_LEN))                 code = 2;
                    else if(!cuda_strncmp(value, "inversion", MAX_TOKEN_LEN) ||
                            !cuda_strncmp(value, "INV", MAX_TOKEN_LEN))                 code = 3;
                    else if(!cuda_strncmp(value, "indel", MAX_TOKEN_LEN))               code = 4;
                    else if(!cuda_strncmp(value, "substitution", MAX_TOKEN_LEN))        code = 5;
                    else if(!cuda_strncmp(value, "sequence_alteration", MAX_TOKEN_LEN)) code = 6;
                    params->in_int[el*params->numLines+thID] = code;
                }else{
                    params->in_int[el*params->numLines+thID] = safeAtoi(value);
                }
            }
        } else if (type == FLOAT) {
            // Process FLOAT type
            int el = 0;
            while (el < params->numInfoFloat && cuda_strncmp(&(params->float_name[el*MAX_NAME_SIZE]), key, MAX_NAME_SIZE) != 0) ++el;
            if (el < params->numInfoFloat) {
                params->in_float[el*params->numLines+thID] = safeStof(value);
            }
        } else if (type == FLAG) {
            // Process FLAG type
            int el = 0;
            while (el < params->numInfoFlag && cuda_strncmp(&(params->flag_name[el*MAX_NAME_SIZE]), key, MAX_NAME_SIZE) != 0) ++el;
            //cuda_strncmp
            if (el < params->numInfoFlag) {
                params->in_flag[el*params->numLines+thID] = 1;
            }
        }
    }

    if(!hasSamp){
        return;
    }

    //Getting the format fields
    reset_tmp(tmp, tmp_idx);
    while (at(iter) != '\t' && at(iter) != ' ' && at(iter) != '\n') {
        append_tmp(tmp, tmp_idx, at(iter));
        ++iter;
    }
    ++iter;
    
    // tmp holds the FORMAT template, e.g. GT:AD
    num_sample_tokens = split(tmp, ':', tmp_values);

    // Process each sample; columns missing at the end of the record read as empty samples
    for (int samp = 0; samp < params->numSample; samp++) {
        reset_tmp(tmp, tmp_idx);
        find1 = false;
        while (!find1) {
            if (at(iter) == '\t' || at(iter) == ' ' || at(iter) == '\n') {
                find1 = true;
                iter++;

                if(params->numGT > 0 && (cuda_strncmp(tmp, "./.", MAX_TMP_LEN)==0 || cuda_strncmp(tmp, ".|.", MAX_TMP_LEN)==0)){
                    params->samp_var_id[thID * params->numSample + samp] = thID;
                    params->samp_id[thID * params->numSample + samp] = static_cast<unsigned short>(samp);
                    params->sample_GT[thID * params->numSample + samp] = getValueFromKeyGT(tmp);
                    continue;
                }

                // A sample may drop trailing FORMAT fields: those stay 0 (the columns are zeroed) like on the
                // CPU, instead of reusing the previous sample's tokens still in tmp_split
                const int num_values = split(tmp, ':', tmp_split);
                for (int j = 0; j < num_sample_tokens && j < num_values; j++) {
                    bool find_type = false;
                    bool find_elem = false;
                    while (!find_type) {
                        if (cuda_strncmp(&tmp_values[MAX_TOKEN_LEN*j], "GT", MAX_TOKEN_LEN) == 0 && !params->hasGT) {
                            find_type = true; // undeclared GT: no column, skipped like on the CPU
                        } else if (cuda_strncmp(&tmp_values[MAX_TOKEN_LEN*j], "GT", MAX_TOKEN_LEN) == 0) {
                            // Process GT (Genotype)
                            params->samp_var_id[thID * params->numSample + samp] = thID;
                            params->samp_id[thID * params->numSample + samp] = static_cast<unsigned short>(samp);
                            if (params->numGT > 1) {
                                int num_gt_tokens = split(&tmp_split[MAX_TOKEN_LEN*j], ',', sub_split);

                                for (int k = 0; k < params->numGT; k++) {
                                    params->sample_GT[(k * params->numLines * params->numSample) + (thID * params->numSample) + samp] = getValueFromKeyGT(&sub_split[MAX_TOKEN_LEN*k]);
                                }
                            } else if (params->numGT == 1) {
                                params->sample_GT[thID * params->numSample + samp] = getValueFromKeyGT(&tmp_split[MAX_TOKEN_LEN*j]);
                            }
                            find_type = true;

                        } else if (getValueFromKeyMap1(&tmp_values[MAX_TOKEN_LEN*j], true) == INT_FORMAT) {
                            // Process INT format
                            params->samp_var_id[thID * params->numSample + samp] = thID;
                            params->samp_id[thID * params->numSample + samp] = samp;
                            int el = 0;                     
                            while (el < params->numSampInt && !find_elem) {
                                if (cuda_strncmp_custom(&tmp_values[MAX_TOKEN_LEN*j], &(params->samp_int_name[el*MAX_NAME_SIZE]), MAX_TOKEN_LEN) == 0) {    
                                    //printf("el = %d\n", el);                                
                                    if (params->samp_int_numb[el] == 1) {
                                        params->samp_int[(el * params->numLines * params->numSample) + (thID * params->numSample) + samp] = safeAtoi(&tmp_split[MAX_TOKEN_LEN*j]);
                                    } else {
                                        int num_int_tokens = split(&tmp_split[MAX_TOKEN_LEN*j], ',', sub_split);
                                        for (int i = 0; i < params->samp_int_numb[el]; i++) {
                                            params->samp_int[((el + i) * params->numLines * params->numSample) + (thID * params->numSample + samp)]= (i < num_int_tokens) ? safeAtoi(&sub_split[MAX_TOKEN_LEN*i]) : MISSING_INT; // a '.' value has a single token
                                        }
                                    }
                                    find_elem = true;
                                }
                                el++;
                            }
                            find_type = true;
                        } else if (getValueFromKeyMap1(&tmp_values[MAX_TOKEN_LEN*j], true) == FLOAT_FORMAT) {
                            // Process FLOAT format
                            params->samp_var_id[thID * params->numSample + samp] = thID;
                            params->samp_id[thID * params->numSample + samp] = samp;
                            int el = 0;
                            while (el < params->numSampFloat && !find_elem) {
                                if (cuda_strncmp_custom(&tmp_values[MAX_TOKEN_LEN*j], &(params->samp_float_name[el*MAX_NAME_SIZE]), MAX_TOKEN_LEN) == 0) {
                                    if (params->samp_float_numb[el] == 1) {
                                        params->samp_float[(el * params->numLines * params->numSample) + (thID * params->numSample) + samp] = safeStof(&tmp_split[MAX_TOKEN_LEN*j]);
                                    } else {
                                        int num_float_tokens = split(&tmp_split[MAX_TOKEN_LEN*j], ',', sub_split);
                                        for (int i = 0; i < params->samp_float_numb[el]; i++) {
                                            params->samp_float[((el + i) * params->numLines * params->numSample) + (thID * params->numSample + samp)] = (i < num_float_tokens) ? safeStof(&sub_split[MAX_TOKEN_LEN*i]) : missing_half(); // a '.' value has a single token
                                        }
                                    }
                                    find_elem = true;
                                }
                                el++;
                            }
                            find_type = true;
                        } else if (getValueFromKeyMap1(&tmp_values[MAX_TOKEN_LEN*j], true) == STRING_FORMAT) {
                            // Parsed on the host; the row still gets its ids, as on the CPU
                            params->samp_var_id[thID * params->numSample + samp] = thID;
                            params->samp_id[thID * params->numSample + samp] = samp;
                            find_type = true;
                        } else {
                            const int code_r = getValueFromKeyMap1(&tmp_values[MAX_TOKEN_LEN*j], true);
                            if (code_r == INT_FORMAT_R || code_r == FLOAT_FORMAT_R || code_r == STRING_FORMAT_R) {
                                // Number=R: only the REF value (the first one) goes to the DF3 column; the host
                                // stores the ALT values in DF4, and both values of a String
                                params->samp_var_id[thID * params->numSample + samp] = thID;
                                params->samp_id[thID * params->numSample + samp] = samp;
                                char* v = &tmp_split[MAX_TOKEN_LEN*j];
                                int c = 0;
                                while (c < MAX_TOKEN_LEN - 1 && v[c] != '\0' && v[c] != ',') ++c;
                                v[c] = '\0';
                                if (code_r == INT_FORMAT_R) {
                                    for (int el = 0; el < params->numSampInt; el++) {
                                        if (cuda_strncmp(&tmp_values[MAX_TOKEN_LEN*j], &(params->samp_int_name[el*MAX_NAME_SIZE]), MAX_TOKEN_LEN) == 0) {   // exact name
                                            params->samp_int[(el * params->numLines * params->numSample) + (thID * params->numSample) + samp] = safeAtoi(v);
                                            break;
                                        }
                                    }
                                } else if (code_r == FLOAT_FORMAT_R) {
                                    for (int el = 0; el < params->numSampFloat; el++) {
                                        if (cuda_strncmp(&tmp_values[MAX_TOKEN_LEN*j], &(params->samp_float_name[el*MAX_NAME_SIZE]), MAX_TOKEN_LEN) == 0) {   // exact name
                                            params->samp_float[(el * params->numLines * params->numSample) + (thID * params->numSample) + samp] = safeStof(v);
                                            break;
                                        }
                                    }
                                }
                            }
                            find_type = true;
                        }
                    }
                }
            } else {
                append_tmp(tmp, tmp_idx, at(iter));
                iter++;
            }
        }
    }

}

/**
 * @brief Main parsing kernel that processes VCF lines in batches
 *
 * @param params [in,out] Structure containing all parsing parameters and data
 * @param my_mem [in] Device memory for temporary string operations
 * @param batch_size [in] Number of lines to process per batch
 * @param hasSamp [in] Flag indicating presence of sample data
 *
 * @details 
 *  1. Calculates required iterations based on total lines and batch size
 *  2. Processes each batch using get_vcf_line
 *  3. Handles memory management for temporary operations
 *
 * @note Uses batch processing to handle large files efficiently
 * @warning Ensure my_mem is large enough for all concurrent threads
 */
__global__ void kernel (const KernelParams* __restrict__ params, char* __restrict__ my_mem, int batch_size, bool hasSamp)
{
    int num_iteration = (params->numLines + batch_size - 1)/batch_size;
    for(int i=0; i<num_iteration; i++){
        get_vcf_line(params, my_mem, i, batch_size, hasSamp);
    }
    
}

cudaError_t upload_gt_table(const char (&keys)[NUM_KEYS_GT][MAX_KEY_LENGTH_GT], const char (&values)[NUM_KEYS_GT]){
    const cudaError_t err = cudaMemcpyToSymbol(d_keys_gt, keys, sizeof(keys));
    return err != cudaSuccess ? err : cudaMemcpyToSymbol(d_values_gt, values, sizeof(values));
}

cudaError_t upload_map1_table(const char (&keys)[NUM_KEYS_MAP1][MAX_KEY_LENGTH_MAP1], const int (&values)[NUM_KEYS_MAP1]){
    const cudaError_t err = cudaMemcpyToSymbol(d_keys_map1, keys, sizeof(keys));
    return err != cudaSuccess ? err : cudaMemcpyToSymbol(d_values_map1, values, sizeof(values));
}

cudaError_t launch_parse_kernel(int blocks, int threads, cudaStream_t stream, const KernelParams* params, char* my_mem, int batch_size, bool hasSamp){
    kernel<<<blocks, threads, 0, stream>>>(params, my_mem, batch_size, hasSamp);
    return cudaGetLastError();
}

template<typename T>
__global__ void fill_kernel(T* __restrict__ p, size_t n, T v){
    for(size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x) p[i] = v;
}

cudaError_t fill_missing(int* p, size_t n){
    if(n == 0) return cudaSuccess;
    fill_kernel<<<256, 256>>>(p, n, MISSING_INT);
    return cudaGetLastError();
}

cudaError_t fill_missing(__half* p, size_t n){
    if(n == 0) return cudaSuccess;
    fill_kernel<<<256, 256>>>(p, n, missing_half());
    return cudaGetLastError();
}