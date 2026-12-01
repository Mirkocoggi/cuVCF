#ifndef DEVICE_DATA_FRAMES_H
#define DEVICE_DATA_FRAMES_H

#include <cuda_fp16.h>
#include <cstdint>

/**
 * @brief Structure containing device pointers for encoding dictionaries.
 * 
 * It holds null-terminated concatenated strings and their relative offset arrays 
 * to quickly map raw bytes into text strings within the CUDA kernel.
 */
struct DeviceMaps {
    char* chrom_strings = nullptr;           ///< Buffer for chromosome strings
    unsigned int* chrom_offsets = nullptr;   ///< Starting offsets for each chromosome string
    char* filter_strings = nullptr;          ///< Buffer for filter strings
    unsigned int* filter_offsets = nullptr;  ///< Starting offsets for each filter string

    char* tsa_strings = nullptr;             ///< Buffer for TSA strings
    unsigned int* tsa_offsets = nullptr;     ///< Starting offsets for TSA
    int tsa_count = 0;
    int chrom_count = 0;                     ///< Entries in chrom_offsets: codes from 0 to chrom_count - 1
};


/**
 * @brief Shadow structure for var_columns_df (DF1) allocated on the device.
 * 
 * Contains core variant data (CHROM, POS, ID, REF, QUAL, FILTER)
 * and general INFO fields at the single-variant level.
 */
struct DeviceVarColumns {
    unsigned int* var_number = nullptr; ///< Sequential variant ID
    uint16_t*     chrom = nullptr;      ///< Chromosome code (16 bit, as chrom_map)
    unsigned int* pos = nullptr;        ///< Position (POS)
    char*         id_data = nullptr;    ///< Flat buffer for ID strings
    unsigned int* id_offsets = nullptr; ///< Offset array for id_data
    char*         ref_data = nullptr;   ///< Flat buffer for REF strings
    unsigned int* ref_offsets = nullptr;///< Offset array for ref_data
    __half*       qual = nullptr;       ///< Quality score in float16 (fp16)
    char*         filter = nullptr;     ///< Raw filter ID
    
    // INFO fields
    int*          in_int = nullptr;     ///< Buffer for integer INFO fields
    __half*       in_float = nullptr;   ///< Buffer for float INFO fields (fp16)
    uint8_t*      in_flag = nullptr;    ///< Buffer for flag (boolean) INFO fields
    char*         int_names = nullptr;  ///< Labels for integer fields
    char*         float_names = nullptr;///< Labels for float fields
    char*         flag_names = nullptr; ///< Labels for flag fields
    char*         in_string_data = nullptr;    ///< Flat buffer containing ALL variant-level INFO strings.
    unsigned int* in_string_offsets = nullptr; ///< Offsets to locate individual strings [num_string_fields * chunk_size].
    char*         string_names = nullptr;      ///< Labels for string INFO fields.
    
    // Dimensions
    int num_int_fields = 0;             ///< Total number of Integer INFO columns
    int num_float_fields = 0;           ///< Total number of Float INFO columns
    int num_flag_fields = 0;            ///< Total number of Flag INFO columns
    int num_string_fields = 0;          ///< Total number of INFO columns of type String.
    int tsa_field = -1;                 ///< Index of TSA among the integer INFO columns, -1 if absent
    int name_stride = 0;                ///< Bytes per name in the *_names tables: longest INFO key + 1

    // Number=R fields: the DF1 column holds the REF value and is written with its DF2 column (dataset constants)
    uint8_t* int_is_r    = nullptr;     ///< [num_int_fields] 1 if the column is the REF part of a Number=R field
    uint8_t* float_is_r  = nullptr;     ///< [num_float_fields]
    uint8_t* string_is_r = nullptr;     ///< [num_string_fields]
};

/**
 * @brief Shadow structure for alt_columns_df (DF2) allocated on the device.
 * 
 * Manages alternative alleles and their associated INFO fields. 
 * Supports the handling of multi-allelic variants.
 */
struct DeviceAltColumns {
    unsigned int* var_id = nullptr;     ///< Variant ID this allele belongs to
    char*         alt_data = nullptr;   ///< Flat buffer for ALT strings
    unsigned int* alt_offsets = nullptr;///< Offset array for alt_data
    unsigned int* alt_start = nullptr;  ///< Starting index in alt_data for the i-th variant
    unsigned int* alt_count = nullptr;  ///< Number of alternative alleles for the i-th variant

    int*          alt_int = nullptr;    ///< Buffer for integer INFO-ALT fields
    __half*       alt_float = nullptr;  ///< Buffer for float INFO-ALT fields (fp16)
    char*         alt_int_names = nullptr;   ///< Labels for integer INFO-ALT fields
    char*         alt_float_names = nullptr; ///< Labels for float INFO-ALT fields
    char*         alt_string_data = nullptr;    ///< Flat buffer containing ALL allele-specific INFO strings.
    unsigned int* alt_string_offsets = nullptr; ///< Offsets to locate strings [num_alt_string_fields * df2_count].
    char*         alt_string_names = nullptr;   ///< Labels for allele-specific string INFO fields.
    
    // Dimensions
    int num_entries = 0;                ///< Total number of DF2 entries for the current chunk
    int num_alt_int_fields = 0;         ///< Number of allele-specific integer fields
    int num_alt_float_fields = 0;       ///< Number of allele-specific float fields
    int num_alt_string_fields = 0;      ///< Number of allele-specific string fields.
    int name_stride = 0;                ///< Bytes per name in the alt_*_names tables: longest INFO key + 1

    // Number=R fields: DF1 column with the REF value of each DF2 column, -1 if not Number=R (dataset constants)
    int* alt_int_ref    = nullptr;      ///< [num_alt_int_fields]
    int* alt_float_ref  = nullptr;      ///< [num_alt_float_fields]
    int* alt_string_ref = nullptr;      ///< [num_alt_string_fields]
};

/**
 * @brief Shadow structure for the sample columns of a chunk (DF3 and DF4), allocated on the device.
 *
 * The kernel builds the text of every sample cell from these columns. A cell is one sample of one
 * variant of the chunk: cell k = r * num_samples + s, with cells = chunk_size * num_samples.
 * The dataset constants (GT texts, column groups) are allocated once and shared by both slots.
 */
struct DeviceSampleColumns {
    int num_samples = 0;                      ///< Total number of samples

    char* format_str    = nullptr;            ///< Constant FORMAT string (e.g., "GT:AD:DP")
    int   format_str_len = 0;                 ///< Length of the FORMAT string

    // --- GT ---
    int           gt_mode    = 0;             ///< 0 = no GT, 1 = GT in DF3, 2 = GT in DF4 (first DF4 row of the cell)
    char*         gt_codes   = nullptr;       ///< DF3 GT code of each cell [cells] (gt_mode 1)
    char*         gt_strings = nullptr;       ///< Text of every GT code, '\0'-terminated (dataset constant)
    unsigned int* gt_offsets = nullptr;       ///< Offset of the text of code c in gt_strings [256] (dataset constant)

    // --- DF3 columns, field by field: column c of cell k is at c * cells + k ---
    int           num_int = 0, num_float = 0, num_string = 0;
    int*          int_vals   = nullptr;
    __half*       float_vals = nullptr;
    char*         string_data    = nullptr;   ///< '\0'-terminated strings; an empty string is a missing value
    unsigned int* string_offsets = nullptr;   ///< Offset of each string in string_data [num_string * cells]

    // --- Groups of DF3 columns written as one field (AB0, AB1, AB2 -> AB): pairs [first, end) (dataset constant) ---
    int  num_int_groups = 0, num_float_groups = 0, num_string_groups = 0;
    int* int_groups    = nullptr;
    int* float_groups  = nullptr;
    int* string_groups = nullptr;

    // --- DF4 rows of the chunk, gathered cell by cell: the rows of cell k are [cell_start[k], cell_start[k] + cell_count[k]) ---
    int           df4_rows   = 0;             ///< Number of gathered DF4 rows in the chunk
    unsigned int* cell_start = nullptr;       ///< [cells]
    unsigned int* cell_count = nullptr;       ///< [cells]
    int           num_alt_int = 0, num_alt_float = 0, num_alt_string = 0;
    int*          alt_int_vals   = nullptr;   ///< Column c of gathered row j at c * df4_rows + j
    __half*       alt_float_vals = nullptr;
    char*         alt_string_data    = nullptr;
    unsigned int* alt_string_offsets = nullptr; ///< [num_alt_string * df4_rows]
    char*         alt_gt = nullptr;           ///< DF4 GT code of each gathered row [df4_rows] (gt_mode 2)
    int  num_alt_int_groups = 0, num_alt_float_groups = 0;
    int* alt_int_groups   = nullptr;          ///< Pairs [first, end) of DF4 columns (dataset constant)
    int* alt_float_groups = nullptr;

    // Number=R fields: DF3 column with the REF value of each DF4 group / string column, -1 if not Number=R
    // (dataset constants). Those DF3 columns are left out of int_groups, float_groups and string_groups.
    int* alt_int_ref    = nullptr;            ///< [num_alt_int_groups]
    int* alt_float_ref  = nullptr;            ///< [num_alt_float_groups]
    int* alt_string_ref = nullptr;            ///< [num_alt_string]
};

#endif