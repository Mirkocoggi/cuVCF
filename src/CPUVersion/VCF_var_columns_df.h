/**
 * @file VCF_var_columns_df.h
 * @brief Column-oriented data structures for VCF variant data storage and processing
 * 
 * This header defines the data structures and methods for storing VCF variant information
 * in a column-oriented format. It provides efficient storage and access patterns for
 * variant data including chromosomes, positions, IDs, reference alleles, and INFO fields.
 * 
 * @note This is part of the CPU-only implementation and requires no CUDA dependencies
 */

#ifndef VCF_VARCOLUMNS_H
#define VCF_VARCOLUMNS_H
#include "VCFparser_mt_col_struct.h"
#include "VCF_parsed.h"
#include <chrono>
#include <Imath/half.h>
#include <algorithm>

// FORMAT columns are named <ID> (Number=1) or <ID>0, <ID>1, ... (Number>1): match the first column
// of key exactly. A prefix match picked GQX for GQ when GQX was declared first.
static inline bool format_name_matches(const std::string& name, const std::string& key){
    return name == key || (name.size() == key.size() + 1 && name.back() == '0' && name.compare(0, key.size(), key) == 0);
}

// Numeric conversions for VCF values: a missing value ('.') or a malformed token yields
// MISSING_INT / NaN instead of throwing and aborting the whole parse.
static inline int safe_stoi(const std::string& s){
    try{ return std::stoi(s); }catch(const std::exception&){ return MISSING_INT; }
}
static inline float safe_stof(const std::string& s){
    try{ return std::stof(s); }catch(const std::exception&){ return MISSING_FLOAT; }
}

// TSA names, values not in the table get TSA_UNKNOWN
static const char* const tsa_names[] = {
    "SNV", "insertion", "deletion", "inversion", "indel",
    "substitution", "sequence_alteration"
};
static constexpr int TSA_UNKNOWN = -1;

static inline int tsa_code(const std::string& v){
    if(v == "INS") return 1;
    if(v == "DEL") return 2;
    if(v == "INV") return 3;
    for(int c = 0; c < static_cast<int>(sizeof(tsa_names) / sizeof(tsa_names[0])); c++)
        if(v == tsa_names[c]) return c;
    return TSA_UNKNOWN;
}

/**
 * @brief Constants defining the types of VCF fields
 * 
 * These constants are used to identify different types of fields in the VCF file,
 * including basic types (FLAG, INT, FLOAT, STRING) and their variants for ALT
 * and FORMAT sections.
 */
const int FLAG = 0;
const int INT = 1;
const int FLOAT = 2;
const int STRING = 3;
const int INT_ALT = 4;
const int FLOAT_ALT = 5;
const int STRING_ALT = 6;
const int STRING_FORMAT = 8;
const int INT_FORMAT = 9;
const int FLOAT_FORMAT = 10;
const int STRING_FORMAT_ALT = 11;
const int INT_FORMAT_ALT = 12;
const int FLOAT_FORMAT_ALT = 13;
const int FLAG_FORMAT = 17; // was 11, which collided with STRING_FORMAT_ALT
// Number=R: one value per allele, REF included. The REF value is stored like a Number=1 field (DF1 for
// INFO, DF3 for FORMAT) and the ALT values like a Number=A field (DF2, DF4), in columns with the same name.
const int INT_R = 18;
const int FLOAT_R = 19;
const int STRING_R = 20;
const int INT_FORMAT_R = 21;
const int FLOAT_FORMAT_R = 22;
const int STRING_FORMAT_R = 23;

/**
 * @class var_columns_df
 * @brief Column-oriented data frame for VCF variant data
 * 
 * Stores VCF data in a column-oriented format for efficient processing and memory usage.
 * Each field from the VCF file (CHROM, POS, ID, etc.) is stored in its own vector,
 * allowing for better cache utilization and SIMD processing.
 */

class var_columns_df
{
public:
    /** @brief Vector storing variant numbers for each entry */
    vector<unsigned int> var_number;
    
    /** 
     * @brief Maps chromosome names to compact 16-bit codes
     * @details Provides efficient storage by mapping chromosome names (e.g., "chr1") 
     *          to 16-bit codes
     */
    std::map<std::string, uint16_t> chrom_map;
    
    /** @brief Vector storing chromosome codes sequentially */
    vector<uint16_t> chrom;
    
    /** @brief Vector storing genomic positions */
    vector<unsigned int> pos;
    
    /** @brief Vector storing variant identifiers */
    vector<string> id;
    
    /** @brief Vector storing reference alleles */
    vector<string> ref;
    
    /** @brief Vector storing quality scores in half precision */
    vector<half> qual;

    /** @brief Maps filter names to compact char representations */
    std::map<std::string, char> filter_map;
    
    /** @brief Vector storing filter status codes */
    vector<char> filter;
    
    /** @brief Vector storing float-type INFO fields */
    vector<info_float> in_float;
    
    /** @brief Vector storing flag-type INFO fields */
    vector<info_flag> in_flag;
    
    /** @brief Vector storing string-type INFO fields */
    vector<info_string> in_string;
    
    /** @brief Vector storing integer-type INFO fields */
    vector<info_int> in_int;
    
    /** @brief Maps INFO field names to their indices */
    map<string,int> info_map1;

    // Read-only lookup for the parsing threads: operator[] would insert missing keys into the
    // shared map concurrently (data race). Returns -1 for keys not declared in the header.
    int info_code(const string& key) const {
        auto it = info_map1.find(key);
        return it == info_map1.end() ? -1 : it->second;
    }

    /** @brief Maps FORMAT field names to their type: separate from info_map1, the same ID can be in both */
    map<string,int> format_map1;

    // Same as info_code, for FORMAT keys
    int format_code(const string& key) const {
        auto it = format_map1.find(key);
        return it == format_map1.end() ? -1 : it->second;
    }

    // Per-thread alternative buffers are pre-sized for ~2 ALTs per line; grow them when a chunk needs more.
    void ensure_alt_capacity(alt_columns_df* tmp_alt, int needed)
    {
        if(needed <= 0) return;
        if(static_cast<int>((*tmp_alt).alt.size()) >= needed) return;

        (*tmp_alt).var_id.resize(needed, 0);
        (*tmp_alt).alt.resize(needed, "\0");
        (*tmp_alt).alt_id.resize(needed, static_cast<char>(0));

        for(size_t j = 0; j < (*tmp_alt).alt_int.size(); j++){
            (*tmp_alt).alt_int[j].i_int.resize(needed, MISSING_INT);
        }
        for(size_t j = 0; j < (*tmp_alt).alt_float.size(); j++){
            (*tmp_alt).alt_float[j].i_float.resize(needed, MISSING_FLOAT);
        }
        for(size_t j = 0; j < (*tmp_alt).alt_string.size(); j++){
            (*tmp_alt).alt_string[j].i_string.resize(needed, "\0");
        }
    }

    void ensure_alt_format_capacity(alt_format_df* tmp_alt_format, int needed)
    {
        if(needed <= 0) return;
        if(static_cast<int>((*tmp_alt_format).var_id.size()) >= needed) return;

        (*tmp_alt_format).var_id.resize(needed, 0);
        (*tmp_alt_format).alt_id.resize(needed, static_cast<char>(0));
        (*tmp_alt_format).samp_id.resize(needed, static_cast<unsigned short>(0));

        for(size_t j = 0; j < (*tmp_alt_format).samp_int.size(); j++){
            (*tmp_alt_format).samp_int[j].i_int.resize(needed, MISSING_INT);
        }
        for(size_t j = 0; j < (*tmp_alt_format).samp_float.size(); j++){
            (*tmp_alt_format).samp_float[j].i_float.resize(needed, MISSING_FLOAT);
        }
        for(size_t j = 0; j < (*tmp_alt_format).samp_string.size(); j++){
            (*tmp_alt_format).samp_string[j].i_string.resize(needed, "\0");
        }
        if(!(*tmp_alt_format).sample_GT.GT.empty()){
            (*tmp_alt_format).sample_GT.GT.resize(needed, static_cast<char>(0));
        }
    }


    /**
     * @brief Stores an INFO field with Number=R: the first value (REF) in the DF1 column, the others
     * (one per ALT) in the DF2 column with the same name. A missing value, or a value that the record
     * does not have, is MISSING_INT, NaN or "".
     *
     * @param code INT_R, FLOAT_R or STRING_R
     * @param key Field ID (name of both columns)
     * @param vals The comma separated values ('.' is a single token)
     * @param i Index of the variant (DF1 row)
     * @param tmp_alt Per-thread DF2 rows; the rows of this variant start at base
     * @param base First DF2 row of this variant
     * @param local_alt Number of ALT alleles of this variant
     */
    void store_info_r(int code, const string& key, const vector<string>& vals, long i,
                      alt_columns_df* tmp_alt, int base, int local_alt)
    {
        const string ref = vals.empty() ? "" : vals[0];
        auto to_half = [](const string& v) -> half {
            try { return (half)safe_stof(v); } catch (const std::exception&) { return MISSING_FLOAT; }
        };
        if(code == INT_R){
            for(auto& c : in_int) if(c.name == key){ c.i_int[i] = safe_stoi(ref); break; }
            for(auto& c : (*tmp_alt).alt_int) if(c.name == key){
                for(int y = 0; y < local_alt; y++)
                    c.i_int[base + y] = y + 1 < (int)vals.size() ? safe_stoi(vals[y + 1]) : MISSING_INT;
                break;
            }
        }else if(code == FLOAT_R){
            for(auto& c : in_float) if(c.name == key){ c.i_float[i] = to_half(ref); break; }
            for(auto& c : (*tmp_alt).alt_float) if(c.name == key){
                for(int y = 0; y < local_alt; y++)
                    c.i_float[base + y] = y + 1 < (int)vals.size() ? to_half(vals[y + 1]) : MISSING_FLOAT;
                break;
            }
        }else if(code == STRING_R){
            for(auto& c : in_string) if(c.name == key){ c.i_string[i] = ref; break; }
            for(auto& c : (*tmp_alt).alt_string) if(c.name == key){
                for(int y = 0; y < local_alt; y++)
                    c.i_string[base + y] = y + 1 < (int)vals.size() ? vals[y + 1] : "";
                break;
            }
        }
    }

    /**
     * @brief Parses a VCF line and populates the variant columns
     * 
     * @param line Pointer to the VCF line buffer
     * @param start Starting position in the line buffer
     * @param end Ending position in the line buffer
     * @param i Index of the current variant
     * @param tmp_alt Pointer to temporary alternative allele storage
     * @param tmp_num_alt Pointer to store number of alternative alleles
     * 
     * @details This function parses a single line from a VCF file and populates
     * the corresponding columns (CHROM, POS, ID, REF, etc.) in the data frame.
     * It handles both basic fields and complex INFO fields.
     */
    void get_vcf_line_in_var_columns(char *line, long start, long end, long i, alt_columns_df* tmp_alt, int *tmp_num_alt)
    { 
        // Reads stop at the end of the record: past it every char is '\n', so a short record ends its
        // fields there instead of reading into the next record (or past the body on the last one)
        auto at = [&](long k) -> char { return start + k < end ? line[start + k] : '\n'; };
        bool find1 = false;
        long iter=0;
        int local_alt = 1;
        string tmp="";
        vector<string> tmp_split;
        vector<string> tmp_format_split;
        
        if(at(iter)=='\n'){
            iter++;
        } 

        //Chromosome
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                // chrom_map is filled before the parallel parse (prebuild_chrom_filter_maps): read only here
                auto chrom_it = chrom_map.find(tmp);
                chrom[i] = (chrom_it != chrom_map.end()) ? chrom_it->second : uint16_t(0);
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Position
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                try{
                    pos[i] = stoul(tmp);
                }catch(const std::exception& e){
                    pos[i] = 0;
                }
                
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //ID
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                id[i] = tmp;
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Reference
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                ref[i] = tmp;
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Alternative
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                split_on(tmp_split, tmp, ',');
                local_alt = tmp_split.size();
                ensure_alt_capacity(tmp_alt, (*tmp_num_alt) + local_alt);
                for(int y = 0; y<local_alt; y++){
                    (*tmp_alt).alt[(*tmp_num_alt)+y] = tmp_split[y];
                    (*tmp_alt).alt_id[(*tmp_num_alt)+y] = (char)y;
                    (*tmp_alt).var_id[(*tmp_num_alt)+y] = var_number[i];
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Quality
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                if(strcmp(&tmp[0], ".")==0){
                    qual[i] = -1.0f; // missing QUAL, as on the GPU backend
                }else{
                    try{
                        qual[i] = (half)safe_stof(tmp);
                    }catch (const std::exception& e){
                        qual[i] = 0;
                    }
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }
        
        //Filter
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                // filter_map is filled before the parallel parse (prebuild_chrom_filter_maps): read only here
                auto filter_it = filter_map.find(tmp);
                filter[i] = (filter_it != filter_map.end()) ? filter_it->second : static_cast<char>(0);
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Info
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                vector<string> tmp_el;
                split_on(tmp_el, tmp, ';'); // Split INFO field into individual key-value pairs
                vector<string> tmp_elems;
                for(int ii=0; ii<tmp_el.size(); ii++){
                    split_on(tmp_elems, tmp_el[ii], '='); // Separate INFO field identifier from its value content
                    bool find_info_type = false;
                    bool find_info_elem = false;
                    if(tmp_elems.size()==2){
                        while(!find_info_type){
                            if(info_code(tmp_elems[0])==INT){
                                //Int
                                bool isAlt = false;
                                int el=0;
                                while(!find_info_elem){
                                    if(in_int[el].name == tmp_elems[0]){
                                        in_int[el].i_int[i] = (tmp_elems[0] == "TSA") ? tsa_code(tmp_elems[1]) : safe_stoi(tmp_elems[1]);
                                        find_info_elem = true;
                                    }
                                    el++; 
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==FLOAT){
                                //Float
                                int el=0;
                                while(!find_info_elem){
                                    if(in_float[el].name == tmp_elems[0]){
                                        try{
                                            in_float[el].i_float[i] = (half)safe_stof(tmp_elems[1]);
                                        }catch (const std::exception& e){
                                            in_float[el].i_float[i] = MISSING_FLOAT;
                                        }
                                        find_info_elem = true;
                                    } 
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==STRING){
                                //String
                                int el=0;
                                while(!find_info_elem){
                                    if(in_string[el].name == tmp_elems[0]){
                                        in_string[el].i_string[i] = tmp_elems[1];
                                        find_info_elem = true;
                                    } 
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==INT_ALT){
                                //Int Alt
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_int[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt).alt_int[el].i_int[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? safe_stoi(tmp_split[y]) : MISSING_INT; // "." has a single token
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==FLOAT_ALT){
                                //Float Alt
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_float[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        
                                        for(int y = 0; y<local_alt; y++){
                                            try{
                                                (*tmp_alt).alt_float[el].i_float[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? (half)safe_stof(tmp_split[y]) : MISSING_FLOAT; // "." has a single token
                                            }catch (const std::exception& e){
                                                (*tmp_alt).alt_float[el].i_float[(*tmp_num_alt)+y] = MISSING_FLOAT;
                                            }
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==STRING_ALT){
                                //String Alt
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_string[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt).alt_string[el].i_string[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? tmp_split[y] : ""; // "." has a single token
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;                            
                            }else if(info_code(tmp_elems[0])==INT_R || info_code(tmp_elems[0])==FLOAT_R || info_code(tmp_elems[0])==STRING_R){
                                // Number=R: the REF value to DF1, the ALT values to DF2
                                split_on(tmp_split, tmp_elems[1], ',');
                                store_info_r(info_code(tmp_elems[0]), tmp_elems[0], tmp_split, i, tmp_alt, *tmp_num_alt, local_alt);
                                find_info_type = true;
                            }else{
                                find_info_type = true;
                            }
                        }
                    }else{
                        if((info_code(tmp_elems[0])==FLAG) && strcmp(&tmp_elems[0][0],"")){
                            //Flag
                            int el=0;
                            const int nFlags = static_cast<int>(in_flag.size());
                            while(!find_info_elem){
                                if(el>=nFlags){
                                    find_info_elem = true;
                                }
                                if(in_flag[el].name == tmp_elems[0]){
                                    in_flag[el].i_flag[i] = 1;
                                    find_info_elem = true;
                                }
                                el++;
                            }
                                
                        }
                        tmp_elems.clear();
                    }
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }
        (*tmp_num_alt) = (*tmp_num_alt)+local_alt;
    }

    /**
     * @brief Parses a VCF line with FORMAT fields and populates data structures
     * 
     * @param line Raw VCF line buffer
     * @param start Starting position in line buffer
     * @param end Ending position in line buffer
     * @param i Current variant index
     * @param tmp_alt Alternative allele storage
     * @param tmp_num_alt Number of alternative alleles counter
     * @param sample Sample data storage
     * @param FORMAT FORMAT field specifications
     * @param tmp_num_alt_format Alternative format entry counter
     * @param tmp_alt_format Alternative format storage
     * 
     * @details Processes a VCF line containing FORMAT fields by:
     *   1. Extracting basic variant information (CHROM, POS, etc.)
     *   2. Processing alternative alleles
     *   3. Handling INFO fields
     *   4. Parsing FORMAT template
     *   5. Processing sample-specific data according to FORMAT
     * 
     * @note Handles both fixed-format and alternative format fields
     */
    void get_vcf_line_in_var_columns_format(char *line, long start, long end, long i, alt_columns_df* tmp_alt, int *tmp_num_alt, sample_columns_df* sample, header_element* FORMAT, int *tmp_num_alt_format, alt_format_df* tmp_alt_format)
    {
        // Reads stop at the end of the record: past it every char is '\n', so a short record ends its
        // fields there instead of reading into the next record (or past the body on the last one)
        auto at = [&](long k) -> char { return start + k < end ? line[start + k] : '\n'; };
        bool find1 = false;
        long iter=0;
        int local_alt = 1;
        string tmp="";
        vector<string> tmp_split;
        vector<string> tmp_format_split;
        vector<string> tmp_subSplit;

        //Chromosome
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                // chrom_map is filled before the parallel parse (prebuild_chrom_filter_maps): read only here
                auto chrom_it = chrom_map.find(tmp);
                chrom[i] = (chrom_it != chrom_map.end()) ? chrom_it->second : uint16_t(0);
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Position
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                try{
                    pos[i] = stoul(tmp);
                }catch(const std::exception& e){
                    pos[i] = 0;
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //ID
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                id[i] = tmp;
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Reference
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                ref[i] = tmp;
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Alternatives
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                split_on(tmp_split, tmp, ',');
                local_alt = tmp_split.size();
                ensure_alt_capacity(tmp_alt, (*tmp_num_alt) + local_alt);
                for(int y = 0; y<local_alt; y++){
                    (*tmp_alt).alt[(*tmp_num_alt)+y] = tmp_split[y];
                    (*tmp_alt).alt_id[(*tmp_num_alt)+y] = (char)y;
                    (*tmp_alt).var_id[(*tmp_num_alt)+y] = var_number[i];
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Quality
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                if(strcmp(&tmp[0], ".")==0){
                    qual[i] = (half)-1.0f; // missing QUAL, as on the GPU backend
                }else{
                    try{
                        qual[i] = (half)safe_stof(tmp);
                    }catch (const std::exception& e){
                        qual[i] = 0;
                    }
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Filter
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                // filter_map is filled before the parallel parse (prebuild_chrom_filter_maps): read only here
                auto filter_it = filter_map.find(tmp);
                filter[i] = (filter_it != filter_map.end()) ? filter_it->second : static_cast<char>(0);
            }else{
                tmp += at(iter);
                iter++;
            }
        }

        //Info
        tmp="";
        find1=false;
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                vector<string> tmp_el;
                split_on(tmp_el, tmp, ';'); // Split INFO field into individual key-value pairs
                vector<string> tmp_elems;
                for(int ii=0; ii<tmp_el.size(); ii++){
                    split_on(tmp_elems, tmp_el[ii], '='); // Separate INFO field identifier from its value content
                    bool find_info_type = false;
                    bool find_info_elem = false;
                    if(tmp_elems.size()==2){
                        while(!find_info_type){
                            if(info_code(tmp_elems[0])==INT){
                                //Int
                                bool isAlt = false;
                                int el=0;
                                while(!find_info_elem){
                                    if(in_int[el].name == tmp_elems[0]){
                                        in_int[el].i_int[i] = (tmp_elems[0] == "TSA") ? tsa_code(tmp_elems[1]) : safe_stoi(tmp_elems[1]);
                                        find_info_elem = true;
                                    }
                                    el++; 
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==FLOAT){
                                //Float                  
                                int el=0;
                                while(!find_info_elem){
                                    if(in_float[el].name == tmp_elems[0]){
                                        try{
                                            in_float[el].i_float[i] = (half)safe_stof(tmp_elems[1]);
                                        }catch (const std::exception& e){
                                            in_float[el].i_float[i] = MISSING_FLOAT;
                                        }
                                        find_info_elem = true;
                                    } 
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==STRING){
                                //String                                
                                int el=0;
                                while(!find_info_elem){
                                    if(in_string[el].name == tmp_elems[0]){
                                        in_string[el].i_string[i] = tmp_elems[1];
                                        find_info_elem = true;
                                    } 
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==INT_ALT){
                                //Int Alternatives
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_int[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt).alt_int[el].i_int[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? safe_stoi(tmp_split[y]) : MISSING_INT; // "." has a single token
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==FLOAT_ALT){
                                //Float Alt
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_float[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        for(int y = 0; y<local_alt; y++){
                                            try{
                                                (*tmp_alt).alt_float[el].i_float[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? (half)safe_stof(tmp_split[y]) : MISSING_FLOAT; // "." has a single token
                                            }catch (const std::exception& e){
                                                (*tmp_alt).alt_float[el].i_float[(*tmp_num_alt)+y] = MISSING_FLOAT;
                                            }
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;
                            }else if(info_code(tmp_elems[0])==STRING_ALT){
                                //String Alt
                                int el=0;
                                while(!find_info_elem){
                                    if((*tmp_alt).alt_string[el].name == tmp_elems[0]){
                                        split_on(tmp_split, tmp_elems[1], ',');
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt).alt_string[el].i_string[(*tmp_num_alt)+y] = y < (int)tmp_split.size() ? tmp_split[y] : ""; // "." has a single token
                                        }
                                        find_info_elem = true;
                                    }
                                    el++;
                                }
                                find_info_type = true;   
                            }else if(info_code(tmp_elems[0])==INT_R || info_code(tmp_elems[0])==FLOAT_R || info_code(tmp_elems[0])==STRING_R){
                                // Number=R: the REF value to DF1, the ALT values to DF2
                                split_on(tmp_split, tmp_elems[1], ',');
                                store_info_r(info_code(tmp_elems[0]), tmp_elems[0], tmp_split, i, tmp_alt, *tmp_num_alt, local_alt);
                                find_info_type = true;
                            }else{
                                find_info_type = true;
                            }
                        }
                    }else{
                        if((info_code(tmp_elems[0])==FLAG) && strcmp(&tmp_elems[0][0],"")){
                            //Flag
                            int el=0;
                            while(!find_info_elem){
                                if(in_flag[el].name == tmp_elems[0]){
                                    in_flag[el].i_flag[i] = 1;
                                    find_info_elem = true;
                                } 
                                el++;
                            }
                        }
                        tmp_elems.clear();
                    }
                }
            }else{
                tmp += at(iter);
                iter++;
            }
        }
        (*tmp_num_alt) = (*tmp_num_alt)+local_alt;

        //Format decomposition
        tmp="";
        find1=false;

        //Format's template
        while(!find1){
            if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                find1 = true;
                iter++;
                split_on(tmp_format_split, tmp, ':');
            }else{
                tmp += at(iter);
                iter++;
            }
        }
        
        //Format's data
        int samp;
        // Sample columns missing at the end of the record read as empty samples (at() gives '\n' there)
        for(samp = 0; samp < (*sample).numSample; samp++){
            tmp="";
            find1=false;
            while(!find1){
                if(at(iter)=='\t'||at(iter)==' '||at(iter)=='\n'){
                    find1 = true;
                    iter++;
                    split_on(tmp_split, tmp, ':');
                    const int samp_base = *tmp_num_alt_format; // first DF4 row of this sample
                    int samp_rows = 0;                         // DF4 rows it needs: the longest Number=A field
                    vector<string> tmp_sub;
                    for(int j = 0; j < tmp_split.size() && j < tmp_format_split.size(); j++){ // extra values have no FORMAT key
                        bool find_type = false;
                        bool find_elem = false;
                        while(!find_type){
                            if(!strcmp(tmp_format_split[j].c_str(), "GT") && (*FORMAT).hasGT){ // an undeclared GT has no column
                                (*sample).var_id[i*(*sample).numSample + samp] = var_number[i];
                                
                                (*sample).samp_id[i*(*sample).numSample + samp] =  static_cast<unsigned short>(samp);
                                if((*sample).sample_GT.size() > 1){ //sample_columns_df* sample, alt_format_df* tmp_alt_format
                                    tmp_sub;
                                    split_on(tmp_sub, tmp_split[j], ',');
                                    for(int k=0; k < (*sample).sample_GT[0].numb; k++){ 
                                        (*sample).sample_GT[k].GT[i*(*sample).numSample + samp] = (*sample).gt_code(tmp_sub[k]);
                                    }
                                }else if((*sample).sample_GT.size() == 1){
                                    (*sample).sample_GT[0].GT[i*(*sample).numSample + samp] = (*sample).gt_code(tmp_split[j]);
                                }else{
                                    split_on(tmp_sub, tmp_split[j], ',');
                                    local_alt = tmp_sub.size();
                                    ensure_alt_format_capacity(tmp_alt_format, (*tmp_num_alt_format) + local_alt);
                                    for(int y = 0; y<local_alt; y++){
                                        //Fill a tuple for each alternatives
                                        (*tmp_alt_format).var_id[(*tmp_num_alt_format) + y] = var_number[i];
                                        (*tmp_alt_format).samp_id[(*tmp_num_alt_format) + y] = samp;
                                        (*tmp_alt_format).alt_id[(*tmp_num_alt_format) + y] = (char)y;
                                        (*tmp_alt_format).sample_GT.GT[(*tmp_num_alt_format) + y] = (*tmp_alt_format).gt_code(tmp_sub[y]);
                                    }
                                    samp_rows = std::max(samp_rows, local_alt);
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == STRING_FORMAT || format_code(tmp_format_split[j] + std::to_string(1)) == STRING_FORMAT){
                                //String - deterministic
                                (*sample).var_id[i*(*sample).numSample + samp] = var_number[i];
                                (*sample).samp_id[i*(*sample).numSample + samp] =  static_cast<unsigned short>(samp);
                                int el = 0;
                                
                                while(!find_elem){
                                    if(format_name_matches((*sample).samp_string[el].name, tmp_format_split[j])){
                                        if((*sample).samp_string[el].numb==1){ //String with numb = 1
                                            //Update the corresponding cell
                                            (*sample).samp_string[el].i_string[i*(*sample).numSample + samp] = tmp_split[j];
                                        }else{
                                            //String with numb > 1 (separated by commas)
                                            //Iterate over the alternatives (lists with the same name + ascending number, e.g., el1, el2, ...)
                                            //referred with 'el + number'
                                            vector<string> tmp_sub;
                                            split_on(tmp_sub, tmp_split[j], ',');
                                            for(int k = 0; k<(*sample).samp_string[el].numb; k++){
                                                // A '.' value has a single token
                                                (*sample).samp_string[el+k].i_string[i*(*sample).numSample + samp] = k < (int)tmp_sub.size() ? tmp_sub[k] : "";
                                            }
                                        }
                                        find_elem = true;
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == INT_FORMAT || format_code(tmp_format_split[j] + std::to_string(1)) == INT_FORMAT){
                                //Integer - deterministic
                                (*sample).var_id[i*(*sample).numSample + samp] = var_number[i];
                                (*sample).samp_id[i*(*sample).numSample + samp] = samp;
                                int el = 0;
                                while(!find_elem){
                                    if(format_name_matches((*sample).samp_int[el].name, tmp_format_split[j])){
                                        if((*sample).samp_int[el].numb==1){
                                            //Integer with numb = 1
                                            (*sample).samp_int[el].i_int[i*(*sample).numSample + samp] = safe_stoi(tmp_split[j]);
                                        }else{
                                            //Integer with numb > 1
                                            vector<string> tmp_sub;
                                            split_on(tmp_sub, tmp_split[j], ',');
                                            // k, not i: i is the record index. A '.' value has a single token.
                                            for(int k = 0; k<(*sample).samp_int[el].numb; k++){
                                                (*sample).samp_int[el+k].i_int[i*(*sample).numSample + samp] = k < (int)tmp_sub.size() ? safe_stoi(tmp_sub[k]) : MISSING_INT;
                                            }
                                        }
                                        find_elem = true;
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == FLOAT_FORMAT || format_code(tmp_format_split[j] + std::to_string(1)) == FLOAT_FORMAT){
                                //Float - deterministic
                                (*sample).var_id[i*(*sample).numSample + samp] = var_number[i];
                                (*sample).samp_id[i*(*sample).numSample + samp] = samp;
                                int el = 0;
                                while(!find_elem){
                                    if(format_name_matches((*sample).samp_float[el].name, tmp_format_split[j])){
                                        if((*sample).samp_float[el].numb==1){
                                            //Float with numb = 1
                                            try{ //Check if format is 10E-40 to crop to 0
                                                (*sample).samp_float[el].i_float[i*(*sample).numSample + samp] = (half)safe_stof(tmp_split[j]);
                                            }catch (const std::exception& e){
                                                (*sample).samp_float[el].i_float[i*(*sample).numSample + samp] = MISSING_FLOAT;
                                            }
                                        }else{
                                            //Float with numb > 1
                                            vector<string> tmp_sub;
                                            split_on(tmp_sub, tmp_split[j], ',');
                                            // k, not i: i is the record index. A '.' value has a single token.
                                            for(int k = 0; k<(*sample).samp_float[el].numb; k++){
                                                (*sample).samp_float[el+k].i_float[i*(*sample).numSample + samp] = k < (int)tmp_sub.size() ? (half)safe_stof(tmp_sub[k]) : MISSING_FLOAT;
                                            }
                                        }
                                        find_elem = true;
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == STRING_FORMAT_ALT){
                                //String alternatives
                                split_on(tmp_sub, tmp_split[j], ',');
                                local_alt = tmp_sub.size();
                                ensure_alt_format_capacity(tmp_alt_format, (*tmp_num_alt_format) + local_alt);
                                int el = 0;
                                while(!find_elem){
                                    //Search the corresponding element
                                    if(!(*tmp_alt_format).samp_string[el].name.compare(tmp_format_split[j])){
                                        for(int y = 0; y<local_alt; y++){
                                            //Fill a tuple for each alternatives
                                            (*tmp_alt_format).var_id[(*tmp_num_alt_format) + y] = var_number[i];
                                            (*tmp_alt_format).samp_id[(*tmp_num_alt_format) + y] = samp;
                                            (*tmp_alt_format).alt_id[(*tmp_num_alt_format) + y] = (char)y;
                                            (*tmp_alt_format).samp_string[el].i_string[(*tmp_num_alt_format) + y] = tmp_sub[y];
                                        }
                                        find_elem = true;
                                        samp_rows = std::max(samp_rows, local_alt);
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == INT_FORMAT_ALT){
                                //Integer alternatives
                                split_on(tmp_sub, tmp_split[j], ',');
                                local_alt = tmp_sub.size();
                                ensure_alt_format_capacity(tmp_alt_format, (*tmp_num_alt_format) + local_alt);
                                int el = 0;
                                while(!find_elem){
                                    //Search the corresponding element
                                    if(!(*tmp_alt_format).samp_int[el].name.compare(tmp_format_split[j])){
                                        //Fill a tuple for each alternatives
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt_format).var_id[(*tmp_num_alt_format) + y] = var_number[i];
                                            (*tmp_alt_format).samp_id[(*tmp_num_alt_format) + y] = samp;
                                            (*tmp_alt_format).alt_id[(*tmp_num_alt_format) + y] = (char)y;
                                            (*tmp_alt_format).samp_int[el].i_int[(*tmp_num_alt_format) + y] = safe_stoi(tmp_sub[y]);
                                        }
                                        find_elem = true;
                                        samp_rows = std::max(samp_rows, local_alt);
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == FLOAT_FORMAT_ALT){
                                //Float alternatives
                                split_on(tmp_sub, tmp_split[j], ',');
                                local_alt = tmp_sub.size();
                                ensure_alt_format_capacity(tmp_alt_format, (*tmp_num_alt_format) + local_alt);
                                int el = 0;
                                while(!find_elem){ 
                                    //Search the corresponding element
                                    if(!(*tmp_alt_format).samp_float[el].name.compare(tmp_format_split[j])){
                                        //Fill a tuple for each alternatives
                                        for(int y = 0; y<local_alt; y++){
                                            (*tmp_alt_format).var_id[(*tmp_num_alt_format) + y] = var_number[i];
                                            (*tmp_alt_format).samp_id[(*tmp_num_alt_format) + y] = samp;
                                            (*tmp_alt_format).alt_id[(*tmp_num_alt_format) + y] = (char)y;
                                            try{
                                                (*tmp_alt_format).samp_float[el].i_float[(*tmp_num_alt_format) + y] = (half)safe_stof(tmp_sub[y]);
                                            }catch (const std::exception& e){
                                                (*tmp_alt_format).samp_float[el].i_float[(*tmp_num_alt_format) + y] = MISSING_FLOAT;
                                            }
                                        }
                                        find_elem = true;
                                        samp_rows = std::max(samp_rows, local_alt);
                                    }
                                    el++;
                                }
                                find_type = true;
                            }else if(format_code(tmp_format_split[j]) == INT_FORMAT_R ||
                                     format_code(tmp_format_split[j]) == FLOAT_FORMAT_R ||
                                     format_code(tmp_format_split[j]) == STRING_FORMAT_R){
                                // Number=R: the first value (REF) to the DF3 column, the others (one per ALT)
                                // to DF4 rows of the DF4 column with the same name
                                const int code = format_code(tmp_format_split[j]);
                                const string& key = tmp_format_split[j];
                                const size_t cell = i*(*sample).numSample + samp;
                                (*sample).var_id[cell] = var_number[i];
                                (*sample).samp_id[cell] = static_cast<unsigned short>(samp);
                                split_on(tmp_sub, tmp_split[j], ',');
                                const string& ref = tmp_sub[0];
                                const int n_alt_values = (int)tmp_sub.size() - 1;   // "." has a single token: no ALT value
                                if(n_alt_values > 0) ensure_alt_format_capacity(tmp_alt_format, samp_base + n_alt_values);
                                auto put_rows = [&](auto&& set_value){
                                    for(int y = 0; y < n_alt_values; y++){
                                        (*tmp_alt_format).var_id[samp_base + y] = var_number[i];
                                        (*tmp_alt_format).samp_id[samp_base + y] = samp;
                                        (*tmp_alt_format).alt_id[samp_base + y] = (char)y;
                                        set_value(samp_base + y, tmp_sub[y + 1]);
                                    }
                                };
                                if(code == INT_FORMAT_R){
                                    for(auto& c : (*sample).samp_int) if(c.name == key){ c.i_int[cell] = safe_stoi(ref); break; }
                                    for(auto& c : (*tmp_alt_format).samp_int) if(c.name == key){
                                        put_rows([&](int row, const string& v){ c.i_int[row] = safe_stoi(v); });
                                        break;
                                    }
                                }else if(code == FLOAT_FORMAT_R){
                                    auto to_half = [](const string& v) -> half {
                                        try { return (half)safe_stof(v); } catch (const std::exception&) { return MISSING_FLOAT; }
                                    };
                                    for(auto& c : (*sample).samp_float) if(c.name == key){ c.i_float[cell] = to_half(ref); break; }
                                    for(auto& c : (*tmp_alt_format).samp_float) if(c.name == key){
                                        put_rows([&](int row, const string& v){ c.i_float[row] = to_half(v); });
                                        break;
                                    }
                                }else{
                                    for(auto& c : (*sample).samp_string) if(c.name == key){ c.i_string[cell] = ref; break; }
                                    for(auto& c : (*tmp_alt_format).samp_string) if(c.name == key){
                                        put_rows([&](int row, const string& v){ c.i_string[row] = v; });
                                        break;
                                    }
                                }
                                samp_rows = std::max(samp_rows, n_alt_values);
                                find_type = true;
                            }else{
                                // Unsupported or undeclared FORMAT field: skip it (the loop never ended otherwise)
                                find_type = true;
                            }
                        }
                    }

                    // The Number=A fields of this sample share the same DF4 rows: advance once, by the longest
                    (*tmp_num_alt_format) = samp_base + samp_rows;

                }else{
                    tmp += at(iter);
                    iter++;
                }
            }
        }
        
    }

    /**
     * @brief Print the VCF variant columns data frame
     * 
     * @param num_lines 
     */
    void print(long num_lines){
        // Reverse lookup of a code in chrom_map / filter_map
        auto name_of = [](const auto& m, auto code) -> std::string {
            for (const auto& pair : m) if (pair.second == code) return pair.first;
            return "nan";
        };
        cout << "VarID\tChrom\tPos\tID\tRef\tQUAL\tFilter\tFlag\t\tInt\t\tFloat\t\tString" << endl;
        long iter = (num_lines > static_cast<long>(var_number.size())) ? var_number.size() : num_lines;
        for(long i=0; i<iter; i++){
            cout << var_number[i] << "\t" << name_of(chrom_map, chrom[i]) << "\t" << pos[i] << "\t"
                 << id[i] << "\t" << ref[i] << "\t";
            if (static_cast<float>(qual[i]) != -1.0f) cout << static_cast<float>(qual[i]) << "\t";
            else cout << ".\t";
            cout << name_of(filter_map, filter[i]) << "\t";

            for(size_t j=0; j<in_flag.size(); j++){
                if (i < static_cast<long>(in_flag[j].i_flag.size()) && in_flag[j].i_flag[i]) cout << in_flag[j].name << ";";
            }
            cout << "\t";
            for(size_t j=0; j<in_int.size(); j++){
                if (i < static_cast<long>(in_int[j].i_int.size())) cout << in_int[j].name << ": " << in_int[j].i_int[i] << " ";
            }
            cout << "\t";
            for(size_t j=0; j<in_float.size(); j++){
                if (i < static_cast<long>(in_float[j].i_float.size())) cout << in_float[j].name << ": " << static_cast<float>(in_float[j].i_float[i]) << " ";
            }
            cout << "\t";
            for(size_t j=0; j<in_string.size(); j++){
                if (i < static_cast<long>(in_string[j].i_string.size())) cout << in_string[j].name << ": " << in_string[j].i_string[i] << " ";
            }
            cout << endl;
        }
    }
};

#endif