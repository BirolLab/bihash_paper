/*
 *
 * bihash_benchmark.cpp
 * Author: Johnathan Wong
 * Canada's Michael Smith Genome Sciences Centre at BC Cancer
 * Modified from nttest.cpp by Hamid Mohamadi
 */

#include <string>
#include <iostream>
#include <limits>
#include <iomanip>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <vector>
#include <algorithm>
#include <stdint.h>
#include <string_view>
#include <unistd.h>
#include <getopt.h>
#include "seqgen.hpp"
#include "rabin_karp.hpp"
#include "BloomFilter.hpp"
#include <btllib/bihash.hpp>
#include <btllib/seq.hpp>
#ifdef _OPENMP
#include <omp.h>
#endif

#define PROGRAM "bihash_benchmark"

static const char VERSION_MESSAGE[] =
    PROGRAM " Version 1.0.0 \n"
            "Written by Johnathan Wong.\n"
            "Copyright 2023 Canada's Michael Smith Genome Science Centre\n";

static const char USAGE_MESSAGE[] =
    "Usage: " PROGRAM " [OPTION]... QUERY\n"
    "Report bugs to jowong@bcgsc.ca.\n";

namespace opt
{
    unsigned threads = 1;
    unsigned kmer_len = 50;
    unsigned ibits = 8;
    unsigned num_hash = 1;
    unsigned dummy; // dummy variable
    unsigned level = 1;
    size_t num_seq;
    size_t len_seq;
    size_t num_seq_db;
    size_t len_seq_db;
    unsigned method;
    bool input_flag = false;
    bool uniformity = false;
    bool hash_print = false;
    bool ram = false;
    bool dir = false;
    uint64_t testArray[1000] = {0};
} // namespace opt

using namespace std;

static const char shortopts[] = "k:h:j:q:l:t:g:a:iuzy:rd";

enum
{
    OPT_HELP = 1,
    OPT_VERSION
};

static const struct option longopts[] = {
    {"method", required_argument, NULL, 'a'},
    {"threads", required_argument, NULL, 'j'},
    {"kmer", required_argument, NULL, 'k'},
    {"seq_num", required_argument, NULL, 'q'},
    {"seq_len", required_argument, NULL, 'l'},
    {"hash", required_argument, NULL, 'h'},
    {"db_seq_num", required_argument, NULL, 't'},
    {"db_seq_len", required_argument, NULL, 'g'},
    {"alg", required_argument, NULL, 'a'},
    {"input", no_argument, NULL, 'i'},
    {"level", no_argument, NULL, 'y'},
    {"ram", no_argument, NULL, 'r'},
    {"dir", no_argument, NULL, 'd'},
    {"uniformity", no_argument, NULL, 'u'},
    {"help", no_argument, NULL, OPT_HELP},
    {"version", no_argument, NULL, OPT_VERSION},
    {NULL, 0, NULL, 0}};

static const std::string itm[] = {
    "biHash-CG",
    "biHash-CC",
    "biHash-CA",
    "biHash-CT",
    "biHash-2base",
    "biHash-3base-CT",
    "biHash-3base-GA",
    "CityHash",
    "MurmurHash",
    "xxHash",
    "Rabin-Karp"
};

void check_file(const char *file_name)
{
    std::ifstream in(file_name);
    std::string first_line;
    bool good = static_cast<bool>(getline(in, first_line));
    in.close();
    if (!good)
    {
        std::cout << "Error in reading file: " << file_name << "\n";
        exit(EXIT_FAILURE);
    }
    if (first_line[0] != '>')
    {
        std::cout << "Error in file format: " << file_name << "\n";
        exit(EXIT_FAILURE);
    }
}

bool get_seq(std::ifstream &file_stream, std::string &line)
{
    bool good = false;
    std::string hline;
    line.clear();

    do
    {
        good = static_cast<bool>(getline(file_stream, hline));
        if (hline[0] == '>' && !line.empty())
            break; // !line.empty() for the first rec
        if (hline[0] != '>')
            line += hline;
    } while (good);
    if (!good && !line.empty())
        good = true;

    return good;
}

void load_seq_bihash(BloomFilter &my_filter, const string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;
    uint64_t hash_val;
    my_filter.insert(seq.c_str(), hash_val);
    for (size_t i = 1; i < seq.size() - opt::kmer_len + 1; i++)
    {
        my_filter.insert(hash_val, seq[i - 1], seq[i + opt::kmer_len - 1]);
    }
}
void load_seq_bihashCG(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CG");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}

void load_seq_bihashCC(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CC");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}

void load_seq_bihashCA(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CA");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}

void load_seq_bihashCT(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CT");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}

void load_seq_bihashDirectionalCT(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHashDirectional hasher(seq, 1, opt::kmer_len, "CT");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}

void load_seq_bihashDirectionalGA(BloomFilter &my_filter, const std::string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;

    btllib::BiHashDirectional hasher(seq, 1, opt::kmer_len, "GA");

    while (hasher.roll()) {
        my_filter.insert(hasher.hashes()[0]);
    }
}


void load_seq_mumur(BloomFilter &my_filter, const string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        my_filter.insertMur(kmer.c_str());
    }
}

void load_seq_city(BloomFilter &my_filter, const string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        my_filter.insertCit(kmer.c_str());
    }
}

void load_seq_xxhash(BloomFilter &my_filter, const string &seq)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        my_filter.insertXxh(kmer.c_str());
    }
}

void loadBf(BloomFilter &my_filter, const char *faqFile)
{
    check_file(faqFile);
    ifstream file_stream(faqFile);
    bool good = true;

#ifdef _OPENMP
#pragma omp parallel
#endif

    for (string line; good;)
    {

#ifdef _OPENMP
#pragma omp critical(file_stream)
#endif

        good = get_seq(file_stream, line);
        if (good)
        {
            /*if (itm[opt::method] == "CityHash") {
                load_seq_city(my_filter, line);
            }
            else if (itm[opt::method] == "MurmurHash") {
                load_seq_murmur(my_filter, line);
            }
            else if (itm[opt::method] == "xxHash") {
                load_seq_xxhash(my_filter, line);
            }
            else*/ if (itm[opt::method] == "biHash-CG") {
                load_seq_bihashCG(my_filter, line);
            }
            else if (itm[opt::method] == "biHash-CC") {
                load_seq_bihashCC(my_filter, line);
            }
            else if (itm[opt::method] == "biHash-CA") {
                load_seq_bihashCA(my_filter, line);
            }
            else if (itm[opt::method] == "biHash-CT") {
                load_seq_bihashCT(my_filter, line);
            }
            else if (itm[opt::method] == "biHash-3base-CT") {
                load_seq_bihashDirectionalCT(my_filter, line);
            }
            else if (itm[opt::method] == "biHash-3base-GA") {
                load_seq_bihashDirectionalGA(my_filter, line);
            }
        }
    }
    file_stream.close();
}

void query_seq_bihash(BloomFilter &my_filter, const string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len)
        return;
    uint64_t hash_val;
    if (my_filter.contains(seq.c_str(), hash_val))
    {
#ifdef _OPENMP
#pragma omp atomic
#endif
        ++false_hit;
    }
    for (size_t i = 1; i < seq.size() - opt::kmer_len + 1; i++)
    {
        if (my_filter.contains(hash_val, seq[i - 1], seq[i + opt::kmer_len - 1]))
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
            ++false_hit;
        }
    }
}

void query_seq_bihash_cg(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CG");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}

void query_seq_bihash_cc(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CC");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}

void query_seq_bihash_ca(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CA");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}

void query_seq_bihash_ct(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHash hasher(seq, 1, opt::kmer_len, "CT");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}

void query_seq_bihashd_ct(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHashDirectional hasher(seq, 1, opt::kmer_len, "CT");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}

void query_seq_bihashd_ga(BloomFilter &my_filter, const std::string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len) return;

    btllib::BiHashDirectional hasher(seq, 1, opt::kmer_len, "GA");

    while (hasher.roll())
    {
        uint64_t h = hasher.hashes()[0];
        if (my_filter.contains(h))
        {
        #ifdef _OPENMP
        #pragma omp atomic
        #endif
            ++false_hit;
        }
    }
}





void query_seq_murmur(BloomFilter &my_filter, const string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        if (my_filter.containsMur(kmer.c_str()))
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
            ++false_hit;
        }
    }
}

void query_seq_city(BloomFilter &my_filter, const string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        if (my_filter.containsCit(kmer.c_str()))
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
            ++false_hit;
        }
    }
}

void query_seq_xxhash(BloomFilter &my_filter, const string &seq, size_t &false_hit)
{
    if (seq.size() < opt::kmer_len)
        return;
    for (size_t i = 0; i < seq.size() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        if (my_filter.containsXxh(kmer.c_str()))
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
            ++false_hit;
        }
    }
}

void query_bf(BloomFilter &my_filter, const char *faqFile)
{
    check_file(faqFile);
    ifstream file_stream(faqFile);
    size_t false_hit = 0, total_kmer = 0;
    bool good = true;
#ifdef _OPENMP
#pragma omp parallel
#endif
    for (string line; good;)
    {
#ifdef _OPENMP
#pragma omp critical(file_stream)
#endif
        good = get_seq(file_stream, line);
        if (good)
        {
            /*if (itm[opt::method] == "CityHash")
            {
                query_seq_city(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "MurmurHash")
            {
                query_seq_murmur(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "xxHash")
            {
                query_seq_xxhash(my_filter, line, false_hit);
            }
            else*/ if (itm[opt::method] == "biHash-CG")
            {
                query_seq_bihash_cg(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "biHash-CC")
            {
                query_seq_bihash_cc(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "biHash-CA")
            {
                query_seq_bihash_ca(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "biHash-CT")
            {
                query_seq_bihash_ct(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "biHash-3base-CT")
            {
                query_seq_bihashd_ct(my_filter, line, false_hit);
            }
            else if (itm[opt::method] == "biHash-3base-GA")
            {
                query_seq_bihashd_ga(my_filter, line, false_hit);
            }
#ifdef _OPENMP
#pragma omp atomic
#endif
            total_kmer += line.size() - opt::kmer_len + 1;
        }
    }
    file_stream.close();
    cout << "total_kmer=" << total_kmer << " ";
    cout << "false_hits=" << false_hit << " %" << setprecision(4) << fixed << (double)false_hit / (double)total_kmer << " ";
}

uint64_t hash_seq_bihash_CG(const string &seq, std::vector<uint64_t>& vec, std::vector<uint64_t>& rev_vec)
{
    using namespace btllib::hashing_internals;
    bool k_equal_len = (opt::kmer_len != seq.length());
    vec = base_forward_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CG_DIMER_TAB);
    rev_vec = base_reverse_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CG_DIMER_TAB);
    volatile uint64_t min_val = std::min(vec[0], rev_vec[0]);

    if (seq.length() == opt::kmer_len) {
        return min_val;
    }
    for (size_t pos = 1; pos < seq.length() - opt::kmer_len - 1; pos += 2) {
        for (int i = 0; i < 2; i++) {
            char out1 = seq[pos + i - 1];
            char out2 = seq[pos + i];
            char in1  = seq[pos + opt::kmer_len + i - 1];
            char in2  = seq[pos + opt::kmer_len + i];

            vec[i] = next_forward_bi_hash(vec[i], opt::kmer_len, out1, out2, in1, in2, CG_DIMER_TAB, MS_TAB_33R_CG, MS_TAB_31L_CG);
            rev_vec[i] = next_reverse_bi_hash(rev_vec[i], opt::kmer_len, out1, out2, in1, in2, CG_DIMER_TAB, MS_TAB_33R_CG, MS_TAB_31L_CG);
            min_val = std::min(vec[i], rev_vec[i]);
        }
    }
    vec[0] = next_forward_bi_hash(
        vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CG_DIMER_TAB, MS_TAB_33R_CG, MS_TAB_31L_CG
    );
    rev_vec[0] = next_reverse_bi_hash(
        rev_vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CG_DIMER_TAB, MS_TAB_33R_CG, MS_TAB_31L_CG
    );
    min_val = std::min(vec[0], rev_vec[0]);

    return min_val;
}

uint64_t hash_seq_bihash_CA(const string &seq, std::vector<uint64_t>& vec, std::vector<uint64_t>& rev_vec)
{
    using namespace btllib::hashing_internals;
    bool k_equal_len = (opt::kmer_len != seq.length());
    vec = base_forward_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CA_DIMER_TAB);
    rev_vec = base_reverse_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CA_DIMER_TAB);
    volatile uint64_t min_val = std::min(vec[0], rev_vec[0]);

    if (seq.length() == opt::kmer_len) {
        return min_val;
    }
    for (size_t pos = 1; pos < seq.length() - opt::kmer_len - 1; pos += 2) {
        for (int i = 0; i < 2; i++) {
            char out1 = seq[pos + i - 1];
            char out2 = seq[pos + i];
            char in1  = seq[pos + opt::kmer_len + i - 1];
            char in2  = seq[pos + opt::kmer_len + i];

            vec[i] = next_forward_bi_hash(vec[i], opt::kmer_len, out1, out2, in1, in2, CA_DIMER_TAB, MS_TAB_33R_CA, MS_TAB_31L_CA);
            rev_vec[i] = next_reverse_bi_hash(rev_vec[i], opt::kmer_len, out1, out2, in1, in2, CA_DIMER_TAB, MS_TAB_33R_CA, MS_TAB_31L_CA);
            min_val = std::min(vec[i], rev_vec[i]);
        }
    }
    vec[0] = next_forward_bi_hash(
        vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CA_DIMER_TAB, MS_TAB_33R_CA, MS_TAB_31L_CA
    );
    rev_vec[0] = next_reverse_bi_hash(
        rev_vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CA_DIMER_TAB, MS_TAB_33R_CA, MS_TAB_31L_CA
    );
    min_val = std::min(vec[0], rev_vec[0]);

    return min_val;
}

uint64_t hash_seq_bihash_CT(const string &seq, std::vector<uint64_t>& vec, std::vector<uint64_t>& rev_vec)
{
    using namespace btllib::hashing_internals;
    bool k_equal_len = (opt::kmer_len != seq.length());
    vec = base_forward_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CT_DIMER_TAB);
    rev_vec = base_reverse_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CT_DIMER_TAB);
    volatile uint64_t min_val = std::min(vec[0], rev_vec[0]);

    if (seq.length() == opt::kmer_len) {
        return min_val;
    }
    for (size_t pos = 1; pos < seq.length() - opt::kmer_len - 1; pos += 2) {
        for (int i = 0; i < 2; i++) {
            char out1 = seq[pos + i - 1];
            char out2 = seq[pos + i];
            char in1  = seq[pos + opt::kmer_len + i - 1];
            char in2  = seq[pos + opt::kmer_len + i];

            vec[i] = next_forward_bi_hash(vec[i], opt::kmer_len, out1, out2, in1, in2, CT_DIMER_TAB, MS_TAB_33R_CT, MS_TAB_31L_CT);
            rev_vec[i] = next_reverse_bi_hash(rev_vec[i], opt::kmer_len, out1, out2, in1, in2, CT_DIMER_TAB, MS_TAB_33R_CT, MS_TAB_31L_CT);
            min_val = std::min(vec[i], rev_vec[i]);
        }
    }
    vec[0] = next_forward_bi_hash(
        vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CT_DIMER_TAB, MS_TAB_33R_CT, MS_TAB_31L_CT
    );
    rev_vec[0] = next_reverse_bi_hash(
        rev_vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CT_DIMER_TAB, MS_TAB_33R_CT, MS_TAB_31L_CT
    );
    min_val = std::min(vec[0], rev_vec[0]);

    return min_val;
}

uint64_t hash_seq_bihash_CC(const string &seq, std::vector<uint64_t>& vec, std::vector<uint64_t>& rev_vec)
{
    using namespace btllib::hashing_internals;
    bool k_equal_len = (opt::kmer_len != seq.length());
    vec = base_forward_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CC_DIMER_TAB);
    rev_vec = base_reverse_bi_hash(seq.c_str(), k_equal_len, opt::kmer_len, CC_DIMER_TAB);
    volatile uint64_t min_val = std::min(vec[0], rev_vec[0]);

    if (seq.length() == opt::kmer_len) {
        return min_val;
    }
    for (size_t pos = 1; pos < seq.length() - opt::kmer_len - 1; pos += 2) {
        for (int i = 0; i < 2; i++) {
            char out1 = seq[pos + i - 1];
            char out2 = seq[pos + i];
            char in1  = seq[pos + opt::kmer_len + i - 1];
            char in2  = seq[pos + opt::kmer_len + i];

            vec[i] = next_forward_bi_hash(vec[i], opt::kmer_len, out1, out2, in1, in2, CC_DIMER_TAB, MS_TAB_33R_CC, MS_TAB_31L_CC);
            rev_vec[i] = next_reverse_bi_hash(rev_vec[i], opt::kmer_len, out1, out2, in1, in2, CC_DIMER_TAB, MS_TAB_33R_CC, MS_TAB_31L_CC);
            min_val = std::min(vec[i], rev_vec[i]);
        }
    }
    vec[0] = next_forward_bi_hash(
        vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CC_DIMER_TAB, MS_TAB_33R_CC, MS_TAB_31L_CC
    );
    rev_vec[0] = next_reverse_bi_hash(
        rev_vec[0], opt::kmer_len,
        seq[seq.length() - opt::kmer_len - 2],
        seq[seq.length() - opt::kmer_len - 1],
        seq[seq.length() - 2],
        seq[seq.length() - 1],
        CC_DIMER_TAB, MS_TAB_33R_CC, MS_TAB_31L_CC
    );
    min_val = std::min(vec[0], rev_vec[0]);

    return min_val;
}


uint64_t hash_seq_bihash_BI(const string &seq)
{
    using namespace btllib::hashing_internals;
    uint64_t fh = base_forward_hash(seq.c_str(), opt::kmer_len, BI_BI_SEED_TAB, BI_BI_DIMER_TAB, BI_BI_TRIMER_TAB, BI_BI_TETRAMER_TAB, BI_BI_CONVERT_TAB);
    uint64_t rh = base_reverse_hash(seq.c_str(), opt::kmer_len, BI_BI_SEED_TAB, BI_BI_DIMER_TAB, BI_BI_TRIMER_TAB, BI_BI_TETRAMER_TAB, BI_BI_RC_CONVERT_TAB);
    volatile uint64_t min_hash = std::min(fh, rh);

    for (size_t i = 1; i <= seq.length() - opt::kmer_len; ++i) {
        char char_out = seq[i - 1];
        char char_in  = seq[i + opt::kmer_len - 1];

        fh = next_forward_hash(fh, opt::kmer_len, char_out, char_in, BI_BI_SEED_TAB, BI_BI_MS_TAB_33R, BI_BI_MS_TAB_31L);
        rh = next_reverse_hash(rh, opt::kmer_len, char_out, char_in, BI_BI_SEED_TAB, BI_BI_MS_TAB_33R, BI_BI_MS_TAB_31L);
        min_hash = std::min(fh, rh);
    }
    return min_hash;
}

uint64_t hash_seq_bihash_directional_CT(const string &seq)
{
    using namespace btllib::hashing_internals;
    uint64_t fh = base_forward_hash(seq.c_str(), opt::kmer_len, BI_CT_SEED_TAB, BI_CT_DIMER_TAB, BI_CT_TRIMER_TAB, BI_CT_TETRAMER_TAB, BI_CT_CONVERT_TAB);
    uint64_t rh = base_reverse_hash(seq.c_str(), opt::kmer_len, BI_CT_SEED_TAB, BI_GA_DIMER_TAB, BI_GA_TRIMER_TAB, BI_GA_TETRAMER_TAB, BI_CT_RC_CONVERT_TAB);
    volatile uint64_t min_hash = std::min(fh, rh);

    for (size_t i = 1; i <= seq.length() - opt::kmer_len; ++i) {
        char char_out = seq[i - 1];
        char char_in  = seq[i + opt::kmer_len - 1];

        fh = next_forward_hash(fh, opt::kmer_len, char_out, char_in, BI_CT_SEED_TAB, BI_CT_MS_TAB_33R, BI_CT_MS_TAB_31L);
        rh = next_reverse_hash(rh, opt::kmer_len, char_out, char_in, BI_CT_SEED_TAB, BI_CT_MS_TAB_33R, BI_CT_MS_TAB_31L);
        min_hash = std::min(fh, rh);
    }
    return min_hash;
}

uint64_t hash_seq_bihash_directional_GA(const string &seq)
{
    using namespace btllib::hashing_internals;
    uint64_t fh = base_forward_hash(seq.c_str(), opt::kmer_len, BI_GA_SEED_TAB, BI_GA_DIMER_TAB, BI_GA_TRIMER_TAB, BI_GA_TETRAMER_TAB, BI_GA_CONVERT_TAB);
    uint64_t rh = base_reverse_hash(seq.c_str(), opt::kmer_len, BI_GA_SEED_TAB, BI_CT_DIMER_TAB, BI_CT_TRIMER_TAB, BI_CT_TETRAMER_TAB, BI_GA_RC_CONVERT_TAB);
    volatile uint64_t min_hash = std::min(fh, rh);

    for (size_t i = 1; i <= seq.length() - opt::kmer_len; ++i) {
        char char_out = seq[i - 1];
        char char_in  = seq[i + opt::kmer_len - 1];

        fh = next_forward_hash(fh, opt::kmer_len, char_out, char_in, BI_GA_SEED_TAB, BI_GA_MS_TAB_33R, BI_GA_MS_TAB_31L);
        rh = next_reverse_hash(rh, opt::kmer_len, char_out, char_in, BI_GA_SEED_TAB, BI_GA_MS_TAB_33R, BI_GA_MS_TAB_31L);
        min_hash = std::min(fh, rh);
    }
    return min_hash;
}

uint64_t hash_seq_bihash_directional_non_dir(const string &seq)
{
    using namespace btllib::hashing_internals;
    uint64_t fh_ct = base_forward_hash(seq.c_str(), opt::kmer_len, BI_CT_SEED_TAB, BI_CT_DIMER_TAB, BI_CT_TRIMER_TAB, BI_CT_TETRAMER_TAB, BI_CT_CONVERT_TAB);
    uint64_t rh_ct = base_reverse_hash(seq.c_str(), opt::kmer_len, BI_CT_SEED_TAB, BI_GA_DIMER_TAB, BI_GA_TRIMER_TAB, BI_GA_TETRAMER_TAB, BI_CT_RC_CONVERT_TAB);

    uint64_t fh_ga = base_forward_hash(seq.c_str(), opt::kmer_len, BI_GA_SEED_TAB, BI_GA_DIMER_TAB, BI_GA_TRIMER_TAB, BI_GA_TETRAMER_TAB, BI_GA_CONVERT_TAB);
    uint64_t rh_ga = base_reverse_hash(seq.c_str(), opt::kmer_len, BI_GA_SEED_TAB, BI_CT_DIMER_TAB, BI_CT_TRIMER_TAB, BI_CT_TETRAMER_TAB, BI_GA_RC_CONVERT_TAB);

    volatile uint64_t min_hash_ct = std::min(fh_ct, rh_ct);
    volatile uint64_t min_hash_ga = std::min(fh_ga, rh_ga);

    for (size_t i = 1; i <= seq.length() - opt::kmer_len; ++i) {
        char char_out = seq[i - 1];
        char char_in  = seq[i + opt::kmer_len - 1];

        fh_ct = next_forward_hash(fh_ct, opt::kmer_len, char_out, char_in, BI_CT_SEED_TAB, BI_CT_MS_TAB_33R, BI_CT_MS_TAB_31L);
        rh_ct = next_reverse_hash(rh_ct, opt::kmer_len, char_out, char_in, BI_CT_SEED_TAB, BI_CT_MS_TAB_33R, BI_CT_MS_TAB_31L);

        fh_ga = next_forward_hash(fh_ga, opt::kmer_len, char_out, char_in, BI_GA_SEED_TAB, BI_GA_MS_TAB_33R, BI_GA_MS_TAB_31L);
        rh_ga = next_reverse_hash(rh_ga, opt::kmer_len, char_out, char_in, BI_GA_SEED_TAB, BI_GA_MS_TAB_33R, BI_GA_MS_TAB_31L);

        min_hash_ct = std::min(fh_ct, rh_ct);
        min_hash_ga = std::min(fh_ga, rh_ga);
    }

    return std::min(min_hash_ct, min_hash_ga);
}


void hash_seq_out_bihash(const std::string &seq)
{
    using btllib::BiHash;
    using btllib::BiHashDirectional;
    using btllib::BiHashBi;

    std::string conv;

    // Pick conversion type based on level
    switch (opt::level) {
        case 1: conv = "CG"; break;
        case 2: conv = "CC"; break;
        case 3: conv = "CA"; break;
        case 4: conv = "CT"; break;
        case 5: conv = "CT"; break; // directional
        case 6: conv = "GA"; break; // directional
        case 7: conv = "CTGA"; break; // bidirectional
        default:
            std::cerr << "Invalid level\n";
            return;
    }

    // Instantiate the correct hasher type
    if (opt::level <= 4) {
        BiHash hasher(seq, 1, opt::kmer_len, conv);
        while (hasher.roll()) {
             std::cout << ((long double)hasher.hashes()[0] / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
        }
    } else if (opt::level == 7) {
        BiHashBi hasher(seq, 1, opt::kmer_len);
        while (hasher.roll()) {
            std::cout << ((long double)hasher.hashes()[0] / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
        }
    } else {
        BiHashDirectional hasher(seq, 1, opt::kmer_len, conv);
        while (hasher.roll()) {
            std::cout << ((long double)hasher.hashes()[0] / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
        }
    }
}
void hash_seq_out_xxhash(const string &seq)
{

    uint64_t hash_val = 0;
    for (size_t i = 0; i < seq.length() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        hash_val = XXH64(kmer.c_str(), opt::kmer_len, 0);
        std::cout << ((long double)hash_val / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
    }
    if (hash_val)
    {
        ++opt::dummy; // dummy operation so compiler doesnt complain
    }
}

void hash_seq_out_city(const string &seq)
{

    uint64_t hash_val = 0;
    for (size_t i = 0; i < seq.length() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        hash_val = CityHash64(kmer.c_str(), opt::kmer_len);
        std::cout << ((long double)hash_val / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
    }
    if (hash_val)
    {
        ++opt::dummy; // dummy operation so compiler doesnt complain
    }
}

void hash_seq_out_murmur(const string &seq)
{

    uint64_t hash_val = 0;
    for (size_t i = 0; i < seq.length() - opt::kmer_len + 1; i++)
    {
        string kmer = seq.substr(i, opt::kmer_len);
        hash_val = MurmurHash64A(kmer.c_str(), opt::kmer_len, 0);
        std::cout << ((long double)hash_val / (long double)std::numeric_limits<uint64_t>::max()) << std::endl;
    }
    if (hash_val)
    {
        ++opt::dummy; // dummy operation so compiler doesnt complain
    }
}

int64_t hash_seq_rabin_karp(const string &seq)
{

    int k = (int)opt::kmer_len;
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc = btllib::get_reverse_complement(seq);
    std::string ga = btllib::get_bs_conversion(rc, "GA");


    int64_t hash_val_rc = string_search::create_hash(ga, k);
    int64_t hash_val = string_search::create_hash(ct_seq, k);
    volatile int64_t min_val = std::min(hash_val, hash_val_rc);


    for (int i = 1; i < (int)seq.length() - k + 1; i++)
    {
        hash_val = string_search::recalculate_hash(ct_seq, i - 1, i + k - 1, hash_val, k);
        hash_val_rc = string_search::recalculate_hash(ga, i - 1, i + k - 1, hash_val_rc, k);
        min_val = std::min(hash_val, hash_val_rc);

    }
    return min_val;

}


int64_t hash_seq_rabin_karp_non_dir(const string &seq)
{

    int k = (int)opt::kmer_len;
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc = btllib::get_reverse_complement(seq);
    std::string ga = btllib::get_bs_conversion(rc, "GA");
    std::string fw_ga = btllib::get_bs_conversion(seq, "GA");
    std::string rc_ct = btllib::get_bs_conversion(rc, "CT");


    int64_t hash_val_rc = string_search::create_hash(ga, k);
    int64_t hash_val = string_search::create_hash(ct_seq, k);
    volatile int64_t min_val = std::min(hash_val, hash_val_rc);

    int64_t hash_val_rc_ct = string_search::create_hash(rc_ct, k);
    int64_t hash_val_ga = string_search::create_hash(fw_ga, k);
    volatile int64_t min_val_ga = std::min(hash_val_ga, hash_val_rc_ct);


    for (int i = 1; i < (int)seq.length() - k + 1; i++)
    {
        hash_val = string_search::recalculate_hash(ct_seq, i - 1, i + k - 1, hash_val, k);
        hash_val_rc = string_search::recalculate_hash(ga, i - 1, i + k - 1, hash_val_rc, k);
        min_val = std::min(hash_val, hash_val_rc);

        hash_val_ga = string_search::recalculate_hash(fw_ga, i - 1, i + k - 1, hash_val, k);
        hash_val_rc_ct = string_search::recalculate_hash(rc_ct, i - 1, i + k - 1, hash_val_rc, k);
        min_val_ga = std::min(hash_val_ga, hash_val_rc_ct);
    }
    return std::min(min_val, min_val_ga);

}

uint64_t hash_seq_xxhash(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");

    uint64_t hash_val = 0;
    uint64_t hash_val_rc = 0;
    volatile uint64_t min_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        std::string kmer    = ct_seq.substr(i, opt::kmer_len);
        std::string kmer_rc = ga.substr(i, opt::kmer_len);

        hash_val    = XXH64(kmer.data(), kmer.size(), 0);
        hash_val_rc = XXH64(kmer_rc.data(), kmer_rc.size(), 0);

        min_val = std::min(hash_val, hash_val_rc);

    }

    return min_val;
}

uint64_t hash_seq_xxhash_non_dir(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");
    std::string fw_ga  = btllib::get_bs_conversion(seq, "GA");
    std::string rc_ct  = btllib::get_bs_conversion(rc, "CT");

    uint64_t hash_val = 0;
    uint64_t hash_val_ga = 0;
    volatile uint64_t min_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        std::string kmer     = ct_seq.substr(i, opt::kmer_len);
        std::string kmer_rc  = ga.substr(i, opt::kmer_len);

        hash_val = std::min(
            XXH64(kmer.data(), kmer.size(), 0),
            XXH64(kmer_rc.data(), kmer_rc.size(), 0)
        );

        std::string kmer_ga     = fw_ga.substr(i, opt::kmer_len);
        std::string kmer_rc_ct  = rc_ct.substr(i, opt::kmer_len);

        hash_val_ga = std::min(
            XXH64(kmer_ga.data(), kmer_ga.size(), 0),
            XXH64(kmer_rc_ct.data(), kmer_rc_ct.size(), 0)
        );
        min_val = std::min(hash_val, hash_val_ga);

    }
    min_val = std::min(hash_val, hash_val_ga);

    return min_val;
}

uint64_t hash_seq_city_non_dir(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");
    std::string fw_ga  = btllib::get_bs_conversion(seq, "GA");
    std::string rc_ct  = btllib::get_bs_conversion(rc, "CT");

    uint64_t hash_val = 0;
    uint64_t hash_val_ga = 0;
    volatile uint64_t min_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        hash_val = std::min(
            CityHash64(ct_seq.substr(i, opt::kmer_len).data(), opt::kmer_len),
            CityHash64(ga.substr(i, opt::kmer_len).data(), opt::kmer_len)
        );

        hash_val_ga = std::min(
            CityHash64(fw_ga.substr(i, opt::kmer_len).data(), opt::kmer_len),
            CityHash64(rc_ct.substr(i, opt::kmer_len).data(), opt::kmer_len)
        );
        min_val = std::min(hash_val, hash_val_ga);
    }

    min_val = std::min(hash_val, hash_val_ga);

    return min_val;
}
// --- CityHash Standard ---
uint64_t hash_seq_city(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");

    volatile uint64_t hash_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        hash_val = std::min(
            CityHash64(ct_seq.substr(i, opt::kmer_len).data(), opt::kmer_len),
            CityHash64(ga.substr(i, opt::kmer_len).data(), opt::kmer_len)
        );

    }

    return hash_val;
}

uint64_t hash_seq_murmur_non_dir(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");
    std::string fw_ga  = btllib::get_bs_conversion(seq, "GA");
    std::string rc_ct  = btllib::get_bs_conversion(rc, "CT");

    uint64_t hash_val = 0;
    uint64_t hash_val_ga = 0;
    volatile uint64_t min_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        hash_val = std::min(
            MurmurHash64A(ct_seq.substr(i, opt::kmer_len).data(), opt::kmer_len, 0),
            MurmurHash64A(ga.substr(i, opt::kmer_len).data(), opt::kmer_len, 0)
        );

        hash_val_ga = std::min(
            MurmurHash64A(fw_ga.substr(i, opt::kmer_len).data(), opt::kmer_len, 0),
            MurmurHash64A(rc_ct.substr(i, opt::kmer_len).data(), opt::kmer_len, 0)
        );
        min_val = std::min(hash_val, hash_val_ga);
    }

    min_val = std::min(hash_val, hash_val_ga);

    return min_val;
}

uint64_t hash_seq_murmur(const std::string &seq)
{
    std::string ct_seq = btllib::get_bs_conversion(seq, "CT");
    std::string rc     = btllib::get_reverse_complement(seq);
    std::string ga     = btllib::get_bs_conversion(rc, "GA");

    volatile uint64_t hash_val = 0;

    for (size_t i = 0; i <= seq.length() - opt::kmer_len; i++)
    {
        hash_val = std::min(
            MurmurHash64A(ct_seq.substr(i, opt::kmer_len).data(), opt::kmer_len, 0),
            MurmurHash64A(ga.substr(i, opt::kmer_len).data(), opt::kmer_len, 0)
        );
                
    }

    return hash_val;
}

void hash_seq_bihash_multi(const string &seq)
{
    (void)seq;
    return;
}

void hash_seq_xxhash_multi(const string &seq)
{

    string kmer = seq.substr(0, opt::kmer_len);
    uint64_t hash_val = XXH64(kmer.c_str(), opt::kmer_len, 0);
    opt::testArray[0] = hash_val;
    for (unsigned h = 1; h < opt::num_hash; h++)
    {
        opt::testArray[h] = XXH64(kmer.c_str(), opt::kmer_len, h);
    }
    for (size_t i = 1; i < seq.length() - opt::kmer_len + 1; i++)
    {
        kmer = seq.substr(i, opt::kmer_len);
        for (unsigned h = 0; h < opt::num_hash; h++)
        {
            opt::testArray[h] = XXH64(kmer.c_str(), opt::kmer_len, h);
        }
    }
    if (opt::testArray[0])
        ++opt::dummy; // dummy operation so compiler doesnt complain
}

void hash_seq_city_multi(const string &seq)
{

    string kmer = seq.substr(0, opt::kmer_len);
    uint64_t hash_val = CityHash64WithSeed(kmer.c_str(), opt::kmer_len, 0);
    opt::testArray[0] = hash_val;
    for (unsigned h = 1; h < opt::num_hash; h++)
    {
        opt::testArray[h] = CityHash64WithSeed(kmer.c_str(), opt::kmer_len, h);
    }

    for (size_t i = 1; i < seq.length() - opt::kmer_len + 1; i++)
    {
        kmer = seq.substr(i, opt::kmer_len);

        for (unsigned h = 0; h < opt::num_hash; h++)
        {
            opt::testArray[h] = CityHash64WithSeed(kmer.c_str(), opt::kmer_len, h);
        }
    }
    if (opt::testArray[0])
        ++opt::dummy; // dummy operation so compiler doesnt complain
}

void hash_seq_murmur_multi(const string &seq)
{

    string kmer = seq.substr(0, opt::kmer_len);
    uint64_t hash_val = MurmurHash64A(kmer.c_str(), opt::kmer_len, 0);
    opt::testArray[0] = hash_val;
    for (unsigned h = 1; h < opt::num_hash; h++)
    {
        opt::testArray[h] = MurmurHash64A(kmer.c_str(), opt::kmer_len, h);
    }

    for (size_t i = 1; i < seq.length() - opt::kmer_len + 1; i++)
    {
        kmer = seq.substr(i, opt::kmer_len);

        for (unsigned h = 0; h < opt::num_hash; h++)
        {
            opt::testArray[h] = MurmurHash64A(kmer.c_str(), opt::kmer_len, h);
        }
    }
    if (opt::testArray[0])
        ++opt::dummy; // dummy operation so compiler doesnt complain
}

void test_hash_bloom_filter(const char *db_name, const char *file_name)
{

#ifdef _OPENMP
    omp_set_num_threads(opt::threads);
#endif
    std::cout << "#threads=" << opt::threads << "\n";
    for (opt::method = 0; opt::method < 11; opt::method++)
    {
        std::cout << "method=" << itm[opt::method] << " ";
        for (unsigned k = 50; k <= opt::len_seq; k += 100)
        {
            opt::kmer_len = k;
            std::cout << "kmerl=" << opt::kmer_len << "\n";
            for (unsigned i = 1; i < 6; i += 2)
            {
                opt::num_hash = i;
                std::cout << "num_hash=" << opt::num_hash << " ";

#ifdef _OPENMP
                double sTime = omp_get_wtime();
#else
                clock_t start = clock();
#endif

                BloomFilter my_filter(opt::ibits * opt::num_seq_db * (opt::len_seq_db - opt::kmer_len + 1), opt::num_hash, opt::kmer_len);
                loadBf(my_filter, db_name);
                cout << "|popBF|=" << my_filter.getPop() << " ";

#ifdef _OPENMP
                std::cout << "load_time=" << setprecision(4) << fixed << omp_get_wtime() - sTime << "\n";
#else
                std::cout << "load_time=" << setprecision(4) << (double)(clock() - start) / CLOCKS_PER_SEC << "\n";
#endif

#ifdef _OPENMP
                sTime = omp_get_wtime();
#else
                start = clock();
#endif

                query_bf(my_filter, file_name);

#ifdef _OPENMP
                std::cout << "query_time=" << setprecision(4) << fixed << omp_get_wtime() - sTime << "\n";
#else
                std::cout << "query_time=" << setprecision(4) << (double)(clock() - start) / CLOCKS_PER_SEC << "\n";
#endif
            }
        }
        cout << "\n";
    }
}
/*
    "biHash-CG",
    "biHash-CC",
    "biHash-CA",
    "biHash-CT",
    "biHash-3base-CT",*/
void test_hash_time(const char *file_name, bool dir = true)
{
    check_file(file_name);
    cout << "CPU time (sec) for hash algorithms for ";
    cout << "kmer=" << opt::kmer_len << "\n";
    cout << "num_hash=" << opt::num_hash << "\n";
    for (unsigned method = 0; method < 11; method++)
    {
        if (itm[method] == "CityHash")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "MurmurHash")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-CG")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-CT")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-CA")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-CC")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-2base")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-3base-CT")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "biHash-3base-GA")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "xxHash")
        {
        cout << itm[method]<< "\t";
        }
        else if (itm[method] == "Rabin-Karp")
        {
        cout << itm[method]<< "\n";
        }
    }
    if (opt::num_hash > 1)
    {
        for (unsigned method = 0; method < 4; method++)
        {
            opt::dummy = 0;
            ifstream file_stream(file_name);
            string line;
            clock_t sTime = clock();
            while (get_seq(file_stream, line))
            {
                if (itm[method] == "CityHash")
                {
                    hash_seq_city_multi(line);
                }
                else if (itm[method] == "MurmurHash")
                {
                    hash_seq_murmur_multi(line);
                }
                else if (itm[method] == "biHash-CG")
                {
                    hash_seq_bihash_multi(line);
                }
                else if (itm[method] == "biHash-3base-CT")
                {
                    hash_seq_bihash_multi(line);
                }
                else if (itm[method] == "xxHash")
                {
                    hash_seq_xxhash_multi(line);
                }
            }
            cout << (double)(clock() - sTime) / CLOCKS_PER_SEC;
            if (method != 3)
            {
                cout << "\t";
            }
            file_stream.close();
        }
        cout << "\n";
    }
    else
    {   if (dir) {
            for (unsigned method = 0; method < 11; method++)
            {
                opt::dummy = 0;
                ifstream file_stream(file_name);
                string line;
                std::vector<uint64_t> vec(2,2);
                std::vector<uint64_t> rev_vec(2,2);
                clock_t sTime = clock();
                while (get_seq(file_stream, line))
                {
                    if (itm[method] == "CityHash")
                    {
                        hash_seq_city(line);
                    }
                    else if (itm[method] == "MurmurHash")
                    {
                        hash_seq_murmur(line);
                    }
                    else if (itm[method] == "biHash-CG")
                    {
                        hash_seq_bihash_CG(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CT")
                    {
                        hash_seq_bihash_CT(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CA")
                    {
                        hash_seq_bihash_CA(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CC")
                    {
                        hash_seq_bihash_CC(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-2base")
                    {
                        hash_seq_bihash_BI(line);
                    }
                    else if (itm[method] == "biHash-3base-CT")
                    {
                        hash_seq_bihash_directional_CT(line);
                    }
                    else if (itm[method] == "biHash-3base-GA")
                    {
                        hash_seq_bihash_directional_GA(line);
                    }
                    else if (itm[method] == "xxHash")
                    {
                        hash_seq_xxhash(line);
                    }
                    else if (itm[method] == "Rabin-Karp")
                    {
                        hash_seq_rabin_karp(line);
                    }
                }
                    if (itm[method] == "CityHash")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "MurmurHash")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CG")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CT")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CA")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CC")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-2base")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-3base-CT")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-3base-GA")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "xxHash")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "Rabin-Karp")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\n";
                    }
                file_stream.close();
            }
        } else {
            for (unsigned method = 0; method < 11; method++)
            {
                opt::dummy = 0;
                ifstream file_stream(file_name);
                string line;
                std::vector<uint64_t> vec(2,2);
                std::vector<uint64_t> rev_vec(2,2);
                clock_t sTime = clock();
                while (get_seq(file_stream, line))
                {
                    if (itm[method] == "CityHash")
                    {
                        hash_seq_city_non_dir(line);
                    }
                    else if (itm[method] == "MurmurHash")
                    {
                        hash_seq_murmur_non_dir(line);
                    }
                    else if (itm[method] == "biHash-CG")
                    {
                        hash_seq_bihash_CG(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CA")
                    {
                        hash_seq_bihash_CA(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CT")
                    {
                        hash_seq_bihash_CT(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-CC")
                    {
                        hash_seq_bihash_CC(line,vec,  rev_vec);
                    }
                    else if (itm[method] == "biHash-2base")
                    {
                        hash_seq_bihash_BI(line);
                    }
                    else if (itm[method] == "biHash-3base-CT")
                    {
                        hash_seq_bihash_directional_non_dir(line);
                    }
                    else if (itm[method] == "biHash-3base-GA")
                    {
                        hash_seq_bihash_directional_non_dir(line);
                    }
                    else if (itm[method] == "xxHash")
                    {
                        hash_seq_xxhash_non_dir(line);
                    }
                    else if (itm[method] == "Rabin-Karp")
                    {
                        hash_seq_rabin_karp_non_dir(line);
                    }
                }
                    if (itm[method] == "CityHash")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "MurmurHash")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CG")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CT")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CC")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-CA")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-2base")
                    {
                                       cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-3base-CT")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "biHash-3base-GA")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "xxHash")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\t";
                    }
                    else if (itm[method] == "Rabin-Karp")
                    {
                                        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC<< "\n";
                    }
                file_stream.close();
            }
        }
    }
}

void test_hash_ram(const char *file_name, bool dir = true)
{
    check_file(file_name);
    cout << "CPU time (sec) for hash algorithms for ";
    cout << "kmer=" << opt::kmer_len << "\n";
    cout << "num_hash=" << opt::num_hash << "\n";

    if (opt::num_hash > 1)
    {
        opt::dummy = 0;
        ifstream file_stream(file_name);
        string line;
        clock_t sTime = clock();

        // Header print
        std::cout << itm[opt::method] << std::endl;

        while (get_seq(file_stream, line))
        {
            if (itm[opt::method] == "CityHash")
            {
                hash_seq_city_multi(line);
            }
            else if (itm[opt::method] == "MurmurHash")
            {
                hash_seq_murmur_multi(line);
            }
            else if (itm[opt::method] == "biHash-CG" || 
                     itm[opt::method] == "biHash-3base-CT")
            {
                hash_seq_bihash_multi(line);
            }
            else if (itm[opt::method] == "xxHash")
            {
                hash_seq_xxhash_multi(line);
            }
        }
        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC << "\t";
        file_stream.close();
        cout << "\n";
    }
    else
    {
        opt::dummy = 0;
        ifstream file_stream(file_name);
        string line;
        std::vector<uint64_t> vec(2, 2);
        std::vector<uint64_t> rev_vec(2, 2);
        clock_t sTime = clock();

        // Header print
        std::cout << itm[opt::method] << std::endl;

        while (get_seq(file_stream, line))
        {
            if (dir)
            {
                if (itm[opt::method] == "CityHash") hash_seq_city(line);
                else if (itm[opt::method] == "MurmurHash") hash_seq_murmur(line);
                else if (itm[opt::method] == "biHash-CG") hash_seq_bihash_CG(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CT") hash_seq_bihash_CT(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CA") hash_seq_bihash_CA(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CC") hash_seq_bihash_CC(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-2base") hash_seq_bihash_BI(line);
                else if (itm[opt::method] == "biHash-3base-CT") hash_seq_bihash_directional_CT(line);
                else if (itm[opt::method] == "biHash-3base-GA") hash_seq_bihash_directional_GA(line);
                else if (itm[opt::method] == "xxHash") hash_seq_xxhash(line);
                else if (itm[opt::method] == "Rabin-Karp") hash_seq_rabin_karp(line);
            }
            else
            {
                if (itm[opt::method] == "CityHash") hash_seq_city_non_dir(line);
                else if (itm[opt::method] == "MurmurHash") hash_seq_murmur_non_dir(line);
                else if (itm[opt::method] == "biHash-CG") hash_seq_bihash_CG(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CT") hash_seq_bihash_CT(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CA") hash_seq_bihash_CA(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-CC") hash_seq_bihash_CC(line, vec, rev_vec);
                else if (itm[opt::method] == "biHash-2base") hash_seq_bihash_BI(line);
                else if (itm[opt::method] == "biHash-3base-CT") hash_seq_bihash_directional_non_dir(line);
                else if (itm[opt::method] == "biHash-3base-GA") hash_seq_bihash_directional_non_dir(line);
                else if (itm[opt::method] == "xxHash") hash_seq_xxhash_non_dir(line);
                else if (itm[opt::method] == "Rabin-Karp") hash_seq_rabin_karp_non_dir(line);
            }
        }
        cout << (double)(clock() - sTime) / CLOCKS_PER_SEC << "\t";
        file_stream.close();

        cout << "\n" << std::endl;
    }
}

void test_hash_print(const char *file_name)
{
    check_file(file_name);
    cout << "kmer=" << opt::kmer_len << "\n";

    // ---- Print method name ----
    if (itm[opt::method] == "CityHash")
    {
        std::cout << "CityHash" << std::endl;
    }
    else if (itm[opt::method] == "MurmurHash")
    {
        std::cout << "MurmurHash" << std::endl;
    }
    else if (itm[opt::method] == "xxHash")
    {
        std::cout << "xxHash" << std::endl;
    }
    else if (itm[opt::method] == "biHash-CG")
    {
        std::cout << "biHash-CG" << std::endl;
    }
    else if (itm[opt::method] == "biHash-CC")
    {
        std::cout << "biHash-CC" << std::endl;
    }
    else if (itm[opt::method] == "biHash-CA")
    {
        std::cout << "biHash-CA" << std::endl;
    }
    else if (itm[opt::method] == "biHash-CT")
    {
        std::cout << "biHash-CT" << std::endl;
    }
    else if (itm[opt::method] == "biHash-2base")
    {
        std::cout << "biHash-2base" << std::endl;
    }
    else if (itm[opt::method] == "biHash-3base-CT")
    {
        std::cout << "biHash-3base-CT" << std::endl;
    }
    else if (itm[opt::method] == "biHash-3base-GA")
    {
        std::cout << "biHash-3base-GA" << std::endl;
    }

    // ---- Loop sequences ----
    ifstream file_stream(file_name);
    string line;
    while (get_seq(file_stream, line))
    {
        if (itm[opt::method] == "CityHash")
        {
            hash_seq_out_city(line);
        }
        else if (itm[opt::method] == "MurmurHash")
        {
            hash_seq_out_murmur(line);
        }
        else if (itm[opt::method] == "xxHash")
        {
            hash_seq_out_xxhash(line);
        }
        else if (itm[opt::method] == "biHash-CG")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-CC")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-CA")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-CT")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-2base")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-3base-CT")
        {
            hash_seq_out_bihash(line);
        }
        else if (itm[opt::method] == "biHash-3base-GA")
        {
            hash_seq_out_bihash(line);
        }
    }
}

int main(int argc, char **argv)
{

    bool die = false;
    for (int c; (c = getopt_long(argc, argv, shortopts, longopts, NULL)) != -1;)
    {
        std::istringstream arg(optarg != NULL ? optarg : "");
        switch (c)
        {
        case '?':
            die = true;
            break;
        case 'a':
            arg >> opt::method;
            break;
        case 'j':
            arg >> opt::threads;
            break;
        case 'q':
            arg >> opt::num_seq;
            break;
        case 'l':
            arg >> opt::len_seq;
            break;
        case 't':
            arg >> opt::num_seq_db;
            break;
        case 'g':
            arg >> opt::len_seq_db;
            break;
        case 'h':
            arg >> opt::num_hash;
            break;
        case 'k':
            arg >> opt::kmer_len;
            break;
        case 'i':
            opt::input_flag = true;
            break;
        case 'u':
            opt::uniformity = true;
            break;
        case 'z':
            opt::hash_print = true;
            break;
        case 'y':
            arg >> opt::level;
            break;
        case 'r':
            opt::ram = true;
            break;
        case 'd':
            opt::dir = true;
            break;
        case OPT_HELP:
            std::cout << USAGE_MESSAGE;
            exit(EXIT_SUCCESS);
        case OPT_VERSION:
            std::cout << VERSION_MESSAGE;
            exit(EXIT_SUCCESS);
        }
        if (optarg != NULL && !arg.eof())
        {
            std::cout << PROGRAM ": invalid option: `-"
                      << (char)c << optarg << "'\n";
            exit(EXIT_FAILURE);
        }
    }
    if (argc - optind != 1 && argc - optind != 2)
    {
        std::cout << argc - optind << std::endl;
        std::cout << PROGRAM ": missing arguments\n";
        die = true;
    }

    if (die)
    {
        std::cout << "Try `" << PROGRAM
                  << " --help' for more information.\n";
        exit(EXIT_FAILURE);
    }

    const char *file_name(argv[argc - 1]);
    std::cout << "read name: " << argv[argc - 1] << std::endl;

    if (opt::ram)
    {
        if (!opt::input_flag)
        {
            // simulate seqs
            std::cout << "generating reads" << std::endl;
            make_seq(opt::num_seq, opt::len_seq, "seqs.fa");
            test_hash_ram("seqs.fa", opt::dir);
            exit(EXIT_SUCCESS);
        }
        else
        {
            // use existing seqs
            std::cout << "using seqs.fa" << std::endl;
            std::cout << "reads=" << file_name << "\n";
            test_hash_ram(file_name, opt::dir);
            exit(EXIT_SUCCESS);
        }
    }

    if (opt::hash_print)
    {
        if (opt::input_flag)
        {
            std::cout << "using seqs.fa" << std::endl;
            test_hash_print("seqs.fa");
            exit(EXIT_SUCCESS);
        }
        else
        {
            // simulate reads
            std::cout << "generating reads" << std::endl;
            make_seq(opt::num_seq, opt::len_seq, "seqs.fa");
            test_hash_print("seqs.fa");
            exit(EXIT_SUCCESS);
        }
    }

    if (opt::uniformity) // test uniformity
    {
        std::cout << "num_seq=" << opt::num_seq << "\n";         // number of reads
        std::cout << "len_seq=" << opt::len_seq << "\n";         // length of reads
        std::cout << "num_seq_db=" << opt::num_seq_db << "\n";   // number of genes
        std::cout << "len_seq_db=" << opt::len_seq_db << "\n\n"; // length of genes

        if (!opt::input_flag)
        {
            std::cout << "generating DB" << std::endl;
            make_db(opt::num_seq_db, opt::len_seq_db, opt::num_seq, opt::len_seq, "db.fa", "db_seq.fa");
            std::cout << "finished generating DB" << std::endl;
            std::cout << "generating seqs" << std::endl;
            make_seq(opt::num_seq, opt::len_seq, "seqs.fa");
            std::cout << "finished generating seqs" << std::endl;
            test_hash_bloom_filter("db.fa", "seqs.fa");
        }
        else
        {
            const char *db_name(argv[argc - 2]);
            std::cout << "Filling in Bloom filter with: " << argv[argc - 2] << std::endl;
            test_hash_bloom_filter(db_name, file_name);
        }
    }
    else
    {
        if (!opt::input_flag)
        {
            // simulate reads
            std::cout << "generating reads" << std::endl;
            make_seq(opt::num_seq, opt::len_seq, "seqs.fa");
            test_hash_time("seqs.fa", opt::dir);
        }
        else
        {
            // use existing reads
            std::cout << "reads=" << file_name << "\n";
            test_hash_time(file_name, opt::dir);
        }
    }

    return 0;
}
