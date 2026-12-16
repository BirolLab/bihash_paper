/*
 *
 * BloomFilter.hpp
 * Author: Hamid Mohamadi
 * Genome Sciences Centre,
 * British Columbia Cancer Agency
 */

#ifndef BLOOMFILTER_H_
#define BLOOMFILTER_H_
#include <string>
#include <stdint.h>
#include <math.h>
#include <fstream>
#include <iostream>
#include <sys/stat.h>
#include <cstring>
#include <cassert>
#include <cstdlib>
#include <stdio.h>
#include <cstring>
#include <btllib/hashing_internals.hpp>
#include "city.h"
#include "xxhash.h"
#include "MurmurHash2.h"

using namespace std;

inline unsigned popCnt(unsigned char x)
{
    return ((0x876543210 >>
             (((0x4332322132212110 >> ((x & 0xF) << 2)) & 0xF) << 2)) >>
            ((0x4332322132212110 >> (((x & 0xF0) >> 2)) & 0xF) << 2)) &
           0xf;
}

class BloomFilter
{
public:
    BloomFilter(size_t filterSize, unsigned hashNum, unsigned kmerSize, const char *fPath) : m_size(filterSize), m_hashNum(hashNum), m_kmerSize(kmerSize)
    {
        m_filter = new unsigned char[(m_size + 7) / 8];
        ifstream myFile(fPath, ios::in | ios::binary);
        myFile.seekg(0, ios::beg);
        myFile.read((char *)m_filter, (m_size + 7) / 8);
        myFile.close();
    }

    BloomFilter(size_t filterSize, unsigned hashNum, unsigned kmerSize) : m_size(filterSize), m_hashNum(hashNum), m_kmerSize(kmerSize)
    {
        m_filter = new unsigned char[(m_size + 7) / 8];
        for (size_t i = 0; i < (m_size + 7) / 8; i++)
            m_filter[i] = 0;
    }

    void insert(const char *kmer)
    {
    (void)kmer;

        /*uint64_t hVal = btllib::aahash_base(kmer, m_kmerSize, 1);
        size_t hLoc = hVal % m_size;
        __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }*/
        return;
    }

    void insert(const char *kmer, uint64_t &hVal)
    {
    (void)kmer;
    (void)hVal;
        /*hVal = btllib::aahash_base(kmer, m_kmerSize, 1);
        size_t hLoc = hVal % m_size;
        __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }*/
        return;
    }

    void insert(const uint64_t &hVal)
    {
        size_t hLoc = hVal % m_size;
        __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }
    }

    void insert(uint64_t &hVal, const char charOut, const char charIn)
    {
            (void)charOut;
             (void)charIn;
    (void)hVal;
        /*hVal = btllib::aahash_roll(hVal, m_kmerSize, charOut, charIn, 1);
        size_t hLoc = hVal % m_size;
        __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }*/
        return;
    }

    void insertMur(const char *kmer)
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = MurmurHash64A(kmer, m_kmerSize, i) % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }
    }

    void insertCit(const char *kmer)
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = CityHash64WithSeed(kmer, m_kmerSize, i) % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }
    }

    void insertXxh(const char *kmer)
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = XXH64(kmer, m_kmerSize, i) % m_size;
            __sync_or_and_fetch(&m_filter[hLoc / 8], (1 << (7 - hLoc % 8)));
        }
    }

    bool contains(const char *kmer) const
    {
    (void)kmer;

        /*uint64_t hVal = btllib::aahash_base(kmer, m_kmerSize, 1);
        size_t hLoc = hVal % m_size;
        if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
            return false;
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }*/
        return true;
    }

    bool contains(const char *kmer, uint64_t &hVal)
    {
    (void)kmer;
    (void)hVal;
        /*hVal = btllib::aahash_base(kmer, m_kmerSize, 1);
        size_t hLoc = hVal % m_size;
        if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
            return false;
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }*/
        return true;
    }

    bool contains(const uint64_t &hVal)
    {
        size_t hLoc = hVal % m_size;
        if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
            return false;
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }
        return true;
    }

    bool contains(uint64_t &hVal, const char charOut, const char charIn)
    {
                    (void)charOut;
             (void)charIn;
    (void)hVal;
        /*hVal = btllib::aahash_roll(hVal, m_kmerSize, charOut, charIn, 1);
        size_t hLoc = hVal % m_size;
        if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
            return false;
        for (unsigned i = 1; i < m_hashNum; i++)
        {
            uint64_t mhVal = hVal * (i ^ m_kmerSize * btllib::hashing_internals::MULTISEED);
            mhVal ^= mhVal >>btllib::hashing_internals::MULTISHIFT;
            size_t hLoc = mhVal % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }*/
        return true;
    }

    bool containsMur(const char *kmer) const
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = MurmurHash64A(kmer, m_kmerSize, i) % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }
        return true;
    }

    bool containsCit(const char *kmer) const
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = CityHash64WithSeed(kmer, m_kmerSize, i) % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }
        return true;
    }

    bool containsXxh(const char *kmer) const
    {
        for (unsigned i = 0; i < m_hashNum; i++)
        {
            size_t hLoc = XXH64(kmer, m_kmerSize, i) % m_size;
            if ((m_filter[hLoc / 8] & (1 << (7 - hLoc % 8))) == 0)
                return false;
        }
        return true;
    }

    void storeFilter(const char *fPath) const
    {
        ofstream myFile(fPath, ios::out | ios::binary);
        myFile.write(reinterpret_cast<char *>(m_filter), (m_size + 7) / 8);
        myFile.close();
    }

    size_t getPop() const
    {
        size_t i, popBF = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ \
                                   : popBF)
#endif
        for (i = 0; i < (m_size + 7) / 8; i++)
            popBF = popBF + popCnt(m_filter[i]);
        return popBF;
    }

    unsigned getHashNum() const
    {
        return m_hashNum;
    }

    unsigned getKmerSize() const
    {
        return m_kmerSize;
    }

    ~BloomFilter()
    {
        delete[] m_filter;
    }

private:
    BloomFilter(const BloomFilter &that); // to prevent copy construction
    unsigned char *m_filter;
    size_t m_size;
    unsigned m_hashNum;
    unsigned m_kmerSize;
};

#endif /* BLOOMFILTER_H_ */
