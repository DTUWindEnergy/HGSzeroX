// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#ifndef LINKBITS_H
#define LINKBITS_H

#include <array>
#include <bit>
#include <concepts>
#include <cstdint>
#include <cstring>
#include <format>
#include <span>
#include <utility>
#include <stdexcept>
#include <vector>

// Compact bitset encoding a topology over ProblemData's E inter-terminal links
// (bits 0 .. E - 1) followed by its T * R feeder links (bits E .. E + T * R - 1, terminal-major).
//
// Words are stored LSB-first for native 64-bit bit-testing, popcount and trailing-zero iteration,
// and converted to/from OptiWindNet's big-endian bitarray layout at the API boundary.
//
// Terminal pairs that are not available inter-terminal links have no bit: an infeasible topology using some keeps them in a
// sorted side list, which the hash, popcount and distances include. Such a topology never reaches the API.
class LinkBits
{
public:
	std::vector<uint64_t> words;
	std::vector<uint64_t> unavailable;	// Sorted terminal pairs (a < b) as (a << 32) | b, after finalize()
	uint64_t hash = 0;
	int nBits = 0;
	int popcount = 0;

	void reset(int totalBits)
	{
		nBits = totalBits;
		const size_t nWords = (size_t(totalBits) + 63) / 64;
		if (words.size() != nWords) words.assign(nWords, 0ULL);
		else if (nWords > 0) std::memset(words.data(), 0, nWords * sizeof(uint64_t));
		unavailable.clear();
		hash = 0;
		popcount = 0;
	}

	void clear()
	{
		words.clear();
		unavailable.clear();
		hash = 0;
		nBits = 0;
		popcount = 0;
	}

	bool empty() const { return nBits == 0; }

	inline void set(int bit)
	{
		words[size_t(bit) >> 6] |= (1ULL << (bit & 63));
	}

	// Record a terminal pair that is not an available inter-terminal link
	void addUnavailable(int a, int b)
	{
		if (a > b) std::swap(a, b);
		unavailable.push_back((uint64_t(uint32_t(a)) << 32) | uint32_t(b));
	}

	inline bool test(int bit) const
	{
		return ((words[size_t(bit) >> 6] >> (bit & 63)) & 1ULL) != 0;
	}

	// Recompute cached hash and popcount after setting bits.
	void finalize();

	// Compare finalized bitsets from the same problem, where the layout and bit count are fixed.
	bool operator==(const LinkBits & other) const
	{
		return hash == other.hash;
	}

	int hammingDistance(const LinkBits & other) const
	{
		int diff = 0;
		const size_t n = words.size();
		for (size_t i = 0; i < n; ++i)
			diff += std::popcount(words[i] ^ other.words[i]);
		if (!unavailable.empty() || !other.unavailable.empty())
			diff += unavailableSymmetricDifference(other);
		return diff;
	}

	// Size of the symmetric difference of the sorted unavailable pairs
	int unavailableSymmetricDifference(const LinkBits & other) const
	{
		const std::vector<uint64_t> & a = unavailable, & b = other.unavailable;
		int common = 0;
		for (size_t i = 0, j = 0; i < a.size() && j < b.size();)
		{
			if (a[i] < b[j]) ++i;
			else if (b[j] < a[i]) ++j;
			else { ++common; ++i; ++j; }
		}
		return int(a.size() + b.size()) - 2 * common;
	}

	// Symmetric normalized cable distance in [0, 1]: |A ^ B| / (|A| + |B|), unavailable pairs included.
	// For Radial topologies |A| == |B| == T, so this equals 1 - |A & B| / T.
	double normalizedDistance(const LinkBits & other) const
	{
		const int denom = popcount + other.popcount;
		if (denom == 0) return 0.;
		return double(hammingDistance(other)) / double(denom);
	}

	// Visit every set bit index in [beginBit, endBit) in ascending order.
	void forEachBit(int beginBit, int endBit, std::invocable<int> auto && fn) const
	{
		if (beginBit >= endBit) return;
		const int firstWord = beginBit >> 6;
		const int lastWord = (endBit - 1) >> 6;
		for (int w = firstWord; w <= lastWord; ++w)
		{
			uint64_t mask = words[size_t(w)];
			if (w == firstWord && (beginBit & 63) != 0)
				mask &= ~((1ULL << (beginBit & 63)) - 1ULL);
			if (w == lastWord && (endBit & 63) != 0)
				mask &= (1ULL << (endBit & 63)) - 1ULL;
			while (mask)
			{
				const int bit = (w << 6) + std::countr_zero(mask);
				fn(bit);
				mask &= mask - 1ULL;
			}
		}
	}

	// Pack LSB-first 64-bit words into the big-endian bitarray bytes of dst (bit 0 = 0x80 of byte 0).
	static void packBigEndianWords(std::span<const uint64_t> src, std::span<uint8_t> dst)
	{
		for (size_t b = 0; b < dst.size(); ++b)
			dst[b] = bitReverse(uint8_t((src[b >> 3] >> ((b & 7) * 8)) & 0xFFu));
	}

	// Pack into big-endian bitarray bytes (bit 0 = 0x80 of byte 0), matching OptiWindNet's bitarray(endian='big').
	// The unavailable pairs have no place there: only topologies without any are packed.
	std::vector<uint8_t> packBigEndian() const
	{
		const size_t nBytes = (size_t(nBits) + 7) / 8;
		std::vector<uint8_t> out(nBytes, 0);
		packBigEndianWords(words, out);
		return out;
	}

	// Unpack big-endian bitarray bytes of length ceil(totalBits / 8).
	static LinkBits unpackBigEndian(std::span<const uint8_t> data, int totalBits)
	{
		const size_t nBytes = data.size();
		const size_t expectedBytes = (size_t(totalBits) + 7) / 8;
		if (nBytes != expectedBytes)
			throw std::invalid_argument(std::format("Input linkbits has {} bytes, expected {} for {} bits.", nBytes, expectedBytes, totalBits));
		if (nBytes > 0 && (totalBits & 7) != 0)
		{
			const uint8_t trailingMask = uint8_t((1u << (8 - (totalBits & 7))) - 1u);
			if ((data[nBytes - 1] & trailingMask) != 0)
				throw std::invalid_argument("Input linkbits has non-zero padding bits.");
		}
		LinkBits result;
		result.reset(totalBits);
		for (size_t b = 0; b < nBytes; ++b)
		{
			const uint64_t v = uint64_t(bitReverse(data[b]));
			result.words[b >> 3] |= v << ((b & 7) * 8);
		}
		result.finalize();
		return result;
	}

	static inline uint8_t bitReverse(uint8_t v)
	{
		static constexpr std::array<uint8_t, 256> TABLE = [] {
			std::array<uint8_t, 256> t{};
			for (int i = 0; i < 256; ++i)
			{
				uint8_t x = uint8_t(i), r = 0;
				for (int k = 0; k < 8; ++k) { r = uint8_t((r << 1) | (x & 1u)); x >>= 1; }
				t[size_t(i)] = r;
			}
			return t;
		}();
		return TABLE[v];
	}
};

#endif
