#ifndef LINKBITS_H
#define LINKBITS_H

#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _MSC_VER
#include <intrin.h>
#endif

// Compact bitset encoding a topology over ProblemData's E terminal links
// (bits 0 .. E - 1) followed by its T * R feeders (bits E .. E + T * R - 1, terminal-major).
//
// Words are stored LSB-first for native 64-bit bit-testing, popcount and trailing-zero iteration,
// and converted to/from OptiWindNet's big-endian bitarray layout at the API boundary.
class LinkBits
{
public:
	std::vector<uint64_t> words;
	uint64_t hash = 0;
	int nBits = 0;
	int popcount = 0;

	static inline int popcnt64(uint64_t x)
	{
#ifdef _MSC_VER
		return (int)__popcnt64(x);
#else
		return __builtin_popcountll(x);
#endif
	}

	static inline int ctz64(uint64_t x)
	{
#ifdef _MSC_VER
		unsigned long idx = 0;
		_BitScanForward64(&idx, x);
		return (int)idx;
#else
		return __builtin_ctzll(x);
#endif
	}

	void reset(int totalBits)
	{
		nBits = totalBits;
		const size_t nWords = (size_t(totalBits) + 63) / 64;
		if (words.size() != nWords) words.assign(nWords, 0ULL);
		else if (nWords > 0) std::memset(words.data(), 0, nWords * sizeof(uint64_t));
		hash = 0;
		popcount = 0;
	}

	void clear()
	{
		words.clear();
		hash = 0;
		nBits = 0;
		popcount = 0;
	}

	bool empty() const { return nBits == 0; }

	inline void set(int bit)
	{
		words[size_t(bit) >> 6] |= (1ULL << (bit & 63));
	}

	inline bool test(int bit) const
	{
		return ((words[size_t(bit) >> 6] >> (bit & 63)) & 1ULL) != 0;
	}

	// Recompute cached hash and popcount after setting bits.
	void finalize()
	{
		uint64_t h = uint64_t(nBits) * 0x9E3779B97F4A7C15ULL;
		int count = 0;
		for (uint64_t w : words)
		{
			count += popcnt64(w);
			uint64_t x = w + 0x9E3779B97F4A7C15ULL;
			x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
			x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
			h ^= (x ^ (x >> 31)) + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
		}
		hash = h;
		popcount = count;
	}

	bool operator==(const LinkBits & other) const
	{
		return hash == other.hash && nBits == other.nBits && words == other.words;
	}

	int hammingDistance(const LinkBits & other) const
	{
		int diff = 0;
		const size_t n = words.size();
		for (size_t i = 0; i < n; ++i)
			diff += popcnt64(words[i] ^ other.words[i]);
		return diff;
	}

	// Symmetric normalized cable distance in [0, 1]: |A ^ B| / (|A| + |B|).
	// For Radial topologies |A| == |B| == T, so this equals 1 - |A & B| / T.
	double normalizedDistance(const LinkBits & other) const
	{
		const int denom = popcount + other.popcount;
		if (denom == 0) return 0.;
		return double(hammingDistance(other)) / double(denom);
	}

	// Visit every set bit index in [beginBit, endBit) in ascending order.
	template <class Fn>
	void forEachBit(int beginBit, int endBit, Fn && fn) const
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
				const int bit = (w << 6) + ctz64(mask);
				fn(bit);
				mask &= mask - 1ULL;
			}
		}
	}

	// Pack LSB-first 64-bit words into big-endian bitarray bytes (bit 0 = 0x80 of byte 0).
	static void packBigEndianWords(const uint64_t * src, uint8_t * dst, size_t nBytes)
	{
		for (size_t b = 0; b < nBytes; ++b)
			dst[b] = bitReverse(uint8_t((src[b >> 3] >> ((b & 7) * 8)) & 0xFFu));
	}

	// Pack into big-endian bitarray bytes (bit 0 = 0x80 of byte 0), matching OptiWindNet's bitarray(endian='big').
	std::vector<uint8_t> packBigEndian() const
	{
		const size_t nBytes = (size_t(nBits) + 7) / 8;
		std::vector<uint8_t> out(nBytes, 0);
		packBigEndianWords(words.data(), out.data(), nBytes);
		return out;
	}

	// Unpack big-endian bitarray bytes of length ceil(totalBits / 8).
	static LinkBits unpackBigEndian(const uint8_t * data, size_t nBytes, int totalBits)
	{
		const size_t expectedBytes = (size_t(totalBits) + 7) / 8;
		if (nBytes != expectedBytes)
			throw std::invalid_argument("Input linkbits has " + std::to_string(nBytes)
				+ " bytes, expected " + std::to_string(expectedBytes) + " for " + std::to_string(totalBits) + " bits.");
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
