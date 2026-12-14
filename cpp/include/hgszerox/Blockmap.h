#ifndef BLOCKMAP_H
#define BLOCKMAP_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

// Geometric line-of-sight blockage computation.
//
// Terminals are 0..T-1 and roots are T..T+R-1 in the rows of vertexC.
// For each active link e = (u, v) and root r, terminal t is marked blocked if segment (u, v)
// crosses the segment from root r to target(t, r), where target(t, r) is:
//   - t (terminal t itself) when blockageTargets is empty (default),
//   - excluded (never blocked) when target == -1,
//   - terminal target's coordinate vertexC[target] when 0 <= target < T,
//   - blockageCoords[target - T] when T <= target < T + blockageCoords.size().
//
// When linkLength is not empty, links with !std::isfinite(linkLength[e]) are skipped and their
// output rows remain zeroed.
struct BlockmapInput
{
	int nbTerminals = 0;
	int nbRoots = 1;
	std::span < const std::array < double, 2 > > vertexC;			// T + R rows
	std::span < const std::array < int, 2 > > links;
	std::span < const double > linkLength;							// Empty, or one entry per link
	std::span < const int > blockageTargets;						// Empty, or T * R entries, terminal-major
	std::span < const std::array < double, 2 > > blockageCoords;
};

// Validates nbRoots, nbTerminals, vertexC finiteness/size, and link endpoint bounds.
void validateBlockmapGeometry(const BlockmapInput & input);

// Computes LSB-first uint64_t blockage words of shape (E, R, ceil(T / 64)).
// Resizes and fills out; returns wordsPerRow = ceil(T / 64).
// When validateGeometry is false, assumes T, R, vertexC, and links were already validated by the caller
// and validates only blockageCoords / blockageTargets.
int computeLinkBlockmapWords(const BlockmapInput & input, std::vector < uint64_t > & out, bool validateGeometry = true);

// Computes big-endian packed uint8_t blockage bytes of shape (E, R, ceil(T / 8)),
// matching numpy.packbits(..., bitorder='big') / bitarray(endian='big').
// Resizes and fills out; returns bytesPerRow = ceil(T / 8).
int computeLinkBlockmapBytes(const BlockmapInput & input, std::vector < uint8_t > & out);

#endif
