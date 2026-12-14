#ifndef BLOCKMAP_H
#define BLOCKMAP_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// Geometric line-of-sight blockage computation.
//
// Terminals are 0..T-1 and roots are T..T+R-1 in vertexC (flattened (T + R, 2), row-major).
// For each active link e = (u, v) and root r, terminal t is marked blocked if segment (u, v)
// crosses the segment from root r to target(t, r), where target(t, r) is:
//   - t (terminal t itself) when blockageTargets is empty (default),
//   - excluded (never blocked) when target == -1,
//   - terminal target's coordinate vertexC[target] when 0 <= target < T,
//   - blockageCoords[target - T] when T <= target < T + nbBlockageCoords.
//
// When linkLength != nullptr, links with !std::isfinite(linkLength[e]) are skipped and their
// output rows remain zeroed.
struct BlockmapInput
{
	int nbTerminals = 0;
	int nbRoots = 1;
	const double * vertexC = nullptr;
	size_t nbVertices = 0;
	const std::array < int, 2 > * links = nullptr;
	size_t nbLinks = 0;
	const double * linkLength = nullptr;
	const int * blockageTargets = nullptr;
	size_t nbBlockageTargets = 0;
	const double * blockageCoords = nullptr;
	size_t nbBlockageCoords = 0;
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
