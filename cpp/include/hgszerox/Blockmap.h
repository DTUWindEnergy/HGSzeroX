// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#ifndef BLOCKMAP_H
#define BLOCKMAP_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

// Geometric line-of-sight blockage computation.
//
// The rows of vertexC are the T terminals (0..T-1), then any extra points, then the R roots (the last R rows).
// For each available inter-terminal link e = (u, v) and root r, terminal t is marked blocked if segment (u, v)
// crosses the segment from root r to target(t, r), where target(t, r) is:
//   - t (terminal t itself) when blockageTargets is empty (default),
//   - excluded (never blocked) when target == -1,
//   - the point vertexC[target] otherwise: a terminal or an extra point (0 <= target < vertexC.size() - R).
//
// When linkAvailable is not empty, links with !linkAvailable[e] are skipped and their output rows remain zeroed.
struct BlockmapInput
{
	int nTerminals = 0;
	int nRoots = 1;
	std::span < const std::array < double, 2 > > vertexC;			// T terminals, any extra points, then R roots
	std::span < const std::array < int, 2 > > links;
	std::span < const char > linkAvailable;							// Empty, or one entry per inter-terminal link
	std::span < const int > blockageTargets;						// Empty, or T * R entries, terminal-major
};

// Validates nRoots, nTerminals, vertexC finiteness/size, and link endpoint bounds.
void validateBlockmapGeometry(const BlockmapInput & input);

// Computes LSB-first uint64_t blockage words of shape (E, R, ceil(T / 64)).
// Resizes and fills out; returns wordsPerRow = ceil(T / 64).
// When validateGeometry is false, assumes T, R, vertexC, and links were already validated by the caller
// and validates only blockageTargets.
int computeLinkBlockmapWords(const BlockmapInput & input, std::vector < uint64_t > & out, bool validateGeometry = true);

// Computes big-endian packed uint8_t blockage bytes of shape (E, R, ceil(T / 8)),
// matching numpy.packbits(..., bitorder='big') / bitarray(endian='big').
// Resizes and fills out; returns bytesPerRow = ceil(T / 8).
int computeLinkBlockmapBytes(const BlockmapInput & input, std::vector < uint8_t > & out);

#endif
