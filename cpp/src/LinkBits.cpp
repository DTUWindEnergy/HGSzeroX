// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#include "LinkBits.h"

#include <algorithm>

#define XXH_INLINE_ALL
#include <xxhash.h>


void LinkBits::finalize()
{
	hash = XXH3_64bits(words.data(), words.size() * sizeof(uint64_t));
	int count = 0;
	for (const uint64_t word : words)
		count += std::popcount(word);
	if (!unavailable.empty())
	{
		std::ranges::sort(unavailable);
		hash = XXH3_64bits_withSeed(unavailable.data(), unavailable.size() * sizeof(uint64_t), hash);
		count += int(unavailable.size());
	}
	popcount = count;
}
