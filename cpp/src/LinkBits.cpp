#include "LinkBits.h"

#define XXH_INLINE_ALL
#include <xxhash.h>

void LinkBits::finalize()
{
	hash = XXH3_64bits(words.data(), words.size() * sizeof(uint64_t));
	int count = 0;
	for (const uint64_t word : words)
		count += std::popcount(word);
	popcount = count;
}
