#include "Blockmap.h"
#include "LinkBits.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

void validateBlockmapGeometry(const BlockmapInput & input)
{
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	if (R < 1) throw std::invalid_argument("The problem must have at least one root.");
	if (T < 1) throw std::invalid_argument("The problem must have at least one terminal.");
	if (input.nbVertices != size_t(T) + size_t(R))
		throw std::invalid_argument("VertexC must have one row per terminal plus one per root ("
			+ std::to_string(T + R) + "), got " + std::to_string(input.nbVertices) + ".");
	for (size_t v = 0; v < input.nbVertices; v++)
		if (!std::isfinite(input.vertexC[2 * v]) || !std::isfinite(input.vertexC[2 * v + 1]))
			throw std::invalid_argument("Coordinates must be finite.");
	for (size_t e = 0; e < input.nbLinks; e++)
	{
		const int u = input.links[e][0], v = input.links[e][1];
		if (u < 0 || u >= T || v < 0 || v >= T || u == v)
			throw std::invalid_argument("Link " + std::to_string(e) + " must join two distinct terminals in [0, " + std::to_string(T) + ").");
	}
}

namespace
{

constexpr double PI_EXACT = 3.14159265358979323846;

struct BlockageTarget
{
	double angle;
	double x;
	double y;
	int singleTerm; // >= 0 when this target represents a single terminal; -1 when shared (uses maskOffset)
	int maskOffset; // offset (in words) into groupMasks when singleTerm < 0
};

void validateBlockmapInput(const BlockmapInput & input, bool validateGeometry)
{
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	if (validateGeometry) validateBlockmapGeometry(input);
	for (size_t m = 0; m < input.nbBlockageCoords; m++)
		if (!std::isfinite(input.blockageCoords[2 * m]) || !std::isfinite(input.blockageCoords[2 * m + 1]))
			throw std::invalid_argument("blockageCoords must be finite.");
	if (input.nbBlockageTargets != 0)
	{
		if (input.nbBlockageTargets != size_t(T) * size_t(R))
			throw std::invalid_argument("blockageTargets must be empty or have T * R entries.");
		const int maxTarget = T + (int)input.nbBlockageCoords;
		for (size_t i = 0; i < input.nbBlockageTargets; i++)
		{
			const int target = input.blockageTargets[i];
			if (target < -1 || target >= maxTarget)
				throw std::invalid_argument("blockageTargets entry " + std::to_string(target) + " is out of range [-1, " + std::to_string(maxTarget) + ").");
		}
	}
}

} // namespace

int computeLinkBlockmapWords(const BlockmapInput & input, std::vector < uint64_t > & out, bool validateGeometry)
{
	validateBlockmapInput(input, validateGeometry);
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	const size_t E = input.nbLinks;
	const int W = (T + 63) / 64;
	const size_t linkStride = size_t(R) * size_t(W);
	out.assign(E * linkStride, 0ULL);
	if (E == 0) return W;

	const double * vc = input.vertexC;
	const bool hasTargets = input.nbBlockageTargets != 0;
	const int totalTargetIds = T + (int)input.nbBlockageCoords;

	std::vector < double > termAngle(static_cast<size_t>(T));
	std::vector < BlockageTarget > targets;
	std::vector < double > sortedAngles;
	std::vector < uint64_t > groupMasks;
	std::vector < int > idSlot;
	if (hasTargets) idSlot.resize(size_t(totalTargetIds), -1);

	for (int r = 0; r < R; r++)
	{
		const double rx = vc[2 * size_t(T + r)];
		const double ry = vc[2 * size_t(T + r) + 1];

		for (int t = 0; t < T; t++)
			termAngle[size_t(t)] = std::atan2(vc[2 * size_t(t) + 1] - ry, vc[2 * size_t(t)] - rx);

		targets.clear();
		groupMasks.clear();
		if (!hasTargets)
		{
			targets.reserve(size_t(T));
			for (int t = 0; t < T; t++)
				targets.push_back({termAngle[size_t(t)], vc[2 * size_t(t)], vc[2 * size_t(t) + 1], t, -1});
		}
		else
		{
			std::fill(idSlot.begin(), idSlot.end(), -1);
			targets.reserve(size_t(T));
			for (int t = 0; t < T; t++)
			{
				const int targetId = input.blockageTargets[size_t(t) * size_t(R) + size_t(r)];
				if (targetId < 0) continue;
				int slot = idSlot[size_t(targetId)];
				if (slot < 0)
				{
					double tx, ty, tang;
					if (targetId < T)
					{
						tx = vc[2 * size_t(targetId)];
						ty = vc[2 * size_t(targetId) + 1];
						tang = termAngle[size_t(targetId)];
					}
					else
					{
						const size_t m = size_t(targetId - T);
						tx = input.blockageCoords[2 * m];
						ty = input.blockageCoords[2 * m + 1];
						tang = std::atan2(ty - ry, tx - rx);
					}
					slot = (int)targets.size();
					idSlot[size_t(targetId)] = slot;
					targets.push_back({tang, tx, ty, t, -1});
				}
				else
				{
					BlockageTarget & bt = targets[size_t(slot)];
					if (bt.singleTerm >= 0)
					{
						const int firstT = bt.singleTerm;
						bt.singleTerm = -1;
						bt.maskOffset = (int)groupMasks.size();
						groupMasks.resize(groupMasks.size() + size_t(W), 0ULL);
						groupMasks[size_t(bt.maskOffset) + size_t(firstT >> 6)] |= (1ULL << (firstT & 63));
					}
					groupMasks[size_t(bt.maskOffset) + size_t(t >> 6)] |= (1ULL << (t & 63));
				}
			}
		}

		if (targets.empty()) continue;

		std::sort(targets.begin(), targets.end(), [](const BlockageTarget & a, const BlockageTarget & b) {
			return a.angle < b.angle;
		});
		const size_t K = targets.size();
		sortedAngles.resize(K);
		for (size_t k = 0; k < K; k++) sortedAngles[k] = targets[k].angle;

		const double * angBegin = sortedAngles.data();
		const double * angEnd = angBegin + K;

		for (size_t e = 0; e < E; e++)
		{
			if (input.linkLength != nullptr && !std::isfinite(input.linkLength[e])) continue;

			int u = input.links[e][0];
			int v = input.links[e][1];
			if (u > v) std::swap(u, v);

			const double angU = termAngle[size_t(u)];
			const double angV = termAngle[size_t(v)];
			const double uvAngle = angV - angU;
			const double loAng = angU <= angV ? angU : angV;
			const double hiAng = angU <= angV ? angV : angU;
			if (loAng == hiAng) continue;

			const double ux = vc[2 * size_t(u)];
			const double uy = vc[2 * size_t(u) + 1];
			const double vecX = vc[2 * size_t(v)] - ux;
			const double vecY = vc[2 * size_t(v) + 1] - uy;
			const double rootCross = (rx - ux) * vecY - (ry - uy) * vecX;
			const bool isRootPos = rootCross > 0.;

			uint64_t * dst = out.data() + e * linkStride + size_t(r) * size_t(W);

			auto testRange = [&](size_t first, size_t last) {
				for (size_t k = first; k < last; k++)
				{
					const BlockageTarget & bt = targets[k];
					const double wCross = (bt.x - ux) * vecY - (bt.y - uy) * vecX;
					if (isRootPos ? (wCross <= 0.) : (wCross >= 0.))
					{
						if (bt.singleTerm >= 0)
							dst[size_t(bt.singleTerm >> 6)] |= (1ULL << (bt.singleTerm & 63));
						else
						{
							const uint64_t * mask = groupMasks.data() + size_t(bt.maskOffset);
							for (int w = 0; w < W; w++) dst[w] |= mask[w];
						}
					}
				}
			};

			if (std::fabs(uvAngle) <= PI_EXACT)
			{
				const size_t first = size_t(std::upper_bound(angBegin, angEnd, loAng) - angBegin);
				const size_t last = size_t(std::lower_bound(angBegin + first, angEnd, hiAng) - angBegin);
				testRange(first, last);
			}
			else
			{
				const size_t splitLo = size_t(std::lower_bound(angBegin, angEnd, loAng) - angBegin);
				const size_t splitHi = size_t(std::upper_bound(angBegin + splitLo, angEnd, hiAng) - angBegin);
				testRange(0, splitLo);
				testRange(splitHi, K);
			}
		}
	}

	return W;
}

int computeLinkBlockmapBytes(const BlockmapInput & input, std::vector < uint8_t > & out)
{
	std::vector < uint64_t > words;
	const int W = computeLinkBlockmapWords(input, words);
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	const size_t E = input.nbLinks;
	const int rowBytes = (T + 7) / 8;
	const size_t nbRows = E * size_t(R);
	out.assign(nbRows * size_t(rowBytes), 0);
	for (size_t row = 0; row < nbRows; row++)
		LinkBits::packBigEndianWords(words.data() + row * size_t(W), out.data() + row * size_t(rowBytes), size_t(rowBytes));
	return rowBytes;
}
