#include "Blockmap.h"
#include "LinkBits.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>

void validateBlockmapGeometry(const BlockmapInput & input)
{
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	if (R < 1) throw std::invalid_argument("The problem must have at least one root.");
	if (T < 1) throw std::invalid_argument("The problem must have at least one terminal.");
	if (input.vertexC.size() != size_t(T) + size_t(R))
		throw std::invalid_argument(std::format("VertexC must have one row per terminal plus one per root ({}), got {}.",
			T + R, input.vertexC.size()));
	for (const auto & [x, y] : input.vertexC)
		if (!std::isfinite(x) || !std::isfinite(y))
			throw std::invalid_argument("Coordinates must be finite.");
	for (size_t e = 0; e < input.links.size(); e++)
	{
		const auto [u, v] = input.links[e];
		if (u < 0 || u >= T || v < 0 || v >= T || u == v)
			throw std::invalid_argument(std::format("Link {} must join two distinct terminals in [0, {}).", e, T));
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
	for (const auto & [x, y] : input.blockageCoords)
		if (!std::isfinite(x) || !std::isfinite(y))
			throw std::invalid_argument("blockageCoords must be finite.");
	if (!input.blockageTargets.empty())
	{
		if (input.blockageTargets.size() != size_t(T) * size_t(R))
			throw std::invalid_argument("blockageTargets must be empty or have T * R entries.");
		const int maxTarget = T + (int)input.blockageCoords.size();
		for (int target : input.blockageTargets)
			if (target < -1 || target >= maxTarget)
				throw std::invalid_argument(std::format("blockageTargets entry {} is out of range [-1, {}).", target, maxTarget));
	}
}

} // namespace

int computeLinkBlockmapWords(const BlockmapInput & input, std::vector < uint64_t > & out, bool validateGeometry)
{
	validateBlockmapInput(input, validateGeometry);
	const int T = input.nbTerminals;
	const int R = input.nbRoots;
	const size_t E = input.links.size();
	const int W = (T + 63) / 64;
	const size_t linkStride = size_t(R) * size_t(W);
	out.assign(E * linkStride, 0ULL);
	if (E == 0) return W;

	const auto vc = input.vertexC;
	const bool hasTargets = !input.blockageTargets.empty();
	const int totalTargetIds = T + (int)input.blockageCoords.size();

	std::vector < double > termAngle(static_cast<size_t>(T));
	std::vector < BlockageTarget > targets;
	std::vector < uint64_t > groupMasks;
	std::vector < int > idSlot;
	if (hasTargets) idSlot.resize(size_t(totalTargetIds), -1);

	for (int r = 0; r < R; r++)
	{
		const double rx = vc[size_t(T + r)][0];
		const double ry = vc[size_t(T + r)][1];

		for (int t = 0; t < T; t++)
			termAngle[size_t(t)] = std::atan2(vc[size_t(t)][1] - ry, vc[size_t(t)][0] - rx);

		targets.clear();
		groupMasks.clear();
		if (!hasTargets)
		{
			targets.reserve(size_t(T));
			for (int t = 0; t < T; t++)
				targets.push_back({termAngle[size_t(t)], vc[size_t(t)][0], vc[size_t(t)][1], t, -1});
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
						tx = vc[size_t(targetId)][0];
						ty = vc[size_t(targetId)][1];
						tang = termAngle[size_t(targetId)];
					}
					else
					{
						const size_t m = size_t(targetId - T);
						tx = input.blockageCoords[m][0];
						ty = input.blockageCoords[m][1];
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

		constexpr auto angle = &BlockageTarget::angle;
		std::ranges::sort(targets, {}, angle);
		const size_t K = targets.size();
		// Positions of the first target whose angle is above (upper) or not below (lower) a, from position from
		auto upper = [&](double a, size_t from = 0) { return size_t(std::ranges::upper_bound(targets.begin() + from, targets.end(), a, {}, angle) - targets.begin()); };
		auto lower = [&](double a, size_t from = 0) { return size_t(std::ranges::lower_bound(targets.begin() + from, targets.end(), a, {}, angle) - targets.begin()); };

		for (size_t e = 0; e < E; e++)
		{
			if (!input.linkLength.empty() && !std::isfinite(input.linkLength[e])) continue;

			int u = input.links[e][0];
			int v = input.links[e][1];
			if (u > v) std::swap(u, v);

			const double angU = termAngle[size_t(u)];
			const double angV = termAngle[size_t(v)];
			const double uvAngle = angV - angU;
			const double loAng = angU <= angV ? angU : angV;
			const double hiAng = angU <= angV ? angV : angU;
			if (loAng == hiAng) continue;

			const double ux = vc[size_t(u)][0];
			const double uy = vc[size_t(u)][1];
			const double vecX = vc[size_t(v)][0] - ux;
			const double vecY = vc[size_t(v)][1] - uy;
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
				const size_t first = upper(loAng);
				testRange(first, lower(hiAng, first));
			}
			else
			{
				const size_t splitLo = lower(loAng);
				testRange(0, splitLo);
				testRange(upper(hiAng, splitLo), K);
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
	const size_t E = input.links.size();
	const int rowBytes = (T + 7) / 8;
	const size_t nbRows = E * size_t(R);
	out.assign(nbRows * size_t(rowBytes), 0);
	for (size_t row = 0; row < nbRows; row++)
		LinkBits::packBigEndianWords(std::span(words).subspan(row * size_t(W), size_t(W)),
			std::span(out).subspan(row * size_t(rowBytes), size_t(rowBytes)));
	return rowBytes;
}
