/*
    This file is part of Mitsuba, a physically based rendering system.

    Copyright (c) 2007-2014 by Wenzel Jakob and others.

    Mitsuba is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License Version 3
    as published by the Free Software Foundation.

    Mitsuba is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once
#if !defined(__BDPT_LIGHT_TREE_H_)
#define __BDPT_LIGHT_TREE_H_

#include "lightcuts_tree.h"
#include <array>
#include <cmath>

MTS_NAMESPACE_BEGIN

/// Slim VPL for BDPT lightcuts: stores only what the tree build needs.
/// Full vertex data is recovered from emitterPaths via subpathIndex.
struct SlimVPL {
	Spectrum P;           // importance weight (12 B)
	Point position;       // world-space position (12 B)
	Normal normal;        // geometric normal (zero for medium interactions)
	Float pathLength;     // cumulative emitter subpath length (4 B)
	int subpathIndex;     // index into emitterPaths (4 B)
	int vertexS;          // emitter subpath vertex index (s in path notation)
};

/// Bounding cone for VPL normals within a light tree node.
struct NormalCone {
	Normal axis;          // unit-length cone axis
	Float cosHalfAngle;   // cos(half-angle); -1 = degenerate (full sphere)

	NormalCone() : axis(0, 0, 1), cosHalfAngle(-1.0f) {}
	NormalCone(const Normal &a, Float c) : axis(a), cosHalfAngle(c) {}
};

/**
 * \brief Binary light tree built from SlimVPLs.
 *
 * Top-down median split on the largest 4D axis (x, y, z, pathLength),
 * reading positions from SlimVPL::position. Uses LightTreeNode (from
 * lightcuts_tree.h) for node storage; the stochastic-bound tree walk in
 * bdptStochasticBoundEx operates on these nodes.
 */
class BDPTLightTree {
public:
	void build(const std::vector<SlimVPL> &vpls, std::vector<int> &vplToLeaf,
			int powerBuckets = 8, int prioritySplitLevels = 3,
			bool skipBuckets = false, bool skipCones = false,
			Float timeStretchFactor = 1.0f, int timeSplitPeriod = 0,
			bool bucketSpatial = false) {
		m_powerBucketCount = powerBuckets;
		m_prioritySplitLevels = prioritySplitLevels;
		m_skipBuckets = skipBuckets;
		m_skipCones = skipCones;
		m_timeStretchFactor = timeStretchFactor;
		m_timeSplitPeriod = timeSplitPeriod;
		m_bucketSpatial = bucketSpatial && !skipBuckets;
		m_vpls = &vpls;
		m_nodes.clear();
		m_cones.clear();
		m_powerBuckets.clear();
		m_powerBucketBBox.clear();
		if (vpls.empty())
			return;

		std::vector<int> indices(vpls.size());
		for (size_t i = 0; i < vpls.size(); ++i)
			indices[i] = (int)i;

		vplToLeaf.resize(vpls.size(), -1);
		m_nodes.reserve(2 * vpls.size());
		if (!m_skipCones)
			m_cones.reserve(2 * vpls.size());
		if (!m_skipBuckets) {
			m_powerBuckets.reserve(2 * vpls.size());
			if (m_bucketSpatial)
				m_powerBucketBBox.reserve(2 * vpls.size());
		}
		buildRecursive(indices, 0, (int)indices.size(), vplToLeaf);
	}

	size_t size() const { return m_nodes.size(); }
	int root() const { return m_nodes.empty() ? -1 : (int)m_nodes.size() - 1; }
	const LightTreeNode &node(int idx) const { return m_nodes[idx]; }
	const NormalCone &cone(int idx) const { return m_cones[idx]; }
	int powerBucketCount() const { return m_powerBucketCount; }
	const std::vector<Float> &powerBuckets(int idx) const { return m_powerBuckets[idx]; }
	bool bucketSpatial() const { return m_bucketSpatial; }
	const std::vector<AABB> &powerBucketBBox(int idx) const { return m_powerBucketBBox[idx]; }

	static NormalCone mergeCones(const NormalCone &c1, const NormalCone &c2) {
		// If either is degenerate, result is degenerate
		if (c1.cosHalfAngle <= -1.0f || c2.cosHalfAngle <= -1.0f)
			return NormalCone(Normal(0, 0, 1), -1.0f);

		Float cosAngleBetween = dot(c1.axis, c2.axis);
		cosAngleBetween = std::min((Float)1.0f, std::max((Float)-1.0f, cosAngleBetween));
		Float angleBetween = std::acos(cosAngleBetween);

		Float half1 = std::acos(c1.cosHalfAngle);
		Float half2 = std::acos(c2.cosHalfAngle);

		// Check if one cone contains the other
		if (angleBetween + half2 <= half1)
			return c1;
		if (angleBetween + half1 <= half2)
			return c2;

		Float halfMerged = (half1 + half2 + angleBetween) * 0.5f;
		if (halfMerged >= (Float)M_PI)
			return NormalCone(Normal(0, 0, 1), -1.0f);

		// Compute new axis by rotating c1.axis toward c2.axis
		if (angleBetween > 1e-7f) {
			Float t = (halfMerged - half1) / angleBetween;
			Vector newAxisUnnorm = Vector(c1.axis) * (1.0f - t) + Vector(c2.axis) * t;
			Float len = newAxisUnnorm.length();
			if (len < 1e-7f)
				return NormalCone(Normal(0, 0, 1), -1.0f);
			return NormalCone(Normal(newAxisUnnorm / len), std::cos(halfMerged));
		} else {
			// Axes are nearly identical
			return NormalCone(c1.axis, std::cos(halfMerged));
		}
	}

private:
	/// Merge power buckets from a child node into parent. When bucketBBoxes is
	/// non-null, also accumulates per-bucket spatial AABBs (parentBBox[b] gets
	/// expanded by every child bucket that maps into parent bucket b).
	void mergeChildBuckets(std::vector<Float> &parentBuckets,
			int childIdx, Float parentPlMin, Float parentRange,
			std::vector<AABB> *parentBBox = nullptr) {
		const LightTreeNode &child = m_nodes[childIdx];
		Float childPlMin = child.bbox4.min.w;
		Float childPlMax = child.bbox4.max.w;
		Float childRange = childPlMax - childPlMin;

		if (childRange < 1e-10f) {
			// Leaf or very narrow child: all power maps to one parent bucket
			Float totalChildPower = 0;
			for (int b = 0; b < m_powerBucketCount; ++b)
				totalChildPower += m_powerBuckets[childIdx][b];
			int parentB = 0;
			if (parentRange > 1e-10f) {
				parentB = std::max(0, std::min(m_powerBucketCount - 1,
					(int)((childPlMin - parentPlMin) / parentRange * m_powerBucketCount)));
			}
			parentBuckets[parentB] += totalChildPower;
			if (parentBBox) {
				// All of the child's spatial extent collapses into parentB.
				const std::vector<AABB> &childBBox = m_powerBucketBBox[childIdx];
				for (int b = 0; b < m_powerBucketCount; ++b)
					if (childBBox[b].isValid())
						(*parentBBox)[parentB].expandBy(childBBox[b]);
			}
		} else {
			// Map each child bucket center to parent bucket
			Float invParentBW = (parentRange > 1e-10f) ? (Float)m_powerBucketCount / parentRange : 0;
			const std::vector<AABB> *childBBox = parentBBox ? &m_powerBucketBBox[childIdx] : nullptr;
			for (int b = 0; b < m_powerBucketCount; ++b) {
				if (m_powerBuckets[childIdx][b] <= 0) continue;
				Float midPl = childPlMin + (b + 0.5f) * childRange / m_powerBucketCount;
				int parentB = 0;
				if (parentRange > 1e-10f) {
					parentB = std::max(0, std::min(m_powerBucketCount - 1,
						(int)((midPl - parentPlMin) * invParentBW)));
				}
				parentBuckets[parentB] += m_powerBuckets[childIdx][b];
				if (childBBox && (*childBBox)[b].isValid())
					(*parentBBox)[parentB].expandBy((*childBBox)[b]);
			}
		}
	}

	int buildRecursive(std::vector<int> &indices, int begin, int end, std::vector<int> &vplToLeaf, int depth = 0) {
		const std::vector<SlimVPL> &vpls = *m_vpls;

		if (begin + 1 == end) {
			int vplIdx = indices[begin];
			LightTreeNode nd;
			nd.left = -1;
			nd.right = -1;
			nd.representativeIdx = vplIdx;
			nd.totalPower = vpls[vplIdx].P;
			Point4 p4(vpls[vplIdx].position.x, vpls[vplIdx].position.y,
			          vpls[vplIdx].position.z, vpls[vplIdx].pathLength);
			nd.bbox4.min = nd.bbox4.max = p4;
			nd.vplIndex = vplIdx;
			m_nodes.push_back(nd);
			vplToLeaf[vplIdx] = (int)m_nodes.size() - 1;

			if (!m_skipCones) {
				// Leaf cone: exact normal or degenerate if zero
				const Normal &n = vpls[vplIdx].normal;
				Float lenSq = n.x*n.x + n.y*n.y + n.z*n.z;
				if (lenSq > 1e-10f) {
					m_cones.push_back(NormalCone(n, 1.0f));
				} else {
					m_cones.push_back(NormalCone(Normal(0, 0, 1), -1.0f));
				}
			}

			if (!m_skipBuckets) {
				// Leaf power buckets: all luminance in bucket 0
				std::vector<Float> leafBuckets(m_powerBucketCount, 0.0f);
				leafBuckets[0] = vpls[vplIdx].P.getLuminance();
				m_powerBuckets.push_back(leafBuckets);
				if (m_bucketSpatial) {
					// Leaf per-bucket spatial bbox: bucket 0 is the VPL point,
					// the rest stay empty (invalid AABB).
					std::vector<AABB> leafBBox(m_powerBucketCount);
					leafBBox[0] = AABB(vpls[vplIdx].position);
					m_powerBucketBBox.push_back(leafBBox);
				}
			}

			return (int)m_nodes.size() - 1;
		}

		// Find largest axis across all 4 dimensions
		AABB4 bbox4;
		for (int i = begin; i < end; ++i) {
			int idx = indices[i];
			Point4 p4(vpls[idx].position.x, vpls[idx].position.y,
			          vpls[idx].position.z, vpls[idx].pathLength);
			bbox4.expandBy(p4);
		}

		// Force path-length splits at top levels and/or periodically through tree
		const int prioritySplitLevels = m_prioritySplitLevels;
		const int timeSplitPeriod = m_timeSplitPeriod;
		bool forceTime = (depth < prioritySplitLevels) ||
		                 (timeSplitPeriod > 0 && depth % timeSplitPeriod == 0);
		int axis;
		if (forceTime) {
			axis = 3; // pathLength
		} else {
			Float extents[4];
			for (int i = 0; i < 4; ++i)
				extents[i] = bbox4.max[i] - bbox4.min[i];
			extents[3] *= m_timeStretchFactor;
			axis = 0;
			for (int i = 1; i < 4; ++i) {
				if (extents[i] > extents[axis])
					axis = i;
			}
		}

		// Median split
		int mid = (begin + end) / 2;
		std::nth_element(indices.begin() + begin, indices.begin() + mid,
			indices.begin() + end,
			[&vpls, axis](int a, int b) {
				if (axis < 3)
					return vpls[a].position[axis] < vpls[b].position[axis];
				else
					return vpls[a].pathLength < vpls[b].pathLength;
			});

		int leftIdx = buildRecursive(indices, begin, mid, vplToLeaf, depth + 1);
		int rightIdx = buildRecursive(indices, mid, end, vplToLeaf, depth + 1);

		const LightTreeNode &leftNode = m_nodes[leftIdx];
		const LightTreeNode &rightNode = m_nodes[rightIdx];

		LightTreeNode nd;
		nd.left = leftIdx;
		nd.right = rightIdx;
		nd.vplIndex = -1;

		nd.totalPower = leftNode.totalPower + rightNode.totalPower;

		Float leftRepPower = vpls[leftNode.representativeIdx].P.max();
		Float rightRepPower = vpls[rightNode.representativeIdx].P.max();
		nd.representativeIdx = (leftRepPower >= rightRepPower)
			? leftNode.representativeIdx : rightNode.representativeIdx;

		nd.bbox4 = leftNode.bbox4;
		nd.bbox4.expandBy(rightNode.bbox4);

		m_nodes.push_back(nd);

		if (!m_skipCones)
			m_cones.push_back(mergeCones(m_cones[leftIdx], m_cones[rightIdx]));

		if (!m_skipBuckets) {
			// Merge power buckets from children
			std::vector<Float> parentBuckets(m_powerBucketCount, 0.0f);
			Float parentPlMin = nd.bbox4.min.w;
			Float parentPlMax = nd.bbox4.max.w;
			Float parentRange = parentPlMax - parentPlMin;
			if (m_bucketSpatial) {
				std::vector<AABB> parentBBox(m_powerBucketCount);
				mergeChildBuckets(parentBuckets, leftIdx, parentPlMin, parentRange, &parentBBox);
				mergeChildBuckets(parentBuckets, rightIdx, parentPlMin, parentRange, &parentBBox);
				m_powerBuckets.push_back(parentBuckets);
				m_powerBucketBBox.push_back(parentBBox);
			} else {
				mergeChildBuckets(parentBuckets, leftIdx, parentPlMin, parentRange);
				mergeChildBuckets(parentBuckets, rightIdx, parentPlMin, parentRange);
				m_powerBuckets.push_back(parentBuckets);
			}
		}

		return (int)m_nodes.size() - 1;
	}

	std::vector<LightTreeNode> m_nodes;
	std::vector<NormalCone> m_cones;
	std::vector<std::vector<Float>> m_powerBuckets;
	std::vector<std::vector<AABB>> m_powerBucketBBox;
	const std::vector<SlimVPL> *m_vpls;
	int m_powerBucketCount;
	int m_prioritySplitLevels;
	bool m_skipBuckets;
	bool m_skipCones;
	bool m_bucketSpatial;
	Float m_timeStretchFactor;
	int m_timeSplitPeriod;
};

/// Extended bound result: both geometry and no-geometry variants.
struct BDPTBoundResult {
	Float boundWithGeometry;    // power * G * materialBound * cosShade * cosVPL
	Float boundWithoutGeometry; // power * materialBound * cosShade * cosVPL
	Float dMin;                 // min distance from shade point to node bbox
	Float diagonal;             // spatial bbox diagonal
};

/// Compute a stochastic bound for a BDPT light tree node, returning both
/// geometry and no-geometry variants for consistent sibling comparison.
inline BDPTBoundResult bdptStochasticBoundEx(const BDPTLightTree &tree, int nodeIdx,
		const Point &shadePoint, const Normal &shadeNormal,
		Float cameraDist, Float maxCameraDist,
		Float minBound, Float maxBound, Float clamping,
		Float materialBound, bool skipCosine = false) {
	const LightTreeNode &nd = tree.node(nodeIdx);
	BDPTBoundResult result;

	// Compute min distance and diagonal of spatial bbox
	Float dMinSq = 0;
	Float diagSq = 0;
	for (int i = 0; i < 3; ++i) {
		Float v = shadePoint[i];
		if (v < nd.bbox4.min[i]) {
			Float diff = nd.bbox4.min[i] - v;
			dMinSq += diff * diff;
		} else if (v > nd.bbox4.max[i]) {
			Float diff = v - nd.bbox4.max[i];
			dMinSq += diff * diff;
		}
		Float extent = nd.bbox4.max[i] - nd.bbox4.min[i];
		diagSq += extent * extent;
	}
	Float dMin = std::sqrt(dMinSq);
	Float diagonal = std::sqrt(diagSq);

	result.dMin = dMin;
	result.diagonal = diagonal;

	// Time gate prunings
	Float plMin = nd.bbox4.min.w;
	Float plMax = nd.bbox4.max.w;

	// Near-side: if even the shortest possible path exceeds maxBound, prune
	if (cameraDist + dMin + plMin > maxBound) {
		result.boundWithGeometry = 0.0f;
		result.boundWithoutGeometry = 0.0f;
		return result;
	}

	// Max distance for temporal filtering and far-side pruning
	Float dMaxSq = 0;
	for (int i = 0; i < 3; ++i) {
		Float v = shadePoint[i];
		Float d1 = v - nd.bbox4.min[i];
		Float d2 = nd.bbox4.max[i] - v;
		Float far = std::max(std::abs(d1), std::abs(d2));
		dMaxSq += far * far;
	}
	Float dMax = std::sqrt(dMaxSq);

	// Compute valid path-length window for temporal filtering.
	Float validPlLo = std::max(plMin, minBound - cameraDist - dMax);
	Float validPlHi = std::min(plMax, maxBound - cameraDist - dMin);
	if (validPlLo > validPlHi) {
		result.boundWithGeometry = 0.0f;
		result.boundWithoutGeometry = 0.0f;
		return result;
	}

	// Sum power from buckets within the valid path-length window
	Float nodeRange = plMax - plMin;
	Float power;
	if (nodeRange > 1e-10f) {
		int nBuckets = tree.powerBucketCount();
		Float invBW = (Float)nBuckets / nodeRange;
		int firstB = std::max(0, std::min(nBuckets - 1,
			(int)((validPlLo - plMin) * invBW)));
		int lastB = std::max(0, std::min(nBuckets - 1,
			(int)((validPlHi - plMin) * invBW)));
		Float bw = nodeRange / nBuckets;
		power = 0;
		if (tree.bucketSpatial()) {
			// Per-bucket spatial tightening: each bucket carries its own spatial
			// AABB. The reachable total s = d + pathLength lies in
			// [dMin_b + bLo, dMax_b + bHi]; scale by its overlap fraction with the
			// valid window [W_lo, W_hi]. Generalizes the no-extent (else) branch.
			Float wLo = minBound - cameraDist;
			Float wHi = maxBound - cameraDist;
			const std::vector<AABB> &bbox = tree.powerBucketBBox(nodeIdx);
			for (int b = firstB; b <= lastB; ++b) {
				Float bucketPower = tree.powerBuckets(nodeIdx)[b];
				if (bucketPower <= 0 || !bbox[b].isValid())
					continue;
				Float bLo = plMin + b * bw;
				Float bHi = bLo + bw;

				// Per-bucket spatial min/max distance from the shade point.
				Float dMinBSq = 0, dMaxBSq = 0;
				for (int i = 0; i < 3; ++i) {
					Float v = shadePoint[i];
					if (v < bbox[b].min[i]) {
						Float diff = bbox[b].min[i] - v;
						dMinBSq += diff * diff;
					} else if (v > bbox[b].max[i]) {
						Float diff = v - bbox[b].max[i];
						dMinBSq += diff * diff;
					}
					Float d1 = v - bbox[b].min[i];
					Float d2 = bbox[b].max[i] - v;
					Float farD = std::max(std::abs(d1), std::abs(d2));
					dMaxBSq += farD * farD;
				}
				Float dMinB = std::sqrt(dMinBSq);
				Float dMaxB = std::sqrt(dMaxBSq);

				Float sLo = dMinB + bLo;
				Float sHi = dMaxB + bHi;
				Float sRange = sHi - sLo;
				Float frac;
				if (sRange > 1e-10f) {
					frac = (std::min(sHi, wHi) - std::max(sLo, wLo)) / sRange;
					frac = std::min((Float)1.0f, std::max((Float)0.0f, frac));
				} else {
					frac = (sLo >= wLo && sLo <= wHi) ? 1.0f : 0.0f;
				}
				power += frac * bucketPower;
			}
		} else {
			for (int b = firstB; b <= lastB; ++b) {
				Float bLo = plMin + b * bw;
				Float bHi = bLo + bw;
				Float overlap = (std::min(bHi, validPlHi) - std::max(bLo, validPlLo)) / bw;
				power += overlap * tree.powerBuckets(nodeIdx)[b];
			}
		}
	} else {
	    // No path length extent, find distance overlap
		Float dLo = std::max((Float)0, minBound - cameraDist - plMax);
		Float dHi = maxBound - cameraDist - plMin;
		if (dHi <= 0) {
			power = 0;
		} else {
			Float overlapLo = std::max(dMin, dLo);
			Float overlapHi = std::min(dMax, dHi);
			Float dRange = dMax - dMin;
			if (dRange > 1e-10f && overlapHi > overlapLo) {
				power = nd.totalPower.getLuminance() * ((overlapHi - overlapLo) / dRange);
			} else if (overlapHi >= overlapLo) {
				power = nd.totalPower.getLuminance();
			} else {
				power = 0;
			}
		}
	}

	if (power <= 0) {
		result.boundWithGeometry = 0.0f;
		result.boundWithoutGeometry = 0.0f;
		return result;
	}

	// cos_theta_shade: bound on |cos(theta)| using shade normal and node bbox
	// Uses absolute value to handle twosided materials correctly
	// For medium interactions (zero normal), cosShade stays at 1.0 (no orientation dependence)
	Float cosShade = 1.0f;
	Float shadeNormalLenSq = shadeNormal[0]*shadeNormal[0] + shadeNormal[1]*shadeNormal[1] + shadeNormal[2]*shadeNormal[2];
	if (!skipCosine && shadeNormalLenSq > 1e-10f && dMinSq > 1e-10f) {
		Float maxDotUnnorm = 0;
		Float minDotUnnorm = 0;
		for (int i = 0; i < 3; ++i) {
			Float coordMax = (shadeNormal[i] >= 0) ? nd.bbox4.max[i] : nd.bbox4.min[i];
			Float coordMin = (shadeNormal[i] >= 0) ? nd.bbox4.min[i] : nd.bbox4.max[i];
			maxDotUnnorm += shadeNormal[i] * (coordMax - shadePoint[i]);
			minDotUnnorm += shadeNormal[i] * (coordMin - shadePoint[i]);
		}
		Float maxAbsDot = std::max(maxDotUnnorm, -minDotUnnorm);
		if (maxAbsDot <= 0) {
			result.boundWithGeometry = 0.0f;
			result.boundWithoutGeometry = 0.0f;
			return result;
		}
		cosShade = std::min((Float)1.0, maxAbsDot / dMin);
	}

	// Direction to bbox center and direction-dependent angular spread.
	// Compute exact max sin^2(angle) over 8 bbox corners instead of
	// the loose circumscribing-sphere bound (halfDiag / distC).
	Float sinPos = 1.0f, cosPos = 0.0f;
	Vector dC(0, 0, 1);
	bool hasValidDirCone = false;
	if (!skipCosine) {
		Vector toCenter(
			0.5f*(nd.bbox4.min[0]+nd.bbox4.max[0]) - shadePoint[0],
			0.5f*(nd.bbox4.min[1]+nd.bbox4.max[1]) - shadePoint[1],
			0.5f*(nd.bbox4.min[2]+nd.bbox4.max[2]) - shadePoint[2]);
		Float distC = toCenter.length();
		if (distC > 1e-7f) {
			dC = toCenter / distC;
			Float hx = 0.5f * (nd.bbox4.max[0] - nd.bbox4.min[0]);
			Float hy = 0.5f * (nd.bbox4.max[1] - nd.bbox4.min[1]);
			Float hz = 0.5f * (nd.bbox4.max[2] - nd.bbox4.min[2]);
			Float maxSinSq = 0;
			bool allValid = true;
			for (int s = 0; s < 8; ++s) {
				Float ox = (s & 1) ? hx : -hx;
				Float oy = (s & 2) ? hy : -hy;
				Float oz = (s & 4) ? hz : -hz;
				Float tx = toCenter.x + ox;
				Float ty = toCenter.y + oy;
				Float tz = toCenter.z + oz;
				Float cornerDistSq = tx*tx + ty*ty + tz*tz;
				if (cornerDistSq < 1e-14f) {
					allValid = false;
					break;
				}
				Float par = tx*dC.x + ty*dC.y + tz*dC.z;
				Float sinSq = std::max((Float)0, (cornerDistSq - par*par) / cornerDistSq);
				maxSinSq = std::max(maxSinSq, sinSq);
			}
			if (allValid && maxSinSq < 1.0f) {
				sinPos = std::sqrt(maxSinSq);
				cosPos = std::sqrt(std::max((Float)0, 1.0f - maxSinSq));
				hasValidDirCone = true;
			}
		}
	}

	// Cone-based cosShade: bound max |n_shade . d| over directions d in
	// the direction cone from shade point to bbox. Takes min with the
	// axis-decomposed bound above (neither dominates the other).
	if (hasValidDirCone && shadeNormalLenSq > 1e-10f && dMinSq > 1e-10f) {
		Float absCosAlpha = std::abs(dot(shadeNormal, dC));
		Float cosShade_cone;
		if (absCosAlpha >= cosPos) {
			cosShade_cone = 1.0f;
		} else {
			Float sinAlpha = std::sqrt(std::max((Float)0, 1.0f - absCosAlpha * absCosAlpha));
			cosShade_cone = absCosAlpha * cosPos + sinAlpha * sinPos;
		}
		cosShade = std::min(cosShade, cosShade_cone);
	}

	// cos_theta_vpl: bound using per-node normal cone with
	// direction-dependent positional spread
	Float cosVPL = 1.0f;
	if (hasValidDirCone) {
		const NormalCone &nc = tree.cone(nodeIdx);
		if (nc.cosHalfAngle > -1.0f) {
			Float cosThD = dot(nc.axis, -dC);
			Float sinHalf = std::sqrt(std::max((Float)0, 1.0f - nc.cosHalfAngle * nc.cosHalfAngle));
			Float effectiveCosHalf = nc.cosHalfAngle * cosPos - sinHalf * sinPos;

			if (effectiveCosHalf > -1.0f) {
				// Bound |cos| for twosided: check both forward and backward hemispheres
				Float cosForward, cosBackward;

				if (cosThD >= effectiveCosHalf) {
					cosForward = 1.0f;
				} else {
					Float sinThD = std::sqrt(std::max((Float)0, 1.0f - cosThD * cosThD));
					Float sinEffHalf = std::sqrt(std::max((Float)0, 1.0f - effectiveCosHalf * effectiveCosHalf));
					cosForward = std::max((Float)0.0f, cosThD * effectiveCosHalf + sinThD * sinEffHalf);
				}

				Float cosThDBack = -cosThD;
				if (cosThDBack >= effectiveCosHalf) {
					cosBackward = 1.0f;
				} else {
					Float sinThDBack = std::sqrt(std::max((Float)0, 1.0f - cosThDBack * cosThDBack));
					Float sinEffHalf = std::sqrt(std::max((Float)0, 1.0f - effectiveCosHalf * effectiveCosHalf));
					cosBackward = std::max((Float)0.0f, cosThDBack * effectiveCosHalf + sinThDBack * sinEffHalf);
				}

				cosVPL = std::max(cosForward, cosBackward);
			}
		}
	}

	// Geometric bound: smooth estimate of 1/r^2 using dMin + halfDiag.
	Float halfDiag = 0.5f * diagonal;
	Float dEff = dMin + halfDiag;
	Float dEffSq = dEff * dEff;
	Float G;
	if (dEffSq > 1e-10f) {
		G = 1.0f / dEffSq;
	} else {
		G = 1.0f;
	}

	if (clamping > 0) {
		Float maxG = 1.0f / (clamping * clamping);
		G = std::min(G, maxG);
	}

	Float baseBound = power * materialBound * cosShade * cosVPL;
	result.boundWithGeometry = baseBound * G;
	result.boundWithoutGeometry = baseBound;

	return result;
}

MTS_NAMESPACE_END

#endif /* __BDPT_LIGHT_TREE_H_ */
