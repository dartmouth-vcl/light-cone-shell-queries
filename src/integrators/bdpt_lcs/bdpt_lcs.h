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

#if !defined(__BDPT_LCS_H)
#define __BDPT_LCS_H

#include <mitsuba/mitsuba.h>
#include <mitsuba/render/film.h>
#include <mitsuba/bidir/mempool.h>
#include <mitsuba/bidir/path.h>
#include "../bdpt/bdpt.h"
#include "bdpt_light_tree.h"
#include <vector>
#include <limits>
#include <set>

MTS_NAMESPACE_BEGIN

/* ==================================================================== */
/*                     Shared lightcuts data                            */
/* ==================================================================== */

struct BDPTLCSSharedData {
	MemoryPool persistentPool;              // Keeps emitter path vertices/edges alive
	std::vector<Path> emitterPaths;         // Full emitter subpaths (PathVertex/PathEdge)
	std::vector<SlimVPL> vpls;              // One slim VPL per vertex (s=1..deepest) of each subpath
	BDPTLightTree lightTree;                // Stochastic lightcuts tree (built from SlimVPLs)
	std::vector<int> subpathVPLOffset;      // subpathVPLOffset[j] = first VPL index of subpath j
	                                        //   sentinel at end: subpathVPLOffset[numSubpaths] = vpls.size()
	std::vector<int> vplToLeaf;             // vplToLeaf[v] = leaf node index for VPL v

	// Split-tree data (only populated when splitTree=true)
	BDPTLightTree directTree;               // Tree of direct VPLs (s=1, on light surfaces)
	BDPTLightTree indirectTree;             // Tree of indirect VPLs (s>=2, bounced)
	std::vector<SlimVPL> directVPLs;        // Direct VPLs
	std::vector<SlimVPL> indirectVPLs;      // Indirect VPLs
	std::vector<int> directVPLGlobalIndices;   // directVPLs[local] -> global VPL index
	std::vector<int> indirectVPLGlobalIndices;  // indirectVPLs[local] -> global VPL index
	std::vector<int> directVplToLeaf;       // local direct VPL index -> leaf node in directTree
	std::vector<int> indirectVplToLeaf;     // local indirect VPL index -> leaf node in indirectTree
	std::vector<int> globalToDirectLocal;   // global VPL index -> local direct index (-1 if absent)
	std::vector<int> globalToIndirectLocal; // global VPL index -> local indirect index (-1 if absent)

	// Collimated beam VPLs — excluded from tree, connected deterministically.
	// Deduplicated: one entry per unique collimated emitter hit point.
	struct CollimatedVPL {
		SlimVPL vpl;          // representative s=2 VPL
		int subpathIndex;     // representative subpath index (for evaluateConnectionDirect)
		int count;            // number of subpaths that sampled this emitter
	};
	std::vector<CollimatedVPL> collimatedVPLs;
	std::set<int> collimatedSubpaths;  // subpath indices from collimated emitters

	// Point emitter VPLs — s=1 excluded from direct tree, connected deterministically.
	// Deduplicated: one entry per unique point emitter position.
	std::vector<CollimatedVPL> pointEmitterVPLs;
	std::set<int> pointEmitterSubpaths;  // subpath indices from point emitters

	// Single-tree filtered VPLs (only when collimatedSubpaths non-empty and splitTree=false)
	std::vector<SlimVPL> treeVPLs;
	std::vector<int> treeVPLGlobalIndices;   // treeVPLs[local] -> global VPL index
	std::vector<int> treeVplToLeaf;          // local tree VPL index -> leaf node in lightTree
};

/// Compute upper bound on BSDF value f(wi,wo) for a path vertex, used in tree queries.
/// Handles diffuse (albedo/pi), glossy (microfacet peak), and delta (conservative floor).
inline Float vertexMaterialBound(const PathVertex *v) {
	Float matBound = (Float)(1.0 / M_PI);
	if (v->isMediumInteraction()) {
		const MediumSamplingRecord &mRec = v->getMediumSamplingRecord();
		Float sigmaS = mRec.sigmaS.max();
		matBound = sigmaS * (Float)(1.0 / (4.0 * M_PI));
	} else if (v->isOnSurface()) {
		const Intersection &its = v->getIntersection();
		const BSDF *bsdf = its.getBSDF();
		if (bsdf) {
			Float bound = 0.0f;
			unsigned int type = bsdf->getType();

			// Diffuse component: albedo/pi
			if (type & BSDF::EDiffuseReflection) {
				Float albedo = bsdf->getDiffuseReflectance(its).max();
				bound = std::max(bound, albedo * (Float)(1.0 / M_PI));
			}

			// Glossy component: conservative constant peak bound. A principled
			// microfacet peak (~ specAlbedo / (pi*alpha^2)) is fragile for BSDFs
			// that don't report roughness/specular reflectance, so we use a fixed
			// upper bound instead.
			if (type & BSDF::EGlossyReflection ||
                type & BSDF::EGlossyTransmission) {
				bound = 10.0f;
			}

			// Floor to avoid zero bound (for delta/unknown BSDFs)
			matBound = std::max(bound, (Float)0.01 * (Float)(1.0 / M_PI));
		}
	}
	return matBound;
}

/* ==================================================================== */
/*                         Configuration storage                        */
/* ==================================================================== */

/**
 * \brief Stores all configuration parameters of the
 * progressive BDPT + Lightcuts integrator
 */
struct BDPTLCSConfiguration {
	int maxDepth, blockSize;
	bool lightImage;
	size_t sampleCount;
	Vector2i cropSize;
	int rrDepthEmitter;
	int rrDepthSensor;
	Film::EDecompositionType m_decompositionType;
	Float m_decompositionMinBound;
	Float m_decompositionMaxBound;

	// Lightcuts-specific parameters
	int numVPLs;  // Target number of VPLs (fixed pool, built once)
	Float maxRenderTime;      // Wall-clock render budget in seconds (<=0: run sampleCount passes)
	int samplesPerPass;       // Samples per pixel per render pass (default 1)
	int numLCSamples;         // Number of lightcuts selections per pixel sample
	Float lcClamping;         // Distance clamping for lightcuts bounds
	Float lcGeometryAlpha;    // Threshold for consistent geometry term (default 1.0)
	BDPTLCSSharedData *sharedData;  // Pointer to shared data (valid during render())
	int maxDiffuseVertices;   // Max diffuse vertices to evaluate on sensor subpath (-1 = all)
	int powerBuckets;         // Number of temporal power buckets in the light tree (default 8)
	int prioritySplitLevels;  // Number of top tree levels forced to split on pathLength (default 3)
	Float timeStretchFactor;  // Multiplier on pathLength-axis extent when picking largest-axis split (default 1.0)
	int timeSplitPeriod;      // Force pathLength split every N levels (0 = disabled). Distributes time splits uniformly through tree.
	int passIndex;            // Current pass index (used for deterministic per-pass seeding)
	bool splitTree;           // If true, split VPLs into direct (s=1) and indirect (s>=2) trees
	int seed;                 // Global seed offset for deterministic but varied runs (default 0)
	bool cosineBounds;        // If true, enable cosine bounds (cosShade & cosVPL) in tree walk
	bool extractCollimated;   // If true, extract collimated beam VPLs from tree for deterministic connection (default true)
	bool bucketSpatialBounds; // If true, give each temporal power bucket its own spatial AABB and apply per-bucket spatial tightening (default false)

	inline BDPTLCSConfiguration() : maxRenderTime(0.0f), samplesPerPass(1), lcClamping(0.0f), lcGeometryAlpha(1.0f), sharedData(NULL), maxDiffuseVertices(-1), powerBuckets(8), prioritySplitLevels(3), timeStretchFactor(1.0f), timeSplitPeriod(0), passIndex(0), splitTree(false), seed(0), cosineBounds(false), extractCollimated(true), bucketSpatialBounds(false) { }

	/// Convert to BDPTConfiguration (for BDPTWorkResult compatibility).
	BDPTConfiguration toBDPTConfig() const {
		BDPTConfiguration c;
		c.maxDepth = maxDepth;
		c.blockSize = blockSize;
		c.lightImage = lightImage;
		c.sampleDirect = false;
		c.sampleCount = sampleCount;
		c.cropSize = cropSize;
		c.rrDepth = rrDepthSensor;
		c.m_decompositionType = Film::ESteadyState;
		c.m_combineBDPTAndElliptic = false;
		c.m_decompositionMinBound = 0;
		c.m_decompositionMaxBound = 0;
		c.m_decompositionBinWidth = 0;
		c.m_isldSampling = false;
		c.m_isAdaptive = false;
		c.m_adapMaxError = 0;
		c.m_adapQuantile = 0;
		c.m_adapPValue = 0;
		c.m_adapAverageLuminance = 0;
		c.m_adapMaxSampleFactor = 0;
		c.m_frames = 1;
		c.m_subSamples = 1;
		c.m_forceBounces = false;
		c.m_sBounces = 0;
		c.m_tBounces = 0;
		return c;
	}

	inline BDPTLCSConfiguration(Stream *stream) {
		maxDepth = stream->readInt();
		blockSize = stream->readInt();
		lightImage = stream->readBool();
		sampleCount = stream->readSize();
		cropSize = Vector2i(stream);
		rrDepthEmitter = stream->readInt();
		rrDepthSensor = stream->readInt();
		m_decompositionType = (Film::EDecompositionType) stream->readUInt();
		m_decompositionMinBound = stream->readFloat();
		m_decompositionMaxBound = stream->readFloat();

		numVPLs = stream->readInt();
		numLCSamples = stream->readInt();
		lcClamping = stream->readFloat();
		lcGeometryAlpha = stream->readFloat();
		maxDiffuseVertices = stream->readInt();
		powerBuckets = stream->readInt();
		prioritySplitLevels = stream->readInt();
		passIndex = stream->readInt();
		splitTree = stream->readBool();
		seed = stream->readInt();
		cosineBounds = stream->readBool();
		extractCollimated = stream->readBool();
		maxRenderTime = stream->readFloat();
		samplesPerPass = stream->readInt();
		bucketSpatialBounds = stream->readBool();
		sharedData = NULL;
	}

	inline void serialize(Stream *stream) const {
		stream->writeInt(maxDepth);
		stream->writeInt(blockSize);
		stream->writeBool(lightImage);
		stream->writeSize(sampleCount);
		cropSize.serialize(stream);
		stream->writeInt(rrDepthEmitter);
		stream->writeInt(rrDepthSensor);
		stream->writeUInt(m_decompositionType);
		stream->writeFloat(m_decompositionMinBound);
		stream->writeFloat(m_decompositionMaxBound);

		stream->writeInt(numVPLs);
		stream->writeInt(numLCSamples);
		stream->writeFloat(lcClamping);
		stream->writeFloat(lcGeometryAlpha);
		stream->writeInt(maxDiffuseVertices);
		stream->writeInt(powerBuckets);
		stream->writeInt(prioritySplitLevels);
		stream->writeInt(passIndex);
		stream->writeBool(splitTree);
		stream->writeInt(seed);
		stream->writeBool(cosineBounds);
		stream->writeBool(extractCollimated);
		stream->writeFloat(maxRenderTime);
		stream->writeInt(samplesPerPass);
		stream->writeBool(bucketSpatialBounds);
	}

	void dump() const {
		std::string decompositionType;
		if (m_decompositionType == Film::ESteadyState) {
			decompositionType = "none";
		} else if (m_decompositionType == Film::ETransient) {
			decompositionType = "transient";
		}

		SLog(EDebug, "Progressive BDPT+Lightcuts configuration:");
		SLog(EDebug, "   Maximum path depth          : %i", maxDepth);
		SLog(EDebug, "   Image size                  : %ix%i",
			cropSize.x, cropSize.y);
		SLog(EDebug, "   Generate light image        : %s",
			lightImage ? "yes" : "no");
		SLog(EDebug, "   RR depth (emitter)          : %i", rrDepthEmitter);
		SLog(EDebug, "   RR depth (sensor)           : %i", rrDepthSensor);
		SLog(EDebug, "   Block size                  : %i", blockSize);
		SLog(EDebug, "   Number of samples           : " SIZE_T_FMT, sampleCount);
		SLog(EDebug, "   decomposition type          : %s", decompositionType.c_str());
		SLog(EDebug, "   decomposition min bound     : %f", m_decompositionMinBound);
		SLog(EDebug, "   decomposition max bound     : %f", m_decompositionMaxBound);
		SLog(EDebug, "   VPLs (target, fixed pool)   : %i", numVPLs);
		SLog(EDebug, "   Max render time (s)         : %f", maxRenderTime);
		SLog(EDebug, "   Samples per pass            : %i", samplesPerPass);
		SLog(EDebug, "   Number of LC samples        : %i", numLCSamples);
		SLog(EDebug, "   LC clamping                 : %f", lcClamping);
		SLog(EDebug, "   LC geometry alpha           : %f", lcGeometryAlpha);
		SLog(EDebug, "   Max diffuse vertices        : %i", maxDiffuseVertices);
		SLog(EDebug, "   Power buckets               : %i", powerBuckets);
		SLog(EDebug, "   Priority split levels       : %i", prioritySplitLevels);
		SLog(EDebug, "   Pass index                  : %i", passIndex);
		SLog(EDebug, "   Split tree                  : %s", splitTree ? "yes" : "no");
		SLog(EDebug, "   Seed                        : %i", seed);
		SLog(EDebug, "   Cosine bounds               : %s", cosineBounds ? "yes" : "no");
		SLog(EDebug, "   Extract collimated          : %s", extractCollimated ? "yes" : "no");
		SLog(EDebug, "   Bucket spatial bounds       : %s", bucketSpatialBounds ? "yes" : "no");
	}
};

MTS_NAMESPACE_END

#endif /* __BDPT_LCS_H */
