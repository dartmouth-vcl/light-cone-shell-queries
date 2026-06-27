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

#include <mitsuba/core/sfcurve.h>
#include <mitsuba/core/plugin.h>
#include <mitsuba/bidir/util.h>
#include <cmath>
#include "bdpt_lcs_proc.h"

MTS_NAMESPACE_BEGIN

/* ==================================================================== */
/*                         Worker implementation                        */
/* ==================================================================== */

class BDPTLCSRenderer : public WorkProcessor {
public:
	BDPTLCSRenderer(const BDPTLCSConfiguration &config) : m_config(config) { }

	BDPTLCSRenderer(Stream *stream, InstanceManager *manager)
		: WorkProcessor(stream, manager), m_config(stream) { }

	virtual ~BDPTLCSRenderer() { }

	void serialize(Stream *stream, InstanceManager *manager) const {
		m_config.serialize(stream);
	}

	ref<WorkUnit> createWorkUnit() const {
		return new RectangularWorkUnit();
	}

	ref<WorkResult> createWorkResult() const {
		BDPTConfiguration bdptConf = m_config.toBDPTConfig();
		return new BDPTWorkResult(bdptConf, m_rfilter.get(),
			Vector2i(m_config.blockSize));
	}

	void prepare() {
		Scene *scene = static_cast<Scene *>(getResource("scene"));
		m_scene = new Scene(scene);
		m_sampler = static_cast<Sampler *>(getResource("sampler"));
		m_sensor = static_cast<Sensor *>(getResource("sensor"));
		m_rfilter = m_sensor->getFilm()->getReconstructionFilter();
		m_scene->removeSensor(scene->getSensor());
		m_scene->addSensor(m_sensor);
		m_scene->setSensor(m_sensor);
		m_scene->setSampler(m_sampler);
		m_scene->wakeup(NULL, m_resources);
		m_scene->initializeBidirectional();

		m_lcData = m_config.sharedData;
	}

	void process(const WorkUnit *workUnit, WorkResult *workResult, const bool &stop) {
		const RectangularWorkUnit *rect = static_cast<const RectangularWorkUnit *>(workUnit);
		BDPTWorkResult *result = static_cast<BDPTWorkResult *>(workResult);
		bool needsTimeSample = m_sensor->needsTimeSample();
		Float time = m_sensor->getShutterOpen();

		/* Create a deterministically-seeded sampler for this block. The pass
		   index makes each pass draw an independent random stream per tile. */
		uint64_t blockSeed = (uint64_t)m_config.passIndex * 1000003ULL
			+ (uint64_t)rect->getOffset().x * 31337ULL
			+ (uint64_t)rect->getOffset().y
			+ (uint64_t)m_config.seed * 999983ULL;
		Properties samplerProps("independent");
		samplerProps.setInteger("seed", (int64_t)blockSeed);
		samplerProps.setSize("sampleCount", (size_t) std::max(1, m_config.samplesPerPass));
		m_sampler = static_cast<Sampler *>(
			PluginManager::getInstance()->createObject(MTS_CLASS(Sampler), samplerProps));
		m_sampler->configure();

		result->setOffset(rect->getOffset());
		result->setSize(rect->getSize());
		result->clear();
		m_hilbertCurve.initialize(TVector2<uint8_t>(rect->getSize()));

		#if defined(MTS_DEBUG_FP)
			enableFPExceptions();
		#endif

		Path sensorSubpath;

		/* Determine the necessary random walk depths */
		int maxDepth = m_config.maxDepth;

		int emitterDepth = maxDepth,
		    sensorDepth = maxDepth;

		/* Go one extra step if the sensor can be intersected */
		if (!m_scene->hasDegenerateSensor() && emitterDepth != -1)
			++emitterDepth;

		/* Go one extra step if there are emitters that can be intersected */
		if (!m_scene->hasDegenerateEmitters() && sensorDepth != -1)
			++sensorDepth;

		const int numLCSamples = std::max(1, m_config.numLCSamples);
		const Float invLCSamples = 1.0f / (Float) numLCSamples;

		for (size_t i=0; i<m_hilbertCurve.getPointCount(); ++i) {
			Point2i offset = Point2i(m_hilbertCurve[i]) + Vector2i(rect->getOffset());
			m_sampler->generate(offset);

			for (size_t j = 0; j<m_sampler->getSampleCount(); j++) {
				if (stop)
					break;

				if (needsTimeSample)
					time = m_sensor->sampleTime(m_sampler->next1D());

				/* ============================================================ */
				/*  Sampling light subpaths (uniform or SLC)                         */
				/* ============================================================ */

				/* 1. Trace sensor subpath */
				sensorSubpath.initialize(m_scene, time, ERadiance, m_pool);
				sensorSubpath.randomWalkFromPixel(m_scene, m_sampler,
					sensorDepth, offset, m_config.rrDepthSensor, m_pool);

				/* Truncate sensor path at maxBound (matches BDPT's alternatingRandomWalkFromPixel) */
				if (m_config.m_decompositionType == Film::ETransient) {
					Float cumLen = 0;
					for (int s = 2; s < (int)sensorSubpath.vertexCount(); ++s) {
						cumLen += sensorSubpath.edge(s - 1)->length;
						if (cumLen > m_config.m_decompositionMaxBound) {
							sensorSubpath.truncate(s, m_pool);
							break;
						}
					}
				}

				Point2 initialSamplePos = sensorSubpath.vertex(1)->getSamplePosition();
				const size_t numSubpaths = m_lcData ? m_lcData->emitterPaths.size() : 0;

				/* Fresh path for light tracing (t < 2), only evaluate t=1 */
				if (m_config.lightImage) {
					Path freshEmitterPath;
					freshEmitterPath.initialize(m_scene, time, EImportance, m_pool);
					freshEmitterPath.randomWalk(m_scene, m_sampler, emitterDepth,
						m_config.rrDepthEmitter, EImportance, m_pool);

					/* Truncate path if longer than time gate max */
					if (m_config.m_decompositionType == Film::ETransient) {
						Float cumLen = 0;
						int vCount = (int)freshEmitterPath.vertexCount();
						for (int s = 2; s < vCount; ++s) {
							cumLen += freshEmitterPath.edge(s - 1)->length;
							if (cumLen > m_config.m_decompositionMaxBound) {
								freshEmitterPath.truncate(s, m_pool);
								break;
							}
						}
					}

					evaluateLightTracing(result, freshEmitterPath, sensorSubpath);
					freshEmitterPath.release(m_pool);
				}

				/* 2. Check if we have enough vertices for a primary hit */
				if (sensorSubpath.vertexCount() < 3) {
					result->putSample(initialSamplePos, Spectrum(0.0f));
					sensorSubpath.release(m_pool);
					m_sampler->advance();
					continue;
				}

				/* Collect all diffuse (non-degenerate) vertex indices on the sensor subpath */
				std::vector<int> diffuseVertices;
				for (int vi = 2; vi < (int)sensorSubpath.vertexCount(); ++vi) {
					if (!sensorSubpath.vertex(vi)->isDegenerate()) {
						diffuseVertices.push_back(vi);
					}
				}

				const int numDiffuseVertices = (int)diffuseVertices.size();

				/* No diffuse vertex found (or no subpaths) — skip */
				if (numDiffuseVertices == 0 || numSubpaths == 0) {
					result->putSample(initialSamplePos, Spectrum(0.0f));
					sensorSubpath.release(m_pool);
					m_sampler->advance();
					continue;
				}

				/* Pre-compute cumulative camera distance to each vertex */
				std::vector<Float> cameraDistTo(sensorSubpath.vertexCount(), 0.0f);
				for (int e = 1; e < (int)sensorSubpath.vertexCount() - 1; ++e)
					cameraDistTo[e + 1] = cameraDistTo[e] + sensorSubpath.edge(e)->length;

				const size_t numVPLs = m_lcData->vpls.size();
				const bool hasCollimated = !m_lcData->collimatedVPLs.empty();
				const size_t numTreeVPLs = (hasCollimated && !m_config.splitTree)
					? m_lcData->treeVPLs.size() : numVPLs;

				/* Accumulate sampleValue across all diffuse vertices and LC samples */
				Spectrum totalSampleValue(0.0f);

				int useUpto = numDiffuseVertices;
				if (m_config.maxDiffuseVertices > 0)
					useUpto = std::min(numDiffuseVertices, m_config.maxDiffuseVertices);

				/* maxDiffuseVertices caps the MIS time index; assumes the sensor subpath
					   is diffuse up to that depth. */
				int maxTForMIS = (m_config.maxDiffuseVertices > 0) ? m_config.maxDiffuseVertices + 1 : -1;

				for (int dv = 0; dv < useUpto; ++dv) {
					int dvIdx = diffuseVertices[dv];

					/* Shade point, normal, and exact camera distance for this vertex */
					const PathVertex *dvVertex = sensorSubpath.vertex(dvIdx);
					Point shadePoint = dvVertex->getPosition();
					Normal shadeNormal = dvVertex->isOnSurface() ? dvVertex->getGeometricNormal() : Normal(0.0f);
					Float cameraDist = cameraDistTo[dvIdx];

					/* Compute BRDF-aware material bound for this shade vertex */
					Float materialBound = vertexMaterialBound(sensorSubpath.vertex(dvIdx));

					/* Precompute sensor path length and radiance weight for this vertex */
					Float sensorLen = cameraDistTo[dvIdx];
					Spectrum radianceWeight(1.0f);
					for (int i = 1; i <= dvIdx; ++i)
						radianceWeight *= sensorSubpath.vertex(i-1)->weight[ERadiance] *
							sensorSubpath.vertex(i-1)->rrWeight *
							sensorSubpath.edge(i-1)->weight[ERadiance];

					if (m_config.splitTree) {
						/* Split tree mode: query both direct and indirect trees */
						struct TreeQuery {
							const BDPTLightTree *tree;
							const std::vector<int> *globalIndices;
						};
						TreeQuery trees[2] = {
							{ &m_lcData->directTree, &m_lcData->directVPLGlobalIndices },
							{ &m_lcData->indirectTree, &m_lcData->indirectVPLGlobalIndices }
						};

						for (int ti = 0; ti < 2; ++ti) {
							const BDPTLightTree &tree = *trees[ti].tree;
							const std::vector<int> &globalIndices = *trees[ti].globalIndices;

							if (globalIndices.empty()) {
								/* Consume random numbers to keep RNG in sync */
								for (int lc = 0; lc < numLCSamples; ++lc)
									m_sampler->next1D();
								continue;
							}

							for (int lc = 0; lc < numLCSamples; ++lc) {
								double selectionProb = 0.0;
								double r = m_sampler->next1D();
								int localVPLIdx = lightcutsSelectFromTreeWithRand(tree,
									shadePoint, shadeNormal, cameraDist, cameraDist,
									selectionProb, materialBound, r);

								if (localVPLIdx < 0 || localVPLIdx >= (int)globalIndices.size() || !(selectionProb > 0.0))
									continue;

								int globalVPLIdx = globalIndices[localVPLIdx];
								int subpathIdx = m_lcData->vpls[globalVPLIdx].subpathIndex;
								int vertexS = m_lcData->vpls[globalVPLIdx].vertexS;

								Float lcWeight = (Float)(invLCSamples / (numSubpaths * selectionProb));
								if (!std::isfinite(lcWeight) || lcWeight <= 0)
									continue;

								totalSampleValue += evaluateConnectionDirect(result, m_lcData->emitterPaths[subpathIdx], sensorSubpath,
									m_lcData->vpls[globalVPLIdx], lcWeight, vertexS, dvIdx, maxTForMIS, subpathIdx, sensorLen, radianceWeight);
							}
						}
					} else {

					/* Single-tree path */
					for (int lc = 0; lc < numLCSamples; ++lc) {
						/* Stochastic lightcuts: select via tree traversal.
						   Use exact cameraDist for this vertex for time gate checks. */
						double selectionProb = 0.0;
						double r = m_sampler->next1D();
						int selectedVPLIndex = lightcutsSelectFromTreeWithRand(m_lcData->lightTree,
							shadePoint, shadeNormal, cameraDist, cameraDist,
							selectionProb, materialBound, r);

						if (selectedVPLIndex < 0 || selectedVPLIndex >= (int)numTreeVPLs || !(selectionProb > 0.0))
							continue;

						/* Translate local tree index to global VPL index */
						int globalVPLIndex = hasCollimated
							? m_lcData->treeVPLGlobalIndices[selectedVPLIndex]
							: selectedVPLIndex;

						/* Get the subpath and vertex index from the selected VPL */
						int selectedSubpathIdx = m_lcData->vpls[globalVPLIndex].subpathIndex;
						int selectedVertexS = m_lcData->vpls[globalVPLIndex].vertexS;
						int selectedGlobalVPLIdx = globalVPLIndex;

						/* Use tree selection probability */
						Float lcWeight = (Float)(invLCSamples / (numSubpaths * selectionProb));
						if (!std::isfinite(lcWeight) || lcWeight <= 0)
							continue;

						{
							totalSampleValue += evaluateConnectionDirect(result, m_lcData->emitterPaths[selectedSubpathIdx], sensorSubpath,
								m_lcData->vpls[selectedGlobalVPLIdx], lcWeight, selectedVertexS, dvIdx, maxTForMIS, selectedSubpathIdx, sensorLen, radianceWeight);
						}
					}

					} /* end if/else splitTree */

					/* Deterministically connect to collimated beam intersection VPLs */
					for (size_t ci = 0; ci < m_lcData->collimatedVPLs.size(); ++ci) {
						const BDPTLCSSharedData::CollimatedVPL &cv = m_lcData->collimatedVPLs[ci];
						Float collimatedWeight = (Float)cv.count / (Float)numSubpaths;
						totalSampleValue += evaluateConnectionDirect(result,
							m_lcData->emitterPaths[cv.subpathIndex], sensorSubpath,
							cv.vpl, collimatedWeight, 2 /*vertexS*/, dvIdx, maxTForMIS,
							cv.subpathIndex, sensorLen, radianceWeight);
					}

					/* Deterministically connect to point emitter s=1 VPLs */
					for (size_t pi = 0; pi < m_lcData->pointEmitterVPLs.size(); ++pi) {
						const BDPTLCSSharedData::CollimatedVPL &pv = m_lcData->pointEmitterVPLs[pi];
						Float pointWeight = (Float)pv.count / (Float)numSubpaths;
						totalSampleValue += evaluateConnectionDirect(result,
							m_lcData->emitterPaths[pv.subpathIndex], sensorSubpath,
							pv.vpl, pointWeight, 1 /*vertexS*/, dvIdx, maxTForMIS,
							pv.subpathIndex, sensorLen, radianceWeight);
					}
				}

				/* single putSample per pixel sample */
				result->putSample(initialSamplePos, totalSampleValue);

				sensorSubpath.release(m_pool);

				m_sampler->advance();
			}
		}

		#if defined(MTS_DEBUG_FP)
			disableFPExceptions();
		#endif

		/* Make sure that there were no memory leaks */
		Assert(m_pool.unused());
	}

	/// Select a VPL index via stochastic lightcuts tree walk on a specific tree.
	/// Takes a pre-drawn random number r in [0,1) for the traversal.
	/// Returns the local VPL index within that tree's VPL array.
	int lightcutsSelectFromTreeWithRand(const BDPTLightTree &tree,
			const Point &shadePoint, const Normal &shadeNormal,
			Float cameraDist, Float maxCameraDist, double &outProb,
			Float materialBound, double r) {
		int rootIdx = tree.root();
		if (rootIdx < 0) {
			outProb = 0.0;
			return -1;
		}

		Float treeMinBound = m_config.m_decompositionMinBound;
		Float treeMaxBound = m_config.m_decompositionMaxBound;

		int nodeIdx = rootIdx;
		double prob = 1.0;

		while (true) {
			const LightTreeNode &nd = tree.node(nodeIdx);

			if (nd.isLeaf()) {
				outProb = prob;
				return nd.vplIndex;
			}

			auto resultLeft = bdptStochasticBoundEx(tree, nd.left,
				shadePoint, shadeNormal, cameraDist, maxCameraDist,
				treeMinBound,
				treeMaxBound, m_config.lcClamping,
				materialBound, !m_config.cosineBounds);
			auto resultRight = bdptStochasticBoundEx(tree, nd.right,
				shadePoint, shadeNormal, cameraDist, maxCameraDist,
				treeMinBound,
				treeMaxBound, m_config.lcClamping,
				materialBound, !m_config.cosineBounds);

			bool bothReliable = (resultLeft.dMin > m_config.lcGeometryAlpha * resultLeft.diagonal)
			                 && (resultRight.dMin > m_config.lcGeometryAlpha * resultRight.diagonal);

			Float boundLeft = bothReliable ? resultLeft.boundWithGeometry : resultLeft.boundWithoutGeometry;
			Float boundRight = bothReliable ? resultRight.boundWithGeometry : resultRight.boundWithoutGeometry;

			double total = (double) boundLeft + (double) boundRight;
			if (total <= 0) {
				outProb = 0.0;
				return -1;
			}

			double pLeft = (double) boundLeft / total;
			if (r < pLeft) {
				nodeIdx = nd.left;
				prob *= pLeft;
				r /= pLeft;
			} else {
				nodeIdx = nd.right;
				prob *= (1.0f - pLeft);
				r = (r - pLeft) / (1 - pLeft);
			}
		}
	}

	/// Clone-free connection evaluation: reads stored emitter path directly,
	/// uses precomputed VPL data for importance weight and path length.
	Spectrum evaluateConnectionDirect(BDPTWorkResult *wr,
			const Path &emitterSubpath, Path &sensorSubpath,
			const SlimVPL &vpl, Float lcWeight, int s, int t, int maxTForMIS,
			int subpathIdx, Float sensorLen, const Spectrum &radianceWeight) {

		if (emitterSubpath.vertexCount() < 2 || sensorSubpath.vertexCount() < 2)
			return Spectrum(0.0f);

		if (s < 1 || s >= (int)emitterSubpath.vertexCount() ||
			t < 2 || t >= (int)sensorSubpath.vertexCount())
			return Spectrum(0.0f);

		int maxDepth = m_config.maxDepth;
		if (maxDepth != -1 && s + t - 1 > maxDepth)
			return Spectrum(0.0f);

		const Scene *scene = m_scene;
		PathEdge connectionEdge;

		PathVertex
			*vsPred = emitterSubpath.vertexOrNull(s-1),
			*vtPred = sensorSubpath.vertexOrNull(t-1),
			*vs = emitterSubpath.vertex(s),
			*vt = sensorSubpath.vertex(t);
		PathEdge
			*vsEdge = emitterSubpath.edgeOrNull(s-1),
			*vtEdge = sensorSubpath.edgeOrNull(t-1);

		if (vs->isEmitterSupernode() || vt->isSensorSupernode())
			return Spectrum(0.0f);

		if (vs->isDegenerate() || vt->isDegenerate())
			return Spectrum(0.0f);

		RestoreMeasureHelper rmh1(vt);

		/* Use precomputed path length from VPL and cached sensor length */
		Float pathLength = 0.0f;
		if (m_config.m_decompositionType == Film::ETransient) {
			pathLength = vpl.pathLength + sensorLen + distance(vs->getPosition(), vt->getPosition());
		}

		/* Hard gate: always apply in transient mode */
		if (m_config.m_decompositionType == Film::ETransient) {
			if (pathLength < m_config.m_decompositionMinBound ||
				pathLength > m_config.m_decompositionMaxBound)
				return Spectrum(0.0f);
		}

		/* Use precomputed importance weight from VPL */
		Spectrum importanceWeight = vpl.P;

		/* Multiply by SLC weight (radianceWeight precomputed by caller) */
		Spectrum value = lcWeight * importanceWeight * radianceWeight *
			vs->eval(scene, vsPred, vt, EImportance) *
			vt->eval(scene, vtPred, vs, ERadiance);

		vt->measure = EArea;

		int remaining = maxDepth - s - t + 1;
		int interactions = remaining;
		if (value.isZero() || !connectionEdge.pathConnectAndCollapse(
				scene, vsEdge, vs, vt, vtEdge, interactions))
			return Spectrum(0.0f);

		value *= connectionEdge.evalCached(vs, vt, PathEdge::EGeneralizedGeometricTerm);

		Float miWeight = Path::miWeight(scene, emitterSubpath, &connectionEdge,
			sensorSubpath, s, t, false, m_config.lightImage, maxTForMIS);

		return value * miWeight;
	}

	/// Evaluate light tracing strategies (t=1) for all emitter subpath vertices.
	/// Called with a freshly traced emitter path; no lightcuts weighting.
	void evaluateLightTracing(BDPTWorkResult *wr,
			Path &emitterSubpath, Path &sensorSubpath) {

		if (emitterSubpath.vertexCount() < 2 || sensorSubpath.vertexCount() < 2)
			return;

		bool isEmitterLaser = false;
		const AbstractEmitter *AE = emitterSubpath.vertex(1)->getAbstractEmitter();
		if (!AE->needsPositionSample() && !AE->needsDirectionSample())
			isEmitterLaser = true;

		const Scene *scene = m_scene;
		PathEdge connectionEdge;
		int maxDepth = m_config.maxDepth;

		Float *emitterPathlength = NULL;
		Float *sensorPathlength = NULL;

		if (m_config.m_decompositionType != Film::ESteadyState) {
			emitterPathlength = (Float *) alloca(emitterSubpath.vertexCount() * sizeof(Float));
			sensorPathlength = (Float *) alloca(sensorSubpath.vertexCount() * sizeof(Float));
			emitterPathlength[0] = sensorPathlength[0] = Float(0.0f);
			emitterPathlength[1] = sensorPathlength[1] = Float(0.0f);
			if (m_config.m_decompositionType == Film::ETransient) {
				for (size_t i = 2; i < emitterSubpath.vertexCount(); ++i)
					emitterPathlength[i] = emitterPathlength[i-1] + emitterSubpath.edge(i - 1)->length;
				for (size_t i = 2; i < sensorSubpath.vertexCount(); ++i)
					sensorPathlength[i] = sensorPathlength[i-1] + sensorSubpath.edge(i - 1)->length;
			}
		}

		/* Compute importance weights for all emitter vertices */
		Spectrum *importanceWeights = (Spectrum *) alloca(emitterSubpath.vertexCount() * sizeof(Spectrum));
		importanceWeights[0] = Spectrum(1.0f);
		for (size_t i=1; i<emitterSubpath.vertexCount(); ++i)
			importanceWeights[i] = importanceWeights[i-1] *
				emitterSubpath.vertex(i-1)->weight[EImportance] *
				emitterSubpath.vertex(i-1)->rrWeight *
				emitterSubpath.edge(i-1)->weight[EImportance];

		/* Compute radiance weight for t=1 only */
		Spectrum radianceWeight1 = sensorSubpath.vertex(0)->weight[ERadiance] *
			sensorSubpath.vertex(0)->rrWeight *
			sensorSubpath.edge(0)->weight[ERadiance];

		const int t = 1;
		for (int s = (int) emitterSubpath.vertexCount()-1; s >= 1; --s) {
			/* Check max depth */
			if (maxDepth != -1 && s + t - 1 > maxDepth)
				continue;

			/* Skip s=1,t=1 in transient mode */
			if (m_config.m_decompositionType == Film::ETransient && s == 1)
				continue;
			/* Skip laser s=2,t=1 in transient mode */
			if (isEmitterLaser && m_config.m_decompositionType == Film::ETransient && s == 2)
				continue;

			PathVertex
				*vsPred = emitterSubpath.vertexOrNull(s-1),
				*vtPred = sensorSubpath.vertexOrNull(t-1),
				*vs = emitterSubpath.vertex(s),
				*vt = sensorSubpath.vertex(t);
			PathEdge
				*vsEdge = emitterSubpath.edgeOrNull(s-1),
				*vtEdge = sensorSubpath.edgeOrNull(t-1);

			RestoreMeasureHelper rmh0(vs), rmh1(vt);

			Point2 samplePos = sensorSubpath.vertex(1)->getSamplePosition();

			int remaining = maxDepth - s - t + 1;

			if (vs->isEmitterSupernode() || vt->isSensorSupernode())
				continue;

			if (vs->isDegenerate() || vt->isDegenerate())
				continue;

			Float pathLength = 0.0f;
			if (m_config.m_decompositionType == Film::ETransient)
				pathLength = emitterPathlength[s] + sensorPathlength[t] + distance(vs->getPosition(), vt->getPosition());

			Spectrum value = importanceWeights[s] * radianceWeight1 *
				vs->eval(scene, vsPred, vt, EImportance) *
				vt->eval(scene, vtPred, vs, ERadiance);

			vs->measure = vt->measure = EArea;

			if (m_config.m_decompositionType == Film::ETransient) {
				if (pathLength < m_config.m_decompositionMinBound ||
					pathLength > m_config.m_decompositionMaxBound)
					continue;
			}

			int interactions = remaining;
			if (value.isZero() || !connectionEdge.pathConnectAndCollapse(
					scene, vsEdge, vs, vt, vtEdge, interactions))
				continue;

			value *= connectionEdge.evalCached(vs, vt, PathEdge::EGeneralizedGeometricTerm);

			Float miWeight = Path::miWeight(scene, emitterSubpath, &connectionEdge,
				sensorSubpath, s, t, false, m_config.lightImage, -1);

			if (vt->isSensorSample() && !vt->getSamplePosition(vs, samplePos))
				continue;

			wr->putLightSample(samplePos, value * miWeight);
		}
	}

	ref<WorkProcessor> clone() const {
		return new BDPTLCSRenderer(m_config);
	}

	MTS_DECLARE_CLASS()
private:
	ref<Scene> m_scene;
	ref<Sensor> m_sensor;
	ref<Sampler> m_sampler;
	ref<ReconstructionFilter> m_rfilter;
	MemoryPool m_pool;
	BDPTLCSConfiguration m_config;
	HilbertCurve2D<uint8_t> m_hilbertCurve;
	BDPTLCSSharedData *m_lcData;
};


/* ==================================================================== */
/*                           Parallel process                           */
/* ==================================================================== */

BDPTLCSProcess::BDPTLCSProcess(const RenderJob *parent, RenderQueue *queue,
		const BDPTLCSConfiguration &config) :
	BlockedRenderProcess(parent, queue, config.blockSize), m_config(config) {
	m_refreshTimer = new Timer();
}

ref<WorkProcessor> BDPTLCSProcess::createWorkProcessor() const {
	return new BDPTLCSRenderer(m_config);
}

void BDPTLCSProcess::processResult(const WorkResult *wr, bool cancelled) {
	if (cancelled)
		return;
	const BDPTWorkResult *result = static_cast<const BDPTWorkResult *>(wr);
	ImageBlock *block = const_cast<ImageBlock *>(result->getImageBlock());
	LockGuard lock(m_resultMutex);
	m_progress->update(++m_resultCount);

	if (m_config.lightImage && m_result.get() != NULL)
		m_result->put(result);

	m_film->put(block);

	m_queue->signalWorkEnd(m_parent, result->getImageBlock(), false);
}

void BDPTLCSProcess::bindResource(const std::string &name, int id) {
	BlockedRenderProcess::bindResource(name, id);
	if (name == "sensor" && m_config.lightImage) {
		BDPTConfiguration bdptConf = m_config.toBDPTConfig();
		m_result = new BDPTWorkResult(bdptConf, NULL, m_film->getCropSize());
		m_result->clear();
	}
}

MTS_IMPLEMENT_CLASS_S(BDPTLCSRenderer, false, WorkProcessor)
MTS_IMPLEMENT_CLASS(BDPTLCSProcess, false, BlockedRenderProcess)
MTS_NAMESPACE_END
