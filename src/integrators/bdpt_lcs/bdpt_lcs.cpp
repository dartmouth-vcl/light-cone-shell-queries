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

#include <mitsuba/bidir/vertex.h>
#include <mitsuba/bidir/edge.h>
#include <mitsuba/core/plugin.h>
#include <mitsuba/core/timer.h>
#include <cstring>
#include "bdpt_lcs_proc.h"

MTS_NAMESPACE_BEGIN

/*!\plugin{bdpt_lcs}{Bidirectional path tracer with light-cone shell (LCS) queries for time-gated rendering}
 *
 * This integrator generates a single fixed pool of emitter subpaths / VPLs and
 * builds the stochastic lightcuts tree once. It then renders the image in
 * repeated passes of \c samplesPerPass samples-per-pixel each, accumulating into
 * the film. After every pass completes (all tiles done — never interrupted
 * mid-tile) the wall-clock budget is checked: if \c maxRenderTime seconds have
 * elapsed the render stops and the image is saved; otherwise another pass runs.
 *
 * Because the VPL pool / tree is fixed across passes, only the sensor subpaths
 * and the stochastic lightcuts selection vary between passes.
 */
class BDPTLCSIntegrator : public Integrator {
public:
	BDPTLCSIntegrator(const Properties &props) : Integrator(props) {
		/* Load the parameters / defaults */
		m_config.maxDepth = props.getInteger("maxDepth", -1);
		m_config.rrDepthEmitter = props.getInteger("rrDepthEmitter", 5);
		m_config.rrDepthSensor = props.getInteger("rrDepthSensor", 5);
		m_config.lightImage = props.getBoolean("lightImage", false);

		/* Progressive-specific parameters */
		/* Target VPL pool size (fixed pool, built once). */
		m_config.numVPLs = props.getInteger("numVPLs", 1000);
		m_config.maxRenderTime = props.getFloat("maxRenderTime", 0.0f);
		m_config.samplesPerPass = props.getInteger("samplesPerPass", 1);

		/* Lightcuts-specific parameters */
		m_config.numLCSamples = props.getInteger("numLCSamples", 1);
		m_config.lcClamping = props.getFloat("lcClamping", 0.0f);
		m_config.lcGeometryAlpha = props.getFloat("lcGeometryAlpha", 1.0f);
		m_config.maxDiffuseVertices = props.getInteger("maxDiffuseVertices", -1);
		m_config.powerBuckets = props.getInteger("powerBuckets", 8);
		m_config.prioritySplitLevels = props.getInteger("prioritySplitLevels", 3);
		m_config.timeStretchFactor = props.getFloat("timeStretchFactor", 1.0f);
		m_config.timeSplitPeriod = props.getInteger("timeSplitPeriod", 0);
		m_config.splitTree = props.getBoolean("splitTree", false);
		m_config.seed = props.getInteger("seed", 0);
		m_config.cosineBounds = props.getBoolean("cosineBounds", false);
		m_config.extractCollimated = props.getBoolean("extractCollimated", true);
		m_config.bucketSpatialBounds = props.getBoolean("bucketSpatialBounds", false);

		if (m_config.samplesPerPass < 1)
			Log(EError, "'samplesPerPass' must be greater than zero!");

		if (m_config.rrDepthEmitter <= 0)
			Log(EError, "'rrDepthEmitter' must be set to a value greater than zero!");
		if (m_config.rrDepthSensor <= 0)
			Log(EError, "'rrDepthSensor' must be set to a value greater than zero!");

		if (m_config.maxDepth <= 0 && m_config.maxDepth != -1)
			Log(EError, "'maxDepth' must be set to -1 (infinite) or a value greater than zero!");
	}

	/// Unserialize from a binary data stream
	BDPTLCSIntegrator(Stream *stream, InstanceManager *manager)
	 : Integrator(stream, manager) {
		m_config = BDPTLCSConfiguration(stream);
	}

	void serialize(Stream *stream, InstanceManager *manager) const {
		Integrator::serialize(stream, manager);
		m_config.serialize(stream);
	}

	bool preprocess(const Scene *scene, RenderQueue *queue,
			const RenderJob *job, int sceneResID, int sensorResID,
			int samplerResID) {
		Integrator::preprocess(scene, queue, job, sceneResID,
				sensorResID, samplerResID);

		if (scene->getSubsurfaceIntegrators().size() > 0)
			Log(EError, "Subsurface integrators are not supported "
				"by the progressive BDPT+Lightcuts integrator!");

		return true;
	}

	void cancel() {
		Scheduler::getInstance()->cancel(m_process);
	}

	void configureSampler(const Scene *scene, Sampler *sampler) {
		/* Prepare the sampler for tile-based rendering */
		sampler->setFilmResolution(scene->getFilm()->getCropSize(), true);
	}

	bool render(Scene *scene, RenderQueue *queue, const RenderJob *job,
			int sceneResID, int sensorResID, int samplerResID) {
		ref<Scheduler> scheduler = Scheduler::getInstance();
		ref<Sensor> sensor = scene->getSensor();
		Film *film = sensor->getFilm();
		size_t sampleCount = scene->getSampler()->getSampleCount();
		size_t nCores = scheduler->getCoreCount();

		m_config.m_decompositionType     = film->getDecompositionType();
		m_config.m_decompositionMinBound = film->getDecompositionMinBound();
		m_config.m_decompositionMaxBound = film->getDecompositionMaxBound();

		Log(EDebug, "Size of data structures: PathVertex=%i bytes, PathEdge=%i bytes",
			(int) sizeof(PathVertex), (int) sizeof(PathEdge));

		m_config.blockSize = scene->getBlockSize();
		m_config.cropSize = film->getCropSize();
		m_config.sampleCount = sampleCount;

		m_config.dump();

		scene->initializeBidirectional();

		int maxDepth = m_config.maxDepth;
		int emitterDepth = maxDepth;

		/* Go one extra step if the sensor can be intersected */
		if (!scene->hasDegenerateSensor() && emitterDepth != -1)
			++emitterDepth;

		Float time = sensor->getShutterOpen();

		const int samplesPerPass = std::max(1, m_config.samplesPerPass);
		const bool timed = (m_config.maxRenderTime > 0);

		Log(EInfo, "Starting progressive render (%ix%i, " SIZE_T_FMT " samples, %i spp/pass, "
			SIZE_T_FMT " %s, " SSE_STR ") ..", film->getCropSize().x, film->getCropSize().y,
			sampleCount, samplesPerPass, nCores, nCores == 1 ? "core" : "cores");
		if (timed)
			Log(EInfo, "Render time budget: %.1f s (passes run until the budget is exhausted)",
				m_config.maxRenderTime);

		/* Budget timer: covers VPL generation + tree build + all render passes.
		   (The scene BVH is built before render() and is therefore excluded.) */
		ref<Timer> renderTimer = new Timer();

		/* ============================================================ */
		/*  Build the VPL pool and light tree ONCE (shared by passes)   */
		/* ============================================================ */

		/* 1. Create a fresh independent sampler with a deterministic seed */
		Properties samplerProps("independent");
		samplerProps.setInteger("seed", 12345 + m_config.seed);
		ref<Sampler> vplSampler = static_cast<Sampler *>(
			PluginManager::getInstance()->createObject(MTS_CLASS(Sampler), samplerProps));
		vplSampler->configure();
		vplSampler->generate(Point2i(0));

		/* 2. Register the VPL sampler as a scheduler resource */
		int vplSamplerResID = scheduler->registerResource(vplSampler);

		/* 3. Generate emitter subpaths and VPLs */
		BDPTLCSSharedData sharedData;

		Log(EInfo, "Generating emitter subpaths until %i VPLs...", m_config.numVPLs);

		/* Safety cap: bound subpath attempts so a degenerate scene that yields
		   no VPLs cannot loop forever. */
		const long maxAttempts = (long)m_config.numVPLs * 100 + 1000;
		long attempts = 0;

		ref<Timer> pathTimer = new Timer();
		while ((int)sharedData.vpls.size() < m_config.numVPLs) {
			if (++attempts > maxAttempts) {
				Log(EWarn, "Reached attempt cap (%ld subpaths) with only %i/%i VPLs; "
					"stopping generation early.", maxAttempts,
					(int)sharedData.vpls.size(), m_config.numVPLs);
				break;
			}
			Path emitterPath;
			emitterPath.initialize(scene, time, EImportance, sharedData.persistentPool);
			emitterPath.randomWalk(scene, vplSampler, emitterDepth,
				m_config.rrDepthEmitter, EImportance, sharedData.persistentPool);

			/* Transient mode: trim vertices whose cumulative path length exceeds maxBound */
			if (m_config.m_decompositionType == Film::ETransient) {
				Float cumLen = 0;
				int vCount = (int) emitterPath.vertexCount();
				for (int s = 2; s < vCount; ++s) {
					cumLen += emitterPath.edge(s - 1)->length;
					if (cumLen > m_config.m_decompositionMaxBound) {
						emitterPath.truncate(s, sharedData.persistentPool);
						break;
					}
				}
			}

			int vCount = (int) emitterPath.vertexCount();
			if (vCount < 2) {
				emitterPath.release(sharedData.persistentPool);
				vplSampler->advance();
				continue;
			}

			/* Record start of this subpath's VPLs */
			int subpathIdx = (int)sharedData.emitterPaths.size();
			sharedData.subpathVPLOffset.push_back((int)sharedData.vpls.size());

			/* Store one slim VPL per vertex s=1..deepest */
			Spectrum importanceWeight(1.0f);
			Float pathLength = 0;

			for (int s = 1; s < vCount; s++) {
				importanceWeight *= emitterPath.vertex(s-1)->weight[EImportance]
						 * emitterPath.vertex(s-1)->rrWeight
						 * emitterPath.edge(s-1)->weight[EImportance];
				if (s >= 2)
					pathLength += emitterPath.edge(s-1)->length;

				PathVertex *pv = emitterPath.vertex(s);

				/* Skip delta surfaces (mirrors, perfect glass) — can never connect to them */
				if (pv->isDegenerate())
					continue;

				SlimVPL vpl;
				vpl.P = importanceWeight;
				vpl.position = pv->getPosition();
				vpl.normal = pv->isOnSurface() ? pv->getGeometricNormal() : Normal(0.0f);
				vpl.pathLength = pathLength;
				vpl.subpathIndex = subpathIdx;
				vpl.vertexS = s;

				sharedData.vpls.push_back(vpl);
			}

			sharedData.emitterPaths.push_back(emitterPath);
			/* DO NOT release - vertices stay allocated in persistentPool */

			/* Detect collimated emitter (EDeltaPosition + EDeltaDirection) */
			if (m_config.extractCollimated && emitterPath.vertexCount() >= 2) {
				const AbstractEmitter *ae = emitterPath.vertex(1)->getAbstractEmitter();
				if (ae && !ae->needsPositionSample() && !ae->needsDirectionSample()) {
					sharedData.collimatedSubpaths.insert(subpathIdx);
				}
			}

			/* Detect point emitter (EDeltaPosition, samples direction) */
			if (emitterPath.vertexCount() >= 2) {
				const AbstractEmitter *ae = emitterPath.vertex(1)->getAbstractEmitter();
				if (ae && !ae->needsPositionSample() && ae->needsDirectionSample()) {
					sharedData.pointEmitterSubpaths.insert(subpathIdx);
				}
			}

			vplSampler->advance();
		}
		Float pathTime = pathTimer->stop();

		/* Add sentinel to offset array */
		sharedData.subpathVPLOffset.push_back((int)sharedData.vpls.size());

		Log(EInfo, "Generated %i VPLs from %i emitter subpaths (%.1f MB)",
			(int) sharedData.vpls.size(), (int) sharedData.emitterPaths.size(),
			(double)(sharedData.vpls.size() * sizeof(SlimVPL)) / (1024.0 * 1024.0));

		/* 3b. Extract and deduplicate collimated beam intersection VPLs */
		if (m_config.extractCollimated && !sharedData.collimatedSubpaths.empty()) {
			for (std::set<int>::iterator it = sharedData.collimatedSubpaths.begin();
					it != sharedData.collimatedSubpaths.end(); ++it) {
				int spIdx = *it;
				int vplStart = sharedData.subpathVPLOffset[spIdx];
				int vplEnd   = sharedData.subpathVPLOffset[spIdx + 1];
				/* Find the VPL with vertexS==2 (s=1 may have been skipped as degenerate) */
				int vi = -1;
				for (int v = vplStart; v < vplEnd; ++v) {
					if (sharedData.vpls[v].vertexS == 2) { vi = v; break; }
				}
				if (vi >= 0) {
					const SlimVPL &vpl = sharedData.vpls[vi];
					/* Check if we already have an entry for this hit point */
					bool found = false;
					for (size_t ci = 0; ci < sharedData.collimatedVPLs.size(); ++ci) {
						if ((sharedData.collimatedVPLs[ci].vpl.position - vpl.position).lengthSquared() < 1e-12f) {
							sharedData.collimatedVPLs[ci].count++;
							found = true;
							break;
						}
					}
					if (!found) {
						BDPTLCSSharedData::CollimatedVPL cv;
						cv.vpl = vpl;
						cv.subpathIndex = spIdx;
						cv.count = 1;
						sharedData.collimatedVPLs.push_back(cv);
					}
				}
			}
			for (size_t ci = 0; ci < sharedData.collimatedVPLs.size(); ++ci) {
				const BDPTLCSSharedData::CollimatedVPL &cv = sharedData.collimatedVPLs[ci];
				Log(EInfo, "Collimated VPL at (%.3f,%.3f,%.3f), K=%d subpaths, power=%.3g",
					cv.vpl.position.x, cv.vpl.position.y, cv.vpl.position.z,
					cv.count, cv.vpl.P.max());
			}
		}

		/* 3c. Extract and deduplicate point emitter s=1 VPLs */
		if (!sharedData.pointEmitterSubpaths.empty()) {
			for (std::set<int>::iterator it = sharedData.pointEmitterSubpaths.begin();
					it != sharedData.pointEmitterSubpaths.end(); ++it) {
				int spIdx = *it;
				int vplStart = sharedData.subpathVPLOffset[spIdx];
				int vplEnd   = sharedData.subpathVPLOffset[spIdx + 1];
				/* Find the VPL with vertexS==1 */
				int vi = -1;
				for (int v = vplStart; v < vplEnd; ++v) {
					if (sharedData.vpls[v].vertexS == 1) { vi = v; break; }
				}
				if (vi >= 0) {
					const SlimVPL &vpl = sharedData.vpls[vi];
					/* Deduplicate by position (same point emitter) */
					bool found = false;
					for (size_t pi = 0; pi < sharedData.pointEmitterVPLs.size(); ++pi) {
						if ((sharedData.pointEmitterVPLs[pi].vpl.position - vpl.position).lengthSquared() < 1e-12f) {
							sharedData.pointEmitterVPLs[pi].count++;
							found = true;
							break;
						}
					}
					if (!found) {
						BDPTLCSSharedData::CollimatedVPL pv;
						pv.vpl = vpl;
						pv.subpathIndex = spIdx;
						pv.count = 1;
						sharedData.pointEmitterVPLs.push_back(pv);
					}
				}
			}
			for (size_t pi = 0; pi < sharedData.pointEmitterVPLs.size(); ++pi) {
				const BDPTLCSSharedData::CollimatedVPL &pv = sharedData.pointEmitterVPLs[pi];
				Log(EInfo, "Point emitter VPL at (%.3f,%.3f,%.3f), K=%d subpaths, power=%.3g",
					pv.vpl.position.x, pv.vpl.position.y, pv.vpl.position.z,
					pv.count, pv.vpl.P.max());
			}
		}

		/* 4. Build the light tree */
		ref<Timer> treeTimer = new Timer();
		if (m_config.splitTree) {
			/* Partition VPLs into direct (s=1) and indirect (s>=2) */
			int numVPLs = (int)sharedData.vpls.size();
			sharedData.globalToDirectLocal.assign(numVPLs, -1);
			sharedData.globalToIndirectLocal.assign(numVPLs, -1);

			for (int vi = 0; vi < numVPLs; ++vi) {
				int subpathIdx = sharedData.vpls[vi].subpathIndex;
				int vertexS = sharedData.vpls[vi].vertexS;

				/* Skip collimated s=1 (degenerate) and s=2 (deterministic) */
				if (sharedData.collimatedSubpaths.count(subpathIdx) && vertexS <= 2)
					continue;

				/* Skip point emitter s=1 VPLs (handled deterministically) */
				if (sharedData.pointEmitterSubpaths.count(subpathIdx) && vertexS == 1)
					continue;

				if (vertexS == 1) {
					sharedData.globalToDirectLocal[vi] = (int)sharedData.directVPLs.size();
					sharedData.directVPLGlobalIndices.push_back(vi);
					sharedData.directVPLs.push_back(sharedData.vpls[vi]);
				} else {
					sharedData.globalToIndirectLocal[vi] = (int)sharedData.indirectVPLs.size();
					sharedData.indirectVPLGlobalIndices.push_back(vi);
					sharedData.indirectVPLs.push_back(sharedData.vpls[vi]);
				}
			}

			/* Build both trees */
			sharedData.directTree.build(sharedData.directVPLs, sharedData.directVplToLeaf,
				m_config.powerBuckets, 0, true, !m_config.cosineBounds, m_config.timeStretchFactor, 0);  // s=1: pathLength always 0, skip buckets/priority/period
			sharedData.indirectTree.build(sharedData.indirectVPLs, sharedData.indirectVplToLeaf,
				m_config.powerBuckets, m_config.prioritySplitLevels, false, !m_config.cosineBounds, m_config.timeStretchFactor, m_config.timeSplitPeriod, m_config.bucketSpatialBounds);

			Float treeTime = treeTimer->stop();
			Log(EInfo, "Path sampling %.3f s, split tree build %.3f s", pathTime, treeTime);
			Log(EInfo, "  Direct tree: %i VPLs, %i nodes",
				(int)sharedData.directVPLs.size(), (int)sharedData.directTree.size());
			Log(EInfo, "  Indirect tree: %i VPLs, %i nodes",
				(int)sharedData.indirectVPLs.size(), (int)sharedData.indirectTree.size());
		} else {
			bool hasExcluded = !sharedData.collimatedSubpaths.empty() || !sharedData.pointEmitterSubpaths.empty();
			if (hasExcluded) {
				/* Build filtered VPL array excluding collimated s<=2 and point emitter s=1 */
				int numVPLs = (int)sharedData.vpls.size();
				for (int vi = 0; vi < numVPLs; ++vi) {
					int subpathIdx = sharedData.vpls[vi].subpathIndex;
					int vertexS = sharedData.vpls[vi].vertexS;
					if (sharedData.collimatedSubpaths.count(subpathIdx) && vertexS <= 2)
						continue;
					if (sharedData.pointEmitterSubpaths.count(subpathIdx) && vertexS == 1)
						continue;
					sharedData.treeVPLGlobalIndices.push_back(vi);
					sharedData.treeVPLs.push_back(sharedData.vpls[vi]);
				}
				sharedData.lightTree.build(sharedData.treeVPLs, sharedData.treeVplToLeaf,
					m_config.powerBuckets, m_config.prioritySplitLevels, false, !m_config.cosineBounds, m_config.timeStretchFactor, m_config.timeSplitPeriod, m_config.bucketSpatialBounds);
				Float treeTime = treeTimer->stop();
				Log(EInfo, "Path sampling %.3f s, tree build %.3f s (%i filtered, %i in tree)",
					pathTime, treeTime, numVPLs, (int)sharedData.treeVPLs.size());
			} else {
				sharedData.lightTree.build(sharedData.vpls, sharedData.vplToLeaf,
					m_config.powerBuckets, m_config.prioritySplitLevels, false, !m_config.cosineBounds, m_config.timeStretchFactor, m_config.timeSplitPeriod, m_config.bucketSpatialBounds);
				Float treeTime = treeTimer->stop();
				Log(EInfo, "Path sampling %.3f s, tree build %.3f s", pathTime, treeTime);
			}
			Log(EInfo, "Built light tree with %i nodes",
				(int) sharedData.lightTree.size());
		}

		/* 5. Publish shared data (valid for the whole render) */
		m_config.sharedData = &sharedData;

		/* Allocate a full-resolution accumulator for the light image across passes */
		ref<ImageBlock> totalLightImage;
		if (m_config.lightImage) {
			totalLightImage = new ImageBlock(Bitmap::ESpectrum,
				film->getCropSize(), NULL);
			totalLightImage->setOffset(Point2i(0, 0));
			totalLightImage->setSize(film->getCropSize());
			totalLightImage->clear();
		}

		/* ============================================================ */
		/*  Progressive pass loop: each pass renders samplesPerPass spp */
		/*  across all tiles; the time budget is checked between passes. */
		/* ============================================================ */

		int pass = 0;
		bool failed = false;

		while (true) {
			if (!timed && pass >= (int) sampleCount)
				break;

			m_config.passIndex = pass;

			/* Create & launch one BDPTLightcuts pass (samplesPerPass spp, all tiles) */
			ref<BDPTLCSProcess> process = new BDPTLCSProcess(job, queue, m_config);
			m_process = process;

			process->bindResource("scene", sceneResID);
			process->bindResource("sensor", sensorResID);
			process->bindResource("sampler", samplerResID);
			scheduler->schedule(process);
			scheduler->wait(process);

			if (process->getReturnStatus() != ParallelProcess::ESuccess) {
				Log(EWarn, "Pass %i failed!", pass + 1);
				m_process = NULL;
				failed = true;
				break;
			}

			/* Accumulate this pass's light image into the total */
			if (m_config.lightImage) {
				const ImageBlock *passLightImage = process->getBatchLightImage();
				if (passLightImage != NULL)
					totalLightImage->put(passLightImage);
			}

			m_process = NULL;
			++pass;

			Float elapsed = renderTimer->getSeconds();
			Log(EInfo, "Pass %i complete (%i spp total, %.1f s elapsed)",
				pass, pass * samplesPerPass, elapsed);

			if (timed && elapsed >= m_config.maxRenderTime)
				break;
		}

		const int totalPasses = pass;
		const int totalSpp = totalPasses * samplesPerPass;

		/* Add the accumulated light image to the film (camera image is auto-
		   normalized by the film's per-pixel weight channel). */
		if (m_config.lightImage && totalLightImage.get() != NULL && totalSpp > 0) {
			Float multiplier = 1.0f / (Float) totalSpp;
			film->addBitmap(totalLightImage->getBitmap(), multiplier);
			Log(EInfo, "Added light image to film (multiplier=%f)", multiplier);
		}

		/* Cleanup */
		m_config.sharedData = NULL;
		scheduler->unregisterResource(vplSamplerResID);

		if (failed)
			return false;

		Log(EInfo, "Progressive rendering complete (%i passes, %i spp total, %.1f s). "
			"VPL pool was fixed across all passes.",
			totalPasses, totalSpp, renderTimer->getSeconds());

		return true;
	}

	MTS_DECLARE_CLASS()
private:
	ref<ParallelProcess> m_process;
	BDPTLCSConfiguration m_config;
};

MTS_IMPLEMENT_CLASS_S(BDPTLCSIntegrator, false, Integrator)
MTS_EXPORT_PLUGIN(BDPTLCSIntegrator, "Bidirectional path tracer with light-cone shell (LCS) queries for time-gated rendering");
MTS_NAMESPACE_END
