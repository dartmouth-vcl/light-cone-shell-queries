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

#if !defined(__BDPT_LCS_PROC_H)
#define __BDPT_LCS_PROC_H

#include <mitsuba/render/renderproc.h>
#include <mitsuba/render/renderjob.h>
#include <mitsuba/core/bitmap.h>
#include "../bdpt/bdpt_wr.h"
#include "bdpt_lcs.h"

MTS_NAMESPACE_BEGIN

/* ==================================================================== */
/*                           Parallel process                           */
/* ==================================================================== */

class BDPTLCSRenderer;

/**
 * \brief Renders work units (rectangular image regions) using
 * progressive BDPT with stochastic lightcuts
 */
class BDPTLCSProcess : public BlockedRenderProcess {
public:
	BDPTLCSProcess(const RenderJob *parent, RenderQueue *queue,
		const BDPTLCSConfiguration &config);

	/* ParallelProcess impl. */
	void processResult(const WorkResult *wr, bool cancelled);
	ref<WorkProcessor> createWorkProcessor() const;
	void bindResource(const std::string &name, int id);

	/// Get the accumulated light image for this batch (NULL if lightImage is disabled)
	const ImageBlock *getBatchLightImage() const {
		return m_result.get() != NULL ? m_result->getLightImage() : NULL;
	}

	/// Clear the accumulated light image (call before each batch)
	void clearBatchLightImage() {
		if (m_result.get() != NULL)
			m_result->clear();
	}

	MTS_DECLARE_CLASS()
protected:
	/// Virtual destructor
	virtual ~BDPTLCSProcess() { }
private:
	ref<BDPTWorkResult> m_result;
	ref<Timer> m_refreshTimer;
	BDPTLCSConfiguration m_config;
};

MTS_NAMESPACE_END

#endif /* __BDPT_LCS_PROC_H */
