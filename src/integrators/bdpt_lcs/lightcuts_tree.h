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
#if !defined(__LIGHTCUTS_TREE_H_)
#define __LIGHTCUTS_TREE_H_

#include <mitsuba/core/aabb.h>
#include <mitsuba/core/point.h>

MTS_NAMESPACE_BEGIN

typedef TPoint4<Float> Point4;
typedef TAABB<Point4> AABB4;

/// Node in the light tree used for lightcuts
struct LightTreeNode {
	int left, right;           // child indices (-1 for leaf)
	int representativeIdx;     // index of representative VPL (highest power)
	Spectrum totalPower;       // sum of VPL power in subtree
	AABB4 bbox4;               // 4D bounding box: (x,y,z,pathLength)
	int vplIndex;              // leaf only: index into VPL array (-1 for internal)

	bool isLeaf() const { return left == -1 && right == -1; }
};

MTS_NAMESPACE_END

#endif /* __LIGHTCUTS_TREE_H_ */
