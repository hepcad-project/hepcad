// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Where a point is with respect to a solid.

#ifndef HEPCAD_CORE_POINTCLASS_H
#define HEPCAD_CORE_POINTCLASS_H

namespace hepcad
{

/// Outside, on the boundary within the solid's surface tolerance, or inside.
enum class PointClass { Outside,
                        Surface,
                        Inside };

} // namespace hepcad

#endif
