// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Counters for benches and tests, compiled out of the hot paths unless HEPCAD_DIAGNOSTIC_COUNTERS is defined.
#ifndef HEPCAD_CORE_DIAGNOSTICS_H
#define HEPCAD_CORE_DIAGNOSTICS_H

#ifdef HEPCAD_DIAGNOSTIC_COUNTERS
#define HEPCAD_COUNT(counter) (++(counter))
#else
#define HEPCAD_COUNT(counter) ((void)0)
#endif

#endif
