// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Binding a thread_local object once per query.
#ifndef HEPCAD_CORE_THREADLOCAL_H
#define HEPCAD_CORE_THREADLOCAL_H

namespace hepcad
{

/// A thread_local object through an address the optimizer cannot rematerialize, so one query looks it up once.
/// GCC otherwise repeats the __tls_get_addr call at each use of a plain reference, in loops and across calls.
/// The price is alias knowledge about the object, so use it for thread_local objects only.
template <typename T>
[[gnu::always_inline]] inline T& boundThreadLocal(T& object)
{
  T* address = &object;
  asm("" : "+r"(address));
  return *address;
}

} // namespace hepcad

#endif
