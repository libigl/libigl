// This file is part of libigl, a simple c++ geometry processing library.
// 
// Copyright (C) 2013 Alec Jacobson <alecjacobson@gmail.com>
// 
// This Source Code Form is subject to the terms of the Mozilla Public License 
// v. 2.0. If a copy of the MPL was not distributed with this file, You can 
// obtain one at http://mozilla.org/MPL/2.0/.
#include "angular_distance.h"
#include "EPS.h"

#include <cassert>

IGL_INLINE double igl::angular_distance(
  const Eigen::Quaterniond & A,
  const Eigen::Quaterniond & B)
{
  assert(fabs(A.norm()-1)<FLOAT_EPS && "A should be unit norm");
  assert(fabs(B.norm()-1)<FLOAT_EPS && "B should be unit norm");
  // Q and -Q represent the same rotation. Eigen computes the smallest
  // rotation between them without using acos of the dot product, which returns
  // NaN when round-off makes the dot product slightly larger than 1.
  return A.angularDistance(B);
}
