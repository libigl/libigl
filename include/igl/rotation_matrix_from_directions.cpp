// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2014 Daniele Panozzo <daniele.panozzo@gmail.com>, Olga Diamanti <olga.diam@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.

#include "rotation_matrix_from_directions.h"
#include <Eigen/Geometry>
#include <cmath>
#include <limits>

template <typename Scalar>
IGL_INLINE Eigen::Matrix<Scalar, 3, 3> igl::rotation_matrix_from_directions(
  const Eigen::Matrix<Scalar, 3, 1> v0,
  const Eigen::Matrix<Scalar, 3, 1> v1)
{
  const Eigen::Matrix<Scalar, 3, 1> a = v0.normalized();
  const Eigen::Matrix<Scalar, 3, 1> b = v1.normalized();
  Eigen::Matrix<Scalar, 3, 1> axis = a.cross(b);
  const Scalar s = axis.norm();
  const Scalar c = a.dot(b);
  if(s > std::numeric_limits<Scalar>::epsilon())
  {
    // cancellation in the cross product can tilt the axis towards v0
    axis /= s;
    axis = (axis - a.dot(axis)*a).normalized();
  }else if(c < 0)
  {
    // opposite directions: any axis perpendicular to v0 will do
    axis = a.unitOrthogonal();
  }else
  {
    return Eigen::Matrix<Scalar, 3, 3>::Identity();
  }
  return Eigen::AngleAxis<Scalar>(std::atan2(s,c),axis).toRotationMatrix();
}

#ifdef IGL_STATIC_LIBRARY
// Explicit template instantiation
template Eigen::Matrix<double, 3, 3, 0, 3, 3> igl::rotation_matrix_from_directions<double>(const Eigen::Matrix<double, 3, 1, 0, 3, 1>, const Eigen::Matrix<double, 3, 1, 0, 3, 1>);
#endif
