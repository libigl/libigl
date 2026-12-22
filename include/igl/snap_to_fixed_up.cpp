// This file is part of libigl, a simple c++ geometry processing library.
// 
// Copyright (C) 2013 Alec Jacobson <alecjacobson@gmail.com>
// 
// This Source Code Form is subject to the terms of the Mozilla Public License 
// v. 2.0. If a copy of the MPL was not distributed with this file, You can 
// obtain one at http://mozilla.org/MPL/2.0/.
#include "snap_to_fixed_up.h"

#include <cassert>

template <typename Qtype>
IGL_INLINE void igl::snap_to_fixed_up(
  const Eigen::Quaternion<Qtype> & q,
  Eigen::Quaternion<Qtype> & s)
{
  const Eigen::Matrix<Qtype,3,1> axis(0,1,0);
  snap_to_fixed_up(q,axis,s);
}

template <typename Qtype>
IGL_INLINE void igl::snap_to_fixed_up(
  const Eigen::Quaternion<Qtype> & q,
  const Eigen::Matrix<Qtype,3,1> & axis,
  Eigen::Quaternion<Qtype> & s)
{
  typedef Eigen::Matrix<Qtype,3,1> Vector3Q;
  assert(axis.allFinite() && axis.cwiseAbs().maxCoeff() > 0);
  const Vector3Q up = q.matrix() * axis.stableNormalized();
  Vector3Q proj_up(0,up(1),up(2));
  if(proj_up.norm() == 0)
  {
    // The projection is in view space, even when axis is in model space.
    proj_up = Vector3Q(0,1,0);
  }
  proj_up.normalize();
  Eigen::Quaternion<Qtype> dq;
  dq = Eigen::Quaternion<Qtype>::FromTwoVectors(up,proj_up);
  s = dq * q;
}

#ifdef IGL_STATIC_LIBRARY
// Explicit template instantiations
template void igl::snap_to_fixed_up<float>(Eigen::Quaternion<float> const&,Eigen::Quaternion<float>&);
template void igl::snap_to_fixed_up<double>(Eigen::Quaternion<double> const&,Eigen::Quaternion<double>&);
template void igl::snap_to_fixed_up<float>(Eigen::Quaternion<float, 0> const&, Eigen::Matrix<float, 3, 1> const&, Eigen::Quaternion<float, 0>&);
template void igl::snap_to_fixed_up<double>(Eigen::Quaternion<double, 0> const&, Eigen::Matrix<double, 3, 1> const&, Eigen::Quaternion<double, 0>&);
#endif
