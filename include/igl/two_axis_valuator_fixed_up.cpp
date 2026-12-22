// This file is part of libigl, a simple c++ geometry processing library.
//
// Copyright (C) 2013 Alec Jacobson <alecjacobson@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public License
// v. 2.0. If a copy of the MPL was not distributed with this file, You can
// obtain one at http://mozilla.org/MPL/2.0/.
#include "two_axis_valuator_fixed_up.h"
#include "PI.h"

#include <cassert>

template <typename Scalardown_quat, typename Scalarquat>
IGL_INLINE void igl::two_axis_valuator_fixed_up(
  const int w, const int h, const double speed,
  const Eigen::Quaternion<Scalardown_quat> & down_quat,
  const int down_x, const int down_y, const int mouse_x, const int mouse_y,
  Eigen::Quaternion<Scalarquat> & quat)
{
  const Eigen::Matrix<Scalarquat,3,1> axis_up(0,1,0);
  two_axis_valuator_fixed_up(w,h,speed,down_quat,down_x,down_y,mouse_x,mouse_y,axis_up,quat);
}

template <typename Scalardown_quat, typename Scalarquat>
IGL_INLINE void igl::two_axis_valuator_fixed_up(
  const int w, const int h, const double speed,
  const Eigen::Quaternion<Scalardown_quat> & down_quat,
  const int down_x, const int down_y, const int mouse_x, const int mouse_y,
  const Eigen::Matrix<Scalarquat,3,1> & axis_up,
  Eigen::Quaternion<Scalarquat> & quat)
{
  assert(axis_up.allFinite() && axis_up.cwiseAbs().maxCoeff() > 0);
  // Horizontal dragging rotates about the chosen axis in model space.
  quat = down_quat * Eigen::Quaternion<Scalarquat>(Eigen::AngleAxis<Scalarquat>(
    PI*Scalarquat(mouse_x-down_x)/Scalarquat(w)*speed/2.0,axis_up.stableNormalized()));
  quat.normalize();
  // Left multiplication applies vertical dragging in down_quat's output
  // frame. ViewerCore includes the camera rotation so x is screen-horizontal.
  const Eigen::Matrix<Scalarquat,3,1> view_x(1,0,0);
  quat = Eigen::Quaternion<Scalarquat>(Eigen::AngleAxis<Scalarquat>(
    PI*Scalarquat(mouse_y-down_y)/Scalarquat(h)*speed/2.0,view_x)) * quat;
  quat.normalize();
}

#ifdef IGL_STATIC_LIBRARY
// Explicit template instantiation
template void igl::two_axis_valuator_fixed_up<float,float>(int,int,double,Eigen::Quaternion<float> const&,int,int,int,int,Eigen::Quaternion<float>&);
template void igl::two_axis_valuator_fixed_up<double,double>(int,int,double,Eigen::Quaternion<double> const&,int,int,int,int,Eigen::Quaternion<double>&);
template void igl::two_axis_valuator_fixed_up<float,float>(int,int,double,Eigen::Quaternion<float> const&,int,int,int,int,Eigen::Matrix<float,3,1> const&,Eigen::Quaternion<float>&);
template void igl::two_axis_valuator_fixed_up<double,double>(int,int,double,Eigen::Quaternion<double> const&,int,int,int,int,Eigen::Matrix<double,3,1> const&,Eigen::Quaternion<double>&);
#endif
