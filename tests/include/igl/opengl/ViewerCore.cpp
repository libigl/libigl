#include <test_common.h>
#include <igl/opengl/ViewerCore.h>
#include <igl/look_at.h>
#include <igl/snap_to_fixed_up.h>
#include <igl/two_axis_valuator_fixed_up.h>
#include <igl/PI.h>
#include <limits>

TEST_CASE("ViewerCore: fixed up follows the camera frame", "[igl/opengl]")
{
  const Eigen::Vector3f center(1,2,3);
  for(const Eigen::Vector3f & offset : {Eigen::Vector3f(5,0,0),Eigen::Vector3f(0,-5,0),Eigen::Vector3f(3,4,5)})
  {
    igl::opengl::ViewerCore core;
    core.camera_center = center;
    core.camera_eye = center+offset;
    core.camera_up = Eigen::Vector3f(0,0,1);
    core.trackball_angle = Eigen::Quaternionf(Eigen::AngleAxisf(0.7f,Eigen::Vector3f(1,2,3).normalized()));
    core.set_rotation_axis_up(Eigen::Vector3f(0,0,1));
    Eigen::Matrix4f camera;
    igl::look_at(core.camera_eye,core.camera_center,core.camera_up,camera);
    const Eigen::Vector3f rendered_up = camera.topLeftCorner<3,3>()*(core.trackball_angle*core.rotation_axis_up);
    REQUIRE(core.trackball_angle.coeffs().allFinite());
    REQUIRE(std::abs(rendered_up.x()) < 1e-5f);
    core.set_rotation_type(igl::opengl::ViewerCore::ROTATION_TYPE_TRACKBALL);
    core.trackball_angle = Eigen::Quaternionf(Eigen::AngleAxisf(0.4f,Eigen::Vector3f(2,1,3).normalized()));
    core.set_rotation_type(igl::opengl::ViewerCore::ROTATION_TYPE_TWO_AXIS_VALUATOR_FIXED_UP);
    const Eigen::Vector3f switched_up = camera.topLeftCorner<3,3>()*(core.trackball_angle*core.rotation_axis_up);
    REQUIRE(std::abs(switched_up.x()) < 1e-5f);
  }
}

TEST_CASE("ViewerCore: fixed up preserves defaults and rejects invalid axes", "[igl/opengl]")
{
  igl::opengl::ViewerCore core;
  const Eigen::Quaternionf q(Eigen::AngleAxisf(0.7f,Eigen::Vector3f(1,2,3).normalized()));
  Eigen::Quaternionf expected;
  igl::snap_to_fixed_up(q,expected);
  core.trackball_angle = q;
  core.set_rotation_axis_up(Eigen::Vector3f(0,1,0));
  REQUIRE(core.trackball_angle.angularDistance(expected) < 1e-5f);
  const Eigen::Quaternionf saved = core.trackball_angle;
  core.set_rotation_axis_up(Eigen::Vector3f::Zero());
  REQUIRE(core.trackball_angle.angularDistance(saved) < 1e-5f);
  Eigen::Vector3f invalid(0,1,0);
  invalid(0) = std::numeric_limits<float>::quiet_NaN();
  core.set_rotation_axis_up(invalid);
  REQUIRE(core.rotation_axis_up == Eigen::Vector3f(0,1,0));
  REQUIRE(core.trackball_angle.angularDistance(saved) < 1e-5f);
  igl::two_axis_valuator_fixed_up(400,300,1,q,0,0,20,30,expected);
  core.rotate_fixed_up(400,300,1,q,0,0,20,30);
  REQUIRE(core.trackball_angle.angularDistance(expected) < 1e-5f);
}


TEST_CASE("ViewerCore: fixed-up drags use screen axes", "[igl/opengl]")
{
  const Eigen::Vector3f z(0,0,1);
  const Eigen::Vector3f y(0,1,0);
  const Eigen::Vector3f x(1,0,0);
  for(const Eigen::Vector3f & offset : {Eigen::Vector3f(5,0,0),Eigen::Vector3f(0,-5,0),Eigen::Vector3f(0,0,5),Eigen::Vector3f(3,4,5)})
  {
    igl::opengl::ViewerCore core;
    core.camera_center = Eigen::Vector3f(1,2,3);
    core.camera_eye = core.camera_center+offset;
    core.camera_up = offset.cross(z).squaredNorm()==0 ? y : z;
    core.trackball_angle = Eigen::Quaternionf(Eigen::AngleAxisf(0.7f,Eigen::Vector3f(1,2,3).normalized()));
    core.set_rotation_axis_up(z);
    const Eigen::Quaternionf down = core.trackball_angle;
    Eigen::Matrix4f camera;
    igl::look_at(core.camera_eye,core.camera_center,core.camera_up,camera);
    const Eigen::Matrix3f before = camera.topLeftCorner<3,3>()*down.toRotationMatrix();
    core.rotate_fixed_up(400,300,1,down,0,0,0,30);
    const Eigen::Matrix3f after = camera.topLeftCorner<3,3>()*core.trackball_angle.toRotationMatrix();
    const Eigen::Matrix3f delta = after*before.transpose();
    REQUIRE((delta*x-x).norm() < 1e-5f);
    const Eigen::Vector3f expected(0,std::cos(float(igl::PI/20)),std::sin(float(igl::PI/20)));
    REQUIRE((delta*y-expected).norm() < 1e-5f);
    core.rotate_fixed_up(400,300,1,down,0,0,30,0);
    const Eigen::Vector3f after_up = camera.topLeftCorner<3,3>()*(core.trackball_angle*z);
    REQUIRE((after_up-before*z).norm() < 1e-5f);
    REQUIRE(core.trackball_angle.norm() == Approx(1));
  }
}
