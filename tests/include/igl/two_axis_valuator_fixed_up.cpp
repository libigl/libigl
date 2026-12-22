#include <test_common.h>
#include <igl/two_axis_valuator_fixed_up.h>
#include <igl/snap_to_fixed_up.h>
#include <igl/PI.h>
#include <limits>

TEMPLATE_TEST_CASE("two_axis_valuator_fixed_up: legacy and custom axes", "[igl]",float,double)
{
  typedef TestType Scalar;
  typedef Eigen::Matrix<Scalar,3,1> Vector;
  typedef Eigen::Quaternion<Scalar> Quaternion;
  const Vector y(0,1,0);
  const Vector z(0,0,1);
  const Vector x(1,0,0);
  const Quaternion down(Eigen::AngleAxis<Scalar>(Scalar(0.7),Vector(1,2,3).normalized()));
  Quaternion legacy,custom;
  igl::two_axis_valuator_fixed_up(400,300,1,down,0,0,30,20,legacy);
  igl::two_axis_valuator_fixed_up(400,300,1,down,0,0,30,20,y,custom);
  REQUIRE(legacy.angularDistance(custom) < Scalar(1e-6));
  for(const Scalar scale : {std::numeric_limits<Scalar>::min(),std::numeric_limits<Scalar>::max()/Scalar(4)})
  {
    const Vector scaled_up = scale*y;
    igl::two_axis_valuator_fixed_up(400,300,1,down,0,0,30,20,scaled_up,custom);
    REQUIRE(custom.coeffs().allFinite());
    REQUIRE(legacy.angularDistance(custom) < Scalar(1e-6));
  }
  for(const Vector & up : {y,z})
  {
    for(const Quaternion & orientation : {Quaternion::Identity(),down,Quaternion(Eigen::AngleAxis<Scalar>(Scalar(1.2),y))})
    {
      // A vertical drag is a view-space x rotation for every camera/model orientation.
      igl::two_axis_valuator_fixed_up(400,300,1,orientation,0,0,0,30,up,custom);
      const Quaternion delta = custom*orientation.conjugate();
      REQUIRE((delta*x-x).norm() < Scalar(1e-6));
      const Vector expected(0,std::cos(Scalar(igl::PI/20)),std::sin(Scalar(igl::PI/20)));
      REQUIRE((delta*y-expected).norm() < Scalar(1e-6));
      // A horizontal drag leaves the image of the chosen model-space up axis fixed.
      igl::two_axis_valuator_fixed_up(400,300,1,orientation,0,0,30,0,up,custom);
      REQUIRE((custom*up-orientation*up).norm() < Scalar(1e-6));
      REQUIRE(custom.norm() == Approx(1));
    }
  }
}

TEMPLATE_TEST_CASE("snap_to_fixed_up: legacy and view-space projection", "[igl]",float,double)
{
  typedef TestType Scalar;
  typedef Eigen::Matrix<Scalar,3,1> Vector;
  typedef Eigen::Quaternion<Scalar> Quaternion;
  const Vector y(0,1,0);
  const Quaternion q(Eigen::AngleAxis<Scalar>(Scalar(0.7),Vector(1,2,3).normalized()));
  Quaternion legacy,custom;
  igl::snap_to_fixed_up(q,legacy);
  igl::snap_to_fixed_up(q,y,custom);
  REQUIRE(legacy.angularDistance(custom) < Scalar(1e-6));
  for(const Scalar scale : {std::numeric_limits<Scalar>::min(),std::numeric_limits<Scalar>::max()/Scalar(4)})
  {
    const Vector scaled_up = scale*y;
    igl::snap_to_fixed_up(q,scaled_up,custom);
    REQUIRE(custom.coeffs().allFinite());
    REQUIRE(legacy.angularDistance(custom) < Scalar(1e-6));
  }
  for(const Vector & up : {Vector(1,0,0),y,Vector(0,0,1)})
  {
    for(const Quaternion & orientation : {Quaternion::Identity(),q})
    {
      igl::snap_to_fixed_up(orientation,up,custom);
      REQUIRE(custom.coeffs().allFinite());
      REQUIRE(custom.norm() == Approx(1));
      REQUIRE(std::abs((custom*up).x()) < Scalar(1e-6));
    }
  }
}
