#include <test_common.h>
#include <igl/rotation_matrix_from_directions.h>
#include <Eigen/Geometry>
#include <cmath>
#include <utility>
#include <vector>

namespace
{
  void check(const Eigen::Vector3d & v0, const Eigen::Vector3d & v1)
  {
    const Eigen::Matrix3d R = igl::rotation_matrix_from_directions<double>(v0,v1);
    CAPTURE(v0.transpose(),v1.transpose());
    REQUIRE(R.allFinite());
    REQUIRE((R*v0.normalized()-v1.normalized()).norm() < 1e-12);
    REQUIRE((R*R.transpose()-Eigen::Matrix3d::Identity()).norm() < 1e-12);
    REQUIRE(R.determinant() == Approx(1.0));
  }
}

TEST_CASE("rotation_matrix_from_directions: parallel and opposite", "[igl]")
{
  const Eigen::Vector3d v(1,2,3);
  const std::vector<std::pair<Eigen::Vector3d,Eigen::Vector3d> > cases = {
    {{1,0,0},{-1,0,0}},
    {{0,1,0},{0,-1,0}},
    {{0,0,1},{0,0,-2}},
    {v,-v},
    {v,-2*v},
    {v,v},
    {v,2.5*v},
    {{1,0,0},{0,1,0}},
    {v,{3,-2,1}}
  };
  for(const auto & c : cases)
  {
    check(c.first,c.second);
  }
}

TEST_CASE("rotation_matrix_from_directions: grid of directions", "[igl]")
{
  const Eigen::Vector3d offset(0.3,-0.7,0.2);
  for(int i = 0;i<200;i++)
  {
    const Eigen::Vector3d v0(std::sin(1.0*i),std::cos(2.0*i),std::sin(3.0*i+1));
    check(v0,Eigen::Vector3d(std::cos(1.0*i),std::sin(5.0*i),std::cos(7.0*i)));
    check(v0,2.5*v0);
    check(v0,-v0);
    // nearly parallel and nearly opposite
    for(const double eps : {1e-2,1e-4,1e-6,1e-8})
    {
      check(v0,v0+eps*offset);
      check(v0,-v0+eps*offset);
    }
  }
}
