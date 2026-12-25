#include <test_common.h>
#include <igl/segment_segment_intersect.h>
#include <Eigen/Geometry>
#include <cmath>

TEST_CASE("segment_segment_intersect: examples", "[igl]")
{
  // example 1
  // https://github.com/libigl/libigl/issues/965

  auto s1 = Eigen::RowVector3d(581, 388, -54);
  auto dir1 = Eigen::RowVector3d(0.75, -4.36, 0.64);

  auto s2 = Eigen::RowVector3d(636, 77, -10);
  auto dir2 = Eigen::RowVector3d(-2.79, 0.96, 0.39);

  double a1, a2;
  bool sect1 = igl::segment_segment_intersect(s1, dir1, s2, dir2, a1, a2);

  bool intersectCondition1 = (a1 >= 0 && a1 <= 1 && a2 >= 0 && a2 <= 1);

  REQUIRE(sect1 == false);
  REQUIRE(intersectCondition1 == false);

  // example 2
  // https://github.com/libigl/libigl/issues/957

  auto s3 = Eigen::RowVector3d(-56.6, 0, -201.7);
  auto dir3 = Eigen::RowVector3d(0, 0, 1);

  auto s4 = Eigen::RowVector3d(-65.6, 0, 258.8);
  auto dir4 = Eigen::RowVector3d(15.4, 0, 1.9);

  double a3, a4;
  bool sect2 = igl::segment_segment_intersect(s3, dir3, s4, dir4, a3, a4);

  bool intersectCondition2 = (a3 >= 0 && a3 <= 1 && a4 >= 0 && a4 <= 1);

  REQUIRE(sect2 == false);
  REQUIRE(intersectCondition2 == false);
}

TEST_CASE("segment_segment_intersect: skew", "[igl]")
{
  // Two unit segments that cross when seen from above, dz apart.
  const Eigen::RowVector3d p(0,0,0), r(1,0,0), s(0,1,0);
  double t,u;
  for(const double dz : {0.5,-0.5,0.1,1e-3})
  {
    const Eigen::RowVector3d q(0.5,-0.5,dz);
    REQUIRE(!igl::segment_segment_intersect(p,r,q,s,t,u));
    REQUIRE(!igl::segment_segment_intersect(q,s,p,r,t,u));
  }
  const Eigen::RowVector3d q(0.5,-0.5,0);
  REQUIRE(igl::segment_segment_intersect(p,r,q,s,t,u));
  REQUIRE(t == Approx(0.5));
  REQUIRE(u == Approx(0.5));
}

TEST_CASE("segment_segment_intersect: coplanar", "[igl]")
{
  // Segments in a common, arbitrarily oriented plane. Known t and u.
  srand(0);
  const Eigen::RowVector3d offset(10,-20,30);
  for(int i = 0;i<1000;i++)
  {
    const double scale = std::pow(10.,i%5-2);
    const Eigen::RowVector3d r = scale*Eigen::RowVector3d::Random();
    const Eigen::RowVector3d s = scale*Eigen::RowVector3d::Random();
    // Skip the parallel case, which is decided by an absolute tolerance.
    if(r.cross(s).norm() < 0.05*scale*scale || r.cross(s).norm() < 1e-5) { continue; }
    const Eigen::Vector2d tu = 0.75*Eigen::Vector2d::Random().array()+0.5;
    if((tu.array().abs() < 1e-3).any() || ((tu.array()-1).abs() < 1e-3).any()) { continue; }
    const Eigen::RowVector3d p = offset;
    const Eigen::RowVector3d q = p + tu(0)*r - tu(1)*s;
    const bool expected = (tu.array() > 0).all() && (tu.array() < 1).all();
    // Zero and negative eps exclude the end points, not interior intersections.
    for(const double eps : {1e-6,0.,-1e-6})
    {
      double t,u;
      REQUIRE(igl::segment_segment_intersect(p,r,q,s,t,u,eps) == expected);
      REQUIRE(t == Approx(tu(0)).margin(1e-8));
      REQUIRE(u == Approx(tu(1)).margin(1e-8));
    }
  }
}
