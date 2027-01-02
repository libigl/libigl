#include <test_common.h>
#include <igl/centroid.h>
#include <iostream>

TEST_CASE("centroid: ", "[igl]" )
{
  Eigen::MatrixXd V(4,3);
  V<<0,0,0,
    1,0,0,
    0,1,0,
    0,0,1;
  Eigen::MatrixXi F(4,3);
    F<< 
    0,1,3,
    0,2,1,
    0,3,2,
    1,2,3;
  {
    Eigen::RowVector3d c;
    igl::centroid(V,F,c);
    REQUIRE(c(0) == Approx(0.25));
    REQUIRE(c(1) == Approx(0.25));
    REQUIRE(c(2) == Approx(0.25));
  }
  {
    Eigen::RowVectorXd c;
    igl::centroid(V,F,c);
    REQUIRE(c(0) == Approx(0.25));
    REQUIRE(c(1) == Approx(0.25));
    REQUIRE(c(2) == Approx(0.25));
  }
}


TEST_CASE("centroid: translated tetrahedron", "[igl]")
{
  Eigen::MatrixXd V(5,3);
  V << 0,0,0, // unreferenced vertex
       0,0,0,
       1,0,0,
       0,1,0,
       0,0,1;
  const Eigen::RowVector3d offset(1e9,-2e9,3e9);
  V.bottomRows(4).rowwise() += offset;
  Eigen::MatrixXi F(4,3);
  F << 1,2,4,
       1,3,2,
       1,4,3,
       2,3,4;

  Eigen::Vector3d c;
  double vol;
  igl::centroid(V,F,c,vol);
  REQUIRE(vol == Approx(1./6.));
  for(int d = 0; d < 3; ++d)
  {
    REQUIRE(c(d) - offset(d) == Approx(0.25));
  }
}
