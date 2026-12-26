#include <test_common.h>
#include <igl/principal_curvature.h>
#include <igl/cylinder.h>
#include <cmath>

TEST_CASE("principal_curvature: cylinder", "[igl]")
{
  using namespace igl;
  const int axis_devisions = 20;
  const int height_devisions = 20;
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  cylinder(axis_devisions,height_devisions,V,F);
  Eigen::MatrixXd PD1,PD2;
  Eigen::VectorXd PV1,PV2;
  //PV1: maximal curvature value for each vertex.
  //PV2: minimal curvature value for each vertex.
  igl::principal_curvature(V,F,PD1,PD2,PV1,PV2);
  REQUIRE (PD1.rows() == V.rows());
  REQUIRE (PD2.rows() == V.rows()); 
  REQUIRE (PD1.cols() == 3);
  REQUIRE (PD2.cols() == 3);
  REQUIRE (PV1.size() == V.rows());
  REQUIRE (PV2.size() == V.rows());
  for(int i = 0; i<PV1.size(); ++i)
  {
    //max curvature is greater than or equal to min curvature
    REQUIRE (PV1[i]>=PV2[i]);
  }
}

TEST_CASE("principal_curvature: vertex ordering", "[igl]")
{
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  igl::cylinder(12,5,V,F);
  // Vary the radii so that both principal curvatures are nonzero.
  V.leftCols(2).array().colwise() *= 1.0 + V.col(2).array().square();
  const int n = static_cast<int>(V.rows());
  const Eigen::MatrixXd Vr = V.colwise().reverse();
  const Eigen::MatrixXi Fr = (n-1) - F.array();

  Eigen::MatrixXd D1,D2,D1r,D2r;
  Eigen::VectorXd K1,K2,K1r,K2r;
  igl::principal_curvature(V,F,D1,D2,K1,K2,2);
  igl::principal_curvature(Vr,Fr,D1r,D2r,K1r,K2r,2);
  for(int i=0; i<n; ++i)
  {
    const int j = n-1-i;
    REQUIRE(std::abs(K1(i)-K1r(j)) < 1e-9);
    REQUIRE(std::abs(K2(i)-K2r(j)) < 1e-9);
    // Each principal direction is defined up to sign.
    REQUIRE(std::abs(D1.row(i).dot(D1r.row(j))) > 1.0-1e-9);
    REQUIRE(std::abs(D2.row(i).dot(D2r.row(j))) > 1.0-1e-9);
  }
}
