#include <test_common.h>
#include <igl/slim.h>

TEST_CASE("slim: default options", "[igl]")
{
  igl::SLIMData data;
  REQUIRE(data.exp_factor == 1.0);
  REQUIRE(!data.mesh_improvement_3d);
}

TEST_CASE("slim: precompute keeps the options", "[igl]")
{
  // octahedron, split into 8 tets around an off-center vertex
  Eigen::MatrixXd V(7,3);
  V<<
     1, 0, 0,
    -1, 0, 0,
     0, 1, 0,
     0,-1, 0,
     0, 0, 1,
     0, 0,-1,
     0.55,0.2,0.1;
  Eigen::MatrixXi T(8,4);
  T<<
    6,0,2,4,
    6,2,0,5,
    6,3,0,4,
    6,0,3,5,
    6,2,1,4,
    6,1,2,5,
    6,1,3,4,
    6,3,1,5;
  const Eigen::VectorXi b = Eigen::VectorXi::LinSpaced(6,0,5);
  const Eigen::MatrixXd bc = V.topRows(6);

  igl::SLIMData data;
  data.exp_factor = 5.0;
  data.mesh_improvement_3d = true;
  igl::slim_precompute(
    V,T,V,data,igl::MappingEnergyType::SYMMETRIC_DIRICHLET,b,bc,1e5);
  REQUIRE(data.exp_factor == 5.0);
  REQUIRE(data.mesh_improvement_3d);

  // mesh improvement moves the vertex towards the center
  const double energy = data.energy;
  igl::slim_solve(data,20);
  REQUIRE(data.energy < energy - 0.5);
  REQUIRE(data.V_o.row(6).norm() < V.row(6).norm() - 0.1);
}
