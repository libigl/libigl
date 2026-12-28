#include <test_common.h>
#include <igl/read_triangle_mesh.h>
#include <igl/write_triangle_mesh.h>
#include <fstream>

TEST_CASE("read_triangle_mesh: surface-only .mesh", "[igl]")
{
  const std::string filename = "read_triangle_mesh_surface.mesh";
  Eigen::MatrixXd V(4,3), rV;
  V<<0,0,0, 1,0,0, 0,1,0, 0,0,1;
  Eigen::MatrixXi F(4,3), rF;
  F<<0,2,1, 0,1,3, 0,3,2, 1,2,3;

  REQUIRE(igl::write_triangle_mesh(filename,V,F));
  REQUIRE(igl::read_triangle_mesh(filename,rV,rF));
  test_common::assert_eq(V,rV);
  test_common::assert_eq(F,rF);
}

TEST_CASE("read_triangle_mesh: unreadable .mesh", "[igl]")
{
  const std::string filename = "read_triangle_mesh_unreadable.mesh";
  std::ofstream(filename)<<"MeshVersionFormatted 1\nDimension 2\n";
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  REQUIRE_FALSE(igl::read_triangle_mesh(filename,V,F));
}
