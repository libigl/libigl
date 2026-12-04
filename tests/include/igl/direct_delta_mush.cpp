#include <test_common.h>
#include <igl/direct_delta_mush.h>
#include <igl/adjacency_list.h>
#include <iostream>

TEST_CASE("direct_delta_mush: cube", "[igl]")
{
  Eigen::MatrixXd V, W, U, Omega;
  Eigen::MatrixXi F;

  // Test that direct delta mush with identity transform reproduces the rest state of the mesh.
  // For simplicity, testing on a cube of dimensions 1.0 x 1.0 x 1.0,
  // with all vertices bound strictly to one and only one imaginary bone (weight is a column of 1s)
  igl::read_triangle_mesh(test_common::data_path("cube.off"), V, F);
  W = Eigen::MatrixXd::Ones(V.rows(), 1);

  // Parameters such as p, lambda, kappa, alpha do not matter given identity transform
  igl::direct_delta_mush_precomputation(V, F, W, 1, 1., 0.5, 0.5, Omega);

  std::vector<Eigen::Affine3d, Eigen::aligned_allocator<Eigen::Affine3d>> T_list;
  T_list.push_back(Eigen::Affine3d::Identity());
  igl::direct_delta_mush(V, T_list, Omega, U);

  test_common::assert_near(U, V, 1e-4);
}

TEST_CASE("direct_delta_mush: isolated vertex", "[igl]")
{
  Eigen::MatrixXd V(5,3),W(5,2),Omega;
  V<<0,0,0, 2,0,0, 0,1,0, 0,0,3, -3,2,4;
  W<<.2,.8, .5,.5, .75,.25, 1,0, .25,.75;
  Eigen::MatrixXi F(4,3);
  F<<0,2,1, 0,1,3, 0,3,2, 1,2,3;
  igl::direct_delta_mush_precomputation(V,F,W,2,1.,.2,.35,Omega);
  REQUIRE(Omega.allFinite());
  const Eigen::Vector4d isolated(-3,2,4,1);
  for(int bone=0;bone<2;++bone)
  {
    int column=0;
    for(int row=0;row<4;++row) for(int col=row;col<4;++col)
      REQUIRE(Omega(4,10*bone+column++)==Approx(W(4,bone)*isolated(row)*isolated(col)));
  }
}
