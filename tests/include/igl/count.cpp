#include <test_common.h>
#include <igl/count.h>

TEST_CASE("count: matches_dense", "[igl]")
{
  Eigen::MatrixXd D(3,4);
  D<<
    5,2,0.5,-1,
    0,2,  0, 4,
    7,0,  0, 1;
  const Eigen::SparseMatrix<double> A = D.sparseView();
  Eigen::VectorXi B;
  igl::count(A,1,B);
  REQUIRE(B.size() == 4);
  for(int j = 0;j<4;j++)
  {
    REQUIRE(B(j) == (D.col(j).array()!=0).count());
  }
  igl::count(A,2,B);
  REQUIRE(B.size() == 3);
  for(int i = 0;i<3;i++)
  {
    REQUIRE(B(i) == (D.row(i).array()!=0).count());
  }
}
