#include <test_common.h>
#include <igl/list_to_matrix.h>
#include <igl/STR.h>
#include <tuple>

namespace list_to_matrix
{
  typedef std::tuple<int/*n*/,int/*m*/> NM;
  // inline std::string NM_test_name(
  //   const ::testing::TestParamInfo<NM>& info)
  // {
  //   return STR(
  //     std::get<0>(info.param)<<"x"<<
  //     std::get<1>(info.param)<<"_");
  // };
}

TEST_CASE("ListToMatrixTest: matrix", "[igl]")
{
	const auto test_case = [](const list_to_matrix::NM &param)
	{
	  const int n = std::get<0>(param);
	  const int m = std::get<1>(param);
	  std::vector<std::vector<double> > vX(n,std::vector<double>(m));
	  for(int i = 0;i<n;i++)
	  {
	    for(int j = 0;j<m;j++)
	    {
	      vX[i][j] = i+j*n;
	    }
	  }
	  Eigen::MatrixXd mX;
	  igl::list_to_matrix(vX,mX);
	  for(int i = 0;i<n;i++)
	  {
	    for(int j = 0;j<m;j++)
	    {
	      REQUIRE (mX(i,j) == vX[i][j]);
	    }
	  }
	};

	std::vector<list_to_matrix::NM> params = {
	    list_to_matrix::NM{100,4},
	    list_to_matrix::NM{4,100},
	    list_to_matrix::NM{100,1},
	    list_to_matrix::NM{1,100},
    };

	test_common::run_test_cases(params, test_case);
}

TEST_CASE("ListToMatrixTest: fixed-size columns", "[igl]")
{
  // Rows narrower than a fixed column count cannot be represented: Eigen would
  // keep reporting three columns over a two-column allocation.
  const std::vector<std::vector<int> > narrow = {{1,2},{3,4},{5,6}};
  Eigen::Matrix<int,Eigen::Dynamic,3> F;
  REQUIRE_FALSE(igl::list_to_matrix(narrow,F));
  // Wider input rows are explicitly truncated to the fixed column count.
  const std::vector<std::vector<double> > wide =
    {{0,0,0,1},{1,0,0,1},{0,1,0,1}};
  Eigen::Matrix<double,Eigen::Dynamic,3> V;
  REQUIRE(igl::list_to_matrix(wide,V));
  REQUIRE(V.rows() == 3);
  REQUIRE(V(1,0) == 1);
  REQUIRE(V(2,1) == 1);
  REQUIRE(V(0,2) == 0);
}


#ifndef IGL_STATIC_LIBRARY
TEST_CASE("ListToMatrixTest: fixed and bounded output shapes", "[igl]")
{
  const std::vector<std::vector<double>> values = {{1,2,3},{4,5,6},{7,8,9}};
  Eigen::Matrix2d fixed = Eigen::Matrix2d::Constant(42);
  REQUIRE_FALSE(igl::list_to_matrix(values,fixed));
  REQUIRE((fixed.array() == 42).all());
  const std::vector<std::vector<double>> two_rows = {{1,2,3},{4,5,6}};
  REQUIRE(igl::list_to_matrix(two_rows,fixed));
  REQUIRE(fixed(0,0) == 1);
  REQUIRE(fixed(1,1) == 5);
  Eigen::Matrix<double,2,2,Eigen::RowMajor> row_major;
  REQUIRE(igl::list_to_matrix(two_rows,row_major));
  REQUIRE(row_major(0,1) == 2);
  REQUIRE(row_major(1,0) == 4);
  Eigen::Matrix<double,2,Eigen::Dynamic> fixed_rows;
  REQUIRE_FALSE(igl::list_to_matrix(values,fixed_rows));
  REQUIRE(igl::list_to_matrix(two_rows,fixed_rows));
  REQUIRE(fixed_rows.cols() == 3);
  Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,0,2,3> bounded;
  REQUIRE_FALSE(igl::list_to_matrix(values,bounded));
  REQUIRE(igl::list_to_matrix(two_rows,bounded));
  REQUIRE(bounded.rows() == 2);
  REQUIRE(bounded.cols() == 3);
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<std::vector<double>>{{1,2,3,4}},bounded));

  const std::vector<std::vector<double>> empty;
  REQUIRE_FALSE(igl::list_to_matrix(empty,fixed));
  Eigen::Matrix<double,Eigen::Dynamic,3> columns;
  REQUIRE(igl::list_to_matrix(empty,columns));
  REQUIRE(columns.rows() == 0);
  REQUIRE(columns.cols() == 3);
}

TEST_CASE("ListToMatrixTest: arrays padding and vectors respect fixed shapes", "[igl]")
{
  const std::vector<std::array<double,3>> arrays = {{{1,2,3}},{{4,5,6}}};
  Eigen::Matrix2d fixed;
  REQUIRE(igl::list_to_matrix(arrays,fixed));
  REQUIRE(fixed(1,1) == 5);
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<std::array<double,3>>(3),fixed));
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<std::array<double,3>>{},fixed));
  REQUIRE(igl::list_to_matrix(std::vector<std::vector<double>>{{1},{2,3}},3,-1.0,fixed));
  REQUIRE(fixed(0,1) == -1);
  REQUIRE(fixed(1,1) == 3);
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<std::vector<double>>{{1}},-1,0.0,fixed));
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<std::vector<double>>{},2,0.0,fixed));
  Eigen::Vector3d column;
  Eigen::RowVector3d row;
  for(const auto & v : {std::vector<double>{},std::vector<double>{1,2},std::vector<double>{1,2,3,4}})
  {
    REQUIRE_FALSE(igl::list_to_matrix(v,column));
    REQUIRE_FALSE(igl::list_to_matrix(v,row));
  }
  REQUIRE(igl::list_to_matrix(std::vector<double>{1,2,3},column));
  REQUIRE(igl::list_to_matrix(std::vector<double>{1,2,3},row));
  REQUIRE(column(2) == 3);
  REQUIRE(row(2) == 3);
  Eigen::Matrix<double,Eigen::Dynamic,1,0,2,1> bounded;
  REQUIRE_FALSE(igl::list_to_matrix(std::vector<double>{1,2,3},bounded));
  REQUIRE(igl::list_to_matrix(std::vector<double>{1,2},bounded));
}
#endif
