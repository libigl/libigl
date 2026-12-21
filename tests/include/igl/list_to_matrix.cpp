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
  // Wider rows are fine, Eigen allocates rows*cols and the leading columns are
  // the ones the matrix exposes.
  const std::vector<std::vector<double> > wide =
    {{0,0,0,1},{1,0,0,1},{0,1,0,1}};
  Eigen::Matrix<double,Eigen::Dynamic,3> V;
  REQUIRE(igl::list_to_matrix(wide,V));
  REQUIRE(V.rows() == 3);
  REQUIRE(V(1,0) == 1);
  REQUIRE(V(2,1) == 1);
  REQUIRE(V(0,2) == 0);
}
