#include <test_common.h>

#include <catch2/catch.hpp>

#include <igl/serialize.h>

#include <Eigen/Sparse>

#include <cstring>
#include <vector>

TEST_CASE("serialize: sparse round trip","[igl]")
{
  Eigen::SparseMatrix<double> M(4,4);
  M.insert(0,0) =  1.5;
  M.insert(2,3) =  7.0;
  M.insert(3,2) = -2.25;
  M.makeCompressed();

  std::vector<char> buffer;
  REQUIRE(igl::serialize(M,"obj",buffer));

  Eigen::SparseMatrix<double> N;
  REQUIRE(igl::deserialize(N,"obj",buffer));
  REQUIRE(N.rows() == M.rows());
  REQUIRE(N.cols() == M.cols());
  REQUIRE(N.nonZeros() == M.nonZeros());
  REQUIRE((Eigen::MatrixXd(N)-Eigen::MatrixXd(M)).norm() == Approx(0.0));
}

TEST_CASE("serialize: sparse entry outside declared shape","[igl]")
{
  // The payload ends with one triplet, laid out as (rowId,colId,value). Point
  // its row at a row the declared 2x2 shape has not got: Eigen only guards the
  // triplet indices with an assert, so setFromTriplets would otherwise write
  // through them.
  Eigen::SparseMatrix<double> M(2,2);
  M.insert(1,1) = 2.0;
  M.makeCompressed();

  std::vector<char> buffer;
  REQUIRE(igl::serialize(M,"obj",buffer));

  const Eigen::Index bad_row = 4000;
  const size_t triplet_size = 2*sizeof(Eigen::Index)+sizeof(double);
  REQUIRE(buffer.size() > triplet_size);
  std::memcpy(&buffer[buffer.size()-triplet_size],&bad_row,sizeof(bad_row));

  Eigen::SparseMatrix<double> N;
  REQUIRE(igl::deserialize(N,"obj",buffer));
  REQUIRE(N.rows() == 2);
  REQUIRE(N.cols() == 2);
  REQUIRE(N.nonZeros() == 0);
}
