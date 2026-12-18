#include <test_common.h>

#include <catch2/catch.hpp>

#include <igl/xml/serialize_xml.h>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <fstream>

TEST_CASE("serialize_xml: dense round trip","[igl/xml]")
{
  const std::string filename = "serialize_xml_dense-round-trip.xml";
  Eigen::MatrixXd M(2,3);
  M << 1,2,3,
       4,5,6;
  igl::xml::serialize_xml(M,"M",filename,false,true);

  Eigen::MatrixXd N;
  igl::xml::deserialize_xml(N,"M",filename);
  REQUIRE(N.rows() == M.rows());
  REQUIRE(N.cols() == M.cols());
  REQUIRE((N-M).norm() == Approx(0.0));
}

TEST_CASE("serialize_xml: dense body longer than declared shape","[igl/xml]")
{
  // The element declares a 2x3 matrix but its body carries four rows. The row
  // index must stay inside the declared shape: writing row 2 lands on
  // coeffRef(0,1) and coeffRef(0,2) of a column major 2x3 matrix and runs off
  // the allocation on the last column.
  const std::string filename = "serialize_xml_dense-extra-rows.xml";
  std::ofstream(filename)<< R"(<serialization>
    <M rows="2" cols="3" matrix="
1,2,3
4,5,6
7,8,9
10,11,12"/>
</serialization>
)";

  Eigen::MatrixXd N;
  igl::xml::deserialize_xml(N,"M",filename);
  REQUIRE(N.rows() == 2);
  REQUIRE(N.cols() == 3);
  REQUIRE(N(0,0) == Approx(1.0));
  REQUIRE(N(0,1) == Approx(2.0));
  REQUIRE(N(0,2) == Approx(3.0));
  REQUIRE(N(1,0) == Approx(4.0));
  REQUIRE(N(1,1) == Approx(5.0));
  REQUIRE(N(1,2) == Approx(6.0));
}

TEST_CASE("serialize_xml: dense body shorter than declared shape","[igl/xml]")
{
  // Rows the body does not carry must not be handed back as uninitialised heap.
  const std::string filename = "serialize_xml_dense-missing-rows.xml";
  std::ofstream(filename)<< R"(<serialization>
    <M rows="3" cols="2" matrix="
1,2"/>
</serialization>
)";

  Eigen::MatrixXd N;
  igl::xml::deserialize_xml(N,"M",filename);
  REQUIRE(N.rows() == 3);
  REQUIRE(N.cols() == 2);
  REQUIRE(N(0,0) == Approx(1.0));
  REQUIRE(N(0,1) == Approx(2.0));
  REQUIRE(N(1,0) == Approx(0.0));
  REQUIRE(N(1,1) == Approx(0.0));
  REQUIRE(N(2,0) == Approx(0.0));
  REQUIRE(N(2,1) == Approx(0.0));
}

TEST_CASE("serialize_xml: sparse round trip","[igl/xml]")
{
  const std::string filename = "serialize_xml_sparse-round-trip.xml";
  Eigen::SparseMatrix<double> M(4,4);
  M.insert(0,0) =  1.5;
  M.insert(2,3) =  7.0;
  M.insert(3,2) = -2.25;
  M.makeCompressed();
  igl::xml::serialize_xml(M,"M",filename,false,true);

  Eigen::SparseMatrix<double> N;
  igl::xml::deserialize_xml(N,"M",filename);
  REQUIRE(N.rows() == M.rows());
  REQUIRE(N.cols() == M.cols());
  REQUIRE(N.nonZeros() == M.nonZeros());
  REQUIRE((Eigen::MatrixXd(N)-Eigen::MatrixXd(M)).norm() == Approx(0.0));
}

TEST_CASE("serialize_xml: sparse entry outside declared shape","[igl/xml]")
{
  // The second entry sits outside the declared 2x2 shape. Eigen only guards the
  // triplet indices with an assert, so it has to be dropped before
  // setFromTriplets writes through them.
  const std::string filename = "serialize_xml_sparse-out-of-range.xml";
  std::ofstream(filename)<< R"(<serialization>
    <M rows="2" cols="2" matrix="
0,0,1
4000,4000,2"/>
</serialization>
)";

  Eigen::SparseMatrix<double> N;
  igl::xml::deserialize_xml(N,"M",filename);
  REQUIRE(N.rows() == 2);
  REQUIRE(N.cols() == 2);
  REQUIRE(N.nonZeros() == 1);
  REQUIRE(N.coeff(0,0) == Approx(1.0));
}
