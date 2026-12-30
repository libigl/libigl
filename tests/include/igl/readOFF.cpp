#include <test_common.h>
#include <igl/readOFF.h>
#include <fstream>

TEST_CASE("readOFF: simple", "[igl]")
{
    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    // wait... so this is actually testing test_common::load_mesh not readOFF
    // directly...
    igl::read_triangle_mesh(test_common::data_path("cube.off"), V, F);
    REQUIRE (V.rows() == 8);
    REQUIRE (V.cols() == 3);
    REQUIRE (F.rows() == 12);
    REQUIRE (F.cols() == 3);
}

TEST_CASE("readOFF: long-header", "[igl]")
{
  const std::string filename = "readOFF_long-header.off";
  std::ofstream(filename) << std::string(2000,'x') <<
    "\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n3 0 1 2\n";
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  REQUIRE_FALSE(igl::readOFF(filename,V,F));
}

TEST_CASE("readOFF: long-comments", "[igl]")
{
  const std::string filename = "readOFF_long-comments.off";
  const std::string comment = "#" + std::string(2000,'x') + "\n";
  std::ofstream(filename) <<
    "OFF\n3 1 0\n0 0 0\n# a\n" << comment << "1 0 0\n0 1 0\n" <<
    comment << "3 0 1 2\n";
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  REQUIRE(igl::readOFF(filename,V,F));
  REQUIRE(V.rows() == 3);
  REQUIRE(F.rows() == 1);
  REQUIRE(F(0,2) == 2);
}

TEST_CASE("readOFF: zero-valence face into fixed-size F", "[igl]")
{
  const std::string filename = "readOFF_zero-valence.off";
  std::ofstream(filename) << "OFF\n3 2 0\n0 0 0\n1 0 0\n0 1 0\n0\n0\n";
  Eigen::Matrix<double,Eigen::Dynamic,3> V;
  Eigen::Matrix<int,Eigen::Dynamic,3> F;
  REQUIRE_FALSE(igl::readOFF(filename,V,F));
}

TEST_CASE("readOFF: claimed counts bounded by file size", "[igl]")
{
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  // Tens of millions of claimed vertices/faces in a few dozen bytes must be
  // rejected before the output lists are sized from the claim.
  const std::string vertices = "readOFF_claimed-vertices.off";
  std::ofstream(vertices) << "OFF\n25000000 0 0\n";
  REQUIRE_FALSE(igl::readOFF(vertices,V,F));
  const std::string faces = "readOFF_claimed-faces.off";
  std::ofstream(faces) << "OFF\n0 25000000 0\n";
  REQUIRE_FALSE(igl::readOFF(faces,V,F));
  // A negative count must be rejected, not converted to a huge list size.
  const std::string negative = "readOFF_negative-count.off";
  std::ofstream(negative) << "OFF\n-1 0 0\n";
  REQUIRE_FALSE(igl::readOFF(negative,V,F));
  // The same bound applies to a face's claimed valence.
  const std::string valence = "readOFF_claimed-valence.off";
  std::ofstream(valence) << "OFF\n3 1 0\n0 0 0\n1 0 0\n0 1 0\n500000000\n";
  REQUIRE_FALSE(igl::readOFF(valence,V,F));
  // A truncated vertex list must fail rather than fabricate the remaining
  // vertices from the previous line.
  const std::string truncated = "readOFF_truncated.off";
  std::ofstream(truncated) << "OFF\n3 0 0\n0 0 0\n";
  REQUIRE_FALSE(igl::readOFF(truncated,V,F));
  // A minimum-size valid file at the bound still parses.
  const std::string minimal = "readOFF_minimal.off";
  std::ofstream(minimal) << "OFF\n1 1 0\n0 0 0\n0\n";
  Eigen::MatrixXd V_min;
  Eigen::MatrixXi F_min;
  REQUIRE(igl::readOFF(minimal,V_min,F_min));
  REQUIRE(V_min.rows() == 1);
}

TEST_CASE("readOFF: LF line endings read by filename", "[igl]")
{
  // Written in binary mode so the file keeps LF endings on Windows, where
  // a text-mode stream's ftell() position is unreliable once buffered.
  const std::string filename = "readOFF_lf-endings.off";
  std::ofstream(filename, std::ios::binary)
    << "OFF\n4 4 0\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n"
       "3 0 2 1\n3 0 1 3\n3 0 3 2\n3 1 2 3\n";
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  REQUIRE(igl::readOFF(filename,V,F));
  REQUIRE(V.rows() == 4);
  REQUIRE(V(0,0) == 0);
  REQUIRE(V(0,1) == 0);
  REQUIRE(V(0,2) == 0);
  REQUIRE(F.rows() == 4);
  REQUIRE(F(0,0) == 0);
  REQUIRE(F(0,1) == 2);
  REQUIRE(F(0,2) == 1);
}
