#include <test_common.h>
#include <igl/readOBJ.h>
#include <igl/writeOBJ.h>
#include <igl/writePLY.h>
#include <igl/writeSTL.h>
#include <igl/writeOFF.h>
#include <igl/writeBF.h>
#include <igl/writeTGF.h>
#include <igl/writeMESH.h>
#include <igl/writeMSH.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

TEST_CASE("writeOBJ: mismatched normal and texture shapes are rejected", "[igl]")
{
  Eigen::MatrixXd V(3,3);
  V << 0,0,0, 1,0,0, 0,1,0;
  Eigen::MatrixXi F(1,3);
  F << 0,1,2;
  Eigen::MatrixXd CN(1,3);
  CN << 0,0,1;
  Eigen::MatrixXi FN(1,3);
  FN << 0,0,0;
  Eigen::MatrixXd TC(1,2);
  TC << 0,0;
  Eigen::MatrixXi FTC(1,3);
  FTC << 0,0,0;
  REQUIRE(igl::writeOBJ("writeOBJ_test.obj", V, F, CN, FN, TC, FTC));

  // Normals declared but no per-face normal indices, as readOBJ returns
  // for an OBJ file whose faces do not reference the declared normals.
  Eigen::MatrixXi empty_FN;
  REQUIRE_FALSE(igl::writeOBJ(
    "writeOBJ_test.obj", V, F, CN, empty_FN, TC, FTC));

  Eigen::MatrixXd short_CN(1,2);
  short_CN << 0,0;
  REQUIRE_FALSE(igl::writeOBJ(
    "writeOBJ_test.obj", V, F, short_CN, FN, TC, FTC));

  Eigen::MatrixXi empty_FTC;
  REQUIRE_FALSE(igl::writeOBJ(
    "writeOBJ_test.obj", V, F, CN, FN, TC, empty_FTC));
}

TEST_CASE("readOBJ: mixed face normal indices are not silently dropped", "[igl]")
{
  {
    std::ofstream o("readOBJ_mixed_test.obj");
    o << "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 1 0\n";
    o << "vn 0 0 1\n";
    o << "f 1 2 3\n";
    o << "f 2//1 4//1 3//1\n";
  }
  Eigen::MatrixXd V, TC, CN;
  Eigen::MatrixXi F, FTC, FN;
  REQUIRE_FALSE(igl::readOBJ("readOBJ_mixed_test.obj", V, TC, CN, F, FTC, FN));
}

TEST_CASE("writeSTL: mismatched shapes and face indices are rejected", "[igl]")
{
  Eigen::MatrixXd V(3,3);
  V << 0,0,0, 1,0,0, 0,1,0;
  Eigen::MatrixXi F(2,3);
  F << 0,1,2, 0,2,1;
  Eigen::MatrixXd N(2,3);
  N << 0,0,1, 0,0,1;
  REQUIRE(igl::writeSTL(
    "writeSTL_test.stl", V, F, N, igl::FileEncoding::Binary));

  Eigen::MatrixXd short_N(1,3);
  short_N << 0,0,1;
  REQUIRE_FALSE(igl::writeSTL(
    "writeSTL_test.stl", V, F, short_N, igl::FileEncoding::Binary));

  Eigen::MatrixXi bad_F(1,3);
  bad_F << 0,1,3;
  Eigen::MatrixXd one_N(1,3);
  one_N << 0,0,1;
  REQUIRE_FALSE(igl::writeSTL(
    "writeSTL_test.stl", V, bad_F, one_N, igl::FileEncoding::Binary));
}

TEST_CASE("writePLY: mismatched per-vertex shapes are rejected", "[igl]")
{
  Eigen::MatrixXd V(3,3);
  V << 0,0,0, 1,0,0, 0,1,0;
  Eigen::MatrixXi F(1,3);
  F << 0,1,2;
  Eigen::MatrixXi E;
  Eigen::MatrixXd N(3,3);
  N.setZero();
  Eigen::MatrixXd UV(3,2);
  UV.setZero();
  Eigen::MatrixXd VD, FD, ED;
  std::vector<std::string> header, comments;
  std::ostringstream stream;
  REQUIRE(igl::writePLY(stream, V, F, E, N, UV, VD, header, FD, header,
    ED, header, comments, igl::FileEncoding::Binary));

  Eigen::MatrixXd short_N(1,3);
  short_N << 0,0,1;
  std::ostringstream bad_stream;
  REQUIRE_FALSE(igl::writePLY(bad_stream, V, F, E, short_N, UV, VD, header,
    FD, header, ED, header, comments, igl::FileEncoding::Binary));
}

TEST_CASE("sibling writers: mismatched shapes are rejected", "[igl]")
{
  Eigen::MatrixXd V(3,3);
  V << 0,0,0, 1,0,0, 0,1,0;
  Eigen::MatrixXi F(1,3);
  F << 0,1,2;
  Eigen::MatrixXd C(3,3);
  C.setZero();
  REQUIRE(igl::writeOFF("writeOFF_test.off", V, F, C));
  Eigen::MatrixXd short_C(3,2);
  short_C.setZero();
  REQUIRE_FALSE(igl::writeOFF("writeOFF_test.off", V, F, short_C));

  Eigen::VectorXi WI(2), P(2);
  WI << 0,1;
  P << -1,0;
  Eigen::MatrixXd O(2,3);
  O.setZero();
  REQUIRE(igl::writeBF("writeBF_test.bf", WI, P, O));
  Eigen::MatrixXd short_O(1,3);
  short_O.setZero();
  REQUIRE_FALSE(igl::writeBF("writeBF_test.bf", WI, P, short_O));

  Eigen::MatrixXi E(1,2);
  E << 0,1;
  REQUIRE(igl::writeTGF("writeTGF_test.tgf", V, E));
  Eigen::MatrixXd short_V(3,2);
  short_V.setZero();
  REQUIRE_FALSE(igl::writeTGF("writeTGF_test.tgf", short_V, E));

  Eigen::MatrixXi T(1,4);
  T << 0,1,2,0;
  REQUIRE(igl::writeMESH("writeMESH_test.mesh", V, T, F));
  Eigen::MatrixXi short_T(1,3);
  short_T << 0,1,2;
  REQUIRE_FALSE(igl::writeMESH("writeMESH_test.mesh", V, short_T, F));

  Eigen::VectorXi TriTag(1), TetTag(1);
  TriTag << 0;
  TetTag << 0;
  std::vector<std::string> XFields, EFields;
  std::vector<Eigen::MatrixXd> XF, TriF, TetF;
  REQUIRE(igl::writeMSH("writeMSH_test.msh", V, F, T, TriTag, TetTag,
    XFields, XF, EFields, TriF, TetF));
  Eigen::MatrixXi short_Tri(1,2);
  short_Tri << 0,1;
  REQUIRE_FALSE(igl::writeMSH("writeMSH_test.msh", V, short_Tri, T,
    TriTag, TetTag, XFields, XF, EFields, TriF, TetF));
  Eigen::VectorXi long_TriTag(2);
  long_TriTag << 0,0;
  REQUIRE_FALSE(igl::writeMSH("writeMSH_test.msh", V, F, T,
    long_TriTag, TetTag, XFields, XF, EFields, TriF, TetF));
}
