#include <test_common.h>
#include <igl/readPLY.h>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

TEST_CASE("readPLY: reordered vertex properties", "[igl]")
{
  std::istringstream ply_stream(
    "ply\n"
    "format ascii 1.0\n"
    "element vertex 3\n"
    "property double z\n"
    "property double x\n"
    "property double y\n"
    "element face 1\n"
    "property list uchar int vertex_indices\n"
    "end_header\n"
    "0 0 0\n"
    "0 1 0\n"
    "0 0 1\n"
    "3 0 1 2\n");

  Eigen::MatrixXd V,N,UV,VD,FD,ED;
  Eigen::MatrixXi F,E;
  std::vector<std::string> Vheader,Fheader,Eheader,comments;
  REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
    FD,Fheader,ED,Eheader,comments));

  Eigen::MatrixXd expected_V(3,3);
  expected_V << 0,0,0, 1,0,0, 0,1,0;
  test_common::assert_eq(V,expected_V);
  Eigen::MatrixXi expected_F(1,3);
  expected_F << 0,1,2;
  test_common::assert_eq(F,expected_F);
}

TEST_CASE("readPLY: repeated vertex coordinate property", "[igl]")
{
  // The repeated `x` used to push the coordinate counter to 3, so the
  // permutation applied to V read a column that V does not have.
  std::istringstream ply_stream(
    "ply\n"
    "format ascii 1.0\n"
    "element vertex 1\n"
    "property double x\n"
    "property double y\n"
    "property double z\n"
    "property double x\n"
    "end_header\n"
    "1 2 3 4\n");

  Eigen::MatrixXd V,N,UV,VD,FD,ED;
  Eigen::MatrixXi F,E;
  std::vector<std::string> Vheader,Fheader,Eheader,comments;
  REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
    FD,Fheader,ED,Eheader,comments));

  Eigen::MatrixXd expected_V(1,3);
  expected_V << 1,2,3;
  test_common::assert_eq(V,expected_V);
}

TEST_CASE("readPLY: cube_with_fold.ply", "[igl]")
{
    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY(test_common::data_path("cube_with_fold.ply"), V, F));
    REQUIRE (V.rows() == 26);
    REQUIRE (V.cols() == 3);
    REQUIRE (F.rows() == 48);
    REQUIRE (F.cols() == 3);
}

TEST_CASE("readPLY: bunny.ply", "[igl]")
{
    std::ifstream f(test_common::data_path("bunny.ply"));
    REQUIRE (f.good());
    f.close();
    
    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;

    Eigen::MatrixXi F,E;

    REQUIRE (igl::readPLY(test_common::data_path("bunny.ply"), V, F, E, N, UV, VD,Vheader, FD,Fheader, ED,Eheader,comments));
    REQUIRE (V.rows() == 35947);
    REQUIRE (V.cols() == 3);
    REQUIRE (F.rows() == 69451);
    REQUIRE (F.cols() == 3);
    // no edge data
    REQUIRE (E.rows() == 0);
    REQUIRE (E.cols() == 0);

    // no normals or texture coordinates
    REQUIRE (N.rows() == 0);
    REQUIRE (N.cols() == 0);
    REQUIRE (UV.rows() == 0);
    REQUIRE (UV.cols() == 0);

    // this bunny have additonal data
    REQUIRE (VD.rows() == 35947);
    REQUIRE (VD.cols() == 2);

    REQUIRE (Vheader.size() == 2);
    REQUIRE (Vheader[0] == "confidence" );
    REQUIRE (Vheader[1] == "intensity" );

    // no Face data or edge data
    REQUIRE (FD.rows() == 0);
    REQUIRE (FD.cols() == 0);
    REQUIRE (Fheader.size() == 0);

    REQUIRE (ED.rows() == 0);
    REQUIRE (ED.cols() == 0);
    REQUIRE (Eheader.size() == 0);

    // there are comments
    REQUIRE (comments.size() == 2);
}

TEST_CASE("readPLY: mesh_error.ply", "[igl]")
{   
    // test on a non-existent file
    std::ifstream f(test_common::data_path("mesh_error.ply"));
    REQUIRE (f.good() == false);
    f.close();

    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY(test_common::data_path("mesh_error.ply"), V, F) == false);
    REQUIRE (V.rows() == 0);
    REQUIRE (F.rows() == 0);
}

TEST_CASE("readPLY: quad_cube.ply", "[igl]")
{
    // small qube from blender
    const char *ply_quad_cube=
"ply\n"
"format ascii 1.0\n"
"comment Created by Blender 2.81 (sub 16) - www.blender.org, source file: ''\n"
"element vertex 24\n"
"property float x\n"
"property float y\n"
"property float z\n"
"property float nx\n"
"property float ny\n"
"property float nz\n"
"property float s\n"
"property float t\n"
"element face 6\n"
"property list uchar uint vertex_indices\n"
"property uchar red\n"
"property uchar green\n"
"property uchar blue\n"
"property uchar alpha\n"
"end_header\n"
"1.000000 1.000000 1.000000 0.000000 -0.000000 1.000000 0.625000 0.500000\n"
"-1.000000 1.000000 1.000000 0.000000 -0.000000 1.000000 0.875000 0.500000\n"
"-1.000000 -1.000000 1.000000 0.000000 -0.000000 1.000000 0.875000 0.750000\n"
"1.000000 -1.000000 1.000000 0.000000 -0.000000 1.000000 0.625000 0.750000\n"
"1.000000 -1.000000 -1.000000 0.000000 -1.000000 0.000000 0.375000 0.750000\n"
"1.000000 -1.000000 1.000000 0.000000 -1.000000 0.000000 0.625000 0.750000\n"
"-1.000000 -1.000000 1.000000 0.000000 -1.000000 0.000000 0.625000 1.000000\n"
"-1.000000 -1.000000 -1.000000 0.000000 -1.000000 0.000000 0.375000 1.000000\n"
"-1.000000 -1.000000 -1.000000 -1.000000 -0.000000 0.000000 0.375000 0.000000\n"
"-1.000000 -1.000000 1.000000 -1.000000 -0.000000 0.000000 0.625000 0.000000\n"
"-1.000000 1.000000 1.000000 -1.000000 -0.000000 0.000000 0.625000 0.250000\n"
"-1.000000 1.000000 -1.000000 -1.000000 -0.000000 0.000000 0.375000 0.250000\n"
"-1.000000 1.000000 -1.000000 0.000000 0.000000 -1.000000 0.125000 0.500000\n"
"1.000000 1.000000 -1.000000 0.000000 0.000000 -1.000000 0.375000 0.500000\n"
"1.000000 -1.000000 -1.000000 0.000000 0.000000 -1.000000 0.375000 0.750000\n"
"-1.000000 -1.000000 -1.000000 0.000000 0.000000 -1.000000 0.125000 0.750000\n"
"1.000000 1.000000 -1.000000 1.000000 -0.000000 0.000000 0.375000 0.500000\n"
"1.000000 1.000000 1.000000 1.000000 -0.000000 0.000000 0.625000 0.500000\n"
"1.000000 -1.000000 1.000000 1.000000 -0.000000 0.000000 0.625000 0.750000\n"
"1.000000 -1.000000 -1.000000 1.000000 -0.000000 0.000000 0.375000 0.750000\n"
"-1.000000 1.000000 -1.000000 0.000000 1.000000 0.000000 0.375000 0.250000\n"
"-1.000000 1.000000 1.000000 0.000000 1.000000 0.000000 0.625000 0.250000\n"
"1.000000 1.000000 1.000000 0.000000 1.000000 0.000000 0.625000 0.500000\n"
"1.000000 1.000000 -1.000000 0.000000 1.000000 0.000000 0.375000 0.500000\n"
"4 0 1 2 3 0 0 255 255\n"
"4 4 5 6 7 0 0 255 255\n"
"4 8 9 10 11 0 0 255 255\n"
"4 12 13 14 15 0 0 255 255\n"
"4 16 17 18 19 0 0 255 255\n"
"4 20 21 22 23 0 0 255 255\n";


    std::ofstream f("quad_cube.ply");
    f.write(ply_quad_cube,strlen(ply_quad_cube));
    f.close();

    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY("quad_cube.ply", V, F));
    REQUIRE (V.rows() == 24);
    REQUIRE (V.cols() == 3);
    REQUIRE (F.rows() == 6);
    REQUIRE (F.cols() == 4);

    Eigen::MatrixXd N,UV,VD,FD,ED;
    Eigen::MatrixXi E;
    std::vector<std::string> headerV;
    std::vector<std::string> headerF, headerE, comments;
 
    REQUIRE (igl::readPLY("quad_cube.ply", V, F, E, N, UV, 
              VD, headerV,
              FD, headerF, 
              ED, headerE, 
              comments));
    
    REQUIRE (V.rows() == 24);
    REQUIRE (V.cols() == 3);
    REQUIRE (F.rows() == 6);
    REQUIRE (F.cols() == 4);

    REQUIRE (E.rows() == 0);
    REQUIRE (E.cols() == 0);

    REQUIRE (N.rows() == 24);
    REQUIRE (N.cols() == 3);

    REQUIRE (UV.rows() == 24);
    REQUIRE (UV.cols() == 2);

    REQUIRE (VD.rows() == 0);
    REQUIRE (VD.cols() == 0);
    REQUIRE (headerV.empty());

    REQUIRE (FD.rows() == 6);
    REQUIRE (FD.cols() == 4);
    REQUIRE (headerF.size() == 4);

    REQUIRE (headerF[0] == "red");
    REQUIRE (headerF[1] == "green");
    REQUIRE (headerF[2] == "blue");
    REQUIRE (headerF[3] == "alpha");

    REQUIRE (ED.rows() == 0);
    REQUIRE (ED.cols() == 0);

    REQUIRE (headerE.size() == 0);
}

TEST_CASE("readPLY: malformed header given as FILE*", "[igl]")
{
    // A `property` line ahead of any `element` line makes the tinyply header
    // parser throw, by which point igl::read_file_binary has already closed
    // fp. The FILE* overload closed fp a second time on that path.
    const char *ply_bad_header =
"ply\n"
"format ascii 1.0\n"
"property float x\n"
"end_header\n";

    std::ofstream f("bad_header.ply");
    f.write(ply_bad_header, strlen(ply_bad_header));
    f.close();

    FILE *fp = fopen("bad_header.ply", "rb");
    REQUIRE (fp != nullptr);

    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY(fp, V, F) == false);
    REQUIRE (V.rows() == 0);
    REQUIRE (F.rows() == 0);
}

TEST_CASE("readPLY: short triangle strip", "[igl]")
{
    // A `tristrips` element whose single strip holds only one index. The strip
    // conversion computes el_len = 1, and the pre-fix loop bound `j < el_len-2`
    // underflowed (size_t), reading far past the strip buffer. Fixed files must
    // parse without a crash and yield no faces, since a strip needs at least
    // three indices to form a triangle.
    const char *ply_short_strip =
"ply\n"
"format ascii 1.0\n"
"element vertex 3\n"
"property float x\n"
"property float y\n"
"property float z\n"
"element tristrips 1\n"
"property list int int vertex_indices\n"
"end_header\n"
"0 0 0\n"
"0 1 0\n"
"1 0 0\n"
"1 5\n";

    std::ofstream f("short_strip.ply");
    f.write(ply_short_strip, strlen(ply_short_strip));
    f.close();

    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY("short_strip.ply", V, F));
    REQUIRE (V.rows() == 3);
    REQUIRE (F.rows() == 0);
}

TEST_CASE("readPLY: triangle strip", "[igl]")
{
    // A single four-vertex strip expands into two triangles with flip-flopped
    // winding; the fix leaves this valid path unchanged.
    const char *ply_strip =
"ply\n"
"format ascii 1.0\n"
"element vertex 4\n"
"property float x\n"
"property float y\n"
"property float z\n"
"element tristrips 1\n"
"property list int int vertex_indices\n"
"end_header\n"
"0 0 0\n"
"1 0 0\n"
"0 1 0\n"
"1 1 0\n"
"4 0 1 2 3\n";

    std::ofstream f("strip.ply");
    f.write(ply_strip, strlen(ply_strip));
    f.close();

    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    REQUIRE (igl::readPLY("strip.ply", V, F));
    REQUIRE (V.rows() == 4);
    REQUIRE (F.rows() == 2);
    REQUIRE (F.cols() == 3);
    REQUIRE (F(0,0) == 0);
    REQUIRE (F(0,1) == 1);
    REQUIRE (F(0,2) == 2);
    REQUIRE (F(1,0) == 1);
    REQUIRE (F(1,1) == 3);
    REQUIRE (F(1,2) == 2);
}

TEST_CASE("readPLY: empty face data list", "[igl]")
{
    // `extra` is a list property that is empty on every face, so tinyply
    // allocates nothing for it. The face data conversion still asked for
    // faces->count * 1 int32s out of that empty block and handed the
    // out-of-bounds bytes back in FD.
    std::istringstream ply_stream(
"ply\n"
"format ascii 1.0\n"
"element vertex 3\n"
"property float x\n"
"property float y\n"
"property float z\n"
"element face 1\n"
"property list uchar int vertex_indices\n"
"property list uchar int extra\n"
"end_header\n"
"0 0 0\n"
"1 0 0\n"
"0 1 0\n"
"3 0 1 2 0\n");

    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    Eigen::MatrixXi F,E;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;
    REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
      FD,Fheader,ED,Eheader,comments));

    REQUIRE (V.rows() == 3);
    REQUIRE (V.cols() == 3);
    Eigen::MatrixXi expected_F(1,3);
    expected_F << 0,1,2;
    test_common::assert_eq(F,expected_F);

    // the header is still reported, but nothing was stored for it
    REQUIRE (Fheader.size() == 1);
    REQUIRE (Fheader[0] == "extra");
    REQUIRE (FD.size() == 0);
}

TEST_CASE("readPLY: vertex element without coordinates", "[igl]")
{
    // Without x/y/z the x/y/z request fails and `vertices` stays null, while
    // `_vertex_header` is non-empty because `confidence` is not a standard
    // name. The vertex data conversion used to size VD from `vertices->count`.
    std::istringstream ply_stream(
"ply\n"
"format ascii 1.0\n"
"element vertex 2\n"
"property float confidence\n"
"end_header\n"
"0.25\n"
"0.5\n");

    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    Eigen::MatrixXi F,E;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;
    REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
      FD,Fheader,ED,Eheader,comments));

    REQUIRE (V.size() == 0);
    REQUIRE (Vheader.size() == 1);
    REQUIRE (Vheader[0] == "confidence");
    Eigen::MatrixXd expected_VD(2,1);
    expected_VD << 0.25, 0.5;
    test_common::assert_eq(VD,expected_VD);
}

TEST_CASE("readPLY: additional properties of different types", "[igl]")
{
    // tinyply only reads properties of the same type together, so asking for
    // all of the additional ones at once failed and nothing was read at all.
    std::istringstream ply_stream(
"ply\n"
"format ascii 1.0\n"
"element vertex 3\n"
"property float x\n"
"property float y\n"
"property float z\n"
"property uchar red\n"
"property uchar green\n"
"property float quality\n"
"property int label\n"
"element face 2\n"
"property list uchar int vertex_indices\n"
"property uchar red\n"
"property double area\n"
"element edge 1\n"
"property int vertex1\n"
"property int vertex2\n"
"property uchar crease\n"
"property float length\n"
"end_header\n"
"0 0 0 255 1 0.5 -7\n"
"1 0 0 254 2 0.25 100000\n"
"0 1 0 253 3 -0.75 9\n"
"3 0 1 2 200 0.5\n"
"3 0 2 1 100 -0.5\n"
"1 2 1 1.5\n");

    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    Eigen::MatrixXi F,E;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;
    REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
      FD,Fheader,ED,Eheader,comments));

    Eigen::MatrixXd expected_V(3,3);
    expected_V << 0,0,0, 1,0,0, 0,1,0;
    test_common::assert_eq(V,expected_V);
    Eigen::MatrixXi expected_F(2,3);
    expected_F << 0,1,2, 0,2,1;
    test_common::assert_eq(F,expected_F);
    Eigen::MatrixXi expected_E(1,2);
    expected_E << 1,2;
    test_common::assert_eq(E,expected_E);

    REQUIRE (Vheader ==
      std::vector<std::string>({"red","green","quality","label"}));
    Eigen::MatrixXd expected_VD(3,4);
    expected_VD << 255,1,0.5,-7, 254,2,0.25,100000, 253,3,-0.75,9;
    test_common::assert_eq(VD,expected_VD);

    REQUIRE (Fheader == std::vector<std::string>({"red","area"}));
    Eigen::MatrixXd expected_FD(2,2);
    expected_FD << 200,0.5, 100,-0.5;
    test_common::assert_eq(FD,expected_FD);

    REQUIRE (Eheader == std::vector<std::string>({"crease","length"}));
    Eigen::MatrixXd expected_ED(1,2);
    expected_ED << 1,1.5;
    test_common::assert_eq(ED,expected_ED);
}

TEST_CASE("readPLY: face texture coordinates and colors", "[igl]")
{
    // MeshLab stores texture coordinates per face corner as a list, which has
    // no place in FD. The mesh itself is still read.
    std::istringstream ply_stream(
"ply\n"
"format ascii 1.0\n"
"element vertex 3\n"
"property float x\n"
"property float y\n"
"property float z\n"
"element face 1\n"
"property list uchar int vertex_indices\n"
"property list uchar float texcoord\n"
"property uchar red\n"
"end_header\n"
"0 0 0\n"
"1 0 0\n"
"0 1 0\n"
"3 0 1 2 6 0 0 1 0 0 1 255\n");

    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    Eigen::MatrixXi F,E;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;
    REQUIRE (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
      FD,Fheader,ED,Eheader,comments));

    REQUIRE (V.rows() == 3);
    REQUIRE (V.cols() == 3);
    Eigen::MatrixXi expected_F(1,3);
    expected_F << 0,1,2;
    test_common::assert_eq(F,expected_F);
    REQUIRE (Fheader == std::vector<std::string>({"texcoord","red"}));
    REQUIRE (FD.size() == 0);
}

TEST_CASE("readPLY: property of unknown type", "[igl]")
{
    // `bool` is not a PLY type, so the size of a vertex is not known.
    std::istringstream ply_stream(
"ply\n"
"format binary_little_endian 1.0\n"
"element vertex 2\n"
"property float x\n"
"property float y\n"
"property float z\n"
"property uchar red\n"
"property bool selected\n"
"end_header\n" + std::string(2*14,'\1'));

    Eigen::MatrixXd V,N,UV,VD,FD,ED;
    Eigen::MatrixXi F,E;
    std::vector<std::string> Vheader,Fheader,Eheader,comments;
    REQUIRE_THROWS (igl::readPLY(ply_stream,V,F,E,N,UV,VD,Vheader,
      FD,Fheader,ED,Eheader,comments));
}
