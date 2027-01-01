#include <test_common.h>

#include <catch2/catch.hpp>

#include <igl/readMESH.h>
#include <fstream>
#include <string>
#include <vector>

TEST_CASE("readMESH: single-tet","[igl]")
{
  const std::string filename = "readMESH_single-tet.mesh";
  std::ofstream(filename)<< R"(MeshVersionFormatted 1
Dimension 3
Vertices
4
0 0 0 0
0 0 1 0
0 1 0 0
1 0 0 0
Triangles
0
Tetrahedra
1
1 2 3 4 0
End
  )";

  Eigen::MatrixXd V;
  Eigen::MatrixXi T,F;
  igl::readMESH(filename,V,T,F);
  REQUIRE(V.rows() == 4);
  REQUIRE(T.rows() == 1);
  REQUIRE(T(0,0) == 0);
  REQUIRE(F.rows() == 0);

}


TEST_CASE("readMESH: no-triangles-line","[igl]")
{
  const std::string filename = "readMESH_no-triangles-line.mesh";
  std::ofstream(filename)<< R"(MeshVersionFormatted 1
Dimension 3
Vertices
4
0 0 0 0
0 0 1 0
0 1 0 0
1 0 0 0
Tetrahedra
1
1 2 3 4 0
  )";

  Eigen::MatrixXd V;
  Eigen::MatrixXi T,F;
  igl::readMESH(filename,V,T,F);
  REQUIRE(V.rows() == 4);
  REQUIRE(T.rows() == 1);
  REQUIRE(T(0,0) == 0);
  REQUIRE(F.rows() == 0);

}


TEST_CASE("readMESH: mesh-version-formatted-2","[igl]")
{
  const std::string filename = "readMESH_mesh-version-formatted-2.mesh";
  std::ofstream(filename)<< R"(MeshVersionFormatted 2
Dimension 3
Vertices
4
0 0 0 0
0 0 1 0
0 1 0 0
1 0 0 0
Triangles
0
Tetrahedra
1
1 2 3 4 0
End
  )";

  Eigen::MatrixXd V;
  Eigen::MatrixXi T,F;
  igl::readMESH(filename,V,T,F);
  REQUIRE(V.rows() == 4);
  REQUIRE(T.rows() == 1);
  REQUIRE(T(0,0) == 0);
  REQUIRE(F.rows() == 0);

}

TEST_CASE("readMESH: bad-element-counts","[igl]")
{
  const std::string filename = "readMESH_bad-element-counts.mesh";
  const auto read = [&filename](const std::string & body)->bool
  {
    std::ofstream(filename)<<"MeshVersionFormatted 1\nDimension 3\n"<<body;
    Eigen::MatrixXd V;
    Eigen::MatrixXi T,F;
    const bool success = igl::readMESH(filename,V,T,F);
    // Nothing should have been allocated from the bad count
    REQUIRE(V.size() == 0);
    REQUIRE(T.size() == 0);
    REQUIRE(F.size() == 0);
    return success;
  };
  for(const std::string & section :
    std::vector<std::string>{"Vertices","Triangles","Tetrahedra","Edges"})
  {
    CAPTURE(section);
    REQUIRE(read(section+"\n0\nEnd\n"));
    // negative
    REQUIRE_FALSE(read(section+"\n-4\nEnd\n"));
    // more than the file can contain
    REQUIRE_FALSE(read(section+"\n10000000\nEnd\n"));
    // not a number
    REQUIRE_FALSE(read(section+"\nEnd\n"));
  }
}

TEST_CASE("readMESH: truncated","[igl]")
{
  const std::string filename = "readMESH_truncated.mesh";
  Eigen::MatrixXd V;
  Eigen::MatrixXi T,F;
  // No header at all
  std::ofstream(filename)<<"";
  REQUIRE_FALSE(igl::readMESH(filename,V,T,F));
  // Fewer records than the count promises
  std::ofstream(filename)<<
    "MeshVersionFormatted 1\nDimension 3\nTriangles\n2\n1 2 3 0\n";
  REQUIRE_FALSE(igl::readMESH(filename,V,T,F));
}

TEST_CASE("readMESH: all-sections","[igl]")
{
  // Shortest possible records and, written in binary mode, LF line endings on
  // every platform. Large enough that the records dominate the file size.
  const int n = 2000;
  const std::string filename = "readMESH_all-sections.mesh";
  {
    std::ofstream f(filename,std::ios::binary);
    f<<"MeshVersionFormatted 1\nDimension 3\nVertices\n"<<n<<"\n";
    for(int i = 0;i<n;i++){ f<<i%10<<" 1 2 0\n"; }
    f<<"Triangles\n"<<n<<"\n";
    for(int i = 0;i<n;i++){ f<<"1 2 3 0\n"; }
    f<<"Tetrahedra\n"<<n<<"\n";
    for(int i = 0;i<n;i++){ f<<"1 2 3 4 0\n"; }
    f<<"Edges\n"<<n<<"\n";
    for(int i = 0;i<n;i++){ f<<"1 2 0\n"; }
    f<<"End\n";
  }
  Eigen::MatrixXd V;
  Eigen::MatrixXi T,F;
  REQUIRE(igl::readMESH(filename,V,T,F));
  REQUIRE(V.rows() == n);
  REQUIRE(V(0,0) == 0);
  REQUIRE(V(n-1,0) == 9);
  REQUIRE(V(n-1,2) == 2);
  REQUIRE(F.rows() == n);
  REQUIRE(F(n-1,2) == 2);
  REQUIRE(T.rows() == n);
  REQUIRE(T(n-1,3) == 3);
}
