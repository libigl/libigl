#include <test_common.h>

#include <catch2/catch.hpp>

#include <igl/readMSH.h>

#include <cstdio>
#include <fstream>
#include <set>

template <typename MatD, typename MatI, typename VecI>
void test()
{
    MatD X;
    MatI Tri;
    MatI Tet;
    VecI TriTag;
    VecI TetTag;

    std::vector<std::string> XFields;
    std::vector<std::string> EFields;

    std::vector<MatD> XF;
    std::vector<MatD> TriF;
    std::vector<MatD> TetF;

    REQUIRE(igl::readMSH(test_common::data_path("sphere_lowres_TMS_1-0001_Magstim_70mm_Fig8_nii_scalar.msh"),
        X, Tri, Tet, TriTag, TetTag, XFields, XF, EFields, TriF, TetF));

    REQUIRE(X.cols() == 3);
    REQUIRE(X.rows() == (398+4506));

    REQUIRE(Tri.cols() == 3);
    REQUIRE(Tri.rows() == 8988);
    REQUIRE(TriTag.rows() == 8988);

    // determine all tags
    std::set<int> tri_tags_unique;
    for(size_t i=0; i<TriTag.rows(); ++i) tri_tags_unique.insert(TriTag(i));
    REQUIRE(tri_tags_unique.size()==6);

    // make sure we have tags 1001-1006
    for(int i=1;i<6;++i)
        REQUIRE(tri_tags_unique.find(i+1000)!=std::end(tri_tags_unique));

    REQUIRE(Tet.cols() == 4);
    REQUIRE(Tet.rows() == 25937);
    REQUIRE(TetTag.rows() == 25937);
    // determine all tags
    std::set<int> tet_tags_unique;
    for(size_t i=0; i<TetTag.rows(); ++i) tet_tags_unique.insert(TetTag(i));
    REQUIRE(tet_tags_unique.size()==6);

    // make sure we have tags 1-6
    for(int i=1;i<6;++i)
        REQUIRE(tet_tags_unique.find(i)!=std::end(tet_tags_unique));

    REQUIRE(XFields.size()==0);
    REQUIRE(EFields.size()==1);

    REQUIRE(EFields[0]=="normE");

    //make sure field sizes are correct
    REQUIRE(XF.size()==0);
    REQUIRE(TriF.size()==1);
    REQUIRE(TetF.size()==1);

    // normE , scalar field
    REQUIRE(TriF[0].cols()==1);
    REQUIRE(TriF[0].rows()==8988);
    REQUIRE(TetF[0].cols()==1);
    REQUIRE(TetF[0].rows()==25937);
}

TEST_CASE("readMSH","[igl]")
{
  test<Eigen::MatrixXd,Eigen::MatrixXi,Eigen::VectorXi>();
  test<
    Eigen::Matrix<double,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>,
    Eigen::Matrix<int,Eigen::Dynamic,Eigen::Dynamic,Eigen::RowMajor>,
    Eigen::VectorXi>();
}

// Writes a .msh file holding one triangle, one scalar $ElementData block
// covering that triangle, and `trailing_elements` further triangles declared
// after the block, then reads it back.
static bool readMSH_split_elements(
  const std::string & path,
  const int trailing_elements,
  Eigen::MatrixXd & X,
  Eigen::MatrixXi & Tri,
  std::vector<Eigen::MatrixXd> & TriF)
{
  {
    std::ofstream out(path);
    out << "$MeshFormat" << std::endl
        << "2.2 0 8" << std::endl
        << "$EndMeshFormat" << std::endl
        << "$Nodes" << std::endl
        << "3" << std::endl
        << "1 0.0 0.0 0.0" << std::endl
        << "2 1.0 0.0 0.0" << std::endl
        << "3 0.0 1.0 0.0" << std::endl
        << "$EndNodes" << std::endl
        << "$Elements" << std::endl
        << "1" << std::endl
        << "1 2 0 1 2 3" << std::endl
        << "$EndElements" << std::endl
        << "$ElementData" << std::endl
        << "1" << std::endl
        << "\"normE\"" << std::endl
        << "1" << std::endl
        << "0.0" << std::endl
        << "3" << std::endl
        << "0" << std::endl
        << "1" << std::endl
        << "1" << std::endl
        << "1 7.0" << std::endl
        << "$EndElementData" << std::endl;
    for(int e = 0;e<trailing_elements;e++)
    {
      out << "$Elements" << std::endl
          << "1" << std::endl
          << (2+e) << " 2 0 1 2 3" << std::endl
          << "$EndElements" << std::endl;
    }
  }

  Eigen::MatrixXi Tet;
  Eigen::VectorXi TriTag,TetTag;
  std::vector<std::string> XFields,EFields;
  std::vector<Eigen::MatrixXd> XF,TetF;
  const bool ok = igl::readMSH(path,X,Tri,Tet,TriTag,TetTag,
    XFields,XF,EFields,TriF,TetF);

  std::remove(path.c_str());
  return ok;
}

TEST_CASE("readMSH: short element field","[igl]")
{
  Eigen::MatrixXd X;
  Eigen::MatrixXi Tri;
  std::vector<Eigen::MatrixXd> TriF;

  // normE holds one value while two triangles are read, so indexing it by the
  // element index reads past the field
  REQUIRE(!readMSH_split_elements(
    test_common::data_path("_tmp_readMSH_short_element_field.msh"),1,X,Tri,TriF));

  // the same file without the trailing element block is consistent and loads
  REQUIRE(readMSH_split_elements(
    test_common::data_path("_tmp_readMSH_element_field.msh"),0,X,Tri,TriF));
  REQUIRE(Tri.rows() == 1);
  REQUIRE(TriF.size() == 1);
  REQUIRE(TriF[0].rows() == 1);
  REQUIRE(TriF[0].cols() == 1);
  REQUIRE(TriF[0](0,0) == 7.0);
}

TEST_CASE("readMSH: zero-component node field","[igl]")
{
  const std::string path =
    test_common::data_path("_tmp_readMSH_zero_component_node_field.msh");
  {
    std::ofstream out(path);
    out << "$MeshFormat" << std::endl
        << "2.2 0 8" << std::endl
        << "$EndMeshFormat" << std::endl
        << "$Nodes" << std::endl
        << "3" << std::endl
        << "1 0.0 0.0 0.0" << std::endl
        << "2 1.0 0.0 0.0" << std::endl
        << "3 0.0 1.0 0.0" << std::endl
        << "$EndNodes" << std::endl
        << "$Elements" << std::endl
        << "1" << std::endl
        << "1 2 0 1 2 3" << std::endl
        << "$EndElements" << std::endl
        << "$NodeData" << std::endl
        << "1" << std::endl
        << "\"normE\"" << std::endl
        << "1" << std::endl
        << "0.0" << std::endl
        << "3" << std::endl
        << "0" << std::endl
        << "0" << std::endl
        << "0" << std::endl
        << "$EndNodeData" << std::endl;
  }

  Eigen::MatrixXd X;
  Eigen::MatrixXi Tri,Tet;
  Eigen::VectorXi TriTag,TetTag;
  std::vector<std::string> XFields,EFields;
  std::vector<Eigen::MatrixXd> XF,TriF,TetF;

  // the declared component count divides the field length when the map is built
  REQUIRE(!igl::readMSH(path,X,Tri,Tet,TriTag,TetTag,
    XFields,XF,EFields,TriF,TetF));

  std::remove(path.c_str());
}
