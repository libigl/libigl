#include <test_common.h>
#include <igl/list_to_matrix.h>
#include <igl/knn.h>
#include <igl/octree.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <vector>



TEST_CASE("knn", "[igl]")
{

    auto run_knn = [](int k, const Eigen::MatrixXd & P, const Eigen::MatrixXd& V, typename Eigen::MatrixXi& I) {
        std::vector<std::vector<int> > point_indices;
        Eigen::Matrix<int,Eigen::Dynamic,8> CH;
        Eigen::Matrix<double,Eigen::Dynamic,3> CN;
        Eigen::Matrix<double,Eigen::Dynamic,1> W;
        Eigen::Matrix<double,Eigen::Dynamic,1> A;

        igl::octree(V,point_indices,CH,CN,W);

        igl::knn(P,V,k,point_indices,CH,CN,W,I);
    };
    Eigen::Matrix<double,Eigen::Dynamic,3> V;
    Eigen::Matrix<double,Eigen::Dynamic,3> P;
    Eigen::MatrixXi I;
    Eigen::MatrixXi answer;
    {
        //Test some simple points off a unit cube
        V.resize(8,3);
        V << 
            0,0,1,
            0,1,0,
            0,1,1,
            0,0,0,
            1,0,0,
            1,1,0,
            1,1,1,
            1,0,1;

        P.resize(3,3);

        P << 
            0 ,0 ,0.6,
              0.3 ,0.1 ,0.2,
              .7,.6,0;


        answer.resize(3,3);
        answer << 0,3,2,
               3,4,0,
               5,4,1;
        run_knn(3,P,V,I);
        REQUIRE (I == answer);

    }
    {
        //Test whether the kdtree works when passed things of different size

        V.resize(2,3);
        V << 0,0,0,
          1,1,1;

        P << 0,0,0,
            -1,-1,-1,
            2,2,2;

        run_knn(10,P,V,I);
        answer.resize(3,2);
        answer << 
            0,1,
            0,1,
            1,0;

        REQUIRE (I == answer);
    }



}

TEST_CASE("knn: coincident_points", "[igl]")
{
  // Every point appears twice, the first one five times
  Eigen::MatrixXd V(13,3);
  V <<
    0,0,0,
    1,0,0,
    0,2,0,
    0,0,3,
    4,4,4,
    0,0,0,
    1,0,0,
    0,2,0,
    0,0,3,
    4,4,4,
    0,0,0,
    0,0,0,
    0,0,0;
  std::vector<std::vector<int> > O_PI;
  Eigen::MatrixXi O_CH,I;
  Eigen::MatrixXd O_CN;
  Eigen::VectorXd O_W;
  igl::octree(V,O_PI,O_CH,O_CN,O_W);

  for(const int k : {1,3,6,12})
  {
    igl::knn(V,k,O_PI,O_CH,O_CN,O_W,I);
    REQUIRE(I.rows() == V.rows());
    REQUIRE(I.cols() == k);
    for(int i = 0;i<V.rows();i++)
    {
      Eigen::VectorXd D = (V.rowwise()-V.row(i)).rowwise().norm();
      Eigen::VectorXd S = D;
      std::sort(S.data(),S.data()+S.size());
      std::set<int> found;
      for(int j = 0;j<k;j++)
      {
        found.insert(I(i,j));
        REQUIRE(D(I(i,j)) == S(j));
      }
      REQUIRE(found.size() == k);
    }
  }
}

TEST_CASE("octree: nearly_coincident_points", "[igl]")
{
  // No cell center falls between these two neighboring numbers
  Eigen::MatrixXd V(3,3);
  V <<
    4.51,0,0,
    std::nextafter(4.51,5.0),0,0,
    2,2,2;
  std::vector<std::vector<int> > O_PI;
  Eigen::MatrixXi O_CH;
  Eigen::MatrixXd O_CN;
  Eigen::VectorXd O_W;
  igl::octree(V,O_PI,O_CH,O_CN,O_W);
  // Each point is in exactly one leaf
  Eigen::VectorXi count = Eigen::VectorXi::Zero(V.rows());
  for(int c = 0;c<O_CH.rows();c++)
  {
    if(O_CH(c,0) == -1)
    {
      for(const int i : O_PI[c]){ count(i)++; }
    }
  }
  REQUIRE((count.array() == 1).all());
}
