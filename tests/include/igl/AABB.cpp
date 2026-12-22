#include <test_common.h>
#include <igl/AABB.h>
#include <igl/EPS.h>
#include <igl/avg_edge_length.h>
#include <igl/barycenter.h>
#include <igl/colon.h>
#include <igl/placeholders.h>
#include <igl/get_seconds.h>
#include <igl/point_mesh_squared_distance.h>
#include <igl/point_simplex_squared_distance.h>
#include <igl/per_face_normals.h>
#include <igl/barycenter.h>
#include <igl/randperm.h>
#include <igl/read_triangle_mesh.h>
#include <iostream>

TEST_CASE("AABB: find_2d", "[igl]")
{
  Eigen::MatrixXd V(6,2);
  V << 
  0,0,
  1,0,
  0,1,
  2,1,
  2,2,
  1,2;
  Eigen::MatrixXi F(4,3);
  F<< 
  2,0,1,
  2,1,5,
  5,3,4,
  5,1,3;
  igl::AABB<Eigen::MatrixXd,2> tree;
  tree.init(V,F);
  Eigen::RowVector2d q(0.5,0.5);
  std::vector<int> r = tree.find(V,F,q);
  REQUIRE(r.size() == 2);
  REQUIRE(r[0] == 0);
  REQUIRE(r[1] == 1);
}

TEST_CASE("AABB: find_3d", "[igl]")
{
  Eigen::MatrixXd V(7,3);
  V << 0,0,1,
    1,0,1,
    0,1,1,
    2,1,1,
    2,2,1,
    1,2,1,
    0,0,0;

  Eigen::MatrixXi F(4,4);
  F << 
    0,1,2,6,
    1,3,2,6,
    3,4,5,6,
    3,5,1,6;

  igl::AABB<Eigen::MatrixXd,3> tree;
  tree.init(V,F);
  Eigen::RowVector3d q(0.5,0.5,1.0);
  std::vector<int> r = tree.find(V,F,q);
  REQUIRE(r.size() == 2);
  REQUIRE(r[0] == 0);
  REQUIRE(r[1] == 1);
}

TEST_CASE("AABB: insert", "[igl]")
{
  igl::AABB<Eigen::MatrixXd, 3> * tree = new igl::AABB<Eigen::MatrixXd, 3>();
  for(int i = 0;i<3;i++)
  {
    igl::AABB<Eigen::MatrixXd, 3> * leaf = new igl::AABB<Eigen::MatrixXd, 3>();
    leaf->m_box = Eigen::AlignedBox<double, 3>(
      Eigen::RowVector3d(-i,-i,-i),
      Eigen::RowVector3d(i,i,i));
    auto * ret = tree->insert(leaf);
    tree = ret->root();
    REQUIRE(leaf->is_leaf());
  }
  REQUIRE(tree->is_root());
  delete tree;
}

TEST_CASE("AABB: dynamic", "[igl]")
{
  const int MAX_RUNS = 10;
  const auto test_case = [&MAX_RUNS](const std::string &param)
  {
    IGL_TICTOC_LAMBDA;
    // Time f() as the fastest of `runs` calls. Preemption on a shared CI
    // runner only ever adds time, so the minimum is a robust estimate of the
    // true cost, whereas a single (or averaged) measurement of a call that
    // takes microseconds can come out ~100× too slow if the process is
    // descheduled for a timeslice in the middle of it.
    const auto fastest = [&tictoc](const int runs, const std::function<void()> & f)
    {
      double t = std::numeric_limits<double>::infinity();
      for(int r = 0;r<runs;r++)
      {
        tictoc();
        f();
        t = std::min(t,tictoc());
      }
      return t;
    };
    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    // Load example mesh: GetParam() will be name of mesh file
    igl::read_triangle_mesh(test_common::data_path(param), V, F);
    // Make into soup
    V = V(Eigen::Map<Eigen::VectorXi>(F.data(),F.size()), igl::placeholders::all).eval();
    F = Eigen::Map<Eigen::MatrixXi>(igl::colon<int>(0,V.rows()-1).data(),V.rows()/3,3).eval();
    Eigen::MatrixXd BC;
    igl::barycenter(V,F,BC);
    Eigen::VectorXi I_gt = igl::colon<int>(0,F.rows()-1);
    Eigen::VectorXd sqrD_gt = Eigen::VectorXd::Zero(F.rows());
    Eigen::VectorXd sqrD;
    Eigen::VectorXi I;
    Eigen::MatrixXd C;
    igl::AABB<Eigen::MatrixXd, 3> * tree = new igl::AABB<Eigen::MatrixXd, 3>();
    tree->init(V,F);
    // Padding is slow. Only test it on small meshes, and only time the
    // initial query repeatedly when it will be compared against.
    const bool test_pad = F.rows() < 4000;
    const double t0 = fastest(test_pad ? MAX_RUNS : 1,[&]
    {
      tree->squared_distance(V,F,BC,sqrD,I,C);
    });
    test_common::assert_eq(I,I_gt);
    test_common::assert_near(sqrD,sqrD_gt,1e-15);
    REQUIRE(tree->size() == 2*F.rows()-1);

    const double pad = igl::EPS<double>();
    const double h = igl::avg_edge_length(V,F);
    const auto leaves = tree->gather_leaves(F.rows());
    for(auto * leaf : leaves)
    {
      REQUIRE(leaf);
      REQUIRE(leaf->is_leaf());
    }
    if(test_pad)
    {
      // Gather list of pointers to leaves and pad by ε to force rebuild
      tree = tree->pad(leaves,pad,2);
      REQUIRE(tree->is_root());
      REQUIRE(tree == tree->root());
      for(auto * leaf : leaves)
      {
        REQUIRE(leaf);
        REQUIRE(leaf->is_leaf());
      }
      const double t1 = fastest(MAX_RUNS,[&]
      {
        tree->squared_distance(V,F,BC,sqrD,I,C);
      });
      REQUIRE(t1 < 10*t0);
      test_common::assert_eq(I,I_gt);
      test_common::assert_near(sqrD,sqrD_gt,1e-15);
      REQUIRE(tree->size() == 2*F.rows()-1);
    }
#ifndef NDEBUG
    if(F.rows()>10000)
    {
      std::cerr<<"#ifndef NDEBUG: Skipping timing test."<<std::endl;
      delete tree;
      return;
    }
#endif


    // Choose a small subset of the triangles to perturb
    Eigen::VectorXi RV;
    Eigen::VectorXi RF;
    {
      igl::randperm(F.rows(),RF);
      RF = RF.topRows(std::min(12,(int)F.rows())).eval();
      RV.resize(RF.size()*3);
      RV << RF, RF.array()+F.rows(), RF.array()+2*F.rows();
    }
    const int qi = RF(0);

    // Each round perturbs those triangles, then times refitting the tree and
    // querying the barycenter of one of them. A refit only takes tens of
    // microseconds, so keep the fastest round.
    double t_dynamic_tree = std::numeric_limits<double>::infinity();
    for(int r = 0;r<MAX_RUNS;r++)
    {
      Eigen::MatrixXd TF = 0.1*h*Eigen::MatrixXd::Random(RF.size(),3);
      Eigen::MatrixXd TV(RV.rows(),3);
      TV<<TF,TF,TF;
      V(RV,igl::placeholders::all) += TV;
      igl::barycenter(V,F,BC);
      tictoc();
      // update those perturbed triangles
      for(int i = 0;i<RF.size();i++)
      {
        tree = leaves[RF(i)]->update_primitive(V,F,pad)->root();
      }
      tree->squared_distance(V,F,Eigen::MatrixXd(BC.row(qi)),sqrD,I,C);
      t_dynamic_tree = std::min(t_dynamic_tree,tictoc());
      REQUIRE(I(0) == qi);
    }
    const double t_static_tree = fastest(MAX_RUNS,[&]
    {
      igl::point_mesh_squared_distance(
        Eigen::MatrixXd(BC.row(qi)),V,F,sqrD,I,C);
    });
    REQUIRE(I(0) == qi);
    double min_dist;
    int min_i;
    const double t_brute_force = fastest(MAX_RUNS,[&]
    {
      min_dist = std::numeric_limits<double>::infinity();
      min_i = -1;
      Eigen::RowVector3d q = Eigen::RowVector3d(BC.row(qi));
      for(int i = 0;i<F.rows();i++)
      {
        Eigen::RowVector3d c;
        double d;
        igl::point_simplex_squared_distance<3>(q,V,F,i,d,c);
        if(d < min_dist)
        {
          min_dist = d;
          min_i = i;
        }
      }
    });
    REQUIRE(min_i == qi);

    // Only compare speeds on large meshes (here bunny ~69k and elephant ~157k
    // faces), where refitting and querying the dynamic tree is ~100× faster
    // than the O(n) brute force and ~1000× faster than rebuilding a static
    // tree. On small and medium meshes the tree's advantage over brute force is
    // within timing noise (they are effectively a wash at ~1e3 faces).
    if(F.rows() > 10000)
    {
      REQUIRE(t_dynamic_tree < t_static_tree);
      REQUIRE(t_dynamic_tree < t_brute_force);
    }
    delete tree;
  };

  test_common::run_test_cases(test_common::all_meshes(), test_case);
}

TEST_CASE("AABB: intersect", "[igl]")
{
  Eigen::MatrixXd V(4,3);
  V << 0,0,1,
    1,0,1,
    0,1,1,
    0,0,0;

  Eigen::MatrixXi F(4,3);
  F << 
    0,1,2,
    0,2,3,
    0,3,1,
    2,1,3;
  Eigen::MatrixXd BC;
  igl::barycenter(V,F,BC);
  Eigen::MatrixXd N;
  igl::per_face_normals(V,F,N);
  Eigen::MatrixXd origin = BC+N;
  Eigen::MatrixXd dir = -N;

  igl::AABB<Eigen::MatrixXd,3> tree;
  tree.init(V,F);
  Eigen::VectorXi I;
  Eigen::VectorXd T;
  Eigen::MatrixXd UV;
  double min_t = 0;
  tree.intersect_ray(V,F,origin,dir,min_t,I,T,UV);
  std::vector<std::vector<igl::Hit<double>>> hits;
  tree.intersect_ray(V,F,origin,dir,hits);

}

TEST_CASE("AABB: intersect_tet", "[igl]")
{
//  V = [
//  0 0 0
//  1 0 0
//  0 1 0
//  0 0 1
//];
//Ele = [
//  3 2 1
//  2 4 1
//  4 3 1
//  3 4 2
//];
//origin_i = [
//  0.2 0.2  -1
//];
//dir_i = [
//  0.05 0.05 1.25
//];
  Eigen::MatrixXd V(4,3);
  V << 0,0,0,
    1,0,0,
    0,1,0,
    0,0,1;
  Eigen::MatrixXi Ele(4,3);
  Ele << 
    2,1,0,
    1,3,0,
    3,2,0,
    2,3,1;
  Eigen::MatrixXd origin(1,3);
  origin << 0.2,0.2,-1;
  Eigen::MatrixXd dir(1,3);
  dir << 0.05,0.05,1.25;
  igl::AABB<Eigen::MatrixXd,3> tree;
  tree.init(V,Ele);
  Eigen::VectorXi I;
  Eigen::VectorXd T;
  Eigen::MatrixXd UV;
  double min_t = 0;
  tree.intersect_ray(V,Ele,origin,dir,min_t,I,T,UV);
  REQUIRE(I(0) == 0);
  REQUIRE(T(0) == Approx(0.8));
  REQUIRE(UV(0) == Approx(0.24));
  REQUIRE(UV(1) == Approx(0.52));

}

TEST_CASE("AABB: intersect_cube_min_t", "[igl]")
{
  // Inline mesh of a cube
  Eigen::MatrixXd V(8,3);
    V <<
    0.0,0.0,0.0,
    0.0,0.0,1.0,
    0.0,1.0,0.0,
    0.0,1.0,1.0,
    1.0,0.0,0.0,
    1.0,0.0,1.0,
    1.0,1.0,0.0,
    1.0,1.0,1.0;
  Eigen::MatrixXi Ele(12,3);
    Ele <<
    0,6,4,
    0,2,6,
    0,3,2,
    0,1,3,
    2,7,6,
    2,3,7,
    4,6,7,
    4,7,5,
    0,4,5,
    0,5,1,
    1,5,7,
    1,7,3;

  Eigen::MatrixXd origin(1,3);
  origin << 0.5,-1,0.5;
  Eigen::MatrixXd dir(1,3);
  dir << 0, 1, 0;
  igl::AABB<Eigen::MatrixXd, 3> tree;
  tree.init(V, Ele);

  igl::Hit<double> hit, hit_with_min_t, hit_with_big_min_t;
  bool is_hit = tree.intersect_ray(V, Ele, origin, dir, hit);
  REQUIRE(is_hit == true);

  bool is_hit_with_small_min_t = tree.intersect_ray(V, Ele, origin, dir, 0.00001, hit_with_min_t);
  REQUIRE(is_hit_with_small_min_t == true);

  bool is_hit_with_big_min_t = tree.intersect_ray(V, Ele, origin, dir, 100.0, hit_with_big_min_t);
  REQUIRE(is_hit_with_big_min_t == false);
}


TEST_CASE("AABB: min_t filters primitive hits inside overlapping boxes", "[igl]")
{
  Eigen::MatrixXd V(6,3);
  V << 0,0,0, 2,0,2, 0,2,2,
       0,0,2, 2,0,4, 0,2,4;
  Eigen::MatrixXi F(2,3);
  F << 0,1,2, 3,4,5;
  const Eigen::RowVector3d origin(0.25,0.25,-1);
  const Eigen::RowVector3d direction(0,0,1);
  SECTION("single leaf")
  {
    F.conservativeResize(1,3);
    igl::AABB<Eigen::MatrixXd,3> tree;
    tree.init(V,F);
    for(const double lower : {0.0,1.0,1.5,1.500001,1.75,2.0,2.5,3.0})
    {
      igl::Hit<double> hit;
      const bool found = tree.intersect_ray(V,F,origin,direction,lower,hit);
      REQUIRE(found == (lower <= 1.5));
      if(found) REQUIRE(hit.t == Approx(1.5));
    }
  }
  SECTION("flat leaf at the inclusive lower bound")
  {
    F.conservativeResize(1,3);
    V.topRows(3) << 0,0,0, 1,0,0, 0,1,0;
    igl::AABB<Eigen::MatrixXd,3> tree;
    tree.init(V,F);
    igl::Hit<double> hit;
    REQUIRE(tree.intersect_ray(V,F,origin,direction,1.0,hit));
    REQUIRE(hit.t == Approx(1.0));
    REQUIRE_FALSE(tree.intersect_ray(V,F,origin,direction,
      std::nextafter(1.0,std::numeric_limits<double>::infinity()),hit));
    // Padding by a relative factor cannot expand the smallest subnormal.
    const double tiny = std::numeric_limits<double>::denorm_min();
    const Eigen::RowVector3d tiny_origin(0.25,0.25,-tiny);
    REQUIRE(tree.intersect_ray(V,F,tiny_origin,direction,tiny,hit));
    REQUIRE(hit.t == tiny);
  }
  SECTION("later primitive remains reachable")
  {
    igl::AABB<Eigen::MatrixXd,3> tree;
    tree.init(V,F);
    for(const double lower : {0.0,1.5,2.0,3.0,3.5,3.500001,4.0})
    {
      igl::Hit<double> hit;
      const bool found = tree.intersect_ray(V,F,origin,direction,lower,hit);
      REQUIRE(found == (lower <= 3.5));
      if(found)
      {
        REQUIRE(hit.t == Approx(lower <= 1.5 ? 1.5 : 3.5));
        REQUIRE(hit.t >= lower);
        REQUIRE(hit.id == (lower <= 1.5 ? 0 : 1));
      }
    }
  }
}
