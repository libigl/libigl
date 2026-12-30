#include <test_common.h>
#include <igl/angular_distance.h>
#include <igl/PI.h>

#include <cmath>
#include <limits>
#include <random>
#include <vector>

TEST_CASE("angular_distance: identical and negated quaternions", "[igl]")
{
  std::mt19937 gen(1);
  std::normal_distribution<double> normal(0.0,1.0);
  std::vector<Eigen::Quaterniond> quaternions;
  quaternions.push_back(Eigen::Quaterniond::Identity());
  quaternions.emplace_back(
    Eigen::AngleAxisd(igl::PI/2.,Eigen::Vector3d::UnitZ()));
  for(int i=0;i<200;i++)
  {
    Eigen::Quaterniond q(normal(gen),normal(gen),normal(gen),normal(gen));
    q.normalize();
    quaternions.push_back(q);
  }
  for(const auto & q : quaternions)
  {
    Eigen::Quaterniond negative;
    negative.coeffs() = -q.coeffs();
    for(int repeat=0;repeat<2;repeat++)
    {
      for(const auto & other : {q,negative})
      {
        const double d = igl::angular_distance(q,other);
        REQUIRE(std::isfinite(d));
        CHECK(d >= 0.);
        CHECK(d < 1e-6);
      }
    }
  }
}

TEST_CASE("angular_distance: shortest rotation", "[igl]")
{
  const Eigen::Quaterniond identity = Eigen::Quaterniond::Identity();
  std::mt19937 gen(2);
  std::normal_distribution<double> normal(0.0,1.0);
  const std::vector<double> angles =
    {0.,1e-12,1e-9,1e-6,0.1,1.,igl::PI/2.,2.5,igl::PI-1e-8,igl::PI};
  for(const double angle : angles)
  {
    for(int i=0;i<10;i++)
    {
      Eigen::Vector3d axis(normal(gen),normal(gen),normal(gen));
      axis.normalize();
      Eigen::Quaterniond a(normal(gen),normal(gen),normal(gen),normal(gen));
      a.normalize();
      const Eigen::Quaterniond b =
        a*Eigen::Quaterniond(Eigen::AngleAxisd(angle,axis));
      for(int sa=-1;sa<=1;sa+=2)
      {
        for(int sb=-1;sb<=1;sb+=2)
        {
          Eigen::Quaterniond x,y;
          x.coeffs() = sa*a.coeffs();
          y.coeffs() = sb*b.coeffs();
          const double d = igl::angular_distance(x,y);
          REQUIRE(std::isfinite(d));
          CHECK(d >= 0.);
          CHECK(d <= igl::PI);
          CHECK(std::abs(d-angle) < 1e-6);
          CHECK(std::abs(d-igl::angular_distance(y,x)) < 1e-12);
        }
      }
    }
  }

  const Eigen::Quaterniond quarter(
    Eigen::AngleAxisd(igl::PI/2.,Eigen::Vector3d::UnitX()));
  const double quarter_angle = igl::angular_distance(identity,quarter);
  CHECK(std::abs(quarter_angle-igl::PI/2.) < 1e-12);
}

TEST_CASE("angular_distance: small error in unit length", "[igl]")
{
  Eigen::Quaterniond a(
    Eigen::AngleAxisd(0.7,Eigen::Vector3d(1.,2.,3.).normalized()));
  Eigen::Quaterniond b = a;
  b.coeffs() *= 1.+1e-8;
  Eigen::Quaterniond negative;
  negative.coeffs() = -b.coeffs();
  const double d = igl::angular_distance(a,b);
  const double e = igl::angular_distance(a,negative);
  REQUIRE(std::isfinite(d));
  REQUIRE(std::isfinite(e));
  CHECK(std::abs(d) < 1e-6);
  CHECK(std::abs(e) < 1e-6);
}

TEST_CASE("angular_distance: non-finite input", "[igl]")
{
#ifdef NDEBUG
  const Eigen::Quaterniond identity = Eigen::Quaterniond::Identity();
  const double values[] = {
    std::numeric_limits<double>::quiet_NaN(),
    std::numeric_limits<double>::infinity(),
    -std::numeric_limits<double>::infinity()};
  for(const double value : values)
  {
    for(int k=0;k<4;k++)
    {
      Eigen::Quaterniond invalid = identity;
      invalid.coeffs()[k] = value;
      CHECK(std::isnan(igl::angular_distance(identity,invalid)));
      CHECK(std::isnan(igl::angular_distance(invalid,identity)));
    }
  }
#endif
}
