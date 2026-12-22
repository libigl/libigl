#include <igl/predicates/point_mesh_closest_point_kernel.h>
#include <igl/predicates/exact_ray_triangle_kernel.h>
#include <cmath>
#include <iostream>

// Defined after all kernel headers to check preservation of consumer settings.
double consumer_product_sum(double a,double b,double c)
{
  return a*b+c;
}

int main()
{
  namespace k=igl::predicates::exact_point_triangle_kernel;
  ::exactinit();
  volatile double a=1+std::ldexp(1.,-27),b=1-std::ldexp(1.,-27),c=-1;
  const auto result=k::NormalFilter(a)*k::NormalFilter(b)+k::NormalFilter(c);
  // Separate rounding yields zero; contraction yields -2^-54. Both rounded
  // answers must be uncertain, and expansion arithmetic must recover the sign.
  if(k::sign(result)!=2 || std::fma(a,b,c)!=-std::ldexp(1.,-54) ||
    k::sign(k::ExpansionStorage<1>(a)*k::ExpansionStorage<1>(b)+k::ExpansionStorage<1>(c))!=-1)
  {
    std::cerr<<"Contracted filter/exact expansion disagreement\n";
    return 1;
  }
#if defined(__FMA__) || defined(__aarch64__)
  if(consumer_product_sum(a,b,c)!=std::fma(a,b,c))
  {
    std::cerr<<"Kernel headers changed consumer contraction settings\n";
    return 1;
  }
#endif
  try
  {
    k::point(Eigen::RowVector3d(std::numeric_limits<double>::infinity(),0,0));
    return 1;
  }
  catch(const std::invalid_argument &) {}
  return 0;
}
