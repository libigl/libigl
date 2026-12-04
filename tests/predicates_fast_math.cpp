// Verify that linking predicates does not override this consumer's fast math.
#include <igl/predicates/orient3d.h>
#include <igl/predicates/exactinit.h>
#if !defined(__FAST_MATH__) && !defined(_M_FP_FAST)
#  error "Linking igl::predicates changed the consumer's floating-point options"
#endif

int main()
{
  igl::predicates::exactinit();
  const Eigen::RowVector3d a(0,0,0),b(1,0,0),c(0,1,0),d(0,0,1);
  return igl::predicates::orient3d(a,b,c,d)==igl::Orientation::COPLANAR;
}
