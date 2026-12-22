#include <igl/cross.h>

int main()
{
  const double a[3]={1,0,0},b[3]={0,1,0};
  double c[3];
  igl::cross(a,b,c);
  return c[0]!=0 || c[1]!=0 || c[2]!=1;
}
