#include <igl/direct_delta_mush.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <new>

namespace
{
bool track_allocations=false;
std::size_t largest_allocation=0;
constexpr std::size_t allocation_limit=8*1024*1024;
bool allow_allocation(std::size_t size)
{
  if(track_allocations)
  {
    largest_allocation=std::max(largest_allocation,size);
    if(size>allocation_limit) return false;
  }
  return true;
}
}
extern "C" void *__real_malloc(std::size_t);
extern "C" void *__real_calloc(std::size_t,std::size_t);
extern "C" void *__real_realloc(void *,std::size_t);
extern "C" void *__wrap_malloc(std::size_t size)
{
  return allow_allocation(size)?__real_malloc(size):nullptr;
}
extern "C" void *__wrap_calloc(std::size_t count,std::size_t size)
{
  // Optimizers can replace malloc followed by zero initialization with calloc.
  if(count && size>std::numeric_limits<std::size_t>::max()/count) return nullptr;
  return allow_allocation(count*size)?__real_calloc(count,size):nullptr;
}
extern "C" void *__wrap_realloc(void *ptr,std::size_t size)
{
  return allow_allocation(size)?__real_realloc(ptr,size):nullptr;
}

int main()
{
  // Disconnected tetrahedra keep factorization and output storage linear.
  // Their independent solutions also provide a numerical reference.
  Eigen::MatrixXd vertices(4,3),weights(4,2),reference;
  vertices<<0,0,0, 2,0,0, 0,1,0, 0,0,3;
  weights<<.2,.8, .5,.5, .75,.25, 1,0;
  Eigen::MatrixXi faces(4,3);
  faces<<0,2,1, 0,1,3, 0,3,2, 1,2,3;
  igl::direct_delta_mush_precomputation(vertices,faces,weights,2,1.,.2,.35,reference);

  constexpr int copies=4096;
  Eigen::MatrixXd V=vertices.replicate(copies,1),W=weights.replicate(copies,1),omega;
  Eigen::MatrixXi F=faces.replicate(copies,1);
  for(int i=0;i<copies;++i) F.middleRows(4*i,4).array()+=4*i;
  try
  {
    track_allocations=true;
    igl::direct_delta_mush_precomputation(V,F,W,2,1.,.2,.35,omega);
    track_allocations=false;
  }
  catch(const std::bad_alloc &)
  {
    track_allocations=false;
    std::fprintf(stderr,"Precomputation requested %zu bytes (limit %zu)\n",
      largest_allocation,allocation_limit);
    return 1;
  }
  if(omega.rows()!=V.rows() || omega.cols()!=reference.cols() || !omega.allFinite()) return 1;
  for(int i=0;i<copies;++i)
    if(!omega.middleRows(4*i,4).isApprox(reference,1e-12)) return 1;
  std::printf("%d vertices; largest allocation %zu bytes\n",int(V.rows()),largest_allocation);
  return 0;
}
