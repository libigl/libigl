#include <Eigen/Core>
#include <cstdlib>
#include <igl/barycenter.h>

void REQUIRE(bool condition) {
  if (!condition) {
    std::exit(1);
  }
}

int main() {
  Eigen::MatrixXf V(3, 3);
  V << 0, 0, 0, 1, 0, 0, 0, 1, 0;
  Eigen::MatrixXi F(1, 3);
  F << 0, 1, 2;
  Eigen::MatrixXf BC;
  igl::barycenter(V, F, BC);
  Eigen::RowVector3f expected(1.0f / 3.0f, 1.0f / 3.0f, 0.0f);
  REQUIRE((BC - expected).norm() <= 1e-6f);
  return 0;
}
