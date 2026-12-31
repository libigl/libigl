#include <test_common.h>
#include <igl/hsv_to_rgb.h>

TEST_CASE("hsv_to_rgb: fractional hues wrap every 360 degrees", "[igl]")
{
  for(const double h : {7.5, 367.5, -352.5})
  {
    CAPTURE(h);
    const double hsv[] = {h,1.0,1.0};
    double rgb[3];
    igl::hsv_to_rgb(hsv,rgb);
    REQUIRE(rgb[0] == Approx(1.0));
    REQUIRE(rgb[1] == Approx(0.125));
    REQUIRE(rgb[2] == Approx(0.0));
  }
}
