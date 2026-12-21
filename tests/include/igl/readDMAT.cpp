#include <test_common.h>

#include <igl/readDMAT.h>
#include <fstream>
#include <vector>

TEST_CASE("readDMAT: Comp", "[igl]")
{
    Eigen::MatrixXd N1, N2;
    igl::readDMAT(test_common::data_path("duplicated_faces_N1.dmat"), N1);
    igl::readDMAT(test_common::data_path("duplicated_faces_N2.dmat"), N2);

    REQUIRE (N2.rows() == N1.rows());
    REQUIRE (N2.cols() == N1.cols());
    REQUIRE (!((N1-N2).array() != 0.0).all());

    const size_t rows = N1.rows();
    const size_t cols = N1.cols();
    for (size_t i=0; i<rows; i++) {
        for (size_t j=0; j<cols; j++) {
            REQUIRE (N2(i,j) == Approx(N1(i,j)));
        }
    }
}

TEST_CASE("readDMAT: binary", "[igl]")
{
    const std::string filename = "readDMAT_binary.dmat";
    {
        std::ofstream f(filename,std::ios::binary);
        f<<"0 0\n2 2\n";
        // column major [1 3;2 4]
        const double data[4] = {1,2,3,4};
        f.write(reinterpret_cast<const char *>(data),sizeof(data));
    }

    Eigen::MatrixXd W;
    REQUIRE (igl::readDMAT(filename,W));
    REQUIRE (W.rows() == 2);
    REQUIRE (W.cols() == 2);
    REQUIRE (W(0,0) == Approx(1));
    REQUIRE (W(1,0) == Approx(2));
    REQUIRE (W(0,1) == Approx(3));
    REQUIRE (W(1,1) == Approx(4));
}

TEST_CASE("readDMAT: ascii-then-binary-header", "[igl]")
{
    // A 1x2 ascii matrix followed by a second header claiming a 3x3 binary
    // section. std::vector::resize() leaves row 0 two wide, so writing the
    // declared three columns runs past it.
    const std::string filename = "readDMAT_ascii-then-binary-header.dmat";
    {
        std::ofstream f(filename,std::ios::binary);
        f<<"2 1\n1 2\n3 3\n";
        const double data[9] = {1,2,3,4,5,6,7,8,9};
        f.write(reinterpret_cast<const char *>(data),sizeof(data));
    }

    std::vector<std::vector<double> > vW;
    REQUIRE_FALSE (igl::readDMAT(filename,vW));
    Eigen::MatrixXd W;
    REQUIRE_FALSE (igl::readDMAT(filename,W));
}

TEST_CASE("readDMAT: truncated-binary-section", "[igl]")
{
    // Header declares four doubles, the file holds one.
    const std::string filename = "readDMAT_truncated-binary-section.dmat";
    {
        std::ofstream f(filename,std::ios::binary);
        f<<"0 0\n2 2\n";
        const double data[1] = {1};
        f.write(reinterpret_cast<const char *>(data),sizeof(data));
    }

    Eigen::MatrixXd W;
    REQUIRE_FALSE (igl::readDMAT(filename,W));
    std::vector<std::vector<double> > vW;
    REQUIRE_FALSE (igl::readDMAT(filename,vW));
}

TEST_CASE("readDMAT: ascii", "[igl]")
{
    const std::string filename = "readDMAT_ascii.dmat";
    {
        std::ofstream f(filename,std::ios::binary);
        f<<"3 2\n1 4 2 5 3 6\n";
    }

    std::vector<std::vector<double> > W;
    REQUIRE (igl::readDMAT(filename,W));
    REQUIRE (W.size() == 2);
    REQUIRE (W[0].size() == 3);
    REQUIRE (W[0][0] == Approx(1));
    REQUIRE (W[1][2] == Approx(6));
}
