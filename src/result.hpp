#ifndef NAIAD_RESULT_HPP
#define NAIAD_RESULT_HPP

#include <vector>

namespace naiad
{

class XSMaterial;

class Result
{
  public:

    Result() {}
    Result(const std::vector<std::vector<double>> & phi_,
        const double & keff_,
        const int pnorder_ = 0,
        const std::vector<std::vector<double>> psi_left_ = std::vector<std::vector<double>>{},
        const std::vector<std::vector<double>> psi_right_ = std::vector<std::vector<double>>{})
      : phi{phi_}, keff{keff_}, pnorder{pnorder_}, psi_left{psi_left_}, psi_right{psi_right_}
    {
    }

    void calculate_power(const std::vector<const XSMaterial *> & mat_map);

    // NOTE: storing a copy.
    // index:
    // [ngroup][i * (pnorder+1) + n] for spatial index i and pn index n
    std::vector<std::vector<double>> phi;

    std::vector<double> power; // nusf reaction rate

    double keff;
    int pnorder;

    // NOTE: storing a copy.
    // [group][quadrature_jidx]
    std::vector<std::vector<double>> psi_left;
    std::vector<std::vector<double>> psi_right;
};

} // namespace naiad

#endif
