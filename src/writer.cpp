#include "writer.hpp"

#include <fstream>

#include "output.hpp"
#include "xslibrary.hpp"
#include "exception_handler.hpp"

namespace naiad
{

void Writer::write_flux(const std::string & fname) const
{
  const std::vector<double> xcenter{geo.xcenter()};
  std::ofstream ofs{fname};

  ofs << "x [cm]";
  for (std::size_t g = 0; g < res.phi.size(); ++g)
    ofs << " , flux_g" << g;
  ofs << std::endl;

  for (std::size_t i = 0; i < xcenter.size(); ++i)
  {
    ofs << std::format("{:.16e}", xcenter[i]);
    for (std::size_t g = 0; g < res.phi.size(); ++g)
      ofs << " , " << std::format("{:.16e}", res.phi[g][i * (res.pnorder + 1)]);
    ofs << std::endl;
  }
}

void Writer::write_phi(const std::string & fname) const
{
  const std::vector<double> xcenter{geo.xcenter()};
  std::ofstream ofs{fname};

  ofs << "x [cm]";
  for (int n = 0; n < res.pnorder + 1; ++n)
    for (std::size_t g = 0; g < res.phi.size(); ++g)
      ofs << " , phi_n" << n << "_g" << g;
  ofs << std::endl;

  for (std::size_t i = 0; i < xcenter.size(); ++i)
  {
    ofs << std::format("{:.16e}", xcenter[i]);
    for (int n = 0; n < res.pnorder + 1; ++n)
      for (std::size_t g = 0; g < res.phi.size(); ++g)
        ofs << " , " << std::format("{:.16e}", res.phi[g][i * (res.pnorder + 1) + n]);
    ofs << std::endl;
  }
}

void Writer::write_power(const std::string & fname) const
{
  const std::vector<double> xcenter{geo.xcenter()};
  std::ofstream ofs{fname};

  ofs << "x [cm] , nusf_reaction_rate" << std::endl;
  for (std::size_t i = 0; i < xcenter.size(); ++i)
    ofs << std::format("{:.16e} , {:.16e}", xcenter[i], res.power[i]) << std::endl;
}

void Writer::write_mat_map(const std::string & fname) const
{
  const std::vector<double> xcenter{geo.xcenter()};
  std::ofstream ofs{fname};

  ofs << "x [cm] , material name" << std::endl;
  for (std::size_t i = 0; i < xcenter.size(); ++i)
    ofs << std::format("{:.16e} , {:s}", xcenter[i], geo.mat_map[i]->name()) << std::endl;
}

void Writer::write_angular(const Quadrature1d * const q, const std::string & fname, const Edge e) const
{
  std::ofstream ofs{fname};
  ofs << "mu";
  for (std::size_t g = 0; g < res.phi.size(); ++g)
    ofs << " , flux_g" << g;
  ofs << std::endl;

  const auto & qvec{q->get_points()};
  for (std::size_t jidx = 0; jidx < qvec.size(); ++jidx)
  {
    const auto & qp{qvec[jidx]};
    ofs << std::format("{:.16e}", qp.x);
    for (std::size_t g = 0; g < res.phi.size(); ++g)
    {
      switch (e)
      {
        case (Edge::left):
          ofs << std::format(" , {:.16e}", res.psi_left[g][jidx]);
          break;
        case (Edge::right):
          ofs << std::format(" , {:.16e}", res.psi_right[g][jidx]);
          break;
        default:
          exception.fatal(std::string{"Unknown edge in write_angular: "} + std::to_string(static_cast<int>(e)));
      }
    }
    ofs << std::endl;
  }
}

} // namespace naiad
