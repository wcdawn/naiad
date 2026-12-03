#include <omp.h>

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "analysis.hpp"
#include "diffusion.hpp"
#include "exception_handler.hpp"
#include "geometry.hpp"
#include "input.hpp"
#include "output.hpp"
#include "quadrature1d.hpp"
#include "quadrature_gauss_legendre.hpp"
#include "quadrature_uniform.hpp"
#include "result.hpp"
#include "timer.hpp"
#include "transport.hpp"
#include "writer.hpp"
#include "xslibrary.hpp"

using namespace naiad;

std::string get_stub(const std::string & fname)
{
  const auto last{fname.find_last_of('.')};
  return fname.substr(0, last); // does not include period
}

int main(int argc, char * argv[])
{
  // process arguments
  std::vector<std::string> args;
  args.reserve(argc);
  for (int i = 0; i < argc; ++i)
    args.emplace_back(argv[i]);

  if (args.size() != std::size_t{2})
  {
    std::cerr << "Expect exactly one argument (filename)." << std::endl;
    return 1;
  }

  const std::string fname_inp{args[1]};
  const std::string fname_stub{get_stub(fname_inp)};
  const std::string fname_out{fname_stub + ".out"};

  std::ofstream fout{fname_out};

  naiad::out.link_stream(std::cout);
  naiad::out.link_stream(fout);

  naiad::out << "BEGIN naiad ναϊάς" << std::endl;

  int nthread;
#pragma omp parallel default(none) shared(nthread)
  {
    nthread = omp_get_num_threads();
  }
  naiad::out << "using " << nthread << " threads" << std::endl;

  naiad::out << std::endl;

  Timer timer{};

  // print arguments to terminal
  naiad::out << "=== COMMAND-LINE ARGUMENTS ===" << std::endl;
  for (const auto & x : args)
    naiad::out << x << std::endl;
  naiad::out << std::endl;

  // parse input
  const Input input{fname_inp};
  input.check();

  input.echo(fout);
  input.summary(naiad::out);

  const XSLibrary & xslib{input.xslibrary()};
  xslib.summary(naiad::out);

  // this is actually a copy so that I can do refinement
  Geometry geo{input.geometry()};

  naiad::out << "(before refinement)" << std::endl;
  geo.summary(naiad::out);

  for (int i = 0; i < input.refine; ++i)
    geo.refine();

  if (input.refine > 0)
  {
    naiad::out << "(after refinement)" << std::endl;
    geo.summary(naiad::out);
  }

  Result res;
  std::unique_ptr<Quadrature1d> quadrature;
  if (input.snorder == 0)
  {
    if (input.pnorder != 0)
      exception.note(std::string{"Ignoring PN order for diffusion calculation."}
                     + std::format(" Requested pnorder={:d}", input.pnorder));
    // diffusion
    const Diffusion_solver diffusion{geo, input.bc_left, input.bc_right, xslib, input.tolerance()};
    timer.start("diffusion");
    res = diffusion.solve();
    timer.stop("diffusion");
  }
  else
  {
    naiad::out << "=== ANISOTROPIC SUMMARY ===" << std::endl;
    naiad::out << "Requested pnorder: " << input.pnorder << std::endl;
    naiad::out << "Highest available scattering moment from cross sections: " << xslib.nmoment() - 1 << std::endl;
    if (input.pnorder > xslib.nmoment() - 1)
      naiad::out << "Flux moments for PN > " << xslib.nmoment() - 1
                 << " will be computed, but will not affect the solution." << std::endl;
    else if (input.pnorder < xslib.nmoment() - 1)
      naiad::out << "Scattering moments for PN > " << xslib.nmoment() - 1 << " are available, but will not be used."
                 << std::endl;
    else
      naiad::out << "Flux moments will be calculated for all available scattering moments (and no more)." << std::endl;
    naiad::out << std::endl;

    // transport
    switch (input.quad_type)
    {
      case (Quadrature_type::gauss_legendre):
        quadrature = std::make_unique<Quadrature_gauss_legendre>(input.snorder);
        break;
      case (Quadrature_type::uniform):
        quadrature = std::make_unique<Quadrature_uniform>(input.snorder);
        break;
      default:
        exception.fatal("Unsupported quadrature type: " + enum2str(input.quad_type));
    }

    const Transport_solver transport{geo,   input.spatial_method, input.calc_type,  input.bc_left, input.bc_right,
                                     xslib, input.tolerance(),    quadrature.get(), input.pnorder};
    timer.start("transport");
    res = transport.solve();
    timer.stop("transport");
  }

  naiad::out << "keff = " << std::format("{:.20f}", res.keff) << std::endl << std::endl;

  std::unique_ptr<Analysis> analysis{nullptr};
  switch (input.analysis_reference)
  {
    case (Analysis_reference::critical):
      analysis = std::make_unique<Analysis_critical>(geo, xslib, res);
      break;
    case (Analysis_reference::onegroup):
      analysis = std::make_unique<Analysis_onegroup>(geo, xslib, res);
      break;
    case (Analysis_reference::twogroup):
      analysis = std::make_unique<Analysis_twogroup>(geo, xslib, res);
      break;
    case (Analysis_reference::tworegion):
      analysis = std::make_unique<Analysis_tworegion>(geo, xslib, res);
      break;
    default:
      // do nothing
      break;
  }
  if (analysis)
  {
    timer.start("analysis");
    analysis->summary(naiad::out);
    timer.stop("analysis");
  }

  const Writer writer{geo, res};

  timer.start("output");

  const std::string fname_flux_csv{fname_stub + "_flux.csv"};
  naiad::out << "writing flux csv on " << fname_flux_csv << std::endl;
  writer.write_flux(fname_flux_csv);

  const std::string fname_phi_csv{fname_stub + "_phi.csv"};
  naiad::out << "writing phi csv on " << fname_phi_csv << std::endl;
  writer.write_phi(fname_phi_csv);

  const std::string fname_mat_map_csv{fname_stub + "_mat_map.csv"};
  naiad::out << "writing mat_map csv on " << fname_mat_map_csv << std::endl;
  writer.write_mat_map(fname_mat_map_csv);

  res.calculate_power(geo.mat_map);
  const std::string fname_power_csv{fname_stub + "_power.csv"};
  naiad::out << "writing power csv on " << fname_power_csv << std::endl;
  writer.write_power(fname_power_csv);

  if (quadrature)
  {
    const std::string fname_left_csv{fname_stub + "_angular_left.csv"};
    naiad::out << "writing angular distribution (left) on " << fname_left_csv << std::endl;
    writer.write_angular_left(quadrature.get(), fname_left_csv);

    const std::string fname_right_csv{fname_stub + "_angular_right.csv"};
    naiad::out << "writing angular distribution (right) on " << fname_right_csv << std::endl;
    writer.write_angular_right(quadrature.get(), fname_right_csv);
  }

  naiad::out << std::endl;

  timer.stop("output");

  exception.summary(naiad::out);

  timer.summary(naiad::out);

  naiad::out << "END naiad ναϊάς" << std::endl;
  naiad::out << "Normal termination :)" << std::endl;

  return 0;
}
