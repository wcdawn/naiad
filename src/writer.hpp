#ifndef NAIAD_WRITER_HPP
#define NAIAD_WRITER_HPP

#include <string>

#include "geometry.hpp"
#include "result.hpp"
#include "quadrature1d.hpp"

namespace naiad
{

enum class Edge
{
  left,
  right,
};

class Writer
{
  public:

    Writer(const Geometry & geo_, const Result & res_) : geo{geo_}, res{res_} {}

    void write_flux(const std::string & fname) const;
    void write_phi(const std::string & fname) const;
    void write_power(const std::string & fname) const;
    void write_mat_map(const std::string & fname) const;

    void write_angular_left(const Quadrature1d * const q, const std::string & fname) const
    {
      write_angular(q, fname, Edge::left);
    }
    void write_angular_right(const Quadrature1d * const q, const std::string & fname) const
    {
      write_angular(q, fname, Edge::right);
    }

  private:

    const Geometry & geo;
    const Result & res;

    void write_angular(const Quadrature1d * const q, const std::string & fname, const Edge e) const;

};

} // namespace naiad

#endif
