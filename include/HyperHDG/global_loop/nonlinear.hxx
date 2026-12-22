#pragma once  // Ensure that file is included only once in a single compilation.

#include <HyperHDG/global_loop/mat_generate.hxx>  // ParallelExceptions, OpenMP macros
#include <HyperHDG/hdg_hypergraph.hxx>
#include <HyperHDG/hy_assert.hxx>

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace GlobalLoop
{
/*!*************************************************************************************************
 * \brief   Global loop for nonlinear (time-dependent) problems solved by Newton's method.
 *
 * The local solver solves a nonlinear local problem for every given trace and keeps its local
 * solution in the hyperedge data (which the next local solve starts from). The condensed problem
 * is the nonlinear system R(x) = 0 for the trace x, where R gathers the flux residuals of all
 * hyperedges (transmission conditions; rows of prescribed trace components are x - g). This loop
 * evaluates R and its Jacobian; the Newton iteration and the linear solver belong to the caller
 * (e.g. scipy). Time stepping is driven from outside as well: the local solver defines the
 * meaning of its state slots (e.g. local solution and old value), which can be read and written
 * here for all hyperedges at once.
 *
 * Local solver protocol (hyEdge is the hyperedge, dofs the local trace [face][dof]):
 * - residual(dofs x, dofs& r, hyEdge&, time),
 * - linearize(dofs x, dofs& r, value_t* jac, hyEdge&, time): r and dr/dx, column major,
 * - set_data(dofs x, hyEdge&, time): local solve, store the local solution,
 * - make_initial(dofs& x, hyEdge&, time): initial state, returns a trace guess,
 * - error_sq(hyEdge&, time), norms(dofs x, hyEdge&, time) (array of n_norm_components()),
 * - n_state_slots(), n_state_dofs(), get_state(hyEdge&, slot, value_t*),
 *   set_state(hyEdge&, slot, const value_t*),
 * - solution_values(hyEdge&, abscissas, value_t*): values at tensor points (optional).
 *
 * The sweeps over the hyperedges run in parallel if HyperHDG is compiled with OpenMP. Then, the
 * local results are written into per-hyperedge buffers that are summed up serially.
 *
 * \authors   Andreas Rupp, Saarland University, 2026.
 **************************************************************************************************/
template <class TopologyT,
          class GeometryT,
          class NodeDescriptorT,
          class LocalSolverT,
          typename LargeVecT = std::vector<double>,
          typename dof_index_t = unsigned int>
class Nonlinear
{
 public:
  static constexpr unsigned int hyEdge_dim = TopologyT::hyEdge_dim();
  static constexpr unsigned int n_dofs_per_node = LocalSolverT::n_glob_dofs_per_node();
  static constexpr unsigned int n_loc = 2 * hyEdge_dim * n_dofs_per_node;
  using dof_value_t = typename LargeVecT::value_type;

 private:
  using dofs_t = std::array<std::array<dof_value_t, n_dofs_per_node>, 2 * hyEdge_dim>;
  HDGHyperGraph<n_dofs_per_node,
                TopologyT,
                GeometryT,
                NodeDescriptorT,
                typename LocalSolverT::data_type>
    hyper_graph_;
  const LocalSolverT local_solver_;

  static_assert(TopologyT::hyEdge_dim() == GeometryT::hyEdge_dim(),
                "Hyperedge dimension of topology and geometry must be equal!");
  static_assert(TopologyT::space_dim() == GeometryT::space_dim(),
                "Space dimension of topology and geometry must be equal!");
  static_assert(TopologyT::hyEdge_dim() == LocalSolverT::hyEdge_dim(),
                "Hyperedge dimension of hypergraph and local solver must be equal!");

 public:
  Nonlinear(const typename TopologyT::constructor_value_type& construct_topo,
            const typename GeometryT::constructor_value_type& construct_geom,
            const typename LocalSolverT::constructor_value_type& construct_loc_sol)
  : hyper_graph_(construct_topo, construct_geom), local_solver_(construct_loc_sol)
  {
  }
  Nonlinear(const typename TopologyT::constructor_value_type& construct_topo,
            const typename LocalSolverT::constructor_value_type& construct_loc_sol)
  : hyper_graph_(construct_topo), local_solver_(construct_loc_sol)
  {
  }

  // ---- sizes
  // ---------------------------------------------------------------------------------------

  LargeVecT zero_vector() const { return LargeVecT(hyper_graph_.n_global_dofs(), 0.); }
  dof_index_t size_of_system() const { return hyper_graph_.n_global_dofs(); }
  std::size_t n_hyEdges() const { return hyper_graph_.n_hyEdges(); }
  /*!***********************************************************************************************
   * \brief   Number of triplets of the Jacobian: one dense block per hyperedge.
   ************************************************************************************************/
  std::size_t n_triplets() const { return n_hyEdges() * (std::size_t)n_loc * n_loc; }
  static constexpr unsigned int n_state_slots() { return LocalSolverT::n_state_slots(); }
  static constexpr unsigned int n_state_dofs() { return LocalSolverT::n_state_dofs(); }
  unsigned int get_refinement() { return hyper_graph_.get_refinement(); }
  void set_refinement(unsigned int level) { hyper_graph_.set_refinement(level); }

  // ---- Newton's method
  // -----------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   r = R(x). Solves all local problems (and keeps their solutions as starting points).
   ************************************************************************************************/
  template <typename VecInT, typename VecOutT>
  void residual(const VecInT& x, VecOutT& r, const dof_value_t time = 0.)
  {
    check_size(x, r.size());
    std::vector<dofs_t> local(n_hyEdges());
    sweep(
      [&](const std::size_t e, auto& hyper_edge)
      {
        const dofs_t lambda = gather(hyper_edge, x);
        local_solver_.residual(lambda, local[e], hyper_edge, time);
      });
    scatter(local, r);
  }
  /*!***********************************************************************************************
   * \brief   r = R(x) and the triplets of dR/dx (arrays of size n_triplets()).
   *
   * Duplicate (row, col) pairs have to be summed by the consumer (as scipy's coo_matrix does).
   ************************************************************************************************/
  template <typename VecInT, typename VecOutT, typename IndexVecT, typename ValueVecT>
  void linearize(const VecInT& x,
                 VecOutT& r,
                 IndexVecT& rows,
                 IndexVecT& cols,
                 ValueVecT& vals,
                 const dof_value_t time = 0.)
  {
    check_size(x, r.size());
    if (rows.size() != n_triplets() || cols.size() != n_triplets() || vals.size() != n_triplets())
      throw std::length_error("Triplet arrays must have size n_triplets().");
    std::vector<dofs_t> local(n_hyEdges());
    sweep(
      [&](const std::size_t e, auto& hyper_edge)
      {
        const dofs_t lambda = gather(hyper_edge, x);
        std::array<dof_value_t, n_loc * n_loc> jac;
        local_solver_.linearize(lambda, local[e], jac.data(), hyper_edge, time);
        const auto dofs = dof_indices(hyper_edge);
        std::size_t index = e * (std::size_t)n_loc * n_loc;
        for (unsigned int col = 0; col < n_loc; ++col)
          for (unsigned int row = 0; row < n_loc; ++row, ++index)
          {
            rows[index] = dofs[row];
            cols[index] = dofs[col];
            vals[index] = jac[col * n_loc + row];
          }
      });
    scatter(local, r);
  }
  /*!***********************************************************************************************
   * \brief   Solve all local problems for x and store the local solutions.
   ************************************************************************************************/
  template <typename VecInT>
  void set_data(const VecInT& x, const dof_value_t time = 0.)
  {
    check_size(x, x.size());
    sweep([&](const std::size_t, auto& hyper_edge)
          { local_solver_.set_data(gather(hyper_edge, x), hyper_edge, time); });
  }
  /*!***********************************************************************************************
   * \brief   Initial state of all hyperedges; returns a guess for the trace.
   *
   * Faces shared by two hyperedges get the guess of the hyperedge visited last.
   ************************************************************************************************/
  template <typename VecInT>
  LargeVecT make_initial(const VecInT& x, const dof_value_t time = 0.)
  {
    LargeVecT result(x.size(), 0.);
    check_size(result, x.size());
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      dofs_t lambda;
      local_solver_.make_initial(lambda, hyper_edge, time);
      const auto nodes = hyper_edge.topology.get_hyNode_indices();
      for (unsigned int face = 0; face < 2 * hyEdge_dim; ++face)
        hyper_graph_.hyNode_factory().set_dof_values(nodes[face], result, lambda[face]);
    }
    return result;
  }

  // ---- state and evaluation
  // ------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   Copy a state slot of all hyperedges into out (size n_hyEdges() * n_state_dofs()).
   ************************************************************************************************/
  template <typename VecOutT>
  void get_state(const unsigned int slot, VecOutT& out)
  {
    check_state(slot, out.size());
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      local_solver_.get_state(hyper_edge, slot, out.data() + e * n_state_dofs());
    }
  }
  /*!***********************************************************************************************
   * \brief   Overwrite a state slot of all hyperedges (size n_hyEdges() * n_state_dofs()).
   ************************************************************************************************/
  template <typename VecInT>
  void set_state(const unsigned int slot, const VecInT& in)
  {
    check_state(slot, in.size());
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      local_solver_.set_state(hyper_edge, slot, in.data() + e * n_state_dofs());
    }
  }
  /*!***********************************************************************************************
   * \brief   L2 error(s) of the local solutions against the exact solution of the local solver.
   ************************************************************************************************/
  template <typename VecInT>
  std::vector<dof_value_t> errors(const VecInT&, const dof_value_t time = 0.)
  {
    dof_value_t sum = 0.;
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      sum += local_solver_.error_sq(hyper_edge, time);
    }
    return {std::sqrt(sum)};
  }
  /*!***********************************************************************************************
   * \brief   Sums over all hyperedges of the local solver's norms (e.g. squared L2 norm, mass) of
   *          the stored local solutions and the trace x.
   ************************************************************************************************/
  template <typename VecInT>
  std::vector<dof_value_t> norms(const VecInT& x, const dof_value_t time = 0.)
  {
    check_size(x, x.size());
    std::vector<dof_value_t> sum(LocalSolverT::n_norm_components(), 0.);
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      const auto local = local_solver_.norms(gather(hyper_edge, x), hyper_edge, time);
      for (unsigned int k = 0; k < sum.size(); ++k)
        sum[k] += local[k];
    }
    return sum;
  }
  /*!***********************************************************************************************
   * \brief   Values of the local solutions at the tensor points of the abscissas in [0,1].
   *
   * Hyperedge by hyperedge, n_abs^hyEdge_dim values with the first coordinate running fastest.
   ************************************************************************************************/
  std::vector<dof_value_t> solution_values(const std::vector<double>& abscissas)
  {
    const std::size_t n_pts = int_pow(abscissas.size());
    std::vector<dof_value_t> values(n_hyEdges() * n_pts);
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      local_solver_.solution_values(hyper_edge, abscissas, values.data() + e * n_pts);
    }
    return values;
  }
  /*!***********************************************************************************************
   * \brief   Physical coordinates of the tensor points (as solution_values, space_dim each).
   ************************************************************************************************/
  std::vector<double> bulk_points(const std::vector<double>& abscissas)
  {
    constexpr unsigned int space_dim = GeometryT::space_dim();
    const unsigned int n_abs = abscissas.size();
    const std::size_t n_pts = int_pow(n_abs);
    std::vector<double> points(n_hyEdges() * n_pts * space_dim);
    std::size_t index = 0;
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      for (std::size_t p = 0; p < n_pts; ++p)
      {
        Point<hyEdge_dim, double> ref;
        std::size_t rest = p;
        for (unsigned int d = 0; d < hyEdge_dim; ++d, rest /= n_abs)
          ref[d] = abscissas[rest % n_abs];
        const auto phys = hyper_edge.geometry.map_ref_to_phys(ref);
        for (unsigned int d = 0; d < space_dim; ++d)
          points[index++] = phys[d];
      }
    }
    return points;
  }

 private:
  static std::size_t int_pow(const std::size_t base)
  {
    std::size_t result = 1;
    for (unsigned int d = 0; d < hyEdge_dim; ++d)
      result *= base;
    return result;
  }
  template <typename VecT>
  void check_size(const VecT& x, const std::size_t other) const
  {
    if (x.size() != hyper_graph_.n_global_dofs() || other != x.size())
      throw std::length_error("Vectors must have size_of_system() entries.");
  }
  void check_state(const unsigned int slot, const std::size_t size) const
  {
    if (slot >= n_state_slots())
      throw std::out_of_range("State slot out of range.");
    if (size != hyper_graph_.n_hyEdges() * (std::size_t)n_state_dofs())
      throw std::length_error("State arrays must have size n_hyEdges() * n_state_dofs().");
  }
  template <typename hyEdgeT>
  std::array<dof_index_t, n_loc> dof_indices(hyEdgeT& hyper_edge) const
  {
    std::array<dof_index_t, n_loc> dofs;
    std::array<dof_index_t, n_dofs_per_node> node_dofs;
    const auto nodes = hyper_edge.topology.get_hyNode_indices();
    for (unsigned int face = 0; face < 2 * hyEdge_dim; ++face)
    {
      hyper_graph_.hyNode_factory().get_dof_indices(nodes[face], node_dofs);
      for (unsigned int d = 0; d < n_dofs_per_node; ++d)
        dofs[face * n_dofs_per_node + d] = node_dofs[d];
    }
    return dofs;
  }
  template <typename hyEdgeT, typename VecT>
  dofs_t gather(hyEdgeT& hyper_edge, const VecT& x) const
  {
    dofs_t lambda;
    const auto dofs = dof_indices(hyper_edge);
    for (unsigned int face = 0; face < 2 * hyEdge_dim; ++face)
      for (unsigned int d = 0; d < n_dofs_per_node; ++d)
        lambda[face][d] = x[dofs[face * n_dofs_per_node + d]];
    return lambda;
  }
  template <typename VecT>
  void scatter(const std::vector<dofs_t>& local, VecT& r)
  {
    for (std::size_t i = 0; i < r.size(); ++i)
      r[i] = 0.;
    for (std::size_t e = 0; e < n_hyEdges(); ++e)
    {
      auto hyper_edge = hyper_graph_[e];
      const auto dofs = dof_indices(hyper_edge);
      for (unsigned int face = 0; face < 2 * hyEdge_dim; ++face)
        for (unsigned int d = 0; d < n_dofs_per_node; ++d)
          r[dofs[face * n_dofs_per_node + d]] += local[e][face][d];
    }
  }
  /*!***********************************************************************************************
   * \brief   body(e, hyper_edge) for all hyperedges, in parallel with OpenMP.
   ************************************************************************************************/
  template <typename BodyT>
  void sweep(BodyT&& body)
  {
    const std::size_t n_edges = n_hyEdges();
    ParallelExceptions exceptions;
    HYPERHDG_OMP_PARALLEL_FOR
    for (long long e = 0; e < (long long)n_edges; ++e)
      exceptions.run(
        [&]()
        {
          auto hyper_edge = hyper_graph_[e];
          body((std::size_t)e, hyper_edge);
        });
    exceptions.rethrow();
  }
};  // end of class Nonlinear

}  // end of namespace GlobalLoop
