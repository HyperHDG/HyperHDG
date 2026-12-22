#pragma once  // Ensure that file is included only once in a single compilation.

#include <HyperHDG/dense_la.hxx>
#include <HyperHDG/hy_assert.hxx>

#include <tpp/quadrature/one_dimensional.hxx>
#include <tpp/shape_function/one_dimensional.hxx>

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace LocalSolver
{
/*!*************************************************************************************************
 * \brief   Default parameters of the Zakharov--Kuznetsov equation: homogeneous data.
 *
 * A parameter struct provides the initial datum and the exact solution (if known) with its two
 * first derivatives. The exact solution defines the boundary data of non-periodic meshes: the
 * Dirichlet datum \f$u_D\f$ on the whole boundary, \f$g_N = u_x\f$ on the right boundary, and the
 * tangential derivative \f$\partial_y u_D\f$ on the right boundary. It is also used for errors and
 * for the initial guess of the numerical traces.
 **************************************************************************************************/
template <unsigned int space_dimT, typename param_float_t = double>
struct ZakharovKuznetsovParametersDefault
{
  static param_float_t initial(const Point<space_dimT, param_float_t>&, const param_float_t = 0.)
  {
    return 0.;
  }
  static param_float_t analytic_result(const Point<space_dimT, param_float_t>&,
                                       const param_float_t = 0.)
  {
    return 0.;
  }
  static param_float_t analytic_dx(const Point<space_dimT, param_float_t>&,
                                   const param_float_t = 0.)
  {
    return 0.;
  }
  static param_float_t analytic_dy(const Point<space_dimT, param_float_t>&,
                                   const param_float_t = 0.)
  {
    return 0.;
  }
};

/*!*************************************************************************************************
 * \brief   HDG local solver for the Zakharov--Kuznetsov equation on axis-parallel rectangles.
 *
 * The equation \f$u_t + \partial_x \Delta u + \partial_x (u^2/2) = 0\f$ is written as the first
 * order system \f$u_t + \partial_x(u^2/2 + p) + \partial_y r = 0\f$, \f$p = \partial_x q\f$,
 * \f$q = \partial_x u\f$, \f$r = \partial_x s\f$, \f$s = \partial_y u\f$. All five unknowns are
 * tensor product polynomials of degree \c poly_deg in each coordinate (\f$Q_k\f$) on every
 * rectangle. The numerical traces are those of the manuscript (M. Dwivedi, A. Rupp, Convergence
 * of HDG approximations for the Zakharov--Kuznetsov equation): on the left side of an element
 * \f[
 *   \hat p = p + \tau_{pu}^+ (\hat u - u) n_x, \quad \hat q = q + \tau_{qu}^+ (\hat u - u) n_x,
 *   \quad \hat s = s + \tau_{su}^+ (\hat u - u) n_x,
 * \f]
 * on the right side \f$\hat p = p + \tau_{pu}^- (\hat u - u) n_x + \tau_{pq}^- (\hat q^R - q)
 * n_x\f$, \f$\hat q = \hat q^R\f$, \f$\hat s = \hat s^R\f$, on the horizontal sides \f$\hat r = r
 * + \tau_{ru} (\hat u - u) n_y\f$, and on the vertical sides \f$\widehat{f(u)} = f(u) - \tau_f
 * (\hat u - u) n_x\f$ with \f$\tau_f = \tilde \tau + \tau_{f,0}\f$, where \f$\tilde \tau = -n_x
 * (\hat u + 2u)/6\f$ is the smallest value that keeps the scheme energy stable. Hence
 * \f$\widehat{f(u)} = (\hat u^2 + \hat u u + u^2)/6 - \tau_{f,0} (\hat u - u) n_x\f$.
 *
 * Global unknowns: every face carries three polynomials of degree \c poly_deg (hypernode dofs
 * \f$[\hat u, \hat q^R, \hat s^R]\f$, each \c poly_deg + 1 Legendre coefficients in the face
 * coordinate). The traces \f$\hat q^R, \hat s^R\f$ live on vertical faces; on horizontal faces
 * and on the left boundary these components are not used and are set to zero by the local
 * residual. Faces with a node type other than 0 are boundary faces, where \f$\hat u = P^\partial
 * u_D\f$, and on the right boundary also \f$(\hat q, \hat s) = (P^\partial g_N, P^\partial
 * \partial_y u_D)\f$ are prescribed (data of the parameter struct). Periodic boundary conditions
 * are obtained by identifying hypernodes of opposite boundary faces in the domain file. Local
 * face numbering: 0 left (x = x_0), 1 right, 2 bottom (y = y_0), 3 top.
 *
 * Time discretization: the local problem is one implicit stage
 * \f$ (u - z) / \delta + A(u) = 0 \f$ with the stage step \f$\delta\f$ given to the constructor
 * and the old value \f$z\f$ stored in the hyperedge data (state slot 1). The implicit midpoint
 * rule is \f$\delta = \Delta t / 2\f$ followed by \f$u^{n+1} = 2u - u^n\f$; diagonally implicit
 * Runge--Kutta methods are combinations of such stages. Both are driven from outside (python),
 * which reads and writes the state slots (0: local solution u, 1: old value z).
 *
 * The auxiliary unknowns p, q, r, s are eliminated on each element (the mass matrix of the
 * orthonormal tensor Legendre basis is diagonal), so that the local nonlinear problem for u has
 * (poly_deg + 1)^2 unknowns. It is solved by Newton's method, starting from the stored local
 * solution. The condensed residual and its Jacobian with respect to the traces are evaluated at
 * the local solution (implicit function theorem).
 *
 * Constructor arguments (vector): \f$[\delta, \tau_{pu}^+, \tau_{pu}^-, \tau_{pq}^-,
 * \tau_{qu}^+, \tau_{su}^+, \tau_{ru}, \tau_{f,0}]\f$. Energy stability (Assumption 3.1 of the
 * manuscript) requires \f$\alpha_L = -\tau_{pu}^+ - ((\tau_{qu}^+)^2 + (\tau_{su}^+)^2)/2 \ge
 * 0\f$, \f$\alpha_R = -\tau_{pu}^- - (\tau_{pq}^-)^2/2 \ge 0\f$, \f$\alpha_H = -\tau_{ru} \ge 0\f$
 * and \f$\tau_{f,0} \ge 0\f$.
 *
 * Local shape functions: \f$\phi_i(\xi) \phi_j(\eta)\f$ with the L2-orthonormal Legendre
 * polynomials \f$\phi_i\f$ on [0,1], index i + (poly_deg + 1) j.
 *
 * \tparam  poly_deg      Polynomial degree of all unknowns.
 * \tparam  parametersT   Struct template with initial datum and exact solution.
 * \tparam  lSol_float_t  Floating point type of the local computations.
 *
 * \authors   Andreas Rupp, Saarland University, 2026.
 **************************************************************************************************/
template <unsigned int poly_deg,
          template <unsigned int, typename> typename parametersT =
            ZakharovKuznetsovParametersDefault,
          typename lSol_float_t = double>
class ZakharovKuznetsov
{
 public:
  /*!***********************************************************************************************
   * \brief   Dimension of the hyperedges (rectangles).
   ************************************************************************************************/
  static constexpr unsigned int hyEdge_dim() { return 2U; }
  /*!***********************************************************************************************
   * \brief   Number of global degrees of freedom per face: [u^, q^R, s^R] of degree poly_deg.
   ************************************************************************************************/
  static constexpr unsigned int n_glob_dofs_per_node() { return 3U * (poly_deg + 1U); }
  /*!***********************************************************************************************
   * \brief   Number of values of one state slot per hyperedge (coefficients of u).
   ************************************************************************************************/
  static constexpr unsigned int n_state_dofs() { return (poly_deg + 1U) * (poly_deg + 1U); }
  /*!***********************************************************************************************
   * \brief   Number of state slots: 0 is the local solution u, 1 the old value z.
   ************************************************************************************************/
  static constexpr unsigned int n_state_slots() { return 2U; }
  /*!***********************************************************************************************
   * \brief   Number of the components of norms(): squared L2 norm of u, integral of u, squared
   *          L2 norms of q = u_x and s = u_y.
   ************************************************************************************************/
  static constexpr unsigned int n_norm_components() { return 4U; }

 private:
  static constexpr unsigned int n1 = poly_deg + 1U;
  static constexpr unsigned int n_sh = n1 * n1;
  static constexpr unsigned int n_node = 3U * n1;
  static constexpr unsigned int n_loc = 4U * n_node;
  /*!***********************************************************************************************
   * \brief   Quadrature that integrates the nonlinear terms (degree 3 poly_deg) exactly.
   ************************************************************************************************/
  using quad_nl_t = TPP::Quadrature::GaussLegendre<3U * poly_deg>;
  /*!***********************************************************************************************
   * \brief   Quadrature for errors and for projections of data.
   ************************************************************************************************/
  using quad_data_t = TPP::Quadrature::GaussLegendre<2U * poly_deg + 9U>;
  using shape_t = TPP::ShapeType::Legendre<poly_deg>;
  static constexpr unsigned int nq = quad_nl_t::n_points();
  static constexpr unsigned int nqd = quad_data_t::n_points();

  using real_t = lSol_float_t;
  template <unsigned int n_cols>
  using BulkMat = SmallMat<n_sh, n_cols, real_t>;
  template <unsigned int n_cols>
  using TraceMat = SmallMat<n_loc, n_cols, real_t>;
  using BulkVec = SmallVec<n_sh, real_t>;
  using TraceVec = SmallVec<n_loc, real_t>;
  using parameters = parametersT<2U, real_t>;

  /*!***********************************************************************************************
   * \brief   Offset of component comp (0: u^, 1: q^, 2: s^) of face face in a local trace.
   ************************************************************************************************/
  static constexpr unsigned int off(const unsigned int face, const unsigned int comp)
  {
    return face * n_node + comp * n1;
  }

  // Parameters of the scheme.
  real_t delta_, tau_pu_p_, tau_pu_m_, tau_pq_m_, tau_qu_p_, tau_su_p_, tau_ru_, tau_f0_;

  // One-dimensional tables on [0, 1]: values and derivatives of the shape functions at the
  // quadrature points, weights, values at the end points, and D1(i, j) = int phi_i' phi_j.
  std::array<std::array<real_t, n1>, nq> val_q_, der_q_;
  std::array<real_t, nq> wgt_q_;
  std::array<std::array<real_t, n1>, nqd> val_d_;
  std::array<real_t, nqd> pts_d_, wgt_d_;
  std::array<std::array<real_t, n1>, 2> end_;
  std::array<std::array<real_t, n1>, n1> d1_;

 public:
  /*!***********************************************************************************************
   * \brief   Data of a hyperedge: local solution u (slot 0) and old value z (slot 1).
   ************************************************************************************************/
  struct data_type
  {
    BulkVec u = BulkVec(0.);
    BulkVec u_old = BulkVec(0.);
  };
  /*!***********************************************************************************************
   * \brief   The local solver is constructed from the vector of its parameters.
   ************************************************************************************************/
  typedef std::vector<real_t> constructor_value_type;
  /*!***********************************************************************************************
   * \brief   Constructor: [delta, tau_pu^+, tau_pu^-, tau_pq^-, tau_qu^+, tau_su^+, tau_ru,
   *tau_f0].
   ************************************************************************************************/
  ZakharovKuznetsov(const constructor_value_type& param =
                      constructor_value_type({1., -10., -10., 0., 0., 0., -10., 0.}))
  {
    if (param.size() != 8)
      throw std::invalid_argument(
        "ZakharovKuznetsov needs 8 parameters: delta, tau_pu^+, tau_pu^-, tau_pq^-, tau_qu^+, "
        "tau_su^+, tau_ru, tau_f0.");
    if (!(param[0] > 0.))
      throw std::invalid_argument("ZakharovKuznetsov: the stage step delta must be positive.");
    delta_ = param[0];
    tau_pu_p_ = param[1];
    tau_pu_m_ = param[2];
    tau_pq_m_ = param[3];
    tau_qu_p_ = param[4];
    tau_su_p_ = param[5];
    tau_ru_ = param[6];
    tau_f0_ = param[7];

    const auto pts = quad_nl_t::template points<real_t>();
    const auto wgt = quad_nl_t::template weights<real_t>();
    for (unsigned int q = 0; q < nq; ++q)
    {
      wgt_q_[q] = wgt[q];
      for (unsigned int i = 0; i < n1; ++i)
      {
        val_q_[q][i] = shape_t::template fct_val<real_t>(i, pts[q]);
        der_q_[q][i] = shape_t::template der_val<real_t>(i, pts[q]);
      }
    }
    pts_d_ = quad_data_t::template points<real_t>();
    wgt_d_ = quad_data_t::template weights<real_t>();
    for (unsigned int q = 0; q < nqd; ++q)
      for (unsigned int i = 0; i < n1; ++i)
        val_d_[q][i] = shape_t::template fct_val<real_t>(i, pts_d_[q]);
    for (unsigned int i = 0; i < n1; ++i)
    {
      end_[0][i] = shape_t::template fct_val<real_t>(i, (real_t)0.);
      end_[1][i] = shape_t::template fct_val<real_t>(i, (real_t)1.);
      for (unsigned int j = 0; j < n1; ++j)
      {
        d1_[i][j] = 0.;
        for (unsigned int q = 0; q < nq; ++q)
          d1_[i][j] += wgt_q_[q] * der_q_[q][i] * val_q_[q][j];
      }
    }
  }

 private:
  // -----------------------------------------------------------------------------------------------
  // Geometry and boundary conditions of a hyperedge.
  // -----------------------------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   An axis-parallel rectangle [x0, x0 + hx] x [y0, y0 + hy] and its boundary faces.
   ************************************************************************************************/
  struct Cell
  {
    real_t x0, y0, hx, hy, area;
    std::array<bool, 4> boundary;
    Point<2, real_t> point(const real_t xi, const real_t eta) const
    {
      Point<2, real_t> pt;
      pt[0] = x0 + hx * xi;
      pt[1] = y0 + hy * eta;
      return pt;
    }
    real_t face_length(const unsigned int face) const { return face < 2 ? hy : hx; }
  };
  template <typename hyEdgeT>
  Cell cell(hyEdgeT& hyper_edge) const
  {
    Cell c;
    const auto origin = hyper_edge.geometry.map_ref_to_phys(Point<2, real_t>(0.));
    const auto span_x = hyper_edge.geometry.span_vec(0);
    const auto span_y = hyper_edge.geometry.span_vec(1);
    c.x0 = origin[0];
    c.y0 = origin[1];
    c.hx = span_x[0];
    c.hy = span_y[1];
    hy_assert(std::abs(span_x[1]) <= 1e-12 * c.hx && std::abs(span_y[0]) <= 1e-12 * c.hy &&
                c.hx > 0. && c.hy > 0.,
              "ZakharovKuznetsov needs positively oriented, axis-parallel rectangles.");
    c.area = c.hx * c.hy;
    for (unsigned int face = 0; face < 4; ++face)
      c.boundary[face] = hyper_edge.node_descriptor[face] != 0;
    return c;
  }
  /*!***********************************************************************************************
   * \brief   L2 projection of a function onto the face polynomials (coefficients).
   ************************************************************************************************/
  template <typename FunctionT>
  std::array<real_t, n1> face_projection(const Cell& c,
                                         const unsigned int face,
                                         FunctionT&& fun) const
  {
    std::array<real_t, n1> coeffs;
    coeffs.fill(0.);
    for (unsigned int q = 0; q < nqd; ++q)
    {
      const real_t s = pts_d_[q];
      const Point<2, real_t> pt =
        face < 2 ? c.point((real_t)(face % 2), s) : c.point(s, (real_t)(face % 2));
      const real_t value = wgt_d_[q] * fun(pt);
      for (unsigned int m = 0; m < n1; ++m)
        coeffs[m] += value * val_d_[q][m];
    }
    return coeffs;
  }
  /*!***********************************************************************************************
   * \brief   Prescribed components of the local trace and their values.
   *
   * Prescribed are the boundary data of boundary faces and the unused components (q^ and s^ on
   * horizontal faces and on the left boundary, value 0).
   ************************************************************************************************/
  void prescribed(const Cell& c,
                  const real_t time,
                  std::array<bool, n_loc>& fixed,
                  TraceVec& values) const
  {
    fixed.fill(false);
    values = TraceVec(0.);
    auto set = [&](const unsigned int face, const unsigned int comp, const auto& coeffs)
    {
      for (unsigned int m = 0; m < n1; ++m)
      {
        fixed[off(face, comp) + m] = true;
        values[off(face, comp) + m] = coeffs[m];
      }
    };
    const std::array<real_t, n1> zero{};
    for (unsigned int face = 2; face < 4; ++face)
    {
      set(face, 1, zero);
      set(face, 2, zero);
    }
    for (unsigned int face = 0; face < 4; ++face)
      if (c.boundary[face])
        set(face, 0,
            face_projection(c, face, [time](const Point<2, real_t>& p)
                            { return parameters::analytic_result(p, time); }));
    if (c.boundary[0])
    {
      set(0, 1, zero);
      set(0, 2, zero);
    }
    if (c.boundary[1])
    {
      set(1, 1,
          face_projection(
            c, 1, [time](const Point<2, real_t>& p) { return parameters::analytic_dx(p, time); }));
      set(1, 2,
          face_projection(
            c, 1, [time](const Point<2, real_t>& p) { return parameters::analytic_dy(p, time); }));
    }
  }

  // -----------------------------------------------------------------------------------------------
  // Tensor product building blocks. Bulk index a = i + n1 * j, with i in x and j in y. Every
  // function adds alpha times the product to its output, column by column.
  // -----------------------------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   y += alpha * Cx x, with Cx(a, b) = (phi_b, d_x phi_a)_K.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_dx(BulkMat<nc>& y, const real_t alpha, const BulkMat<nc>& x, const Cell& c) const
  {
    const real_t factor = alpha * c.hy;
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int j = 0; j < n1; ++j)
        for (unsigned int i = 0; i < n1; ++i)
        {
          real_t sum = 0.;
          for (unsigned int k = 0; k < n1; ++k)
            sum += d1_[i][k] * x(k + n1 * j, col);
          y(i + n1 * j, col) += factor * sum;
        }
  }
  /*!***********************************************************************************************
   * \brief   y += alpha * Cy x, with Cy(a, b) = (phi_b, d_y phi_a)_K.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_dy(BulkMat<nc>& y, const real_t alpha, const BulkMat<nc>& x, const Cell& c) const
  {
    const real_t factor = alpha * c.hx;
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int j = 0; j < n1; ++j)
        for (unsigned int i = 0; i < n1; ++i)
        {
          real_t sum = 0.;
          for (unsigned int k = 0; k < n1; ++k)
            sum += d1_[j][k] * x(i + n1 * k, col);
          y(i + n1 * j, col) += factor * sum;
        }
  }
  /*!***********************************************************************************************
   * \brief   y += alpha * F x, with F(a, b) = <phi_b, phi_a> on face face.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_face(const unsigned int face,
                BulkMat<nc>& y,
                const real_t alpha,
                const BulkMat<nc>& x,
                const Cell& c) const
  {
    const auto& e = end_[face % 2];
    const real_t factor = alpha * c.face_length(face);
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int t = 0; t < n1; ++t)  // index along the face
      {
        real_t sum = 0.;
        for (unsigned int k = 0; k < n1; ++k)
          sum += e[k] * x(face < 2 ? k + n1 * t : t + n1 * k, col);
        for (unsigned int k = 0; k < n1; ++k)
          y(face < 2 ? k + n1 * t : t + n1 * k, col) += factor * e[k] * sum;
      }
  }
  /*!***********************************************************************************************
   * \brief   y += alpha * T lambda_(face, comp), with T(a, m) = <mu_m, phi_a> on face face.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_trace(const unsigned int face,
                 BulkMat<nc>& y,
                 const real_t alpha,
                 const TraceMat<nc>& lambda,
                 const unsigned int comp,
                 const Cell& c) const
  {
    const auto& e = end_[face % 2];
    const real_t factor = alpha * c.face_length(face);
    const unsigned int o = off(face, comp);
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int t = 0; t < n1; ++t)
        for (unsigned int k = 0; k < n1; ++k)
          y(face < 2 ? k + n1 * t : t + n1 * k, col) += factor * e[k] * lambda(o + t, col);
  }
  /*!***********************************************************************************************
   * \brief   phi_(face, comp) += alpha * T^T x, i.e. (int_F x mu_m)_m.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_trace_t(const unsigned int face,
                   const unsigned int comp,
                   TraceMat<nc>& phi,
                   const real_t alpha,
                   const BulkMat<nc>& x,
                   const Cell& c) const
  {
    const auto& e = end_[face % 2];
    const real_t factor = alpha * c.face_length(face);
    const unsigned int o = off(face, comp);
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int t = 0; t < n1; ++t)
      {
        real_t sum = 0.;
        for (unsigned int k = 0; k < n1; ++k)
          sum += e[k] * x(face < 2 ? k + n1 * t : t + n1 * k, col);
        phi(o + t, col) += factor * sum;
      }
  }
  /*!***********************************************************************************************
   * \brief   phi_(face, comp) += alpha * |F| lambda_(face, lcomp), i.e. (int_F lambda mu_m)_m.
   ************************************************************************************************/
  template <unsigned int nc>
  void add_face_mass(const unsigned int face,
                     const unsigned int comp,
                     TraceMat<nc>& phi,
                     const real_t alpha,
                     const TraceMat<nc>& lambda,
                     const unsigned int lcomp,
                     const Cell& c) const
  {
    const real_t factor = alpha * c.face_length(face);
    for (unsigned int col = 0; col < nc; ++col)
      for (unsigned int t = 0; t < n1; ++t)
        phi(off(face, comp) + t, col) += factor * lambda(off(face, lcomp) + t, col);
  }

  /*!***********************************************************************************************
   * \brief   The auxiliary unknowns q = u_x and s = u_y of the local problem (added to q and s).
   *
   * For nc columns of u and of the local trace lambda: (q, v) + (u, d_x v) - <u^, n_x v> = 0 and
   * (s, v) + (u, d_y v) - <u^, n_y v> = 0 for all test functions v.
   ************************************************************************************************/
  template <unsigned int nc>
  void gradient_part(const Cell& c,
                     const BulkMat<nc>& u,
                     const TraceMat<nc>& lambda,
                     BulkMat<nc>& q,
                     BulkMat<nc>& s) const
  {
    const real_t inv_a = 1. / c.area;
    // (q, v) + (u, d_x v) - <u^, n_x v> = 0
    add_dx(q, -inv_a, u, c);
    add_trace(0, q, -inv_a, lambda, 0, c);
    add_trace(1, q, inv_a, lambda, 0, c);
    // (s, v) + (u, d_y v) - <u^, n_y v> = 0
    add_dy(s, -inv_a, u, c);
    add_trace(2, s, -inv_a, lambda, 0, c);
    add_trace(3, s, inv_a, lambda, 0, c);
  }
  /*!***********************************************************************************************
   * \brief   The linear part of the local residual G and of the flux residual Phi.
   *
   * For nc columns of u and of the local trace lambda, the auxiliary unknowns q, s, p, r are
   * eliminated, and the linear parts of the first local equation (without the time derivative
   * and the nonlinear terms) and of the transmission conditions are returned.
   ************************************************************************************************/
  template <unsigned int nc>
  void linear_part(const Cell& c,
                   const BulkMat<nc>& u,
                   const TraceMat<nc>& lambda,
                   BulkMat<nc>& g,
                   TraceMat<nc>& phi) const
  {
    const real_t inv_a = 1. / c.area;
    BulkMat<nc> q(0.), s(0.), p(0.), r(0.);
    gradient_part<nc>(c, u, lambda, q, s);
    // (p, v) + (q, d_x v) - <q^, n_x v> = 0, q^ = q - tau_qu^+ (u^ - u) left, q^R right
    add_dx(p, -inv_a, q, c);
    add_face(0, p, -inv_a, q, c);
    add_face(0, p, -tau_qu_p_ * inv_a, u, c);
    add_trace(0, p, tau_qu_p_ * inv_a, lambda, 0, c);
    add_trace(1, p, inv_a, lambda, 1, c);
    // (r, v) + (s, d_x v) - <s^, n_x v> = 0, s^ = s - tau_su^+ (u^ - u) left, s^R right
    add_dx(r, -inv_a, s, c);
    add_face(0, r, -inv_a, s, c);
    add_face(0, r, -tau_su_p_ * inv_a, u, c);
    add_trace(0, r, tau_su_p_ * inv_a, lambda, 0, c);
    add_trace(1, r, inv_a, lambda, 2, c);

    // -(p, d_x v) - (r, d_y v) + <p^, n_x v> + <r^, n_y v>
    g = BulkMat<nc>(0.);
    add_dx(g, -1., p, c);
    add_face(0, g, -1., p, c);
    add_face(1, g, 1., p, c);
    add_dy(g, -1., r, c);
    add_face(2, g, -1., r, c);
    add_face(3, g, 1., r, c);
    add_face(0, g, -tau_pu_p_, u, c);
    add_face(1, g, -tau_pu_m_, u, c);
    add_face(2, g, -tau_ru_, u, c);
    add_face(3, g, -tau_ru_, u, c);
    add_face(1, g, -tau_pq_m_, q, c);
    add_trace(0, g, tau_pu_p_, lambda, 0, c);
    add_trace(1, g, tau_pu_m_, lambda, 0, c);
    add_trace(1, g, tau_pq_m_, lambda, 1, c);
    add_trace(2, g, tau_ru_, lambda, 0, c);
    add_trace(3, g, tau_ru_, lambda, 0, c);

    // Transmission conditions: <p^, n_x mu>, <q^, n_x mu>, <s^, n_x mu>, <r^, n_y mu>.
    phi = TraceMat<nc>(0.);
    add_trace_t(0, 0, phi, -1., p, c);
    add_face_mass(0, 0, phi, tau_pu_p_, lambda, 0, c);
    add_trace_t(0, 0, phi, -tau_pu_p_, u, c);
    add_trace_t(0, 1, phi, -1., q, c);
    add_face_mass(0, 1, phi, tau_qu_p_, lambda, 0, c);
    add_trace_t(0, 1, phi, -tau_qu_p_, u, c);
    add_trace_t(0, 2, phi, -1., s, c);
    add_face_mass(0, 2, phi, tau_su_p_, lambda, 0, c);
    add_trace_t(0, 2, phi, -tau_su_p_, u, c);

    add_trace_t(1, 0, phi, 1., p, c);
    add_face_mass(1, 0, phi, tau_pu_m_, lambda, 0, c);
    add_trace_t(1, 0, phi, -tau_pu_m_, u, c);
    add_face_mass(1, 0, phi, tau_pq_m_, lambda, 1, c);
    add_trace_t(1, 0, phi, -tau_pq_m_, q, c);
    add_face_mass(1, 1, phi, 1., lambda, 1, c);
    add_face_mass(1, 2, phi, 1., lambda, 2, c);

    add_trace_t(2, 0, phi, -1., r, c);
    add_face_mass(2, 0, phi, tau_ru_, lambda, 0, c);
    add_trace_t(2, 0, phi, -tau_ru_, u, c);
    add_trace_t(3, 0, phi, 1., r, c);
    add_face_mass(3, 0, phi, tau_ru_, lambda, 0, c);
    add_trace_t(3, 0, phi, -tau_ru_, u, c);
  }

  // -----------------------------------------------------------------------------------------------
  // Nonlinear terms.
  // -----------------------------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   Nonlinear terms and their derivatives at a local solution and trace.
   *
   * g_nl is the nonlinear part of the local residual, -(u^2/2, d_x v) + <f^, n_x v>, and phi_nl
   * the nonlinear part of the transmission condition for u^, <f^, n_x mu>, on the faces 0 and 1.
   ************************************************************************************************/
  struct Nonlinear
  {
    BulkVec g;
    SmallSquareMat<n_sh, real_t> g_u;
    std::array<SmallMat<n_sh, n1, real_t>, 2> g_l;  // derivative by u^ of the faces 0, 1
    std::array<SmallVec<n1, real_t>, 2> phi;
    std::array<SmallMat<n1, n_sh, real_t>, 2> phi_u;
    std::array<SmallSquareMat<n1, real_t>, 2> phi_l;
  };
  void nonlinear(const Cell& c,
                 const BulkVec& u,
                 const TraceVec& lambda,
                 Nonlinear& nl,
                 const bool derivatives) const
  {
    nl.g = BulkVec(0.);
    if (derivatives)
      nl.g_u = SmallSquareMat<n_sh, real_t>(0.);

    // Volume term -(u^2 / 2, d_x v) = -hy sum w_q w_r phi_i'(x_q) phi_j(y_r) u(x_q, y_r)^2 / 2.
    std::array<std::array<real_t, nq>, nq> u_q;  // u_q[q][r] = u(x_q, y_r)
    {
      std::array<std::array<real_t, n1>, nq> tmp;  // tmp[q][j] = sum_i phi_i(x_q) u_ij
      for (unsigned int q = 0; q < nq; ++q)
        for (unsigned int j = 0; j < n1; ++j)
        {
          real_t sum = 0.;
          for (unsigned int i = 0; i < n1; ++i)
            sum += val_q_[q][i] * u[i + n1 * j];
          tmp[q][j] = sum;
        }
      for (unsigned int q = 0; q < nq; ++q)
        for (unsigned int r = 0; r < nq; ++r)
        {
          real_t sum = 0.;
          for (unsigned int j = 0; j < n1; ++j)
            sum += val_q_[r][j] * tmp[q][j];
          u_q[q][r] = sum;
        }
    }
    for (unsigned int q = 0; q < nq; ++q)
      for (unsigned int r = 0; r < nq; ++r)
      {
        const real_t weight = -c.hy * wgt_q_[q] * wgt_q_[r];
        const real_t value = weight * 0.5 * u_q[q][r] * u_q[q][r];
        for (unsigned int j = 0; j < n1; ++j)
          for (unsigned int i = 0; i < n1; ++i)
            nl.g[i + n1 * j] += value * der_q_[q][i] * val_q_[r][j];
      }
    if (derivatives)
    {
      // g_u(ij, kl) = -hy sum_r w_r phi_j(y_r) phi_l(y_r) B_r(i, k),
      // B_r(i, k) = sum_q w_q phi_i'(x_q) phi_k(x_q) u(x_q, y_r)
      for (unsigned int r = 0; r < nq; ++r)
      {
        std::array<std::array<real_t, n1>, n1> b;
        for (unsigned int i = 0; i < n1; ++i)
          for (unsigned int k = 0; k < n1; ++k)
          {
            real_t sum = 0.;
            for (unsigned int q = 0; q < nq; ++q)
              sum += wgt_q_[q] * der_q_[q][i] * val_q_[q][k] * u_q[q][r];
            b[i][k] = sum;
          }
        const real_t weight = -c.hy * wgt_q_[r];
        for (unsigned int l = 0; l < n1; ++l)
          for (unsigned int k = 0; k < n1; ++k)
            for (unsigned int j = 0; j < n1; ++j)
            {
              const real_t factor = weight * val_q_[r][j] * val_q_[r][l];
              for (unsigned int i = 0; i < n1; ++i)
                nl.g_u(i + n1 * j, k + n1 * l) += factor * b[i][k];
            }
      }
    }

    // Faces 0 and 1: <f^, n_x v> with f^ = (u^2 + u^ u + u^2) / 6 - tau_f0 (u^ - u) n_x.
    for (unsigned int face = 0; face < 2; ++face)
    {
      const real_t n_x = face == 0 ? -1. : 1.;
      const auto& e = end_[face];
      nl.phi[face] = SmallVec<n1, real_t>(0.);
      if (derivatives)
      {
        nl.g_l[face] = SmallMat<n_sh, n1, real_t>(0.);
        nl.phi_u[face] = SmallMat<n1, n_sh, real_t>(0.);
        nl.phi_l[face] = SmallSquareMat<n1, real_t>(0.);
      }
      // trace of u on the face, as polynomial in y: tr[j] = sum_i e_i u_ij
      std::array<real_t, n1> tr;
      for (unsigned int j = 0; j < n1; ++j)
      {
        real_t sum = 0.;
        for (unsigned int i = 0; i < n1; ++i)
          sum += e[i] * u[i + n1 * j];
        tr[j] = sum;
      }
      for (unsigned int r = 0; r < nq; ++r)
      {
        real_t uh = 0., ut = 0.;
        for (unsigned int m = 0; m < n1; ++m)
        {
          uh += val_q_[r][m] * lambda[off(face, 0) + m];
          ut += val_q_[r][m] * tr[m];
        }
        const real_t flux = (uh * uh + uh * ut + ut * ut) / 6. - tau_f0_ * n_x * (uh - ut);
        const real_t weight = n_x * c.hy * wgt_q_[r];
        for (unsigned int m = 0; m < n1; ++m)
        {
          nl.phi[face][m] += weight * flux * val_q_[r][m];
          for (unsigned int i = 0; i < n1; ++i)
            nl.g[i + n1 * m] += weight * flux * e[i] * val_q_[r][m];
        }
        if (!derivatives)
          continue;
        const real_t d_uh = (2. * uh + ut) / 6. - tau_f0_ * n_x;
        const real_t d_ut = (uh + 2. * ut) / 6. + tau_f0_ * n_x;
        for (unsigned int l = 0; l < n1; ++l)
          for (unsigned int k = 0; k < n1; ++k)
          {
            const real_t v_kl = e[k] * val_q_[r][l];  // trial bulk function on the face
            for (unsigned int j = 0; j < n1; ++j)
              for (unsigned int i = 0; i < n1; ++i)
                nl.g_u(i + n1 * j, k + n1 * l) += weight * d_ut * e[i] * val_q_[r][j] * v_kl;
            for (unsigned int m = 0; m < n1; ++m)
              nl.phi_u[face](m, k + n1 * l) += weight * d_ut * val_q_[r][m] * v_kl;
          }
        for (unsigned int mm = 0; mm < n1; ++mm)
        {
          for (unsigned int j = 0; j < n1; ++j)
            for (unsigned int i = 0; i < n1; ++i)
              nl.g_l[face](i + n1 * j, mm) += weight * d_uh * e[i] * val_q_[r][j] * val_q_[r][mm];
          for (unsigned int m = 0; m < n1; ++m)
            nl.phi_l[face](m, mm) += weight * d_uh * val_q_[r][m] * val_q_[r][mm];
        }
      }
    }
  }

  // -----------------------------------------------------------------------------------------------
  // Local solve.
  // -----------------------------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   Everything needed by the local solve and the condensation of a hyperedge.
   ************************************************************************************************/
  struct Local
  {
    Cell c;
    std::array<bool, n_loc> fixed;
    TraceVec prescribed_values, lambda;  // lambda with prescribed components inserted
    SmallSquareMat<n_sh, real_t> k_uu;   // linear part of dG / du
    TraceMat<n_sh> phi_uu;               // linear part of dPhi / du
    BulkVec g_l;                         // linear part of G from lambda
    TraceVec phi_l;                      // linear part of Phi from lambda
    BulkVec u;
    Nonlinear nl;
    SmallSquareMat<n_sh, real_t> jac_lu;  // LU factors of dG / du at u
    std::array<int, n_sh> ipiv;
  };
  /*!***********************************************************************************************
   * \brief   Solve the local nonlinear problem for the trace lambda (Newton's method).
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT>
  void solve_local(const dofsT& lambda_values,
                   hyEdgeT& hyper_edge,
                   const real_t time,
                   Local& loc) const
  {
    loc.c = cell(hyper_edge);
    prescribed(loc.c, time, loc.fixed, loc.prescribed_values);
    for (unsigned int face = 0; face < 4; ++face)
      for (unsigned int d = 0; d < n_node; ++d)
      {
        const unsigned int index = face * n_node + d;
        loc.lambda[index] =
          loc.fixed[index] ? loc.prescribed_values[index] : (real_t)lambda_values[face][d];
      }

    {
      BulkMat<n_sh> identity(0.);
      for (unsigned int a = 0; a < n_sh; ++a)
        identity(a, a) = 1.;
      linear_part<n_sh>(loc.c, identity, TraceMat<n_sh>(0.), loc.k_uu, loc.phi_uu);
      BulkMat<1> g_l;
      TraceMat<1> phi_l;
      linear_part<1>(loc.c, BulkMat<1>(0.), loc.lambda, g_l, phi_l);
      loc.g_l = g_l;
      loc.phi_l = phi_l;
    }

    const real_t mass = loc.c.area / delta_;
    const BulkVec& u_old = hyper_edge.data.u_old;
    loc.u = hyper_edge.data.u;
    constexpr unsigned int max_iterations = 50;
    for (unsigned int iteration = 0;; ++iteration)
    {
      nonlinear(loc.c, loc.u, loc.lambda, loc.nl, true);
      BulkVec residual = loc.g_l + loc.k_uu * loc.u + loc.nl.g;
      for (unsigned int a = 0; a < n_sh; ++a)
        residual[a] += mass * (loc.u[a] - u_old[a]);
      loc.jac_lu = loc.k_uu + loc.nl.g_u;
      for (unsigned int a = 0; a < n_sh; ++a)
        loc.jac_lu(a, a) += mass;
      LU::factorize<n_sh>(loc.jac_lu.data(), loc.ipiv);

      real_t norm_u = 0., norm_step = 0.;
      for (unsigned int a = 0; a < n_sh; ++a)
        norm_u = std::max(norm_u, std::abs(loc.u[a]));
      LU::solve_factored<n_sh, 1>(loc.jac_lu.data(), loc.ipiv, residual.data());
      for (unsigned int a = 0; a < n_sh; ++a)
        norm_step = std::max(norm_step, std::abs(residual[a]));
      if (!(norm_step == norm_step))
        throw std::runtime_error("ZakharovKuznetsov: the local Newton iteration produced NaN.");
      // Newton converges quadratically: a step below 1e-9 leaves an error of about 1e-18.
      // Below 1e-15 (relative), the step is not applied, and u, the nonlinear terms and the
      // factors of the Jacobian belong to the same point.
      if (norm_step <= 1e-15 * (1. + norm_u))
        break;
      loc.u -= residual;
      if (norm_step <= 1e-9 * (1. + norm_u))
      {
        nonlinear(loc.c, loc.u, loc.lambda, loc.nl, true);
        loc.jac_lu = loc.k_uu + loc.nl.g_u;
        for (unsigned int a = 0; a < n_sh; ++a)
          loc.jac_lu(a, a) += mass;
        LU::factorize<n_sh>(loc.jac_lu.data(), loc.ipiv);
        break;
      }
      if (iteration + 1 == max_iterations)
      {
        std::stringstream msg;
        msg << "ZakharovKuznetsov: the local Newton iteration did not converge (last step "
            << norm_step << ", |u| = " << norm_u << ").";
        throw std::runtime_error(msg.str());
      }
    }
  }
  /*!***********************************************************************************************
   * \brief   Flux residual Phi at the local solution, with the rows of prescribed components.
   ************************************************************************************************/
  template <typename dofsT>
  void flux_residual(const Local& loc, const dofsT& lambda_values, dofsT& residual) const
  {
    TraceVec phi = loc.phi_l + loc.phi_uu * loc.u;
    for (unsigned int face = 0; face < 2; ++face)
      for (unsigned int m = 0; m < n1; ++m)
        phi[off(face, 0) + m] += loc.nl.phi[face][m];
    for (unsigned int face = 0; face < 4; ++face)
      for (unsigned int d = 0; d < n_node; ++d)
      {
        const unsigned int index = face * n_node + d;
        residual[face][d] = loc.fixed[index]
                              ? loc.c.face_length(face) *
                                  ((real_t)lambda_values[face][d] - loc.prescribed_values[index])
                              : phi[index];
      }
  }

 public:
  // -----------------------------------------------------------------------------------------------
  // Interface of GlobalLoop::Nonlinear.
  // -----------------------------------------------------------------------------------------------

  /*!***********************************************************************************************
   * \brief   Flux residual of the local trace (transmission conditions), after the local solve.
   *
   * The local solution is stored in the hyperedge data (state slot 0); it is the starting point
   * of the next local Newton iteration.
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT>
  void residual(const dofsT& lambda_values,
                dofsT& residual,
                hyEdgeT& hyper_edge,
                const real_t time) const
  {
    Local loc;
    solve_local(lambda_values, hyper_edge, time, loc);
    flux_residual(loc, lambda_values, residual);
    hyper_edge.data.u = loc.u;
  }
  /*!***********************************************************************************************
   * \brief   Flux residual and its derivative by the local trace (column major, n_loc x n_loc).
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT, typename value_t>
  void linearize(const dofsT& lambda_values,
                 dofsT& residual,
                 value_t* jacobian,
                 hyEdgeT& hyper_edge,
                 const real_t time) const
  {
    Local loc;
    solve_local(lambda_values, hyper_edge, time, loc);
    flux_residual(loc, lambda_values, residual);
    hyper_edge.data.u = loc.u;

    // dG / dlambda and dPhi / dlambda (with the nonlinear terms), dPhi / du.
    BulkMat<n_loc> g_lambda;
    TraceMat<n_loc> phi_lambda;
    {
      TraceMat<n_loc> identity(0.);
      for (unsigned int l = 0; l < n_loc; ++l)
        identity(l, l) = 1.;
      linear_part<n_loc>(loc.c, BulkMat<n_loc>(0.), identity, g_lambda, phi_lambda);
    }
    TraceMat<n_sh> phi_u = loc.phi_uu;
    for (unsigned int face = 0; face < 2; ++face)
      for (unsigned int m = 0; m < n1; ++m)
      {
        for (unsigned int a = 0; a < n_sh; ++a)
        {
          g_lambda(a, off(face, 0) + m) += loc.nl.g_l[face](a, m);
          phi_u(off(face, 0) + m, a) += loc.nl.phi_u[face](m, a);
        }
        for (unsigned int mm = 0; mm < n1; ++mm)
          phi_lambda(off(face, 0) + m, off(face, 0) + mm) += loc.nl.phi_l[face](m, mm);
      }
    // Prescribed components of lambda do not enter the local problem.
    for (unsigned int l = 0; l < n_loc; ++l)
      if (loc.fixed[l])
      {
        for (unsigned int a = 0; a < n_sh; ++a)
          g_lambda(a, l) = 0.;
        for (unsigned int row = 0; row < n_loc; ++row)
          phi_lambda(row, l) = 0.;
      }
    // Implicit function theorem: du / dlambda = -(dG / du)^-1 dG / dlambda.
    LU::solve_factored<n_sh, n_loc>(loc.jac_lu.data(), loc.ipiv, g_lambda.data());
    const TraceMat<n_loc> condensed = phi_lambda - phi_u * g_lambda;
    for (unsigned int col = 0; col < n_loc; ++col)
      for (unsigned int row = 0; row < n_loc; ++row)
        jacobian[col * n_loc + row] = loc.fixed[row]
                                        ? (row == col ? loc.c.face_length(row / n_node) : 0.)
                                        : condensed(row, col);
  }
  /*!***********************************************************************************************
   * \brief   Solve the local problem for the trace and store the local solution (slot 0).
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT>
  void set_data(const dofsT& lambda_values, hyEdgeT& hyper_edge, const real_t time) const
  {
    Local loc;
    solve_local(lambda_values, hyper_edge, time, loc);
    hyper_edge.data.u = loc.u;
  }
  /*!***********************************************************************************************
   * \brief   Initial state (L2 projection of the initial datum) and initial guess of the traces.
   *
   * Both state slots are set to the projection of parameters::initial. The trace guess is the
   * face projection of the initial datum and of the exact derivatives (parameters::analytic_dx,
   * analytic_dy) at the given time, with the prescribed components inserted.
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT>
  void make_initial(dofsT& lambda_values, hyEdgeT& hyper_edge, const real_t time) const
  {
    const Cell c = cell(hyper_edge);
    BulkVec u(0.);
    for (unsigned int q = 0; q < nqd; ++q)
      for (unsigned int r = 0; r < nqd; ++r)
      {
        const real_t value =
          wgt_d_[q] * wgt_d_[r] * parameters::initial(c.point(pts_d_[q], pts_d_[r]), time);
        for (unsigned int j = 0; j < n1; ++j)
          for (unsigned int i = 0; i < n1; ++i)
            u[i + n1 * j] += value * val_d_[q][i] * val_d_[r][j];
      }
    hyper_edge.data.u = u;
    hyper_edge.data.u_old = u;

    std::array<bool, n_loc> fixed;
    TraceVec values;
    prescribed(c, time, fixed, values);
    for (unsigned int face = 0; face < 4; ++face)
    {
      const auto u_hat = face_projection(
        c, face, [time](const Point<2, real_t>& p) { return parameters::initial(p, time); });
      const auto q_hat = face_projection(
        c, face, [time](const Point<2, real_t>& p) { return parameters::analytic_dx(p, time); });
      const auto s_hat = face_projection(
        c, face, [time](const Point<2, real_t>& p) { return parameters::analytic_dy(p, time); });
      for (unsigned int m = 0; m < n1; ++m)
      {
        const std::array<real_t, 3> guess = {u_hat[m], q_hat[m], s_hat[m]};
        for (unsigned int comp = 0; comp < 3; ++comp)
        {
          const unsigned int index = off(face, comp) + m;
          lambda_values[face][comp * n1 + m] = fixed[index] ? values[index] : guess[comp];
        }
      }
    }
  }
  /*!***********************************************************************************************
   * \brief   Squared L2 error of the local solution (slot 0) against parameters::analytic_result.
   ************************************************************************************************/
  template <typename hyEdgeT>
  real_t error_sq(hyEdgeT& hyper_edge, const real_t time) const
  {
    const Cell c = cell(hyper_edge);
    const BulkVec& u = hyper_edge.data.u;
    real_t error = 0.;
    for (unsigned int q = 0; q < nqd; ++q)
      for (unsigned int r = 0; r < nqd; ++r)
      {
        real_t value = 0.;
        for (unsigned int j = 0; j < n1; ++j)
          for (unsigned int i = 0; i < n1; ++i)
            value += u[i + n1 * j] * val_d_[q][i] * val_d_[r][j];
        const real_t diff =
          value - parameters::analytic_result(c.point(pts_d_[q], pts_d_[r]), time);
        error += wgt_d_[q] * wgt_d_[r] * diff * diff;
      }
    return error * c.area;
  }
  /*!***********************************************************************************************
   * \brief   Squared L2 norm and integral of the local solution u (slot 0), and the squared L2
   *          norms of the HDG gradient (q, s) of u and the local trace.
   *
   * q = u_x and s = u_y are the auxiliary unknowns of the local problem for u and the trace
   * (with the prescribed components inserted). They belong to the local solution if the trace
   * is the one of the last local solve (as after set_data).
   ************************************************************************************************/
  template <typename hyEdgeT, typename dofsT>
  std::array<real_t, 4> norms(const dofsT& lambda_values,
                              hyEdgeT& hyper_edge,
                              const real_t time) const
  {
    const Cell c = cell(hyper_edge);
    const BulkVec& u = hyper_edge.data.u;
    std::array<bool, n_loc> fixed;
    TraceVec prescribed_values, lambda;
    prescribed(c, time, fixed, prescribed_values);
    for (unsigned int face = 0; face < 4; ++face)
      for (unsigned int d = 0; d < n_node; ++d)
      {
        const unsigned int index = face * n_node + d;
        lambda[index] = fixed[index] ? prescribed_values[index] : (real_t)lambda_values[face][d];
      }
    BulkVec q(0.), s(0.);
    gradient_part<1>(c, u, lambda, q, s);
    real_t u_sq = 0., q_sq = 0., s_sq = 0.;
    for (unsigned int a = 0; a < n_sh; ++a)
    {
      u_sq += u[a] * u[a];
      q_sq += q[a] * q[a];
      s_sq += s[a] * s[a];
    }
    // The basis is orthonormal on the reference square; its constant function is 1, all others
    // have zero mean.
    return {u_sq * c.area, u[0] * c.area, q_sq * c.area, s_sq * c.area};
  }
  /*!***********************************************************************************************
   * \brief   Read the state slot (0: local solution, 1: old value) of a hyperedge.
   ************************************************************************************************/
  template <typename hyEdgeT, typename value_t>
  void get_state(hyEdgeT& hyper_edge, const unsigned int slot, value_t* values) const
  {
    hy_assert(slot < n_state_slots(), "There are only two state slots.");
    const BulkVec& u = slot == 0 ? hyper_edge.data.u : hyper_edge.data.u_old;
    for (unsigned int a = 0; a < n_sh; ++a)
      values[a] = u[a];
  }
  /*!***********************************************************************************************
   * \brief   Write the state slot (0: local solution, 1: old value) of a hyperedge.
   ************************************************************************************************/
  template <typename hyEdgeT, typename value_t>
  void set_state(hyEdgeT& hyper_edge, const unsigned int slot, const value_t* values) const
  {
    hy_assert(slot < n_state_slots(), "There are only two state slots.");
    BulkVec& u = slot == 0 ? hyper_edge.data.u : hyper_edge.data.u_old;
    for (unsigned int a = 0; a < n_sh; ++a)
      u[a] = values[a];
  }
  /*!***********************************************************************************************
   * \brief   Values of the local solution (slot 0) at the tensor points of the abscissas.
   ************************************************************************************************/
  template <typename hyEdgeT, typename value_t>
  void solution_values(hyEdgeT& hyper_edge,
                       const std::vector<real_t>& abscissas,
                       value_t* values) const
  {
    const BulkVec& u = hyper_edge.data.u;
    const unsigned int n_abs = abscissas.size();
    std::vector<std::array<real_t, n1> > phi(n_abs);
    for (unsigned int p = 0; p < n_abs; ++p)
      for (unsigned int i = 0; i < n1; ++i)
        phi[p][i] = shape_t::template fct_val<real_t>(i, abscissas[p]);
    for (unsigned int py = 0; py < n_abs; ++py)
      for (unsigned int px = 0; px < n_abs; ++px)
      {
        real_t value = 0.;
        for (unsigned int j = 0; j < n1; ++j)
          for (unsigned int i = 0; i < n1; ++i)
            value += u[i + n1 * j] * phi[px][i] * phi[py][j];
        values[px + n_abs * py] = value;
      }
  }
};  // end of class ZakharovKuznetsov

}  // end of namespace LocalSolver
