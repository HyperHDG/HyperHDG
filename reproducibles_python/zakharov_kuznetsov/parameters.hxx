#pragma once

// Exact solutions of the Zakharov--Kuznetsov equation u_t + u u_x + u_xxx + u_xyy = 0 that are
// used in the numerical experiments of the manuscript
//
//   M. Dwivedi, A. Rupp: Convergence of HDG approximations for the Zakharov--Kuznetsov equation.
//
// Every struct provides the initial datum, the exact solution, and its derivatives in x and y
// (see LocalSolver::ZakharovKuznetsovParametersDefault).

#include <HyperHDG/dense_la.hxx>

#include <cmath>

namespace ZK
{
/*!*************************************************************************************************
 * \brief   Jacobi elliptic functions sn, cn, dn of argument z and parameter m in [0, 1).
 *
 * Arithmetic-geometric mean and descending Landen transformation (Abramowitz and Stegun, 16.4).
 **************************************************************************************************/
inline void jacobi_sn_cn_dn(const double z, const double m, double& sn, double& cn, double& dn)
{
  constexpr unsigned int max_steps = 32;
  double a[max_steps + 1], c[max_steps + 1];
  double b = std::sqrt(1. - m);
  a[0] = 1.;
  c[0] = std::sqrt(m);
  unsigned int n = 0;
  while (std::abs(c[n]) > 1e-17 && n < max_steps)
  {
    a[n + 1] = 0.5 * (a[n] + b);
    c[n + 1] = 0.5 * (a[n] - b);
    b = std::sqrt(a[n] * b);
    ++n;
  }
  double phi = std::ldexp(a[n] * z, (int)n), phi_previous = phi;
  for (unsigned int k = n; k > 0; --k)
  {
    phi_previous = phi;
    phi = 0.5 * (phi + std::asin(c[k] * std::sin(phi) / a[k]));
  }
  sn = std::sin(phi);
  cn = std::cos(phi);
  dn = n == 0 ? 1. : cn / std::cos(phi_previous - phi);
}
/*!*************************************************************************************************
 * \brief   Complete elliptic integral of the first kind K(m) = pi / (2 AGM(1, sqrt(1 - m))).
 **************************************************************************************************/
inline double elliptic_k(const double m)
{
  double a = 1., b = std::sqrt(1. - m);
  for (unsigned int k = 0; k < 64 && std::abs(a - b) > 1e-16 * a; ++k)
  {
    const double a_next = 0.5 * (a + b);
    b = std::sqrt(a * b);
    a = a_next;
  }
  return M_PI / (a + b);
}

/*!*************************************************************************************************
 * \brief   Example 1: periodic traveling wave u = U(x + 2y - ct), U = 45 kappa^2 cn^2(kappa xi|m).
 *
 * m = 3/4, kappa = K(m) / pi, c = 10 kappa^2. Periods 2 pi in x and pi in y, so the solution is
 * periodic on (-pi, pi)^2.
 **************************************************************************************************/
template <unsigned int space_dimT, typename param_float_t = double>
struct CnoidalWave
{
  static constexpr double m = 0.75;
  static double kappa() { return elliptic_k(m) / M_PI; }
  static double speed() { return 10. * kappa() * kappa(); }
  // U(xi) and U'(xi)
  static void profile(const double xi, double& value, double& derivative)
  {
    const double k = kappa();
    double sn, cn, dn;
    jacobi_sn_cn_dn(k * xi, m, sn, cn, dn);
    value = 45. * k * k * cn * cn;
    derivative = -90. * k * k * k * cn * sn * dn;
  }
  static double xi(const Point<space_dimT, param_float_t>& p, const param_float_t t)
  {
    return p[0] + 2. * p[1] - speed() * t;
  }
  static param_float_t analytic_result(const Point<space_dimT, param_float_t>& p,
                                       const param_float_t t = 0.)
  {
    double value, derivative;
    profile(xi(p, t), value, derivative);
    return value;
  }
  static param_float_t analytic_dx(const Point<space_dimT, param_float_t>& p,
                                   const param_float_t t = 0.)
  {
    double value, derivative;
    profile(xi(p, t), value, derivative);
    return derivative;
  }
  static param_float_t analytic_dy(const Point<space_dimT, param_float_t>& p,
                                   const param_float_t t = 0.)
  {
    return 2. * analytic_dx(p, t);
  }
  static param_float_t initial(const Point<space_dimT, param_float_t>& p,
                               const param_float_t t = 0.)
  {
    return analytic_result(p, t);
  }
};

/*!*************************************************************************************************
 * \brief   Example 2: two interacting oblique line solitons, u = 2 V(x + y, 2 (t - 1)).
 *
 * V(X, S) = 18 A / B^2 with A = 3 + 4 cosh(X - S) + cosh(2X - 8S) and B = 3 cosh((X - 7S) / 2) +
 * cosh((3X - 9S) / 2) solves the KdV equation V_S + V V_X + V_XXX = 0 (two solitons of speeds 1
 * and 4 in S). At t = 1 the solution is 18 sech^2((x + y) / 2).
 **************************************************************************************************/
template <unsigned int space_dimT, typename param_float_t = double>
struct TwoSolitons
{
  // V and V_X
  static void kdv(const double x, const double s, double& value, double& derivative)
  {
    const double a = 3. + 4. * std::cosh(x - s) + std::cosh(2. * x - 8. * s);
    const double b = 3. * std::cosh(0.5 * (x - 7. * s)) + std::cosh(0.5 * (3. * x - 9. * s));
    const double a_x = 4. * std::sinh(x - s) + 2. * std::sinh(2. * x - 8. * s);
    const double b_x = 1.5 * (std::sinh(0.5 * (x - 7. * s)) + std::sinh(0.5 * (3. * x - 9. * s)));
    value = 18. * a / (b * b);
    derivative = 18. * (a_x * b - 2. * a * b_x) / (b * b * b);
  }
  static param_float_t analytic_result(const Point<space_dimT, param_float_t>& p,
                                       const param_float_t t = 0.)
  {
    double value, derivative;
    kdv(p[0] + p[1], 2. * (t - 1.), value, derivative);
    return 2. * value;
  }
  static param_float_t analytic_dx(const Point<space_dimT, param_float_t>& p,
                                   const param_float_t t = 0.)
  {
    double value, derivative;
    kdv(p[0] + p[1], 2. * (t - 1.), value, derivative);
    return 2. * derivative;
  }
  static param_float_t analytic_dy(const Point<space_dimT, param_float_t>& p,
                                   const param_float_t t = 0.)
  {
    return analytic_dx(p, t);
  }
  static param_float_t initial(const Point<space_dimT, param_float_t>& p,
                               const param_float_t t = 0.)
  {
    return analytic_result(p, t);
  }
};

}  // end of namespace ZK
