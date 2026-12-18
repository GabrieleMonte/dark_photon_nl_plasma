#ifndef PGEN_DPDM_COULOMB_HPP
#define PGEN_DPDM_COULOMB_HPP

#include "enums.h"
#include "global.h"

#include "arch/kokkos_aliases.h"
#include "utils/error.h"
#include "utils/numeric.h"

#include "framework/containers/particles.h"

/*
  Takizuka-Abe binary Coulomb collisions, relativistic (Perez) form.

  WHY THE CENTRE-OF-MOMENTUM FORMULATION.  The measurement this exists to serve
  is an energy budget at the 1e-6 level (DPDM_COLLISIONS.md section 2), so an
  operator that conserves energy only on average -- a Langevin/Fokker-Planck
  form -- would swamp the signal.  Scattering in the COM frame makes
  conservation EXACT to round-off rather than statistical: the boost is exact,
  and rotating the COM momentum direction leaves |p*| and therefore both COM
  energies untouched.  Momentum and energy then come back conserved by
  construction, not by cancellation.

  WHY IT NEEDS 3V.  In 1V an elastic collision between identical particles has
  only the identity and the velocity swap as solutions, which for
  indistinguishable particles are the same state -- e-e and i-i collisions are
  kinematically trivial (section 1).  Run with setup.one_v = false.

  Note this gives isotropization in 1D3V WITHOUT needing 2D: collisions scatter
  into uy,uz, which are otherwise constants of the motion in a 1D electrostatic
  run.  That is a cheaper route to the question section 4.5 poses than the 2D
  Weibel run, though it is a different mechanism reaching the same consequence.

  !! NORMALISATION IS NOT YET CALIBRATED.  `coeff` below is derived from an
  analytic first guess.  It MUST be fixed by the relaxation test (section 6,
  Gate 1) before any physics run: load a two-temperature f, run undriven, fit
  the relaxation rate, and compare against the requested nu_norm.  Until that
  is done the operator has the right STRUCTURE and an unverified SCALE.
*/

namespace user {
  using namespace ntt;

  // Lorentz boost of a four-velocity (g, u) by frame velocity v (gamma = gc).
  Inline void boost_u(real_t u[3], real_t& g, const real_t v[3], real_t gc) {
    const real_t vu = v[0] * u[0] + v[1] * u[1] + v[2] * u[2];
    const real_t v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const real_t f  = (v2 > static_cast<real_t>(1e-30))
                        ? ((gc - ONE) * vu / v2 - gc * g)
                        : (-gc * g);
    u[0] += f * v[0];
    u[1] += f * v[1];
    u[2] += f * v[2];
    g     = gc * (g - vu);
  }

  /*
    Per-cell pairwise scattering for ONE pair of species (possibly the same).

    Particles must already be spatially sorted, and `offs`/`cnt` must describe
    the ALIVE prefix only -- dead particles keep whatever i1 they had and are
    merely permuted to the end (src/global/utils/sorting.h:116), so a scan that
    ignores `tag` silently pairs particles from unrelated cells.
  */
  template <Dimension D, Coord::type C>
  struct Collide_kernel {
    array_t<real_t*>  ux1_a, ux2_a, ux3_a;
    array_t<real_t*>  ux1_b, ux2_b, ux3_b;
    array_t<npart_t*> off_a, cnt_a, off_b, cnt_b;
    array_t<npart_t*> perm_a, perm_b;
    random_number_pool_t pool;
    const real_t      ma, mb, coeff, dt;
    const bool        same;

    Collide_kernel(Particles<D, C>& spa, Particles<D, C>& spb,
                   const array_t<npart_t*>& off_a, const array_t<npart_t*>& cnt_a,
                   const array_t<npart_t*>& off_b, const array_t<npart_t*>& cnt_b,
                   const array_t<npart_t*>& perm_a, const array_t<npart_t*>& perm_b,
                   const random_number_pool_t& pool,
                   real_t ma, real_t mb, real_t coeff, real_t dt, bool same)
      : ux1_a { spa.ux1 }, ux2_a { spa.ux2 }, ux3_a { spa.ux3 }
      , ux1_b { spb.ux1 }, ux2_b { spb.ux2 }, ux3_b { spb.ux3 }
      , off_a { off_a }, cnt_a { cnt_a }, off_b { off_b }, cnt_b { cnt_b }
      , perm_a { perm_a }, perm_b { perm_b }, pool { pool }
      , ma { ma }, mb { mb }, coeff { coeff }, dt { dt }, same { same } {}

    // One binary collision. EXACTLY conserves total momentum and energy.
    Inline void scatter(npart_t ia, npart_t ib, real_t dtau,
                        random_generator_t& gen) const {
      real_t ua[3] { ux1_a(ia), ux2_a(ia), ux3_a(ia) };
      real_t ub[3] { ux1_b(ib), ux2_b(ib), ux3_b(ib) };
      real_t ga = math::sqrt(ONE + ua[0]*ua[0] + ua[1]*ua[1] + ua[2]*ua[2]);
      real_t gb = math::sqrt(ONE + ub[0]*ub[0] + ub[1]*ub[1] + ub[2]*ub[2]);

      // relative speed in the lab frame, for the scattering strength
      real_t dv[3];
      for (auto d { 0 }; d < 3; ++d) {
        dv[d] = ua[d] / ga - ub[d] / gb;
      }
      const real_t urel = math::sqrt(dv[0]*dv[0] + dv[1]*dv[1] + dv[2]*dv[2]);
      if (urel < static_cast<real_t>(1e-12)) {
        return;                       // co-moving pair: no deflection
      }

      // --- to the centre-of-momentum frame -------------------------------
      const real_t Etot = ma * ga + mb * gb;
      real_t vc[3];
      for (auto d { 0 }; d < 3; ++d) {
        vc[d] = (ma * ua[d] + mb * ub[d]) / Etot;
      }
      const real_t vc2 = vc[0]*vc[0] + vc[1]*vc[1] + vc[2]*vc[2];
      if (vc2 >= ONE) {
        return;                       // numerically degenerate; skip
      }
      const real_t gc = ONE / math::sqrt(ONE - vc2);
      boost_u(ua, ga, vc, gc);
      boost_u(ub, gb, vc, gc);

      // in COM, p_a* = -p_b*; rotate the direction of p_a*
      const real_t pa = ma * math::sqrt(ua[0]*ua[0] + ua[1]*ua[1] + ua[2]*ua[2]);
      if (pa < static_cast<real_t>(1e-30)) {
        return;
      }
      real_t n[3] { ma * ua[0] / pa, ma * ua[1] / pa, ma * ua[2] / pa };

      // --- scattering angle ----------------------------------------------
      // s = <1 - cos(theta)>.  Weak-scattering sampler (Perez et al. 2012):
      // cos(theta) = 1 + s*ln(U) reproduces <1-cos> = s for s << 1, which is
      // our regime (nu*dt ~ 1e-4).
      const real_t mu = ma * mb / (ma + mb);
      real_t s = coeff * dtau / (mu * mu * urel * urel * urel);
      if (s > static_cast<real_t>(0.1)) {
        s = static_cast<real_t>(0.1);  // sampler validity; see Gate 1
      }
      real_t U = Random<real_t>(gen);
      if (U < static_cast<real_t>(1e-30)) {
        U = static_cast<real_t>(1e-30);
      }
      real_t cth = ONE + s * math::log(U);
      if (cth < -ONE) { cth = -ONE; }
      if (cth > ONE)  { cth = ONE; }
      const real_t sth = math::sqrt((ONE - cth) * (ONE + cth));
      const real_t phi = static_cast<real_t>(constant::TWO_PI) * Random<real_t>(gen);

      // orthonormal basis perpendicular to n
      real_t e1[3];
      if (math::abs(n[0]) < static_cast<real_t>(0.9)) {
        e1[0] = ONE - n[0]*n[0]; e1[1] = -n[0]*n[1]; e1[2] = -n[0]*n[2];
      } else {
        e1[0] = -n[1]*n[0]; e1[1] = ONE - n[1]*n[1]; e1[2] = -n[1]*n[2];
      }
      const real_t e1n = math::sqrt(e1[0]*e1[0] + e1[1]*e1[1] + e1[2]*e1[2]);
      for (auto d { 0 }; d < 3; ++d) { e1[d] /= e1n; }
      const real_t e2[3] { n[1]*e1[2] - n[2]*e1[1],
                           n[2]*e1[0] - n[0]*e1[2],
                           n[0]*e1[1] - n[1]*e1[0] };

      real_t nn[3];
      for (auto d { 0 }; d < 3; ++d) {
        nn[d] = cth * n[d] + sth * (math::cos(phi) * e1[d] + math::sin(phi) * e2[d]);
      }

      // |p*| unchanged => both COM energies unchanged => energy conserved
      for (auto d { 0 }; d < 3; ++d) {
        ua[d] =  (pa / ma) * nn[d];
        ub[d] = -(pa / mb) * nn[d];
      }
      ga = math::sqrt(ONE + ua[0]*ua[0] + ua[1]*ua[1] + ua[2]*ua[2]);
      gb = math::sqrt(ONE + ub[0]*ub[0] + ub[1]*ub[1] + ub[2]*ub[2]);

      // --- back to the lab ------------------------------------------------
      const real_t mvc[3] { -vc[0], -vc[1], -vc[2] };
      boost_u(ua, ga, mvc, gc);
      boost_u(ub, gb, mvc, gc);

      ux1_a(ia) = ua[0]; ux2_a(ia) = ua[1]; ux3_a(ia) = ua[2];
      ux1_b(ib) = ub[0]; ux2_b(ib) = ub[1]; ux3_b(ib) = ub[2];
    }

    Inline void operator()(ncells_t c) const {
      const auto na = cnt_a(c);
      const auto nb = cnt_b(c);
      if (same) {
        if (na < 2u) { return; }
      } else if (na < 1u or nb < 1u) {
        return;
      }
      auto       gen = pool.get_state();
      const auto la  = off_a(c);

      // Fisher-Yates within this cell's slice. Cells own disjoint slices, so
      // this is safe in parallel.
      for (npart_t k = na; k > 1u; --k) {
        const auto j   = static_cast<npart_t>(Random<real_t>(gen) * (real_t)k);
        const auto tmp = perm_a(la + k - 1u);
        perm_a(la + k - 1u) = perm_a(la + j);
        perm_a(la + j)      = tmp;
      }

      if (same) {
        npart_t start = 0u;
        if (na % 2u == 1u) {
          // Takizuka-Abe's odd-count trick: the first three form three pairs,
          // each at half the step, which preserves the pair rate on average.
          scatter(perm_a(la+0u), perm_a(la+1u), HALF * dt, gen);
          scatter(perm_a(la+1u), perm_a(la+2u), HALF * dt, gen);
          scatter(perm_a(la+2u), perm_a(la+0u), HALF * dt, gen);
          start = 3u;
        }
        for (npart_t k = start; k + 1u < na; k += 2u) {
          scatter(perm_a(la + k), perm_a(la + k + 1u), dt, gen);
        }
      } else {
        const auto lb = off_b(c);
        for (npart_t k = nb; k > 1u; --k) {
          const auto j   = static_cast<npart_t>(Random<real_t>(gen) * (real_t)k);
          const auto tmp = perm_b(lb + k - 1u);
          perm_b(lb + k - 1u) = perm_b(lb + j);
          perm_b(lb + j)      = tmp;
        }
        // unequal counts: cycle the shorter list, which is the standard
        // Takizuka-Abe prescription for inter-species pairing
        const auto np = (na > nb) ? na : nb;
        for (npart_t k = 0u; k < np; ++k) {
          scatter(perm_a(la + (k % na)), perm_b(lb + (k % nb)), dt, gen);
        }
      }
      pool.free_state(gen);
    }
  };

  /*
    Count ALIVE particles per cell for a spatially sorted species, and record
    each particle's slot. Keying on tag is not optional: RemoveDead runs only on
    clearing_interval (metadomain_sort.cpp:21), so between clearings the array
    carries dead particles that keep whatever i1 they last had.
  */
  template <Dimension D, Coord::type C>
  struct CellCount_kernel {
    array_t<int*>     i1;
    array_t<short*>   tag;
    array_t<npart_t*> cnt;
    const ncells_t    ncell;

    CellCount_kernel(Particles<D, C>& sp, const array_t<npart_t*>& cnt,
                     ncells_t ncell)
      : i1 { sp.i1 }, tag { sp.tag }, cnt { cnt }, ncell { ncell } {}

    Inline void operator()(npart_t p) const {
      if (tag(p) != ParticleTag::alive) {
        return;
      }
      const auto c = static_cast<ncells_t>(i1(p));
      if (c < ncell) {
        Kokkos::atomic_fetch_add(&cnt(c), 1u);
      }
    }
  };

  // Fill perm with the alive particle indices, grouped by cell.
  template <Dimension D, Coord::type C>
  struct CellFill_kernel {
    array_t<int*>     i1;
    array_t<short*>   tag;
    array_t<npart_t*> off, fill, perm;
    const ncells_t    ncell;

    CellFill_kernel(Particles<D, C>& sp, const array_t<npart_t*>& off,
                    const array_t<npart_t*>& fill,
                    const array_t<npart_t*>& perm, ncells_t ncell)
      : i1 { sp.i1 }, tag { sp.tag }, off { off }, fill { fill }
      , perm { perm }, ncell { ncell } {}

    Inline void operator()(npart_t p) const {
      if (tag(p) != ParticleTag::alive) {
        return;
      }
      const auto c = static_cast<ncells_t>(i1(p));
      if (c < ncell) {
        const auto k = Kokkos::atomic_fetch_add(&fill(c), 1u);
        perm(off(c) + k) = p;
      }
    }
  };

} // namespace user

#endif // PGEN_DPDM_COULOMB_HPP
