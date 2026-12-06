/**
 * implementation of the eckold-sobolev algo
 *
 * @author Tobias Weber <tobias.weber@tum.de>
 * @date feb-2015
 * @license GPLv2
 *
 * @desc for algorithm: [eck14] G. Eckold and O. Sobolev, NIM A 752, pp. 54-64 (2014), doi: 10.1016/j.nima.2014.03.019
 * @desc for alternate R0 normalisation: [mit84] P. W. Mitchell, R. A. Cowley and S. A. Higgins, Acta Cryst. Sec A, 40(2), 152-160 (1984), doi: 10.1107/S0108767384000325
 * @desc for vertical scattering modification: [eck20] G. Eckold, personal communication, 2020.
 *
 * ----------------------------------------------------------------------------
 * Takin (inelastic neutron scattering software package)
 * Copyright (C) 2017-2023  Tobias WEBER (Institut Laue-Langevin (ILL),
 *                          Grenoble, France).
 * Copyright (C) 2013-2017  Tobias WEBER (Technische Universitaet Muenchen
 *                          (TUM), Garching, Germany).
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; version 2 of the License.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 * ----------------------------------------------------------------------------
 */

#include "eck.h"
#include "../ellipse.h"

#include "tlibs/math/linalg.h"
#include "tlibs/math/math.h"

#include <tuple>
#include <future>
#include <string>
#include <iostream>


typedef t_real_reso t_real;
typedef ublas::matrix<t_real> t_mat;
typedef ublas::vector<t_real> t_vec;

using angle = tl::t_angle_si<t_real>;
using wavenumber = tl::t_wavenumber_si<t_real>;
using energy = tl::t_energy_si<t_real>;
using length = tl::t_length_si<t_real>;
using inv_length = tl::t_length_inverse_si<t_real>;
using volume = tl::t_volume_si<t_real>;

static const auto angs = tl::get_one_angstrom<t_real>();
static const auto cm = tl::get_one_centimeter<t_real>();
static const auto rads = tl::get_one_radian<t_real>();
static const auto meV = tl::get_one_meV<t_real>();
static const t_real zero = t_real(0);
static const t_real one = t_real(1);
static const t_real half = t_real(0.5);
static const t_real two = t_real(2);
static const t_real pi = tl::get_pi<t_real>();
static const t_real twopi = two * tl::get_pi<t_real>();
static const t_real fwhm2sig = tl::get_FWHM2SIGMA<t_real>();


enum EckQE : std::size_t
{
	ECK_Q_X = 0, ECK_Q_Y, ECK_Q_Z,
	ECK_OM, ECK_K_Y, ECK_K_Z,

	ECK_NUM_QE
};


enum EckKiKfIdx : std::size_t
{
	ECK_KI_X = 0, ECK_KI_Y, ECK_KI_Z,
	ECK_KF_X, ECK_KF_Y, ECK_KF_Z,

	ECK_NUM_KIKF
};


static std::tuple<t_mat, t_vec, t_real, t_real, t_real>
get_mono_vals(const length& src_w, const length& src_h,
	const length& mono_w, const length& mono_h, const length& mono_thick,
	const length& dist_vsrc_mono, const length& dist_hsrc_mono,
	const length& dist_mono_sample,
	const wavenumber& ki, const angle& thetam,
	const angle& coll_h_pre_mono, const angle& coll_h_pre_sample,
	const angle& coll_v_pre_mono, const angle& coll_v_pre_sample,
	const angle& mono_mosaic, const angle& mono_mosaic_v,
	const inv_length& inv_mono_curvh, const inv_length& inv_mono_curvv,
	const length& pos_y, const length& pos_z,
	t_real dRefl)
{
	const t_real s_th_m = units::abs(units::sin(thetam));
	const t_real t_th_m = units::tan(thetam);

	// A matrix: formula 26 in [eck14]
	t_mat A = ublas::identity_matrix<t_real>(3);
	{
		const auto A_t0 = one / mono_mosaic;
		const auto A_tx = inv_mono_curvh*dist_mono_sample / s_th_m;
		const auto A_t1 = A_t0*A_tx;

		A(0, 0) = half / (ki*angs*ki*angs) * t_th_m*t_th_m *
		(
/*a*/		+ units::pow<2>(two/coll_h_pre_mono) *rads*rads
/*b*/		+ units::pow<2>(two*dist_hsrc_mono/src_w)
/*c*/		+ A_t0*A_t0 * rads*rads
		);
		A(0, 1) = A(1, 0) = half / (ki*angs*ki*angs) * t_th_m *
		(
/*w*/		+ two*tl::my_units_pow2(one/coll_h_pre_mono) *rads*rads
/*x*/		+ two*dist_hsrc_mono*(dist_hsrc_mono-dist_mono_sample)/(src_w*src_w)
/*y*/		+ A_t0*A_t0 * rads*rads
/*z*/		- A_t0*A_t1 * rads*rads
		);
		A(1, 1) = half / (ki*angs*ki*angs) *
		(
/*1*/		+ units::pow<2>(one/coll_h_pre_mono) *rads*rads
/*2*/		+ units::pow<2>(one/coll_h_pre_sample) *rads*rads
/*3*/		+ units::pow<2>((dist_hsrc_mono-dist_mono_sample)/src_w)
/*4*/		+ units::pow<2>(dist_mono_sample/(mono_w*s_th_m))

/*5*/		+ A_t0*A_t0 * rads*rads
/*6*/		- two*A_t0*A_t1 * rads*rads
/*7*/		+ A_t1*A_t1 * rads*rads
		);
	}

	// Av matrix: formula 38 in [eck14]
	// some typos in paper leading to the (false) result of a better Qz resolution when focusing
	// => trying to match terms in Av with corresponding terms in A
	// corresponding pre-mono terms commented out in Av, as they are not considered there
	t_mat Av(2, 2);
	{
		const auto Av_t0 = half / (mono_mosaic_v*s_th_m);
		const auto Av_t1 = inv_mono_curvv*dist_mono_sample / mono_mosaic_v;

		Av(0, 0) = half / (ki*angs*ki*angs) *
		(
/*1*/	//	+ units::pow<2>(one / coll_v_pre_mono) *rads*rads	// missing in paper?
/*2*/		+ units::pow<2>(one / coll_v_pre_sample) *rads*rads
/*~3*/		+ units::pow<2>(dist_mono_sample / src_h)
/*4*/		+ units::pow<2>(dist_mono_sample / mono_h)

/*5*/		+ Av_t0*Av_t0 * rads*rads
/*6*/		- two*Av_t0*Av_t1 * rads*rads     // typo in paper?
/*7*/		+ Av_t1*Av_t1 * rads*rads               // missing in paper?
		);
		Av(0, 1) = Av(1, 0) = half / (ki*angs*ki*angs) *
		(
/*w*/	//	- units::pow<2>(one/coll_v_pre_mono) *rads*rads   // missing in paper?
/*~x*/		+ dist_vsrc_mono*dist_mono_sample/(src_h*src_h)
/*y*/		- Av_t0*Av_t0 * rads*rads
/*z*/		+ Av_t0*Av_t1 * rads*rads
		);
		Av(1, 1) = half / (ki*angs*ki*angs) *
		(
/*a*/		+ units::pow<2>(one / coll_v_pre_mono) *rads*rads
/*b*/		+ units::pow<2>(dist_vsrc_mono/src_h)
/*c*/		+ Av_t0*Av_t0 *rads*rads
		);
	}

	// B vector: formula 27 in [eck14]
	t_vec B(3);
	{
		const auto B_t0 = inv_mono_curvh / (mono_mosaic*mono_mosaic*s_th_m);

		B(0) = pos_y / (ki*angs) * t_th_m *
		(
/*i*/		+ two*dist_hsrc_mono / (src_w*src_w)
/*j*/		+ B_t0 *rads*rads
		);
		B(1) = pos_y / (ki*angs) *
		(
/*r*/		- dist_mono_sample / (units::pow<2>(mono_w*s_th_m))
/*s*/		+ B_t0 * rads*rads
/*t*/		- B_t0 * rads*rads * inv_mono_curvh*dist_mono_sample / s_th_m
/*u*/		+ (dist_hsrc_mono-dist_mono_sample) / (src_w*src_w)
		);
	}

	// Bv vector: formula 39 in [eck14]
	t_vec Bv(2);
	{
		const auto Bv_t0 = inv_mono_curvv / (mono_mosaic_v*mono_mosaic_v);

		Bv(0) = -pos_z / (ki*angs) *
		(
/*r*/		+ dist_mono_sample / (mono_h*mono_h)    // typo in paper?
/*~s*/		- half*Bv_t0 *rads*rads / s_th_m
/*~t*/		+ Bv_t0 * rads*rads * inv_mono_curvv*dist_mono_sample
/*~u*/		+ dist_mono_sample / (src_h*src_h)      // typo in paper?
		);
		Bv(1) = -pos_z / (ki*angs) *
		(
/*i*/		+ dist_vsrc_mono / (src_h*src_h)        // typo in paper?
/*j*/		+ half*Bv_t0/s_th_m * rads*rads
		);
	}


	// C scalar: formula 28 in [eck14]
	t_real C = half * pos_y*pos_y *
	(
		one / (src_w*src_w) +
		units::pow<2>(one / (mono_w*s_th_m)) +
		units::pow<2>(inv_mono_curvh/(mono_mosaic * s_th_m)) * rads*rads
	);

	// Cv scalar: formula 40 in [eck14]
	t_real Cv = half * pos_z*pos_z *
	(
		one / (src_h*src_h) +
		one / (mono_h*mono_h) +
		units::pow<2>(inv_mono_curvv/mono_mosaic_v) * rads*rads
	);


	// z components, [eck14], equ. 42
	A(2, 2) = Av(0, 0) - Av(0, 1)*Av(0, 1)/Av(1, 1);
	B[2] = Bv[0] - Bv[1]*Av(0, 1)/Av(1, 1);
	t_real D = Cv - t_real(0.25)*Bv[1]*Bv[1]/Av(1, 1);  // typo in paper? (thanks to F. Bourdarot for pointing this out)

	// [eck14], equ. 54, in the paper the sqrt factor is missing in some other equations
	t_real refl = dRefl * std::sqrt(pi / (Av(1, 1)));


	if(mono_thick > zero*angs)
	{
		t_real c_th_m = units::cos(thetam);
		t_real thick = mono_thick/angs / s_th_m;
		t_vec ws = tl::make_vec({ src_w/angs, mono_w/angs, mono_mosaic/rads });

		t_mat matD = ublas::zero_matrix<t_real>(2, 3);
		matD(0, 0) = two*dist_hsrc_mono/angs * t_th_m/ki/angs / ws[0];
		matD(0, 2) = t_th_m/ki/angs / ws[2];
		matD(1, 0) = (dist_hsrc_mono/angs - dist_mono_sample/angs) / ki/angs / ws[0];
		matD(1, 1) = -dist_mono_sample/angs / (ki*angs*s_th_m) / ws[1];
		matD(1, 2) = (one - inv_mono_curvh*angs * dist_mono_sample/angs/s_th_m) / ki/angs / ws[2];

		t_vec vecW = tl::make_vec({ one/ws[0], one/s_th_m/ws[1], inv_mono_curvh*angs/s_th_m/ws[2] });
		t_vec vecV = tl::make_vec({ 2.*s_th_m*c_th_m/ws[0], c_th_m/ws[1], inv_mono_curvh*angs*c_th_m/ws[2] });
		if(t_th_m < zero)
			vecV = -vecV;

		t_real vv = half * (ublas::inner_prod(vecV, vecV) + one / thick / thick);
		t_vec Dv = half * ublas::prod(matD, vecV);

		t_mat Avv = ublas::zero_matrix<t_real>(4, 4);
		t_vec bv = ublas::zero_vector<t_real>(4);

		tl::submatrix_copy(Avv, A, 0, 0);
		tl::subvector_copy(bv, B, 0);

		Avv(0, 3) = Avv(3, 0) = Dv[0];
		Avv(1, 3) = Avv(3, 1) = Dv[1];
		Avv(3, 3) = vv;
		bv[3] = two * ublas::inner_prod(vecV, vecW) * pos_y/angs;

		A = quadric_proj(Avv, 3);
		B = quadric_proj(bv, Avv, 3);
		C -= 0.25 * bv[3]*bv[3] / vv;

		refl /= std::sqrt(2.*vv) * thick;
	}


	return std::make_tuple(A, B, C, D, refl);
}


ResoResults calc_eck(const EckParams& eck)
{
	// if the user moved the scattering angle to the other
	// side of the scattering sense indicated by the flag
	t_real manually_changed_sense = one;
	if(eck.twotheta/rads < zero)
		manually_changed_sense = -one;

	angle twotheta = eck.twotheta * eck.dsample_sense;
	angle thetaa = eck.thetaa * eck.dana_sense;
	angle thetam = eck.thetam * eck.dmono_sense;
	angle ki_Q = eck.angle_ki_Q * eck.dsample_sense * manually_changed_sense;
	angle kf_Q = eck.angle_kf_Q * eck.dsample_sense * manually_changed_sense;
	//kf_Q = ki_Q + twotheta;


	// --------------------------------------------------------------------
	// mono/ana focus
	length mono_curvh = eck.mono_curvh, mono_curvv = eck.mono_curvv;
	length ana_curvh = eck.ana_curvh, ana_curvv = eck.ana_curvv;

	if(eck.bMonoIsOptimallyCurvedH)
		mono_curvh = tl::foc_curv(eck.dist_hsrc_mono, eck.dist_mono_sample, units::abs(two*thetam), false);
	if(eck.bMonoIsOptimallyCurvedV)
		mono_curvv = tl::foc_curv(eck.dist_vsrc_mono, eck.dist_mono_sample, units::abs(two*thetam), true);
	if(eck.bAnaIsOptimallyCurvedH)
		ana_curvh = tl::foc_curv(eck.dist_sample_ana, eck.dist_ana_det, units::abs(two*thetaa), false);
	if(eck.bAnaIsOptimallyCurvedV)
		ana_curvv = tl::foc_curv(eck.dist_sample_ana, eck.dist_ana_det, units::abs(two*thetaa), true);

	//mono_curvh *= eck.dmono_sense; mono_curvv *= eck.dmono_sense;
	//ana_curvh *= eck.dana_sense; ana_curvv *= eck.dana_sense;

	inv_length inv_mono_curvh = zero/angs, inv_mono_curvv = zero/angs;
	inv_length inv_ana_curvh = zero/angs, inv_ana_curvv = zero/angs;

	if(eck.bMonoIsCurvedH) inv_mono_curvh = one/mono_curvh;
	if(eck.bMonoIsCurvedV) inv_mono_curvv = one/mono_curvv;
	if(eck.bAnaIsCurvedH) inv_ana_curvh = one/ana_curvh;
	if(eck.bAnaIsCurvedV) inv_ana_curvv = one/ana_curvv;
	// --------------------------------------------------------------------


	angle coll_h_pre_mono = eck.coll_h_pre_mono;
	angle coll_v_pre_mono = eck.coll_v_pre_mono;

	if(eck.bGuide)
	{
		const length lam = tl::k2lam(eck.ki);

		coll_h_pre_mono = lam*(eck.guide_div_h/angs);
		coll_v_pre_mono = lam*(eck.guide_div_v/angs);
	}


	// covariance matrix of component geometries, S, [pop75], Appendices 2 and 3
	// uniform distribution variance = L^2/12, see: https://en.wikipedia.org/wiki/Continuous_uniform_distribution
	// circular distribution variance = R^2/4 = D^2/16, see: https://en.wikipedia.org/wiki/Wigner_semicircle_distribution
	// these factors are used to approximate a uniform or circular variance by a gaussian variance
	t_real var_uniform = /*fwhm2sig **/ std::sqrt(1. / 12.);
	t_real var_circular = /*fwhm2sig **/ std::sqrt(1. / 16.);
	t_real dMultSrc = eck.bSrcRect ? var_uniform : var_circular;
	t_real dMultMono = var_uniform;
	//t_real dMultSample = eck.bSampleCub ? var_uniform : var_circular;
	t_real dMultAna = var_uniform;
	t_real dMultDet = eck.bDetRect ? var_uniform : var_circular;
	//t_real dMultMonitor = eck.bMonitorRect ? var_uniform : var_circular;


	ResoResults res;

	res.Q_avg.resize(4);
	res.Q_avg[0] = eck.Q*angs;
	res.Q_avg[1] = zero;
	res.Q_avg[2] = zero;
	res.Q_avg[3] = eck.E/meV;


	// -------------------------------------------------------------------------

	// - if the instruments works in kf=const mode and the scans are counted for
	//   or normalised to monitor counts no ki^3 or kf^3 factor is needed.
	// - if the instrument works in ki=const mode the kf^3 factor is needed.
	const auto tupScFact = get_scatter_factors(eck.flags, eck.thetam, eck.ki, eck.thetaa, eck.kf);

	const t_real s_th_m = units::abs(units::sin(thetam));
	t_real dmono_refl = eck.dmono_refl * pi / (two * s_th_m) * std::get<0>(tupScFact);
	const t_real s_th_a = units::abs(units::sin(thetaa));
	t_real dana_effic = eck.dana_effic * pi / (two * s_th_a) * std::get<1>(tupScFact);
	if(eck.mono_refl_curve)
		dmono_refl *= (*eck.mono_refl_curve)(eck.ki);
	if(eck.ana_effic_curve)
		dana_effic *= (*eck.ana_effic_curve)(eck.kf);
	t_real dxsec = std::get<2>(tupScFact);
	t_real dmonitor = std::get<3>(tupScFact);


	// if no vertical mosaic is given, use the horizontal one
	angle mono_mosaic_v = eck.mono_mosaic_v;
	angle ana_mosaic_v = eck.ana_mosaic_v;
	angle sample_mosaic_v = eck.sample_mosaic_v;
	if(tl::float_equal<t_real>(mono_mosaic_v/rads, zero))
		mono_mosaic_v = eck.mono_mosaic;
	if(tl::float_equal<t_real>(ana_mosaic_v/rads, zero))
		ana_mosaic_v = eck.ana_mosaic;
	if(tl::float_equal<t_real>(sample_mosaic_v/rads, zero))
		sample_mosaic_v = eck.sample_mosaic;


	//--------------------------------------------------------------------------
	// mono part

	std::launch lpol = /*std::launch::deferred |*/ std::launch::async;
	std::future<std::tuple<t_mat, t_vec, t_real, t_real, t_real>> futMono
		= std::async(lpol, get_mono_vals,
			dMultSrc * eck.src_w, dMultSrc * eck.src_h,
			dMultMono * eck.mono_w, dMultMono * eck.mono_h, dMultMono * eck.mono_thick,
			eck.dist_vsrc_mono,  eck.dist_hsrc_mono,
			eck.dist_mono_sample,
			eck.ki, thetam,
			fwhm2sig * coll_h_pre_mono, fwhm2sig * eck.coll_h_pre_sample,
			fwhm2sig * coll_v_pre_mono, fwhm2sig * eck.coll_v_pre_sample,
			fwhm2sig * eck.mono_mosaic, fwhm2sig * mono_mosaic_v,
			inv_mono_curvh, inv_mono_curvv,
			eck.pos_y, eck.pos_z,
			dmono_refl);

	//--------------------------------------------------------------------------


	//--------------------------------------------------------------------------
	// ana part

	// equ 43 in [eck14]
	length pos_y2 =
		- eck.pos_x * units::sin(twotheta)
		+ eck.pos_y * units::cos(twotheta);
	length pos_z2 = eck.pos_z;

	// vertical scattering in kf axis, formula from [eck20]
	bool bKfVertical = (!tl::float_equal<t_real>(eck.angle_kf/rads, zero));
	if(bKfVertical)
	{
		// rotation around x
		pos_z2 = pos_y2 * units::sin(-eck.angle_kf)
			+ eck.pos_z * units::cos(-eck.angle_kf);
		pos_y2 = pos_y2 * units::cos(-eck.angle_kf)
			- eck.pos_z * units::sin(-eck.angle_kf);
	}

	std::future<std::tuple<t_mat, t_vec, t_real, t_real, t_real>> futAna
		= std::async(lpol, get_mono_vals,
			dMultDet * eck.det_w, dMultDet * eck.det_h,
			dMultAna * eck.ana_w, dMultAna * eck.ana_h, dMultAna * eck.ana_thick,
			eck.dist_ana_det, eck.dist_ana_det,
			eck.dist_sample_ana,
			eck.kf, -thetaa,
			fwhm2sig * eck.coll_h_post_ana, fwhm2sig * eck.coll_h_post_sample,
			fwhm2sig * eck.coll_v_post_ana, fwhm2sig * eck.coll_v_post_sample,
			fwhm2sig * eck.ana_mosaic, fwhm2sig * ana_mosaic_v,
			inv_ana_curvh, inv_ana_curvv,
			pos_y2, pos_z2,
			dana_effic);

	//--------------------------------------------------------------------------
	// get mono & ana results

	std::tuple<t_mat, t_vec, t_real, t_real, t_real> tupMono = futMono.get();
	const t_mat& A = std::get<0>(tupMono);
	const t_vec& B = std::get<1>(tupMono);
	const t_real& C = std::get<2>(tupMono);
	const t_real& D = std::get<3>(tupMono);
	const t_real& dReflM = std::get<4>(tupMono);

	std::tuple<t_mat, t_vec, t_real, t_real, t_real> tupAna = futAna.get();
	t_mat& E = std::get<0>(tupAna);
	t_vec& F = std::get<1>(tupAna);
	const t_real& G = std::get<2>(tupAna);
	const t_real& H = std::get<3>(tupAna);
	const t_real& dReflA = std::get<4>(tupAna);
	F = -F;  // thanks to M. Enderle for pointing this out

	// vertical scattering in kf axis, formula from [eck20]
	if(bKfVertical)
	{
		t_mat matTvert = tl::rotation_matrix_3d_x(-eck.angle_kf / rads);

		E = tl::transform(E, matTvert, true);
		F = ublas::prod(ublas::trans(matTvert), F);  // typo in paper (transpose)?
	}
	//--------------------------------------------------------------------------


	// equ 4 & equ 53 in [eck14]
	const t_real dE = (eck.ki*eck.ki - eck.kf*eck.kf) / (two*eck.Q*eck.Q);
	const wavenumber kipara = eck.Q * (half+dE);
	const wavenumber kfpara = eck.Q - kipara;
	wavenumber kperp = tl::my_units_sqrt<wavenumber>(units::abs(kipara*kipara - eck.ki*eck.ki));
	kperp *= eck.dsample_sense * manually_changed_sense;

	const t_real ksq2E = tl::get_KSQ2E<t_real>();

	// trafo, equ 52 in [eck14]
	t_mat T = ublas::zero_matrix<t_real>(ECK_NUM_QE, ECK_NUM_KIKF);
	T(ECK_Q_X, ECK_KI_X) = T(ECK_Q_Y, ECK_KI_Y) = T(ECK_Q_Z, ECK_KI_Z) = +one;
	T(ECK_Q_X, ECK_KF_X) = T(ECK_Q_Y, ECK_KF_Y) = T(ECK_Q_Z, ECK_KF_Z) = -one;
	T(ECK_OM, ECK_KI_X) = two*ksq2E * kipara * angs;
	T(ECK_OM, ECK_KF_X) = two*ksq2E * kfpara * angs;
	T(ECK_OM, ECK_KI_Y) = two*ksq2E * kperp * angs;
	T(ECK_OM, ECK_KF_Y) = t_real(-2)*ksq2E * kperp * angs;
	T(ECK_K_Y, ECK_KI_Y) = T(ECK_K_Z, ECK_KI_Z) = (half - dE);
	T(ECK_K_Y, ECK_KF_Y) = T(ECK_K_Z, ECK_KF_Z) = (half + dE);
	t_mat Tinv;
	if(!tl::inverse(T, Tinv))
	{
		res.bOk = false;
		res.strErr = "Matrix T cannot be inverted.";
		return res;
	}

	// equ 54 in [eck14]
	t_mat Dalph_i = tl::rotation_matrix_3d_z(-ki_Q/rads);
	t_mat Dalph_f = tl::rotation_matrix_3d_z(-kf_Q/rads);
	t_mat Arot = tl::transform(A, Dalph_i, true);
	t_mat Erot = tl::transform(E, Dalph_f, true);

	t_mat matAE = ublas::zero_matrix<t_real>(Arot.size1() + Erot.size1(), Arot.size2() + Erot.size2());
	tl::submatrix_copy(matAE, Arot, 0, 0);
	tl::submatrix_copy(matAE, Erot, 3, 3);

	// U1 matrix
	t_mat U1 = tl::transform(matAE, Tinv, true);  // typo in paper in quadric trafo in equ 54 (top)?

	// V1 vector
	t_vec vecBrot = ublas::prod(ublas::trans(Dalph_i), B);
	t_vec vecFrot = ublas::prod(ublas::trans(Dalph_f), F);
	t_vec vecBF = ublas::zero_vector<t_real>(vecBrot.size() + vecFrot.size());
	tl::subvector_copy(vecBF, vecBrot, 0);
	tl::subvector_copy(vecBF, vecFrot, 3);
	t_vec V1 = ublas::prod(vecBF, Tinv);


	//--------------------------------------------------------------------------
	// integrate last 2 vars -> equs 57 & 58 in [eck14]
	t_mat U2 = quadric_proj(U1, ECK_K_Z);
	// careful: factor -0.5*... missing in U matrix compared to normal gaussian!
	t_mat U = two * quadric_proj(U2, ECK_K_Y);

	t_vec V2 = quadric_proj(V1, U1, ECK_K_Z);
	t_vec V = quadric_proj(V2, U2, ECK_K_Y);

	t_real W = C + D + G + H;
	// squares in Vs missing in paper? (thanks to F. Bourdarot for pointing this out)
	W -= 0.25*V1[ECK_K_Z]*V1[ECK_K_Z] / U1(ECK_K_Z, ECK_K_Z)
		+ 0.25*V2[ECK_K_Y]*V2[ECK_K_Y] / U2(ECK_K_Y, ECK_K_Y);

	t_real Z0 = std::sqrt(pi/std::abs(U1(ECK_K_Z, ECK_K_Z)))
		* std::sqrt(pi/std::abs(U2(ECK_K_Y, ECK_K_Y)))
		/ std::abs(tl::determinant(T));
	t_real Z = dReflM * dReflA * Z0;

	// these are already implicitly included
	t_real ki_factor = tl::ana_effic_factor(eck.ki, units::abs(thetam)) * eck.ki*angs / two;
	t_real kf_factor = tl::ana_effic_factor(eck.kf, units::abs(thetaa)) * eck.kf*angs / two;
	Z /= ki_factor * kf_factor;

	// mono & ana mosaics
	Z /= twopi*fwhm2sig*fwhm2sig * eck.mono_mosaic/rads * mono_mosaic_v/rads;
	Z /= twopi*fwhm2sig*fwhm2sig * eck.ana_mosaic/rads  * ana_mosaic_v/rads;

	// convert to pop prefactors for comparison
	Z /= 288.*4. * std::sqrt(3.) * pi * pi;
	//--------------------------------------------------------------------------


	// TODO: add a flag to explicitly include the sample mosaic, because in
	// this method, sample effects are generated by a secondary convolution
	t_mat U_beforemosaic = U;

	// add horizontal sample mosaic
	const t_real mos_Q_sq =
		fwhm2sig * eck.sample_mosaic/rads * eck.Q*angs *
		fwhm2sig * eck.sample_mosaic/rads * eck.Q*angs;
	t_vec vec1 = tl::get_column<t_vec>(U, 1);
	U -= ublas::outer_prod(vec1, vec1) / (one/mos_Q_sq + U(1, 1));

	// add vertical sample mosaic
	const t_real mos_v_Q_sq =
		fwhm2sig * sample_mosaic_v/rads * eck.Q*angs *
		fwhm2sig * sample_mosaic_v/rads * eck.Q*angs;
	t_vec vec2 = tl::get_column<t_vec>(U, 2);
	U -= ublas::outer_prod(vec2, vec2) / (one/mos_v_Q_sq + U(2, 2));

	Z *= std::sqrt(std::abs(tl::determinant(U) / tl::determinant(U_beforemosaic)));


	// quadratic part of quadric (matrix U)
	res.reso = U;
	// linear (vector V) and constant (scalar W) part of quadric
	res.reso_v = V;
	res.reso_s = W;

	/*if(eck.dsample_sense < zero)
	{
		// mirror Q_perp
		t_mat matMirror = tl::mirror_matrix<t_mat>(res.reso.size1(), 1);
		res.reso = tl::transform(res.reso, matMirror, true);
		res.reso_v[1] = -res.reso_v[1];
	}*/

	// prefactor and volume
	res.dResVol = tl::get_ellipsoid_volume(res.reso);
	res.dR0 = Z;

	/*
	// alternate R0 normalisation factor, see [mit84], equ. A.57
	res.dR0 = mitch_R0<t_real>(use_monitor, dReflM*ki_factor, dReflA*kf_factor,
		tl::get_ellipsoid_volume(Arot), tl::get_ellipsoid_volume(Erot),
		res.dResVol, false);
	*/

	if((eck.flags & CALC_MON) != 0)
	{
		length dist_mono_monitor = eck.dist_mono_monitor;
		if(tl::float_equal<t_real>(dist_mono_monitor / cm, zero))
			dist_mono_monitor = eck.dist_mono_sample;

		auto tupMon = get_mono_vals(
			dMultSrc * eck.src_w, dMultSrc * eck.src_h,
			dMultMono * eck.mono_w, dMultMono * eck.mono_h, dMultMono * eck.mono_thick,
			eck.dist_vsrc_mono, eck.dist_hsrc_mono,
			dist_mono_monitor,
			eck.ki, thetam,
			fwhm2sig * coll_h_pre_mono, fwhm2sig * eck.coll_h_pre_sample,
			fwhm2sig * coll_v_pre_mono, fwhm2sig * eck.coll_v_pre_sample,
			fwhm2sig * eck.mono_mosaic, fwhm2sig * mono_mosaic_v,
			inv_mono_curvh, inv_mono_curvv,
			angs, zero*angs,
			dmono_refl);

		auto tupMonV = get_mono_vals(
			dMultSrc * eck.src_w, dMultSrc * eck.src_h,
			dMultMono * eck.mono_w, dMultMono * eck.mono_h, dMultMono * eck.mono_thick,
			eck.dist_vsrc_mono, eck.dist_hsrc_mono,
			dist_mono_monitor,
			eck.ki, thetam,
			fwhm2sig * coll_h_pre_mono, fwhm2sig * eck.coll_h_pre_sample,
			fwhm2sig * coll_v_pre_mono, fwhm2sig * eck.coll_v_pre_sample,
			fwhm2sig * eck.mono_mosaic, fwhm2sig * mono_mosaic_v,
			inv_mono_curvh, inv_mono_curvv,
			zero*angs, angs,
			dmono_refl);

		length monitor_w = eck.monitor_w;
		length monitor_h = eck.monitor_h;
		length monitor_thick = eck.monitor_thick;
		if(tl::float_equal<t_real>(monitor_w / cm, zero))
			monitor_w = eck.mono_w;
		if(tl::float_equal<t_real>(monitor_h / cm, zero))
			monitor_h = eck.mono_h;
		if(tl::float_equal<t_real>(monitor_thick / cm, zero))
			monitor_thick = eck.mono_thick;

		t_mat mon_B = tl::column_matrix<t_mat>({ tl::zero_v<t_vec>(3), std::get<1>(tupMon), std::get<1>(tupMonV) });
		t_mat mon_C = tl::diag_matrix<t_mat>({ zero, std::get<2>(tupMon), std::get<3>(tupMonV) });

		t_real mon_shape = eck.bMonitorRect ? half/var_uniform/var_uniform : half/var_circular/var_circular;
		t_mat mon_dims = tl::diag_matrix<t_mat>({
			half/var_uniform/var_uniform / (monitor_thick*monitor_thick /angs/angs),
			mon_shape / (monitor_w*monitor_w /angs/angs),
			mon_shape / (monitor_h*monitor_h /angs/angs) });

		t_mat mon_int = ublas::zero_matrix<t_real>(6, 6);
		tl::submatrix_copy<t_mat>(mon_int, std::get<0>(tupMon), 0, 0);
		tl::submatrix_copy<t_mat>(mon_int, half * ublas::trans(mon_B), 3, 0);
		tl::submatrix_copy<t_mat>(mon_int, half * mon_B, 0, 3);
		tl::submatrix_copy<t_mat>(mon_int, mon_C + mon_dims, 3, 3);

		// removes all monochromator intensity factors
		res.dR0 *= ki_factor;
		res.dR0 *= twopi*fwhm2sig*fwhm2sig * eck.mono_mosaic/rads * mono_mosaic_v/rads;
		res.dR0 *= std::sqrt(std::abs(tl::determinant(mon_int)));
		res.dR0 /= std::get<4>(tupMon) * pi*pi*pi;
		res.dR0 /= std::sqrt(6.*6.*6. / pi/pi/pi);

		// convert to pop prefactors for comparison
		res.dR0 *= 288. * pi / std::pow(angs / cm, t_real(3.));

		// normalise R0 to monitor volume
		if(!tl::float_equal<t_real>(monitor_thick/cm, zero))
		{
			volume V_mon = monitor_w * monitor_h * monitor_thick;
			if(!eck.bMonitorRect)
			{
				V_mon *= var_circular * var_circular;
				V_mon /= var_uniform * var_uniform;
			}
			res.dR0 *= V_mon / units::pow<3>(cm);
		}

		//res.dR0 /= dReflM;
	}


	if(!(eck.flags & NORM_TO_RESVOL))
	{
		// missing volume prefactor to normalise gaussian,
		// cf. equ. 56 in [eck14] to equ. 1 in [pop75] and equ. A.57 in [mit84]
		// res.dR0 /= std::sqrt(std::abs(tl::determinant(res.reso))) / (twopi*twopi);
		res.dR0 *= res.dResVol * t_real(8);
	}

	res.dR0 *= std::exp(-W);
	res.dR0 *= dxsec * dmonitor;
	res.dR0 = std::abs(res.dR0);

	// Bragg widths
	const std::vector<t_real> vecFwhms = calc_bragg_fwhms(res.reso);
	std::copy(vecFwhms.begin(), vecFwhms.end(), res.dBraggFWHMs);

	if(tl::is_nan_or_inf(res.dR0) || tl::is_nan_or_inf(res.reso))
	{
		res.strErr = "Invalid result.";
		res.bOk = false;
		return res;
	}

	res.bOk = true;
	return res;
}
