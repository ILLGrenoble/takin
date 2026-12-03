#
# sample takin/phonopy S(q,w) interface 
#
# @author Tobias Weber <tweber@ill.fr>
# @license GPLv2
# @date 3-dec-2026
#

import math as m

import numpy as np
import numpy.linalg as la
from numpy import array	# in global namespace so that Takin can access it

import scipy as sp
import scipy.constants as const

# phonopy interface
import phonopy

phonopy_obj = None


# -----------------------------------------------------------------------------
# dispersion
# -----------------------------------------------------------------------------
kB = const.k / const.e * 1e3    # kB in meV/K
meV = const.h / const.e * 1e15  # E in meV


# Bose factor
def bose(E, T):
	n = 1./(m.exp(abs(E)/(kB*T)) - 1.)
	if E >= 0.:
		n += 1.
	return n

# Bose factor which is cut off below Ecut
def bose_cutoff(E, T, Ecut=0.02):
	Ecut = abs(Ecut)

	if abs(E) < Ecut:
		b = bose(np.sign(E)*Ecut, T)
	else:
		b = bose(E, T)

	return b



# Gaussian peak
def gauss(x, x0, sig, amp):
	norm = (np.sqrt(2.*m.pi) * sig)
	return amp * np.exp(-0.5*((x-x0)/sig)**2.) / norm


#
# peak shape of a damped harmonic oscillator
# see: B. Fak, B. Dorner, Physica B 234-236 (1997) pp. 1107-1108
#
def DHO(E, T, E0, hwhm, amp):
	#E0 = np.sqrt(E0**2 - hwhm**2)
	return np.abs(bose(E, T)*amp/(E0*np.pi) *
		(hwhm/((E-E0)**2. + hwhm**2.) - hwhm/((E+E0)**2. + hwhm**2.)))

# -----------------------------------------------------------------------------



# -----------------------------------------------------------------------------
# Takin interface
# -----------------------------------------------------------------------------

# global variables which can be accessed / changed by Takin
g_phonopy_cfg = "phonopy_NaCl.yaml"
g_mesh = 8
# https://www.ncnr.nist.gov/resources/activation/scattering_table.html#na
g_scatlens = { "Na" : 3.6, "Cl" : 9.6 }

g_HWHM = 0.02         # linewidth
g_S0 = 1.             # intensity

g_inc_sig = 0.02      # incoherent-elastic width
g_inc_amp = 1.        # incoherent-elastic intensity

g_bragg_sig = 0.02    # coherent-elastic width (to simulate bragg tails)
g_bragg_amp = 9999.   # coherent-elastic intensity
g_bragg_eps = 0.001   # epsilon sphere for comparing Q and G

g_T = 300.            # temperature
g_bose_cut = 0.01     # lower cutoff energy for the Bose factor


#
# the init function is called after Takin has changed a global variable (optional)
#
def TakinInit():
	print("Init: cfg=%s, T=%.2f" % (g_phonopy_cfg, g_T))

	# load phonopy configuration
	global phonopy_obj
	phonopy_obj = phonopy.load(g_phonopy_cfg)
	phonopy_obj.run_mesh((g_mesh, g_mesh, g_mesh),
		with_eigenvectors = True, is_mesh_symmetry = False)


#
# dispersion E(Q) and weight factor (optional)
#
def TakinDisp(h, k, l):
	global phonopy_obj

	Q_rlu = np.array([h, k, l])
	Q_lab = [ Q_rlu @ np.asarray(phonopy_obj.primitive_matrix, dtype = float) ]

	# query dispersion using phonopy
	S = phonopy_obj.run_dynamic_structure_factor(Q_lab, g_T, scattering_lengths = g_scatlens)

	# get energies in meV and weights
	Es = np.array(S.frequencies[0]) * meV
	ws = np.array(S.dynamic_structure_factors[0])

	return [ [ Es, -Es ], [ ws, ws ] ]


#
# S(Q,E) function, called for every Monte-Carlo point
#
def TakinSqw(h, k, l, E):
	try:
#		print("h={0}, k={1}, l={2}, E={3}".format(h,k,l,E))

		[Ep_peak, Em_peak], [wp_peak, wm_peak] = TakinDisp(h, k, l)

#		S_p = DHO(E, g_T, Ep_peak, g_HWHM, g_S0*wp_peak)
#		S_m = DHO(E, g_T, Em_peak, g_HWHM, g_S0*wm_peak)
#
#		S = (S_p + S_m)*bose_cutoff(E, g_T, g_bose_cut) + incoh

		S = np.abs(DHO(E, g_T, Ep_peak, g_HWHM, g_S0*wp_peak))
		incoh = gauss(E, 0., g_inc_sig, g_inc_amp)

		S = S + incoh
#		print("S={0}".format(S))
		return S
	except ZeroDivisionError:
		return 0.

# -----------------------------------------------------------------------------



#
# this will be executed when the module loads
#
import os
print("Script working directory: " + os.getcwd())



#
# this python file can also be called directly for testing or plotting
#
if __name__ == "__main__":
	# testing the TakinInit() and TakinSqw() functions
	TakinInit()
	print(TakinSqw(4.1, 3.9, 0., 0.4))

	# plotting the transverse dispersion branch
	Qs = np.linspace(-2., 2., 64)
	Es_plus = []
	Es_minus = []
	for Q in Qs:
		[[E_p, E_m], [w_p, w_m]] = TakinDisp(Q, -Q, 0.)
		Es_plus.append(E_p)
		Es_minus.append(E_m)

	try:
		import matplotlib.pyplot as plt

		plt.xlabel("Q (rlu)")
		plt.ylabel("E (meV)")
		plt.plot(Qs, Es_plus)
		plt.plot(Qs, Es_minus)
		plt.show()
	except ModuleNotFoundError:
		print("Could not plot dispersion.")
