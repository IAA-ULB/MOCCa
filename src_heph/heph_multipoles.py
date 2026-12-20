#-------------------------------------------------------------------------------
# | | | |  ___  _ __  | |__    __ _   ___  ___ | |_  ___   ___ 
# | |_| | / _ \| '_ \ | '_ \  / _` | / _ \/ __|| __|/ _ \ / __|
# |  _  ||  __/| |_) || | | || (_| ||  __/\__ \| |_| (_) |\__ \
# |_| |_| \___|| .__/ |_| |_| \__,_| \___||___/ \__|\___/ |___/
#              |_|                                             
#-------------------------------------------------------------------------------
# This module processes the 
#  (a) moments.f90 
#  (b) fission_MOI.f90 
# modules of MOCCa, tailoring several aspects of the calculation of multipole
# moments to the symmetry choices. 
#
# We take spherical harmonics in the convention of Messiah, i.e. in terms
# of spherical coordinates theta and phi: 
#
#        Y^{l}_{m} = (-1)^{m}[(2*l+1)/4\pi (l-m)!/(l+m)!]^{1/2}
#                  *   P^{m}_{l}(cos(\theta)) e^{i m \phi}
#
# The P^{m}_{l} are the associated Legendre Polynomials and -l <= m <= l. 
# The multipole moments calculated by MOCCa are then
#
#        Q_{l m} = r^l Y^l_m(theta, phi).
#
# The nuclear multipole moments are then simply integrals of the nuclear density
#     
#     < Q_{l m} > = int d^3 r  Q_{lm}(r) rho(r)
# 
# These expectation values are not necessarily real. 
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#
# This module sorts out which multipole moments are restricted by the symmetry
# choices. For example:
#
#         < Q_10 >  ~  int d^3 r  z rho(r) = 0 
# 
# if there is a reflection symmetry along the z-axis. 
#
# Which of all possible Q_{lm} are restricted by symmetry depends on 
# the choice of orientation of the nucleus with respect to the Cartesian axes.
# This is exactly the degree of freedom related to the correspondence between
# the spherical coordinates theta, phi and the Cartesian axes. 
# 
# There are six possibilities, and the distinction is made by two parameters:
#
#     QuantisationAxis = X/Y/Z (1,2,3)
#
# which determines which of the Cartesian coordinates determines the 
# polar angle theta
#    
#           X/Y/Z = r cos(theta)
#
# The second parameter
#
#     SecondaryAxis = 1/2
#
# simply determines the reference Cartesian axis for the angle \phi. 
# SecondaryAxis = "1" corresponds to lexographical order (x,y) while "2"
# corresponds to non-lexicographical order (y,x).
#
# The angle phi is determined by
#     \phi = atan2(x_2, x_1)
#
# Examples:
#    (QuantisationAxis, SecondaryAxis,Permutation)
#    (3,1, (x,y,z))
#    (3,2, (y,x,z))
#    (2,1, (x,z,y))
#    (2,2, (z,x,y))
#    (1,1, (y,z,x))
#    (1,2, (z,y,x))
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

from src_heph.heph_symmetries  import *
from src_heph.heph_substitute import substitute

def ProcessMoments(fname, src, target, so, fam_active=False, dry_run=False):
  """
    Generate the required Fortran code to process the moments.f90 file. 
    
    Input: 
      fname : filename of the Fortran template
      src   : directory of the templates
      target: directory to put the finished source code
      so    : SymmetryOption object, containing all the details on the 
              symmetries conserved during the calculation.
      fam_active : Boolean, whether we are compiling a mf or fam executable.
      dry_run    : Boolean, if True, do not write any files (default: False)
  """
  from src_heph.heph_densities  import Densities_needed

  # This routine is currently hardcoded to work up to and including l = 20 
  maxl = 20

  dic={}
  dic['MAX_ELL']   = maxl 
  dic['QUANT_AX']  = '%d'%(['X','Y','Z'].index(so.quant_axis) + 1)
  dic['SECOND_AX'] = so.second_axis
  
  if(so.timelike):
    dic['TR']  = ''
    dic['NTR'] = '!'
  else:
    dic['TR']  = '!'
    dic['NTR'] = ''

  if(fam_active):
    dic['FAM']  = 1
  else:
    dic['FAM']  = 0

  # Hack to detect whether we are working with an LO EDF
  if('D_Nm_Nm' in Densities_needed or 'D_N_N'  in Densities_needed ):
    dic['CAN_DO_MAGNETIC'] = 1
  else:
    dic['CAN_DO_MAGNETIC'] = 0

  # Ugly hack to check for parity conservation, entirely analogous to the
  #  one in ProcessFission_MOI below. Needed since the legacy Qlm_spme
  #  routine (with its $PCONSERVED/$PBROKEN-gated selection rules) moved
  #  from fission_MOI.f90 into moments.f90.
  symdic  = populatesymmetries()
  dic['PBROKEN']    = ' '
  dic['PCONSERVED'] = '!'
  for sym in so.generators:
    if (sym == symdic['P']):
      dic['PBROKEN'] = '!'
      dic['PCONSERVED'] = ''

  if(not dry_run):
    substitute(src+fname, target+fname, dic)
        
def ProcessFission_MOI(fname, src, target, so, dry_run=False):
  """
    Generate the required Fortran code to process the fission_MOI.f90 file. 
    
    Input: 
      fname : filename of the Fortran template
      src   : directory of the templates
      target: directory to put the finished source code
      so    : SymmetryOption object, containing all the details on the 
              symmetries conserved during the calculation.
      dry_run    : Boolean, if True, do not write any files (default: False)
  """
  from src_heph.heph_substitute  import substitute

  dic = {}

  # Ugly Hack to check for parity conservation  
  symdic  = populatesymmetries()
  dic['PBROKEN']    = ' '
  dic['PCONSERVED'] = '!'
  for sym in so.generators:
    if (sym == symdic['P']):
      dic['PBROKEN'] = '!'
      dic['PCONSERVED'] = ''
  
  if(so.timelike):
    dic['TR']  = ''
    dic['NTR'] = '!'
  else:
    dic['TR']  = '!'
    dic['NTR'] = ''

  if(not dry_run):
    substitute(src+fname, target+fname, dic)
