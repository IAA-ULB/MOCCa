# Configuration file for Tantalus compilation
# Functional : BXL (BSkG3-type) with COUPLED particle-hole and particle-particle
#              fields: the feedback of the normal densities on the pairing
#              fields (the induced pairing term of the linear response, see
#              pairing_strengths.f90) is retained. Use this configuration for
#              checks of the self-consistent QFAM response with microscopic
#              pairing strengths; the plain BXL configuration decouples the
#              sectors.
FUNC_FILE = 'BXL.func'
# Symmetries : EV8-style
SYMSTRING = 'Rz,T,P,STy'
REDUCE    = [1,1,1]
# Read symmetries: EV8-style
INSYM     = 'Rz,T,P,STy'
INREDUCE  = [1,1,1]
# Axis orientation for multipole moments : default
QUANT_AXIS='Z'
SECOND_AXIS=1
# Couple the particle-hole and particle-particle fields?
PH_PP_DECOUPL = False
