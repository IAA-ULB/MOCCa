#-------------------------------------------------------------------------------
# | | | |  ___  _ __  | |__    __ _   ___  ___ | |_  ___   ___ 
# | |_| | / _ \| '_ \ | '_ \  / _` | / _ \/ __|| __|/ _ \ / __|
# |  _  ||  __/| |_) || | | || (_| ||  __/\__ \| |_| (_) |\__ \
# |_| |_| \___|| .__/ |_| |_| \__,_| \___||___/ \__|\___/ |___/
#              |_|                                             
#-------------------------------------------------------------------------------
from string          import Template
from src_heph.heph_symmetries import symmetryencoding
from src_heph.heph_transform import PythLogicalToFortranString
from src_heph.heph_functional import Densities_needed

def ProcessIO(fname, src, target, so, oldso, fam_active, dry_run=False):
    """
    Preprocess the IO.f90 file.
    
    Input:
      fname:       name of the file to be processed
      src:         source directory of the file
      target:      target directory of the file
      so:          symmetry object for the current system
      oldso:       symmetry object characterising a previous mf run
      fam_active:  whether we are compiling a mean-field code (False)
                   or a finite amplitude linear response code (True)
      dry_run:    if True, do not write any files (default: False)
    
    """
    from src_heph.heph_substitute import substitute

    dic = {}
    
    dic['ININX'] = "nx/2"
    dic['ININY'] = "ny/2"
    dic['ININZ'] = "nz/2"
    if( so.ReduceAxes[0] == 1):
      dic['ININX'] = "nx"
    if( so.ReduceAxes[1] == 1):
      dic['ININY'] = "ny"
    if( so.ReduceAxes[2] == 1):
      dic['ININZ'] = "nz"

    nonspatial = False
    for g in so.generators:
        if(not g.linear and not g.hermitian):
          nonspatial = True
    if(nonspatial):
      dic['ININWT']  ='nwt'
      dic['ININWN']  ='nwn'
      dic['ININWP']  ='nwp'
    else:
      dic['ININWT']  ='nwt/2'
      dic['ININWN']  ='nwn/2'
      dic['ININWP']  ='nwp/2'
          
    if(so.timelike):
      dic['TR'] = ''
      dic['NTR']= '!'
    else:
      dic['TR'] = '!'
      dic['NTR']= ''

    if('D_Nm_Nm' not in Densities_needed):
      if('D_N_N' not in Densities_needed):
        dic['TAUSCALAR']  = '!'
        dic['TAUTENSOR']  = '!'
        dic['TAUPRESENT'] = 0
      else:
        dic['TAUSCALAR']  = '!'
        dic['TAUTENSOR']  = ' '
        dic['TAUPRESENT'] = 1
    else:
      dic['TAUSCALAR']    = ' '
      dic['TAUTENSOR']    = '!'
      dic['TAUPRESENT']   = 1
      
    if(fam_active):
      dic['FAM'] = '1'
    else:
      dic['FAM'] = '0'

    # Symmetry-breaking semantics for the resolution of the input spwf
    # counts; the same definitions as in the transform.f90 processing.
    tobreak = []
    for og in oldso.generators:
      found = False
      for ng in so.generators:
        if(og == ng):
          found = True
          break
      if(not found):
        tobreak.append(og)
    nonspatial_break = False
    for g in tobreak:
      if((not g.linear) and (not g.hermitian)):
        nonspatial_break = True
    spatial_break = (so.ReduceAxes != oldso.ReduceAxes)
    dic['NONSPATIAL'] = PythLogicalToFortranString(nonspatial_break)
    dic['SPATIAL']    = PythLogicalToFortranString(spatial_break)
    dic['EXPANDX'] = PythLogicalToFortranString(so.ReduceAxes[0] != oldso.ReduceAxes[0])
    dic['EXPANDY'] = PythLogicalToFortranString(so.ReduceAxes[1] != oldso.ReduceAxes[1])
    dic['EXPANDZ'] = PythLogicalToFortranString(so.ReduceAxes[2] != oldso.ReduceAxes[2])

    if(not dry_run):
      substitute(src+fname, target+fname, dic)
  
def ProcessIO_wf(fname, src, target, so, oldso, fam_active, dry_run=False):
  """
    
  """
  from src_heph.heph_substitute import substitute

  dic = {}

  SYM_CODE   = symmetryencoding(so)
  TRANS_CODE = symmetryencoding(oldso)

  dic['SYM_CODE'] = SYM_CODE
  dic['TRANS_CODE'] = TRANS_CODE
        
  if(fam_active):
    dic['FAM'] = 1
  else:
    dic['FAM'] = 0

  # Which axes are expanded when breaking a spatial symmetry, needed for
  # the consistency checks of the wavefunction files.
  dic['EXPANDX'] = PythLogicalToFortranString(so.ReduceAxes[0] != oldso.ReduceAxes[0])
  dic['EXPANDY'] = PythLogicalToFortranString(so.ReduceAxes[1] != oldso.ReduceAxes[1])
  dic['EXPANDZ'] = PythLogicalToFortranString(so.ReduceAxes[2] != oldso.ReduceAxes[2])

  if(not dry_run):
    substitute(src+fname, target+fname, dic)
