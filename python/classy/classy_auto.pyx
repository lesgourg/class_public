"""
Define the part of the module 'classy' called 'classy_auto',
which is a semi-automatic-generated Cython wrapper of the CLASS C code.
The module 'classy' inherits from its properties and
completes them with the end-user functions defined manually in classy.py
Main Author: Fynn Janssen, July 2025
Helping authors: JL, November 2026, Thomas Tram, December 2026, Nils Schöneberg, December 2026
"""

##############################################################
#     AUTOMATICALLY GENERATED FILE! NEVER EDIT MANUALLY!     #
##############################################################
# This file is re-generated at each build 'pip install .',   #
# when setup.py calls generate_new_wrapper(), which executes #
# python/classy_auto_gen/generator/generate_main.py,         #
# which executes                                             #
# python python/classy_auto_gen/generator/generate_pyx.py.   #
# If you made changes in CLASS, they will automatically      #
# be applied to this file in the next build.                 #
#                                                            #
# To change/add functionalities in 'classy', you simply      #
# need to edit python/classy/classy.py                       #
#                                                            #
# (For advanced structural changes in 'classy_auto', you     #
# would need to edit some files in                           #
# python/classy_auto_gen/generator/)                         #
#                                                            #
# More details in: https://class-code.readthedocs.io         #
##############################################################

##############################################################
# classy_auto.pyx starts with the part of the                #
# semi-automatic-generated python wrapper                    #
# that is NOT automatically generated.                       #
#                                                            #
# The technical functions and properties defined             #
# below are defined manually in                              #
# python/classy_auto_gen/generator/classy_basics.pyx         #
# and copied at the beginning of classy_auto.pxd             #
##############################################################

from math import exp,log
from os.path import abspath, dirname, isdir, join
import numpy as np
cimport numpy as np
from libc.stdlib cimport *
from libc.stdio cimport *
from libc.string cimport *
import cython
cimport cython
from scipy.interpolate import CubicSpline, UnivariateSpline, interp1d

# ----------- import cclassy from pxd -----------
# An absolute cimport, found through the include_dirs of the extension in setup.py: a
# relative one would look for <package>/cclassy_auto.pxd, which fails when the package is
# renamed (as the CI does to build the reference classyref)
from cclassy_auto cimport *



ctypedef np.float64_t DTYPE_t
ctypedef np.int64_t DTYPE_i





# Nils : Added for python 3.x and python 2.x compatibility
import sys
def viewdictitems(d):
    if sys.version_info >= (3,0):
        return d.items()
    else:
        return d.viewitems()


__version__ = _VERSION_.decode("utf-8")

# Physical constants of CLASS (include/common.h), for the plain-python part of the wrapper
PHYSICAL_CONSTANTS = {"_c_": _c_, "_G_": _G_, "_Mpc_over_m_": _Mpc_over_m_, "_eV_": _eV_}

# A little utility function to ensure backwards compatibility. This allows classy to define properties that you can also call at the same time
class CallableFloat(float):
  def __call__(self):
    return self

# Implement a specific Exception (this might not be optimally designed, nor
# even acceptable for python standards. It, however, does the job).
# The idea is to raise either an AttributeError if the problem happened while
# reading the parameters (in the normal Class, this would just return a line in
# the unused_parameters file), or a NameError in other cases. This allows
# MontePython to handle things differently.
class CosmoError(Exception):
    def __init__(self, message=""):
        self.message = message.decode() if isinstance(message,bytes) else message

    def __str__(self):
        return '\n\nError in Class: ' + self.message


class CosmoSevereError(CosmoError):
    """
    Raised when Class failed to understand one or more input parameters.

    This case would not raise any problem in Class default behaviour. However,
    for parameter extraction, one has to be sure that all input parameters were
    understood, otherwise the wrong cosmological model would be selected.
    """
    pass


class CosmoComputationError(CosmoError):
    """
    Raised when Class could not compute the cosmology at this point.

    This will be caught by the parameter extraction code to give an extremely
    unlikely value to this point
    """
    pass


# Forward declarations of the classes that mirror the structures of the C modules
# (fully defined in the classy_structures.pyx part of classy_auto.pyx)
cdef class Ba
cdef class Th
cdef class Pt
cdef class Pm
cdef class Fo
cdef class Tr
cdef class Hr
cdef class Le
cdef class Sd
cdef class Op
cdef class Pr


cdef class Class_auto:
    """
    Class wrapping, creates the glue between C and python

    The actual Class wrapping, the only class we will call from MontePython
    (indeed the only one we will import, with the command:
    from classy import Class

    """
    # A single real C-structure in this class
    cdef file_content struct_fc

    # 'fake' C structures that actually behave a little like python objects.
    # These CONTAIN the actual C structures as _internal_struct,
    # to which the function struct_ptr() returns a pointer
    # See the actual (auto-generated) definitions below for more info on these !
    cdef readonly Ba ba
    cdef readonly Th th
    cdef readonly Pt pt
    cdef readonly Pm pm
    cdef readonly Fo fo
    cdef readonly Tr tr
    cdef readonly Hr hr
    cdef readonly Le le
    cdef readonly Sd sd
    cdef readonly Op op
    cdef readonly Pr pr

    cdef int computed # Flag to see if classy has already computed with the given pars
    cdef int allocated # Flag to see if classy structs are allocated already
    cdef object _pars # Dictionary of the parameters
    cdef object ncp   # Keeps track of the structures initialized, in view of cleaning.

    # Absolute path to the installed 'classy' package directory (see __cinit__), used as
    # CLASS's base_path so that the data files located in classy/external/ (bbn,
    # distortions, heating, HyRec2020 ...) are found regardless of where the
    # package was installed, instead of relying on the path compiled in at build time.
    cdef char path_to_this[1000]

    # Whether path_to_this/external/bbn actually exists: false in a development checkout
    # (e.g. an editable install) where the data files are not provided alongside the
    # package; in that case, base_path is left unset in _fillparfile() and CLASS falls
    # back to its compiled-in default (__CLASSDIR__)
    cdef bint has_bundled_data

    _levellist = ["input","background","thermodynamics","perturbations", "primordial", "fourier", "transfer", "harmonic", "lensing", "distortions"]

    # Defining new properties to recover, e.g., the parameters used.
    # Follow this syntax if you want to access other quantities.
    # Alternatively, you can also define a method, and
    # call it (see _T_cmb method, at the very bottom).
    property pars:
        def __get__(self):
            return self._pars
    property state:
        def __get__(self):
            return True

    def set_default(self):
        _pars = {
            "output":"tCl mPk",}
        self.set(**_pars)

    def __cinit__(self, default=False):
        cdef char* dumc
        self.allocated = False
        self.computed = False
        self._pars = {}
        self.struct_fc.size=0
        self.struct_fc.filename = <char*>malloc(sizeof(char)*30)
        assert(self.struct_fc.filename!=NULL)
        dumc = "NOFILE"
        sprintf(self.struct_fc.filename,"%s",dumc)
        self.ncp = set()
        if default: self.set_default()
        try:
          import importlib.resources
          resource_path = abspath(importlib.resources.files(__package__))
        except ImportError as ie:
          resource_path = dirname(abspath(__file__))
        self.has_bundled_data = isdir(join(resource_path, "external", "bbn"))
        path_to_this_as_bytes = resource_path.encode()
        dumc = path_to_this_as_bytes
        sprintf(self.path_to_this,"%s",dumc)

        # Initialize all the pointers to the C structs
        # Some structures keep pointers to others for fast and easy access
        self.pr = Pr()
        self.ba = Ba()
        self.th = Th(self.ba)
        self.pt = Pt(self.ba)
        self.pm = Pm(self.pt)
        self.fo = Fo(self.ba, self.pm, self.pr)
        self.tr = Tr()
        self.hr = Hr(self.ba)
        self.le = Le()
        self.sd = Sd()
        self.op = Op()

    def __dealloc__(self):
        # The module objects (self.ba, ...) free their own tables when they are deallocated,
        # so this reads no Python member: the garbage collector may have cleared them already.
        # Reset all the fc to zero if its not already done
        if self.struct_fc.size !=0:
            self.struct_fc.size=0
            free(self.struct_fc.name)
            free(self.struct_fc.value)
            free(self.struct_fc.read)
        free(self.struct_fc.filename)

    # Mark the tables of all modules as belonging to older parameters, or not
    cdef void _set_out_of_date(self, bint out_of_date):
        self.ba._out_of_date = out_of_date
        self.th._out_of_date = out_of_date
        self.pt._out_of_date = out_of_date
        self.pm._out_of_date = out_of_date
        self.fo._out_of_date = out_of_date
        self.tr._out_of_date = out_of_date
        self.hr._out_of_date = out_of_date
        self.le._out_of_date = out_of_date
        self.sd._out_of_date = out_of_date

    # Set up the dictionary
    def set(self,*pars,**kars):
        oldpars = self._pars.copy()
        if len(pars)==1:
            self._pars.update(dict(pars[0]))
        elif len(pars)!=0:
            raise CosmoSevereError("bad call")
        self._pars.update(kars)
        if viewdictitems(self._pars) <= viewdictitems(oldpars):
          return # Don't change the computed states, if the new dict was already contained in the previous dict
        self.computed=False
        self._set_out_of_date(True)
        return True

    def empty(self):
        self._pars = {}
        self.computed = False
        self._set_out_of_date(True)

    # Create an equivalent of the parameter file. Non specified values will be
    # taken at their default (in Class)
    def _fillparfile(self):
        cdef char* dumc

        if self.struct_fc.size!=0:
            free(self.struct_fc.name)
            free(self.struct_fc.value)
            free(self.struct_fc.read)

        # If the data located in classy/external/ was found (see __cinit__) and the
        # user did not already set their own base_path, append one more parameter,
        # base_path = path_to_this, so CLASS looks for sBBN, HyRec, heating, distortions
        # data next to the installed package instead of at the path compiled in at
        # build time (which is not valid after relocating/redistributing the install).
        set_base_path = self.has_bundled_data and 'base_path' not in self._pars
        self.struct_fc.size = len(self._pars)+1 if set_base_path else len(self._pars)
        self.struct_fc.name = <FileArg*> malloc(sizeof(FileArg)*self.struct_fc.size)
        assert(self.struct_fc.name!=NULL)

        self.struct_fc.value = <FileArg*> malloc(sizeof(FileArg)*self.struct_fc.size)
        assert(self.struct_fc.value!=NULL)

        self.struct_fc.read = <short*> malloc(sizeof(short)*self.struct_fc.size)
        assert(self.struct_fc.read!=NULL)

        # fill parameter file
        i = 0
        for kk in self._pars:

            dumcp = kk.strip().encode()
            dumc = dumcp
            sprintf(self.struct_fc.name[i],"%s",dumc)
            dumcp = str(self._pars[kk]).strip().encode()
            dumc = dumcp
            sprintf(self.struct_fc.value[i],"%s",dumc)
            self.struct_fc.read[i] = _FALSE_
            i+=1
        if set_base_path:
            dumcp = str('base_path').encode()
            dumc = dumcp
            sprintf(self.struct_fc.name[i],"%s", dumc)
            dumc = self.path_to_this
            sprintf(self.struct_fc.value[i], "%s", dumc)

    # Called at the end of a run, to free memory
    def struct_cleanup(self):
        if(self.allocated != True):
          return
        # Each module object frees the tables of its structure, and for background, thermodynamics
        # and perturbations also the arrays that the input module allocated when the module itself
        # failed or was not computed
        self.sd._free()
        self.le._free()
        self.hr._free()
        self.tr._free()
        self.fo._free()
        self.pm._free()
        self.pt._free()
        self.th._free()
        self.ba._free()
        self.ncp = set()

        self.allocated = False
        self.computed = False

    def _check_task_dependency(self, level):
        """
        Fill the level list with all the needed modules

        .. warning::

            the ordering of modules is obviously dependent on CLASS module order
            in the main.c file. This has to be updated in case of a change to
            this file.

        Parameters
        ----------

        level : list
            list of strings, containing initially only the last module required.
            For instance, to recover all the modules, the input should be
            ['lensing']

        """
        # If it's a string only, treat as a list
        if isinstance(level, str):
          level=[level]
        # For each item in the list
        levelset = set()
        for item in level:
          # If the item is not in the list of allowed levels, make error message
          if item not in self._levellist:
            raise CosmoSevereError("Unknown computation level: '{}'".format(item))
          # Otherwise, add to list of levels up to and including the specified level
          levelset.update(self._levellist[:self._levellist.index(item)+1])
        return levelset

    def _pars_check(self, key, value, contains=False, add=""):
        val = ""
        if key in self._pars:
            val = self._pars[key]
            if contains:
                if value in val:
                    return True
            else:
                if value==val:
                    return True
        if add:
            sep = " "
            if isinstance(add,str):
                sep = add

            if contains and val:
                    self.set({key:val+sep+value})
            else:
                self.set({key:value})
            return True
        return False

    def compute(self, level=["distortions"]):
        """
        compute(level=["distortions"])

        Main function, execute all the _init methods for all desired modules.
        This is called in MontePython, and this ensures that the Class instance
        of this class contains all the relevant quantities. Then, one can deduce
        Pk, Cl, etc...

        Parameters
        ----------
        level : list
                list of the last module desired. The internal function
                _check_task_dependency will then add to this list all the
                necessary modules to compute in order to initialize this last
                one. The default last module is "lensing".

        .. warning::

            level default value should be left as an array (it was creating
            problem when casting as a set later on, in _check_task_dependency)

        """
        cdef ErrorMsg errmsg

        # Check if this function ran before (self.computed should be true), and
        # if no other modules were requested, i.e. if self.ncp contains level.
        # If it is the case, simply stop the execution of the function.
        # self.ncp holds every module up to the last one computed, so this needs
        # no call to _check_task_dependency, which costs more than the rest of
        # this check: the methods in classy.py call compute() each time.
        if self.computed and self.ncp.issuperset([level] if isinstance(level, str) else level):
            return

        # Append to the list level all the modules necessary to compute.
        level = self._check_task_dependency(level)

        # Check if already allocated to prevent memory leaks
        if self.allocated:
            self.struct_cleanup()

        # Otherwise, proceed with the normal computation.
        self.computed = False

        # Equivalent of writing a parameter file
        self._fillparfile()

        # self.ncp will contain the list of computed modules (under the form of
        # a set, instead of a python list)
        self.ncp=set()
        # Up until the empty set, all modules are allocated
        # (And then we successively keep track of the ones we allocate additionally)
        self.allocated = True
        # The tables computed from here on belong to the current parameters
        self._set_out_of_date(False)

        # --------------------------------------------------------------------
        # Check the presence for all CLASS modules in the list 'level'. If a
        # module is found in level, executure its "_init" method.
        # --------------------------------------------------------------------
        # The input module should raise a CosmoSevereError, because
        # non-understood parameters asked to the wrapper is a problematic
        # situation.
        if "input" in level:
            if input_read_from_file(&self.struct_fc, self.pr.struct_ptr(), self.ba.struct_ptr(), self.th.struct_ptr(),
                                    self.pt.struct_ptr(), self.tr.struct_ptr(), self.pm.struct_ptr(), self.hr.struct_ptr(),
                                    self.fo.struct_ptr(), self.le.struct_ptr(), self.sd.struct_ptr(), self.op.struct_ptr(), errmsg) == _FAILURE_:
                raise CosmoSevereError(errmsg)
            self.ncp.add("input")
            self.ba._input_filled = True
            self.th._input_filled = True
            self.pt._input_filled = True
            # This part is done to list all the unread parameters, for debugging
            problem_flag = False
            problematic_parameters = []
            for i in range(self.struct_fc.size):
                if self.struct_fc.read[i] == _FALSE_:
                    problem_flag = True
                    problematic_parameters.append(self.struct_fc.name[i].decode())
            if problem_flag:
                raise CosmoSevereError(
                    "Class did not read input parameter(s): %s\n" % ', '.join(
                    problematic_parameters))

        # The following list of computation is straightforward. If the "_init"
        # methods fail, call `struct_cleanup` and raise a CosmoComputationError
        # with the error message from the faulty module of CLASS.
        if "background" in level:
            if background_init(self.pr.struct_ptr(), self.ba.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.ba.error_message)
            self.ncp.add("background")

        if "thermodynamics" in level:
            if thermodynamics_init(self.pr.struct_ptr(), self.ba.struct_ptr(),
                                   self.th.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.th.error_message)
            self.ncp.add("thermodynamics")

        if "perturbations" in level:
            if perturbations_init(self.pr.struct_ptr(),self.ba.struct_ptr(),
                            self.th.struct_ptr(), self.pt.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.pt.error_message)
            self.ncp.add("perturbations")

        if "primordial" in level:
            if primordial_init(self.pr.struct_ptr(), self.pt.struct_ptr(),
                               self.pm.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.pm.error_message)
            self.ncp.add("primordial")

        if "fourier" in level:
            if fourier_init(self.pr.struct_ptr(), self.ba.struct_ptr(), self.th.struct_ptr(),
                            self.pt.struct_ptr(), self.pm.struct_ptr(), self.fo.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.fo.error_message)
            self.ncp.add("fourier")

        if "transfer" in level:
            if transfer_init(self.pr.struct_ptr(), self.ba.struct_ptr(), self.th.struct_ptr(),
                             self.pt.struct_ptr(), self.fo.struct_ptr(), self.tr.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.tr.error_message)
            self.ncp.add("transfer")

        if "harmonic" in level:
            if harmonic_init(self.pr.struct_ptr(), self.ba.struct_ptr(), self.pt.struct_ptr(),
                             self.pm.struct_ptr(), self.fo.struct_ptr(), self.tr.struct_ptr(),
                             self.hr.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.hr.error_message)
            self.ncp.add("harmonic")

        if "lensing" in level:
            if lensing_init(self.pr.struct_ptr(), self.pt.struct_ptr(), self.hr.struct_ptr(),
                            self.fo.struct_ptr(), self.le.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.le.error_message)
            self.ncp.add("lensing")

        if "distortions" in level:
            if distortions_init(self.pr.struct_ptr(), self.ba.struct_ptr(), self.th.struct_ptr(),
                                self.pt.struct_ptr(), self.pm.struct_ptr(), self.sd.struct_ptr()) == _FAILURE_:
                self.struct_cleanup()
                raise CosmoComputationError(self.sd.error_message)
            self.ncp.add("distortions")

        self.computed = True

        # At this point, the cosmological instance contains everything needed. The
        # following functions are only to output the desired numbers
        return


##############################################################
#     AUTOMATICALLY GENERATED FILE! NEVER EDIT MANUALLY!     #
##############################################################
# classy_auto.pyx ends with the classes matching each        #
# C-module's structure (Ba, Th, Pt, ...), exposing the       #
# enums, variables and arrays of each struct, as well as     #
# the C-module's external functions wrapped with cython      #
# Generated automatically by parsing the C code with         #
# python/classy_auto_gen/generator/generate_structures.py    #
##############################################################

# -------------------------- background structure --------------------------
cdef class Ba:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef background _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef background* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date
    # Set by compute() when the input module allocated arrays of this structure
    cdef bint _input_filled

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            background_free(&self._internal_struct)
        elif self._input_filled:
            background_free_input(&self._internal_struct)
        self._input_filled = False

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("background is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("background is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    @property
    def CLP(self):
        return CLP
    @property
    def EDE(self):
        return EDE

    @property
    def varconst_none(self):
        return varconst_none
    @property
    def varconst_instant(self):
        return varconst_instant

    @property
    def short_info(self):
        return short_info
    @property
    def normal_info(self):
        return normal_info
    @property
    def long_info(self):
        return long_info

    @property
    def inter_normal(self):
        return inter_normal
    @property
    def inter_closeby(self):
        return inter_closeby

    # Second, all single-valued fields of this structure

    @property
    def H0(self):
        return self._internal_struct.H0
    @property
    def h(self):
        return self._internal_struct.h
    @property
    def Omega0_g(self):
        return self._internal_struct.Omega0_g
    @property
    def T_cmb(self):
        return self._internal_struct.T_cmb
    @property
    def Omega0_b(self):
        return self._internal_struct.Omega0_b
    @property
    def Omega0_ur(self):
        return self._internal_struct.Omega0_ur
    @property
    def Omega0_cdm(self):
        return self._internal_struct.Omega0_cdm
    @property
    def Omega0_idm(self):
        return self._internal_struct.Omega0_idm
    @property
    def Omega0_idr(self):
        return self._internal_struct.Omega0_idr
    @property
    def T_idr(self):
        return self._internal_struct.T_idr
    @property
    def Omega0_dcdmdr(self):
        return self._internal_struct.Omega0_dcdmdr
    @property
    def Omega_ini_dcdm(self):
        return self._internal_struct.Omega_ini_dcdm
    @property
    def Gamma_dcdm(self):
        return self._internal_struct.Gamma_dcdm
    @property
    def tau_dcdm(self):
        return self._internal_struct.tau_dcdm
    @property
    def N_ncdm(self):
        return self._internal_struct.N_ncdm
    @property
    def Omega0_ncdm_tot(self):
        return self._internal_struct.Omega0_ncdm_tot
    @property
    def Omega0_k(self):
        return self._internal_struct.Omega0_k
    @property
    def Omega0_lambda(self):
        return self._internal_struct.Omega0_lambda
    @property
    def Omega0_fld(self):
        return self._internal_struct.Omega0_fld
    @property
    def Omega0_scf(self):
        return self._internal_struct.Omega0_scf
    @property
    def use_ppf(self):
        return self._internal_struct.use_ppf
    @property
    def c_gamma_over_c_fld(self):
        return self._internal_struct.c_gamma_over_c_fld
    @property
    def fluid_equation_of_state(self):
        return self._internal_struct.fluid_equation_of_state
    @property
    def w0_fld(self):
        return self._internal_struct.w0_fld
    @property
    def wa_fld(self):
        return self._internal_struct.wa_fld
    @property
    def cs2_fld(self):
        return self._internal_struct.cs2_fld
    @property
    def Omega_EDE(self):
        return self._internal_struct.Omega_EDE
    @property
    def attractor_ic_scf(self):
        return self._internal_struct.attractor_ic_scf
    @property
    def scf_tuning_index(self):
        return self._internal_struct.scf_tuning_index
    @property
    def phi_ini_scf(self):
        return self._internal_struct.phi_ini_scf
    @property
    def phi_prime_ini_scf(self):
        return self._internal_struct.phi_prime_ini_scf
    @property
    def scf_parameters_size(self):
        return self._internal_struct.scf_parameters_size
    @property
    def varconst_alpha(self):
        return self._internal_struct.varconst_alpha
    @property
    def varconst_me(self):
        return self._internal_struct.varconst_me
    @property
    def varconst_dep(self):
        return self._internal_struct.varconst_dep
    @property
    def varconst_transition_redshift(self):
        return self._internal_struct.varconst_transition_redshift
    @property
    def age(self):
        return self._internal_struct.age
    @property
    def conformal_age(self):
        return self._internal_struct.conformal_age
    @property
    def K(self):
        return self._internal_struct.K
    @property
    def sgnK(self):
        return self._internal_struct.sgnK
    @property
    def Neff(self):
        return self._internal_struct.Neff
    @property
    def Omega0_dcdm(self):
        return self._internal_struct.Omega0_dcdm
    @property
    def Omega0_dr(self):
        return self._internal_struct.Omega0_dr
    @property
    def Omega0_m(self):
        return self._internal_struct.Omega0_m
    @property
    def Omega0_r(self):
        return self._internal_struct.Omega0_r
    @property
    def Omega0_de(self):
        return self._internal_struct.Omega0_de
    @property
    def Omega0_nfsm(self):
        return self._internal_struct.Omega0_nfsm
    @property
    def a_eq(self):
        return self._internal_struct.a_eq
    @property
    def H_eq(self):
        return self._internal_struct.H_eq
    @property
    def z_eq(self):
        return self._internal_struct.z_eq
    @property
    def tau_eq(self):
        return self._internal_struct.tau_eq
    @property
    def index_bg_a(self):
        return self._internal_struct.index_bg_a
    @property
    def index_bg_H(self):
        return self._internal_struct.index_bg_H
    @property
    def index_bg_H_prime(self):
        return self._internal_struct.index_bg_H_prime
    @property
    def index_bg_rho_g(self):
        return self._internal_struct.index_bg_rho_g
    @property
    def index_bg_rho_b(self):
        return self._internal_struct.index_bg_rho_b
    @property
    def index_bg_rho_cdm(self):
        return self._internal_struct.index_bg_rho_cdm
    @property
    def index_bg_rho_idm(self):
        return self._internal_struct.index_bg_rho_idm
    @property
    def index_bg_rho_lambda(self):
        return self._internal_struct.index_bg_rho_lambda
    @property
    def index_bg_rho_fld(self):
        return self._internal_struct.index_bg_rho_fld
    @property
    def index_bg_w_fld(self):
        return self._internal_struct.index_bg_w_fld
    @property
    def index_bg_rho_idr(self):
        return self._internal_struct.index_bg_rho_idr
    @property
    def index_bg_rho_ur(self):
        return self._internal_struct.index_bg_rho_ur
    @property
    def index_bg_rho_dcdm(self):
        return self._internal_struct.index_bg_rho_dcdm
    @property
    def index_bg_rho_dr(self):
        return self._internal_struct.index_bg_rho_dr
    @property
    def index_bg_phi_scf(self):
        return self._internal_struct.index_bg_phi_scf
    @property
    def index_bg_phi_prime_scf(self):
        return self._internal_struct.index_bg_phi_prime_scf
    @property
    def index_bg_V_scf(self):
        return self._internal_struct.index_bg_V_scf
    @property
    def index_bg_dV_scf(self):
        return self._internal_struct.index_bg_dV_scf
    @property
    def index_bg_ddV_scf(self):
        return self._internal_struct.index_bg_ddV_scf
    @property
    def index_bg_rho_scf(self):
        return self._internal_struct.index_bg_rho_scf
    @property
    def index_bg_p_scf(self):
        return self._internal_struct.index_bg_p_scf
    @property
    def index_bg_p_prime_scf(self):
        return self._internal_struct.index_bg_p_prime_scf
    @property
    def index_bg_rho_ncdm1(self):
        return self._internal_struct.index_bg_rho_ncdm1
    @property
    def index_bg_p_ncdm1(self):
        return self._internal_struct.index_bg_p_ncdm1
    @property
    def index_bg_pseudo_p_ncdm1(self):
        return self._internal_struct.index_bg_pseudo_p_ncdm1
    @property
    def index_bg_rho_tot(self):
        return self._internal_struct.index_bg_rho_tot
    @property
    def index_bg_p_tot(self):
        return self._internal_struct.index_bg_p_tot
    @property
    def index_bg_p_tot_prime(self):
        return self._internal_struct.index_bg_p_tot_prime
    @property
    def index_bg_Omega_r(self):
        return self._internal_struct.index_bg_Omega_r
    @property
    def index_bg_rho_crit(self):
        return self._internal_struct.index_bg_rho_crit
    @property
    def index_bg_Omega_m(self):
        return self._internal_struct.index_bg_Omega_m
    @property
    def index_bg_conf_distance(self):
        return self._internal_struct.index_bg_conf_distance
    @property
    def index_bg_ang_distance(self):
        return self._internal_struct.index_bg_ang_distance
    @property
    def index_bg_lum_distance(self):
        return self._internal_struct.index_bg_lum_distance
    @property
    def index_bg_time(self):
        return self._internal_struct.index_bg_time
    @property
    def index_bg_rs(self):
        return self._internal_struct.index_bg_rs
    @property
    def index_bg_D(self):
        return self._internal_struct.index_bg_D
    @property
    def index_bg_f(self):
        return self._internal_struct.index_bg_f
    @property
    def index_bg_varc_alpha(self):
        return self._internal_struct.index_bg_varc_alpha
    @property
    def index_bg_varc_me(self):
        return self._internal_struct.index_bg_varc_me
    @property
    def bg_size_short(self):
        return self._internal_struct.bg_size_short
    @property
    def bg_size_normal(self):
        return self._internal_struct.bg_size_normal
    @property
    def bg_size(self):
        return self._internal_struct.bg_size
    @property
    def bt_size(self):
        return self._internal_struct.bt_size
    @property
    def index_bi_rho_dcdm(self):
        return self._internal_struct.index_bi_rho_dcdm
    @property
    def index_bi_rho_dr(self):
        return self._internal_struct.index_bi_rho_dr
    @property
    def index_bi_rho_fld(self):
        return self._internal_struct.index_bi_rho_fld
    @property
    def index_bi_phi_scf(self):
        return self._internal_struct.index_bi_phi_scf
    @property
    def index_bi_phi_prime_scf(self):
        return self._internal_struct.index_bi_phi_prime_scf
    @property
    def index_bi_time(self):
        return self._internal_struct.index_bi_time
    @property
    def index_bi_rs(self):
        return self._internal_struct.index_bi_rs
    @property
    def index_bi_tau(self):
        return self._internal_struct.index_bi_tau
    @property
    def index_bi_D(self):
        return self._internal_struct.index_bi_D
    @property
    def index_bi_D_prime(self):
        return self._internal_struct.index_bi_D_prime
    @property
    def bi_B_size(self):
        return self._internal_struct.bi_B_size
    @property
    def bi_size(self):
        return self._internal_struct.bi_size
    @property
    def has_cdm(self):
        return self._internal_struct.has_cdm
    @property
    def has_idm(self):
        return self._internal_struct.has_idm
    @property
    def has_dcdm(self):
        return self._internal_struct.has_dcdm
    @property
    def has_dr(self):
        return self._internal_struct.has_dr
    @property
    def has_scf(self):
        return self._internal_struct.has_scf
    @property
    def has_ncdm(self):
        return self._internal_struct.has_ncdm
    @property
    def has_lambda(self):
        return self._internal_struct.has_lambda
    @property
    def has_fld(self):
        return self._internal_struct.has_fld
    @property
    def has_ur(self):
        return self._internal_struct.has_ur
    @property
    def has_idr(self):
        return self._internal_struct.has_idr
    @property
    def has_curvature(self):
        return self._internal_struct.has_curvature
    @property
    def has_varconst(self):
        return self._internal_struct.has_varconst
    @property
    def shooting_failed(self):
        return self._internal_struct.shooting_failed
    @property
    def number_of_titles(self):
        return self._internal_struct.number_of_titles
    @property
    def data_size(self):
        return self._internal_struct.data_size
    @property
    def background_verbose(self):
        return self._internal_struct.background_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Third, only the relevant array-valued fields of this structure
    # we only include those declared in array_properties.yaml

    @property
    def m_ncdm_in_eV(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.N_ncdm]> self._internal_struct.m_ncdm_in_eV).copy()

    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def background_at_z(self, double a_rel, vecback_format return_format, interpolation_method inter_mode):
        self._check()

        cdef int last_index
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pvecback = np.zeros((self._internal_struct.bg_size), 'float64')

        if background_at_z(&self._internal_struct, a_rel, return_format, inter_mode, &last_index, <double *> array_pvecback.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return last_index, array_pvecback


    def background_at_tau(self, double tau, vecback_format return_format, interpolation_method inter_mode):
        self._check()

        cdef int last_index
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pvecback = np.zeros((self._internal_struct.bg_size), 'float64')

        if background_at_tau(&self._internal_struct, tau, return_format, inter_mode, &last_index, <double *> array_pvecback.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return last_index, array_pvecback


    def background_tau_of_z(self, double z):
        self._check()

        cdef double tau

        if background_tau_of_z(&self._internal_struct, z, &tau)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return tau


    def background_z_of_tau(self, double tau):
        self._check()

        cdef double z

        if background_z_of_tau(&self._internal_struct, tau, &z)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return z


    def background_functions(self, double a_rel, np.ndarray[double, ndim=1, mode='c'] pvecback_B, vecback_format return_format):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pvecback = np.zeros((self._internal_struct.bg_size), 'float64')

        if background_functions(&self._internal_struct, a_rel, <double *> pvecback_B.data, return_format, <double *> array_pvecback.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_pvecback


    def background_w_fld(self, double a):
        self._check()

        cdef double w_fld
        cdef double dw_over_da_fld
        cdef double integral_fld

        if background_w_fld(&self._internal_struct, a, &w_fld, &dw_over_da_fld, &integral_fld)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return w_fld, dw_over_da_fld, integral_fld


    def background_varconst_of_z(self, double z):
        self._check()

        cdef double alpha
        cdef double me

        if background_varconst_of_z(&self._internal_struct, z, &alpha, &me)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return alpha, me


    def background_output_titles(self):
        self._check()

        cdef char *titles
        titles = <char*>calloc(_MAXTITLESTRINGLENGTH_, sizeof(char))

        if background_output_titles(&self._internal_struct, titles)==_FAILURE_:
            free(titles)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_titles = <bytes> titles

        free(titles)
        return string_titles


    def background_output_data(self):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size), 'float64')

        if background_output_data(&self._internal_struct, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data



# -------------------------- thermodynamics structure --------------------------
cdef class Th:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef thermodynamics _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef thermodynamics* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date
    # Set by compute() when the input module allocated arrays of this structure
    cdef bint _input_filled

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            thermodynamics_free(&self._internal_struct)
        elif self._input_filled:
            thermodynamics_free_input(&self._internal_struct)
        self._input_filled = False

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("thermodynamics is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("thermodynamics is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving

    # Define all pointers to C structs/python modules that this specific module depends on
    cdef background* _ptr_to_ba
    cdef Ba _ba_instance # For python reference counting

    # Define the __cinit__ that allocates all C struct/python module pointers
    def __cinit__(self, Ba ba_instance):
        self._ba_instance = ba_instance
        self._ptr_to_ba = ba_instance.struct_ptr()

    # First, all enum entries related to this structure

    @property
    def recfast(self):
        return recfast
    @property
    def hyrec(self):
        return hyrec

    @property
    def reio_none(self):
        return reio_none
    @property
    def reio_camb(self):
        return reio_camb
    @property
    def reio_bins_tanh(self):
        return reio_bins_tanh
    @property
    def reio_half_tanh(self):
        return reio_half_tanh
    @property
    def reio_many_tanh(self):
        return reio_many_tanh
    @property
    def reio_inter(self):
        return reio_inter

    @property
    def reio_z(self):
        return reio_z
    @property
    def reio_tau(self):
        return reio_tau

    # Second, all single-valued fields of this structure

    @property
    def YHe(self):
        return self._internal_struct.YHe
    @property
    def bbn_alpha_sensitivity(self):
        return self._internal_struct.bbn_alpha_sensitivity
    @property
    def recombination(self):
        return self._internal_struct.recombination
    @property
    def recfast_photoion_mode(self):
        return self._internal_struct.recfast_photoion_mode
    @property
    def reio_parametrization(self):
        return self._internal_struct.reio_parametrization
    @property
    def reio_z_or_tau(self):
        return self._internal_struct.reio_z_or_tau
    @property
    def tau_reio(self):
        return self._internal_struct.tau_reio
    @property
    def z_reio(self):
        return self._internal_struct.z_reio
    @property
    def compute_cb2_derivatives(self):
        return self._internal_struct.compute_cb2_derivatives
    @property
    def compute_damping_scale(self):
        return self._internal_struct.compute_damping_scale
    @property
    def has_idm_b(self):
        return self._internal_struct.has_idm_b
    @property
    def has_idm_g(self):
        return self._internal_struct.has_idm_g
    @property
    def has_idm_dr(self):
        return self._internal_struct.has_idm_dr
    @property
    def reionization_width(self):
        return self._internal_struct.reionization_width
    @property
    def reionization_exponent(self):
        return self._internal_struct.reionization_exponent
    @property
    def helium_fullreio_redshift(self):
        return self._internal_struct.helium_fullreio_redshift
    @property
    def helium_fullreio_width(self):
        return self._internal_struct.helium_fullreio_width
    @property
    def binned_reio_num(self):
        return self._internal_struct.binned_reio_num
    @property
    def binned_reio_step_sharpness(self):
        return self._internal_struct.binned_reio_step_sharpness
    @property
    def many_tanh_num(self):
        return self._internal_struct.many_tanh_num
    @property
    def many_tanh_width(self):
        return self._internal_struct.many_tanh_width
    @property
    def reio_inter_num(self):
        return self._internal_struct.reio_inter_num
    @property
    def has_exotic_injection(self):
        return self._internal_struct.has_exotic_injection
    @property
    def annihilation(self):
        return self._internal_struct.annihilation
    @property
    def has_on_the_spot(self):
        return self._internal_struct.has_on_the_spot
    @property
    def decay(self):
        return self._internal_struct.decay
    @property
    def annihilation_variation(self):
        return self._internal_struct.annihilation_variation
    @property
    def annihilation_z(self):
        return self._internal_struct.annihilation_z
    @property
    def annihilation_zmax(self):
        return self._internal_struct.annihilation_zmax
    @property
    def annihilation_zmin(self):
        return self._internal_struct.annihilation_zmin
    @property
    def annihilation_f_halo(self):
        return self._internal_struct.annihilation_f_halo
    @property
    def annihilation_z_halo(self):
        return self._internal_struct.annihilation_z_halo
    @property
    def has_varconst(self):
        return self._internal_struct.has_varconst
    @property
    def index_th_xe(self):
        return self._internal_struct.index_th_xe
    @property
    def index_th_dkappa(self):
        return self._internal_struct.index_th_dkappa
    @property
    def index_th_kappa_b(self):
        return self._internal_struct.index_th_kappa_b
    @property
    def index_th_ddkappa(self):
        return self._internal_struct.index_th_ddkappa
    @property
    def index_th_dddkappa(self):
        return self._internal_struct.index_th_dddkappa
    @property
    def index_th_exp_m_kappa(self):
        return self._internal_struct.index_th_exp_m_kappa
    @property
    def index_th_g(self):
        return self._internal_struct.index_th_g
    @property
    def index_th_dg(self):
        return self._internal_struct.index_th_dg
    @property
    def index_th_ddg(self):
        return self._internal_struct.index_th_ddg
    @property
    def index_th_T_idm(self):
        return self._internal_struct.index_th_T_idm
    @property
    def index_th_c2_idm(self):
        return self._internal_struct.index_th_c2_idm
    @property
    def index_th_T_idr(self):
        return self._internal_struct.index_th_T_idr
    @property
    def index_th_dmu_idm_dr(self):
        return self._internal_struct.index_th_dmu_idm_dr
    @property
    def index_th_ddmu_idm_dr(self):
        return self._internal_struct.index_th_ddmu_idm_dr
    @property
    def index_th_dddmu_idm_dr(self):
        return self._internal_struct.index_th_dddmu_idm_dr
    @property
    def index_th_dmu_idr(self):
        return self._internal_struct.index_th_dmu_idr
    @property
    def index_th_tau_idm_dr(self):
        return self._internal_struct.index_th_tau_idm_dr
    @property
    def index_th_tau_idr(self):
        return self._internal_struct.index_th_tau_idr
    @property
    def index_th_g_idm_dr(self):
        return self._internal_struct.index_th_g_idm_dr
    @property
    def index_th_dmu_idm_g(self):
        return self._internal_struct.index_th_dmu_idm_g
    @property
    def index_th_ddmu_idm_g(self):
        return self._internal_struct.index_th_ddmu_idm_g
    @property
    def index_th_dddmu_idm_g(self):
        return self._internal_struct.index_th_dddmu_idm_g
    @property
    def index_th_exp_mu_idm_g(self):
        return self._internal_struct.index_th_exp_mu_idm_g
    @property
    def index_th_R_idm_b(self):
        return self._internal_struct.index_th_R_idm_b
    @property
    def index_th_dR_idm_b(self):
        return self._internal_struct.index_th_dR_idm_b
    @property
    def index_th_ddR_idm_b(self):
        return self._internal_struct.index_th_ddR_idm_b
    @property
    def index_th_Tb(self):
        return self._internal_struct.index_th_Tb
    @property
    def index_th_dTb(self):
        return self._internal_struct.index_th_dTb
    @property
    def index_th_wb(self):
        return self._internal_struct.index_th_wb
    @property
    def index_th_cb2(self):
        return self._internal_struct.index_th_cb2
    @property
    def index_th_dcb2(self):
        return self._internal_struct.index_th_dcb2
    @property
    def index_th_ddcb2(self):
        return self._internal_struct.index_th_ddcb2
    @property
    def index_th_rate(self):
        return self._internal_struct.index_th_rate
    @property
    def index_th_r_d(self):
        return self._internal_struct.index_th_r_d
    @property
    def th_size(self):
        return self._internal_struct.th_size
    @property
    def tt_size(self):
        return self._internal_struct.tt_size
    @property
    def z_rec(self):
        return self._internal_struct.z_rec
    @property
    def tau_rec(self):
        return self._internal_struct.tau_rec
    @property
    def rs_rec(self):
        return self._internal_struct.rs_rec
    @property
    def ds_rec(self):
        return self._internal_struct.ds_rec
    @property
    def ra_rec(self):
        return self._internal_struct.ra_rec
    @property
    def da_rec(self):
        return self._internal_struct.da_rec
    @property
    def rd_rec(self):
        return self._internal_struct.rd_rec
    @property
    def z_star(self):
        return self._internal_struct.z_star
    @property
    def tau_star(self):
        return self._internal_struct.tau_star
    @property
    def rs_star(self):
        return self._internal_struct.rs_star
    @property
    def ds_star(self):
        return self._internal_struct.ds_star
    @property
    def ra_star(self):
        return self._internal_struct.ra_star
    @property
    def da_star(self):
        return self._internal_struct.da_star
    @property
    def rd_star(self):
        return self._internal_struct.rd_star
    @property
    def z_d(self):
        return self._internal_struct.z_d
    @property
    def tau_d(self):
        return self._internal_struct.tau_d
    @property
    def ds_d(self):
        return self._internal_struct.ds_d
    @property
    def rs_d(self):
        return self._internal_struct.rs_d
    @property
    def conf_time_reio(self):
        return self._internal_struct.conf_time_reio
    @property
    def tau_cut(self):
        return self._internal_struct.tau_cut
    @property
    def angular_rescaling(self):
        return self._internal_struct.angular_rescaling
    @property
    def tau_free_streaming(self):
        return self._internal_struct.tau_free_streaming
    @property
    def tau_idr_free_streaming(self):
        return self._internal_struct.tau_idr_free_streaming
    @property
    def tau_idr(self):
        return self._internal_struct.tau_idr
    @property
    def tau_idm_dr(self):
        return self._internal_struct.tau_idm_dr
    @property
    def tau_ini(self):
        return self._internal_struct.tau_ini
    @property
    def fHe(self):
        return self._internal_struct.fHe
    @property
    def n_e(self):
        return self._internal_struct.n_e
    @property
    def m_idm(self):
        return self._internal_struct.m_idm
    @property
    def a_idm_dr(self):
        return self._internal_struct.a_idm_dr
    @property
    def b_idr(self):
        return self._internal_struct.b_idr
    @property
    def n_index_idm_dr(self):
        return self._internal_struct.n_index_idm_dr
    @property
    def cross_idm_b(self):
        return self._internal_struct.cross_idm_b
    @property
    def n_index_idm_b(self):
        return self._internal_struct.n_index_idm_b
    @property
    def n_coeff_idm_b(self):
        return self._internal_struct.n_coeff_idm_b
    @property
    def cross_idm_g(self):
        return self._internal_struct.cross_idm_g
    @property
    def u_idm_g(self):
        return self._internal_struct.u_idm_g
    @property
    def n_index_idm_g(self):
        return self._internal_struct.n_index_idm_g
    @property
    def inter_normal(self):
        return self._internal_struct.inter_normal
    @property
    def inter_closeby(self):
        return self._internal_struct.inter_closeby
    @property
    def thermodynamics_verbose(self):
        return self._internal_struct.thermodynamics_verbose
    @property
    def hyrec_verbose(self):
        return self._internal_struct.hyrec_verbose
    @property
    def number_of_titles(self):
        return self._internal_struct.number_of_titles
    @property
    def data_size(self):
        return self._internal_struct.data_size
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def thermodynamics_at_z(self, double z, interpolation_method inter_mode, np.ndarray[double, ndim=1, mode='c'] pvecback):
        self._check()

        cdef int last_index
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pvecthermo = np.zeros((self._internal_struct.th_size), 'float64')

        if thermodynamics_at_z(self._ptr_to_ba, &self._internal_struct, z, inter_mode, &last_index, <double *> pvecback.data, <double *> array_pvecthermo.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return last_index, array_pvecthermo


    def thermodynamics_output_titles(self):
        self._check()

        cdef char *titles
        titles = <char*>calloc(_MAXTITLESTRINGLENGTH_, sizeof(char))

        if thermodynamics_output_titles(self._ptr_to_ba, &self._internal_struct, titles)==_FAILURE_:
            free(titles)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_titles = <bytes> titles

        free(titles)
        return string_titles


    def thermodynamics_output_data(self):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size), 'float64')

        if thermodynamics_output_data(self._ptr_to_ba, &self._internal_struct, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data



# -------------------------- perturbations structure --------------------------
cdef class Pt:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef perturbations _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef perturbations* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date
    # Set by compute() when the input module allocated arrays of this structure
    cdef bint _input_filled

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            perturbations_free(&self._internal_struct)
        elif self._input_filled:
            perturbations_free_input(&self._internal_struct)
        self._input_filled = False

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("perturbations is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("perturbations is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving

    # Define all pointers to C structs/python modules that this specific module depends on
    cdef background* _ptr_to_ba
    cdef Ba _ba_instance # For python reference counting

    # Define the __cinit__ that allocates all C struct/python module pointers
    def __cinit__(self, Ba ba_instance):
        self._ba_instance = ba_instance
        self._ptr_to_ba = ba_instance.struct_ptr()

    # First, all enum entries related to this structure

    @property
    def tca_on(self):
        return tca_on
    @property
    def tca_off(self):
        return tca_off

    @property
    def rsa_off(self):
        return rsa_off
    @property
    def rsa_on(self):
        return rsa_on

    @property
    def tca_idm_dr_on(self):
        return tca_idm_dr_on
    @property
    def tca_idm_dr_off(self):
        return tca_idm_dr_off

    @property
    def rsa_idr_off(self):
        return rsa_idr_off
    @property
    def rsa_idr_on(self):
        return rsa_idr_on

    @property
    def ufa_off(self):
        return ufa_off
    @property
    def ufa_on(self):
        return ufa_on

    @property
    def ncdmfa_off(self):
        return ncdmfa_off
    @property
    def ncdmfa_on(self):
        return ncdmfa_on

    @property
    def first_order_MB(self):
        return first_order_MB
    @property
    def first_order_CAMB(self):
        return first_order_CAMB
    @property
    def first_order_CLASS(self):
        return first_order_CLASS
    @property
    def second_order_CRS(self):
        return second_order_CRS
    @property
    def second_order_CLASS(self):
        return second_order_CLASS
    @property
    def compromise_CLASS(self):
        return compromise_CLASS

    @property
    def rsa_null(self):
        return rsa_null
    @property
    def rsa_MD(self):
        return rsa_MD
    @property
    def rsa_MD_with_reio(self):
        return rsa_MD_with_reio
    @property
    def rsa_none(self):
        return rsa_none

    @property
    def idr_free_streaming(self):
        return idr_free_streaming
    @property
    def idr_fluid(self):
        return idr_fluid

    @property
    def rsa_idr_none(self):
        return rsa_idr_none
    @property
    def rsa_idr_MD(self):
        return rsa_idr_MD

    @property
    def ufa_mb(self):
        return ufa_mb
    @property
    def ufa_hu(self):
        return ufa_hu
    @property
    def ufa_CLASS(self):
        return ufa_CLASS
    @property
    def ufa_none(self):
        return ufa_none

    @property
    def ncdmfa_mb(self):
        return ncdmfa_mb
    @property
    def ncdmfa_hu(self):
        return ncdmfa_hu
    @property
    def ncdmfa_CLASS(self):
        return ncdmfa_CLASS
    @property
    def ncdmfa_none(self):
        return ncdmfa_none

    @property
    def tm_photons_only(self):
        return tm_photons_only
    @property
    def tm_massless_approximation(self):
        return tm_massless_approximation
    @property
    def tm_exact(self):
        return tm_exact

    @property
    def vm_massless_approximation(self):
        return vm_massless_approximation
    @property
    def vm_exact(self):
        return vm_exact

    @property
    def newtonian(self):
        return newtonian
    @property
    def synchronous(self):
        return synchronous

    @property
    def optimal(self):
        return optimal
    @property
    def tam(self):
        return tam

    @property
    def gaussian(self):
        return gaussian
    @property
    def tophat(self):
        return tophat
    @property
    def dirac(self):
        return dirac
    @property
    def tabulated(self):
        return tabulated

    # Second, all single-valued fields of this structure

    @property
    def has_perturbations(self):
        return self._internal_struct.has_perturbations
    @property
    def has_cls(self):
        return self._internal_struct.has_cls
    @property
    def has_scalars(self):
        return self._internal_struct.has_scalars
    @property
    def has_vectors(self):
        return self._internal_struct.has_vectors
    @property
    def has_tensors(self):
        return self._internal_struct.has_tensors
    @property
    def has_ad(self):
        return self._internal_struct.has_ad
    @property
    def has_bi(self):
        return self._internal_struct.has_bi
    @property
    def has_cdi(self):
        return self._internal_struct.has_cdi
    @property
    def has_nid(self):
        return self._internal_struct.has_nid
    @property
    def has_niv(self):
        return self._internal_struct.has_niv
    @property
    def has_iso_v(self):
        return self._internal_struct.has_iso_v
    @property
    def has_oct_v(self):
        return self._internal_struct.has_oct_v
    @property
    def has_perturbed_recombination(self):
        return self._internal_struct.has_perturbed_recombination
    @property
    def tensor_method(self):
        return self._internal_struct.tensor_method
    @property
    def vector_method(self):
        return self._internal_struct.vector_method
    @property
    def evolve_tensor_ur(self):
        return self._internal_struct.evolve_tensor_ur
    @property
    def evolve_tensor_ncdm(self):
        return self._internal_struct.evolve_tensor_ncdm
    @property
    def evolve_vector_ur(self):
        return self._internal_struct.evolve_vector_ur
    @property
    def evolve_vector_ncdm(self):
        return self._internal_struct.evolve_vector_ncdm
    @property
    def has_cl_cmb_temperature(self):
        return self._internal_struct.has_cl_cmb_temperature
    @property
    def has_cl_cmb_polarization(self):
        return self._internal_struct.has_cl_cmb_polarization
    @property
    def has_cl_cmb_lensing_potential(self):
        return self._internal_struct.has_cl_cmb_lensing_potential
    @property
    def has_cl_lensing_potential(self):
        return self._internal_struct.has_cl_lensing_potential
    @property
    def has_cl_number_count(self):
        return self._internal_struct.has_cl_number_count
    @property
    def has_pk_matter(self):
        return self._internal_struct.has_pk_matter
    @property
    def has_density_transfers(self):
        return self._internal_struct.has_density_transfers
    @property
    def has_velocity_transfers(self):
        return self._internal_struct.has_velocity_transfers
    @property
    def has_metricpotential_transfers(self):
        return self._internal_struct.has_metricpotential_transfers
    @property
    def has_Nbody_gauge_transfers(self):
        return self._internal_struct.has_Nbody_gauge_transfers
    @property
    def has_vector_velocity_transfers(self):
        return self._internal_struct.has_vector_velocity_transfers
    @property
    def has_nl_corrections_based_on_delta_m(self):
        return self._internal_struct.has_nl_corrections_based_on_delta_m
    @property
    def has_nc_density(self):
        return self._internal_struct.has_nc_density
    @property
    def has_nc_rsd(self):
        return self._internal_struct.has_nc_rsd
    @property
    def has_nc_lens(self):
        return self._internal_struct.has_nc_lens
    @property
    def has_nc_gr(self):
        return self._internal_struct.has_nc_gr
    @property
    def l_scalar_max(self):
        return self._internal_struct.l_scalar_max
    @property
    def l_vector_max(self):
        return self._internal_struct.l_vector_max
    @property
    def l_tensor_max(self):
        return self._internal_struct.l_tensor_max
    @property
    def l_lss_max(self):
        return self._internal_struct.l_lss_max
    @property
    def k_max_for_pk(self):
        return self._internal_struct.k_max_for_pk
    @property
    def want_lcmb_full_limber(self):
        return self._internal_struct.want_lcmb_full_limber
    @property
    def selection_num(self):
        return self._internal_struct.selection_num
    @property
    def selection(self):
        return self._internal_struct.selection
    @property
    def selection_mean(self):
        return self._internal_struct.selection_mean
    @property
    def selection_width(self):
        return self._internal_struct.selection_width
    @property
    def switch_sw(self):
        return self._internal_struct.switch_sw
    @property
    def switch_eisw(self):
        return self._internal_struct.switch_eisw
    @property
    def switch_lisw(self):
        return self._internal_struct.switch_lisw
    @property
    def switch_dop(self):
        return self._internal_struct.switch_dop
    @property
    def switch_pol(self):
        return self._internal_struct.switch_pol
    @property
    def eisw_lisw_split_z(self):
        return self._internal_struct.eisw_lisw_split_z
    @property
    def store_perturbations(self):
        return self._internal_struct.store_perturbations
    @property
    def k_output_values_num(self):
        return self._internal_struct.k_output_values_num
    @property
    def k_output_values(self):
        return self._internal_struct.k_output_values
    @property
    def three_ceff2_ur(self):
        return self._internal_struct.three_ceff2_ur
    @property
    def three_cvis2_ur(self):
        return self._internal_struct.three_cvis2_ur
    @property
    def z_max_pk(self):
        return self._internal_struct.z_max_pk
    @property
    def idr_nature(self):
        return self._internal_struct.idr_nature
    @property
    def has_cmb(self):
        return self._internal_struct.has_cmb
    @property
    def has_lss(self):
        return self._internal_struct.has_lss
    @property
    def has_idm_dr(self):
        return self._internal_struct.has_idm_dr
    @property
    def has_idm_soundspeed(self):
        return self._internal_struct.has_idm_soundspeed
    @property
    def gauge(self):
        return self._internal_struct.gauge
    @property
    def has_matter_source_in_current_gauge(self):
        return self._internal_struct.has_matter_source_in_current_gauge
    @property
    def get_perturbations_in_current_gauge(self):
        return self._internal_struct.get_perturbations_in_current_gauge
    @property
    def hierarchy(self):
        return self._internal_struct.hierarchy
    @property
    def index_md_scalars(self):
        return self._internal_struct.index_md_scalars
    @property
    def index_md_tensors(self):
        return self._internal_struct.index_md_tensors
    @property
    def index_md_vectors(self):
        return self._internal_struct.index_md_vectors
    @property
    def md_size(self):
        return self._internal_struct.md_size
    @property
    def index_ic_ad(self):
        return self._internal_struct.index_ic_ad
    @property
    def index_ic_cdi(self):
        return self._internal_struct.index_ic_cdi
    @property
    def index_ic_bi(self):
        return self._internal_struct.index_ic_bi
    @property
    def index_ic_nid(self):
        return self._internal_struct.index_ic_nid
    @property
    def index_ic_niv(self):
        return self._internal_struct.index_ic_niv
    @property
    def index_ic_ten(self):
        return self._internal_struct.index_ic_ten
    @property
    def index_ic_iso_v(self):
        return self._internal_struct.index_ic_iso_v
    @property
    def index_ic_oct_v(self):
        return self._internal_struct.index_ic_oct_v
    @property
    def has_source_t(self):
        return self._internal_struct.has_source_t
    @property
    def has_source_p(self):
        return self._internal_struct.has_source_p
    @property
    def has_source_delta_m(self):
        return self._internal_struct.has_source_delta_m
    @property
    def has_source_delta_cb(self):
        return self._internal_struct.has_source_delta_cb
    @property
    def has_source_delta_tot(self):
        return self._internal_struct.has_source_delta_tot
    @property
    def has_source_delta_g(self):
        return self._internal_struct.has_source_delta_g
    @property
    def has_source_delta_b(self):
        return self._internal_struct.has_source_delta_b
    @property
    def has_source_delta_cdm(self):
        return self._internal_struct.has_source_delta_cdm
    @property
    def has_source_delta_idm(self):
        return self._internal_struct.has_source_delta_idm
    @property
    def has_source_delta_idr(self):
        return self._internal_struct.has_source_delta_idr
    @property
    def has_source_delta_dcdm(self):
        return self._internal_struct.has_source_delta_dcdm
    @property
    def has_source_delta_fld(self):
        return self._internal_struct.has_source_delta_fld
    @property
    def has_source_delta_scf(self):
        return self._internal_struct.has_source_delta_scf
    @property
    def has_source_delta_dr(self):
        return self._internal_struct.has_source_delta_dr
    @property
    def has_source_delta_ur(self):
        return self._internal_struct.has_source_delta_ur
    @property
    def has_source_delta_ncdm(self):
        return self._internal_struct.has_source_delta_ncdm
    @property
    def has_source_theta_m(self):
        return self._internal_struct.has_source_theta_m
    @property
    def has_source_theta_cb(self):
        return self._internal_struct.has_source_theta_cb
    @property
    def has_source_theta_tot(self):
        return self._internal_struct.has_source_theta_tot
    @property
    def has_source_theta_g(self):
        return self._internal_struct.has_source_theta_g
    @property
    def has_source_theta_b(self):
        return self._internal_struct.has_source_theta_b
    @property
    def has_source_theta_cdm(self):
        return self._internal_struct.has_source_theta_cdm
    @property
    def has_source_theta_idm(self):
        return self._internal_struct.has_source_theta_idm
    @property
    def has_source_theta_idr(self):
        return self._internal_struct.has_source_theta_idr
    @property
    def has_source_theta_dcdm(self):
        return self._internal_struct.has_source_theta_dcdm
    @property
    def has_source_theta_fld(self):
        return self._internal_struct.has_source_theta_fld
    @property
    def has_source_theta_scf(self):
        return self._internal_struct.has_source_theta_scf
    @property
    def has_source_theta_dr(self):
        return self._internal_struct.has_source_theta_dr
    @property
    def has_source_theta_ur(self):
        return self._internal_struct.has_source_theta_ur
    @property
    def has_source_theta_ncdm(self):
        return self._internal_struct.has_source_theta_ncdm
    @property
    def has_source_phi(self):
        return self._internal_struct.has_source_phi
    @property
    def has_source_phi_prime(self):
        return self._internal_struct.has_source_phi_prime
    @property
    def has_source_phi_plus_psi(self):
        return self._internal_struct.has_source_phi_plus_psi
    @property
    def has_source_psi(self):
        return self._internal_struct.has_source_psi
    @property
    def has_source_h(self):
        return self._internal_struct.has_source_h
    @property
    def has_source_h_prime(self):
        return self._internal_struct.has_source_h_prime
    @property
    def has_source_eta(self):
        return self._internal_struct.has_source_eta
    @property
    def has_source_eta_prime(self):
        return self._internal_struct.has_source_eta_prime
    @property
    def has_source_H_T_Nb_prime(self):
        return self._internal_struct.has_source_H_T_Nb_prime
    @property
    def has_source_k2gamma_Nb(self):
        return self._internal_struct.has_source_k2gamma_Nb
    @property
    def has_source_vector_theta_g(self):
        return self._internal_struct.has_source_vector_theta_g
    @property
    def has_source_vector_theta_b(self):
        return self._internal_struct.has_source_vector_theta_b
    @property
    def has_source_vector_theta_ur(self):
        return self._internal_struct.has_source_vector_theta_ur
    @property
    def index_tp_t0(self):
        return self._internal_struct.index_tp_t0
    @property
    def index_tp_t1(self):
        return self._internal_struct.index_tp_t1
    @property
    def index_tp_vector_t1(self):
        return self._internal_struct.index_tp_vector_t1
    @property
    def index_tp_t2(self):
        return self._internal_struct.index_tp_t2
    @property
    def index_tp_p(self):
        return self._internal_struct.index_tp_p
    @property
    def index_tp_delta_m(self):
        return self._internal_struct.index_tp_delta_m
    @property
    def index_tp_delta_cb(self):
        return self._internal_struct.index_tp_delta_cb
    @property
    def index_tp_delta_tot(self):
        return self._internal_struct.index_tp_delta_tot
    @property
    def index_tp_delta_g(self):
        return self._internal_struct.index_tp_delta_g
    @property
    def index_tp_delta_b(self):
        return self._internal_struct.index_tp_delta_b
    @property
    def index_tp_delta_cdm(self):
        return self._internal_struct.index_tp_delta_cdm
    @property
    def index_tp_delta_idm(self):
        return self._internal_struct.index_tp_delta_idm
    @property
    def index_tp_delta_dcdm(self):
        return self._internal_struct.index_tp_delta_dcdm
    @property
    def index_tp_delta_fld(self):
        return self._internal_struct.index_tp_delta_fld
    @property
    def index_tp_delta_scf(self):
        return self._internal_struct.index_tp_delta_scf
    @property
    def index_tp_delta_dr(self):
        return self._internal_struct.index_tp_delta_dr
    @property
    def index_tp_delta_ur(self):
        return self._internal_struct.index_tp_delta_ur
    @property
    def index_tp_delta_idr(self):
        return self._internal_struct.index_tp_delta_idr
    @property
    def index_tp_delta_ncdm1(self):
        return self._internal_struct.index_tp_delta_ncdm1
    @property
    def index_tp_perturbed_recombination_delta_temp(self):
        return self._internal_struct.index_tp_perturbed_recombination_delta_temp
    @property
    def index_tp_perturbed_recombination_delta_chi(self):
        return self._internal_struct.index_tp_perturbed_recombination_delta_chi
    @property
    def index_tp_theta_m(self):
        return self._internal_struct.index_tp_theta_m
    @property
    def index_tp_theta_cb(self):
        return self._internal_struct.index_tp_theta_cb
    @property
    def index_tp_theta_tot(self):
        return self._internal_struct.index_tp_theta_tot
    @property
    def index_tp_theta_g(self):
        return self._internal_struct.index_tp_theta_g
    @property
    def index_tp_theta_b(self):
        return self._internal_struct.index_tp_theta_b
    @property
    def index_tp_theta_cdm(self):
        return self._internal_struct.index_tp_theta_cdm
    @property
    def index_tp_theta_dcdm(self):
        return self._internal_struct.index_tp_theta_dcdm
    @property
    def index_tp_theta_fld(self):
        return self._internal_struct.index_tp_theta_fld
    @property
    def index_tp_theta_scf(self):
        return self._internal_struct.index_tp_theta_scf
    @property
    def index_tp_theta_ur(self):
        return self._internal_struct.index_tp_theta_ur
    @property
    def index_tp_theta_idr(self):
        return self._internal_struct.index_tp_theta_idr
    @property
    def index_tp_theta_idm(self):
        return self._internal_struct.index_tp_theta_idm
    @property
    def index_tp_theta_dr(self):
        return self._internal_struct.index_tp_theta_dr
    @property
    def index_tp_theta_ncdm1(self):
        return self._internal_struct.index_tp_theta_ncdm1
    @property
    def index_tp_phi(self):
        return self._internal_struct.index_tp_phi
    @property
    def index_tp_phi_prime(self):
        return self._internal_struct.index_tp_phi_prime
    @property
    def index_tp_phi_plus_psi(self):
        return self._internal_struct.index_tp_phi_plus_psi
    @property
    def index_tp_psi(self):
        return self._internal_struct.index_tp_psi
    @property
    def index_tp_h(self):
        return self._internal_struct.index_tp_h
    @property
    def index_tp_h_prime(self):
        return self._internal_struct.index_tp_h_prime
    @property
    def index_tp_eta(self):
        return self._internal_struct.index_tp_eta
    @property
    def index_tp_eta_prime(self):
        return self._internal_struct.index_tp_eta_prime
    @property
    def index_tp_H_T_Nb_prime(self):
        return self._internal_struct.index_tp_H_T_Nb_prime
    @property
    def index_tp_k2gamma_Nb(self):
        return self._internal_struct.index_tp_k2gamma_Nb
    @property
    def index_tp_vector_theta_g(self):
        return self._internal_struct.index_tp_vector_theta_g
    @property
    def index_tp_vector_theta_b(self):
        return self._internal_struct.index_tp_vector_theta_b
    @property
    def index_tp_vector_theta_ur(self):
        return self._internal_struct.index_tp_vector_theta_ur
    @property
    def index_tp_V(self):
        return self._internal_struct.index_tp_V
    @property
    def k_size_pk(self):
        return self._internal_struct.k_size_pk
    @property
    def k_min(self):
        return self._internal_struct.k_min
    @property
    def k_max(self):
        return self._internal_struct.k_max
    @property
    def tau_size(self):
        return self._internal_struct.tau_size
    @property
    def selection_min_of_tau_min(self):
        return self._internal_struct.selection_min_of_tau_min
    @property
    def selection_max_of_tau_max(self):
        return self._internal_struct.selection_max_of_tau_max
    @property
    def selection_delta_tau(self):
        return self._internal_struct.selection_delta_tau
    @property
    def ln_tau_size(self):
        return self._internal_struct.ln_tau_size
    @property
    def scalar_titles(self):
        return self._internal_struct.scalar_titles
    @property
    def vector_titles(self):
        return self._internal_struct.vector_titles
    @property
    def tensor_titles(self):
        return self._internal_struct.tensor_titles
    @property
    def number_of_scalar_titles(self):
        return self._internal_struct.number_of_scalar_titles
    @property
    def number_of_vector_titles(self):
        return self._internal_struct.number_of_vector_titles
    @property
    def number_of_tensor_titles(self):
        return self._internal_struct.number_of_tensor_titles
    @property
    def size_scalar_perturbation_data(self):
        return self._internal_struct.size_scalar_perturbation_data
    @property
    def size_vector_perturbation_data(self):
        return self._internal_struct.size_vector_perturbation_data
    @property
    def size_tensor_perturbation_data(self):
        return self._internal_struct.size_tensor_perturbation_data
    @property
    def perturbations_verbose(self):
        return self._internal_struct.perturbations_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Third, only the relevant array-valued fields of this structure
    # we only include those declared in array_properties.yaml

    @property
    def ic_size(self):
        self._check()
        return np.asarray(<int[:self._internal_struct.md_size]> self._internal_struct.ic_size).copy()

    @property
    def tp_size(self):
        self._check()
        return np.asarray(<int[:self._internal_struct.md_size]> self._internal_struct.tp_size).copy()

    @property
    def k_size(self):
        self._check()
        return np.asarray(<int[:self._internal_struct.md_size]> self._internal_struct.k_size).copy()

    @property
    def k(self):
        self._check()
        cdef int size_dim1, size_dim2
        cdef int index_dim1, index_dim2
        size_dim1 = self._internal_struct.md_size
        size_dim2 = int(max(self.k_size))
        cdef np.ndarray[DTYPE_t, ndim=2] arr = np.zeros((size_dim1, size_dim2), dtype=np.float64)
        for index_dim1 in range(self._internal_struct.md_size):
            for index_dim2 in range(self._internal_struct.k_size[index_dim1]):
                arr[index_dim1, index_dim2] = self._internal_struct.k[index_dim1][index_dim2]
        return arr

    @property
    def ln_tau(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.ln_tau_size]> self._internal_struct.ln_tau).copy()

    @property
    def tau_sampling(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.tau_size]> self._internal_struct.tau_sampling).copy()

    @property
    def sources(self):
        self._check()
        cdef int size_dim1, size_dim2, size_dim3
        cdef int index_dim1, index_dim2, index_dim3
        size_dim1 = self._internal_struct.md_size
        size_dim2 = int(max(self.ic_size)*max(self.tp_size))
        size_dim3 = int(max(self.k_size)*self._internal_struct.tau_size)
        cdef np.ndarray[DTYPE_t, ndim=3] arr = np.zeros((size_dim1, size_dim2, size_dim3), dtype=np.float64)
        for index_dim1 in range(self._internal_struct.md_size):
            for index_dim2 in range(self.ic_size[index_dim1]*self.tp_size[index_dim1]):
                for index_dim3 in range(self.k_size[index_dim1]*self._internal_struct.tau_size):
                    arr[index_dim1, index_dim2, index_dim3] = self._internal_struct.sources[index_dim1][index_dim2][index_dim3]
        return arr

    @property
    def scalar_perturbations_data(self):
        self._check()
        cdef int size_dim1, size_dim2
        cdef int index_dim1, index_dim2
        size_dim1 = self._internal_struct.k_output_values_num
        size_dim2 = int(max(self.size_scalar_perturbation_data))
        cdef np.ndarray[DTYPE_t, ndim=2] arr = np.zeros((size_dim1, size_dim2), dtype=np.float64)
        for index_dim1 in range(self._internal_struct.k_output_values_num):
            for index_dim2 in range(self._internal_struct.size_scalar_perturbation_data[index_dim1]):
                arr[index_dim1, index_dim2] = self._internal_struct.scalar_perturbations_data[index_dim1][index_dim2]
        return arr

    @property
    def vector_perturbations_data(self):
        self._check()
        cdef int size_dim1, size_dim2
        cdef int index_dim1, index_dim2
        size_dim1 = self._internal_struct.k_output_values_num
        size_dim2 = int(max(self.size_vector_perturbation_data))
        cdef np.ndarray[DTYPE_t, ndim=2] arr = np.zeros((size_dim1, size_dim2), dtype=np.float64)
        for index_dim1 in range(self._internal_struct.k_output_values_num):
            for index_dim2 in range(self._internal_struct.size_vector_perturbation_data[index_dim1]):
                arr[index_dim1, index_dim2] = self._internal_struct.vector_perturbations_data[index_dim1][index_dim2]
        return arr

    @property
    def tensor_perturbations_data(self):
        self._check()
        cdef int size_dim1, size_dim2
        cdef int index_dim1, index_dim2
        size_dim1 = self._internal_struct.k_output_values_num
        size_dim2 = int(max(self.size_tensor_perturbation_data))
        cdef np.ndarray[DTYPE_t, ndim=2] arr = np.zeros((size_dim1, size_dim2), dtype=np.float64)
        for index_dim1 in range(self._internal_struct.k_output_values_num):
            for index_dim2 in range(self._internal_struct.size_tensor_perturbation_data[index_dim1]):
                arr[index_dim1, index_dim2] = self._internal_struct.tensor_perturbations_data[index_dim1][index_dim2]
        return arr

    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def perturbations_sources_at_tau(self, int index_md, int index_ic, int index_tp, double tau):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_psource_at_tau = np.zeros((self._internal_struct.k_size[index_md]), 'float64')

        if perturbations_sources_at_tau(&self._internal_struct, index_md, index_ic, index_tp, tau, <double *> array_psource_at_tau.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_psource_at_tau


    def perturbations_sources_at_z(self, int index_md, int index_ic, int index_tp, double z):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_psource_at_z = np.zeros((self._internal_struct.k_size[index_md]), 'float64')

        if perturbations_sources_at_z(self._ptr_to_ba, &self._internal_struct, index_md, index_ic, index_tp, z, <double *> array_psource_at_z.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_psource_at_z


    def perturbations_sources_at_k_and_z(self, int index_md, int index_ic, int index_tp, double k, double z):
        self._check()

        cdef double psource_at_k_and_z

        if perturbations_sources_at_k_and_z(self._ptr_to_ba, &self._internal_struct, index_md, index_ic, index_tp, k, z, &psource_at_k_and_z)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return psource_at_k_and_z


    def perturbations_output_titles_class_format(self, int index_md):
        self._check()

        cdef char *titles
        titles = <char*>calloc(_MAXTITLESTRINGLENGTH_, sizeof(char))

        if perturbations_output_titles_class_format(self._ptr_to_ba, &self._internal_struct, index_md, titles)==_FAILURE_:
            free(titles)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_titles = <bytes> titles

        free(titles)
        return string_titles


    def perturbations_output_titles_camb_format(self, int index_md):
        self._check()

        cdef char *titles
        titles = <char*>calloc(_MAXTITLESTRINGLENGTH_, sizeof(char))

        if perturbations_output_titles_camb_format(self._ptr_to_ba, &self._internal_struct, index_md, titles)==_FAILURE_:
            free(titles)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_titles = <bytes> titles

        free(titles)
        return string_titles


    def perturbations_output_data_at_index_tau_class_format(self, int index_md, int index_tau):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size_class_format[index_md]), 'float64')

        if perturbations_output_data_at_index_tau_class_format(self._ptr_to_ba, &self._internal_struct, index_md, index_tau, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data


    def perturbations_output_data_at_index_tau_camb_format(self, int index_md, int index_tau):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size_camb_format[index_md]), 'float64')

        if perturbations_output_data_at_index_tau_camb_format(self._ptr_to_ba, &self._internal_struct, index_md, index_tau, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data


    def perturbations_output_data_at_z_class_format(self, int index_md, double z):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size_class_format[index_md]), 'float64')

        if perturbations_output_data_at_z_class_format(self._ptr_to_ba, &self._internal_struct, index_md, z, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data


    def perturbations_output_data_at_z_camb_format(self, int index_md, double z):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size_camb_format[index_md]), 'float64')

        if perturbations_output_data_at_z_camb_format(self._ptr_to_ba, &self._internal_struct, index_md, z, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data


    def perturbations_output_firstline_and_ic_suffix(self, int index_md, int index_ic):
        self._check()

        cdef char *first_line
        first_line = <char*>calloc(_LINE_LENGTH_MAX_, sizeof(char))

        cdef char *ic_suffix
        ic_suffix = <char*>calloc(_SUFFIXNAMESIZE_, sizeof(char))

        if perturbations_output_firstline_and_ic_suffix(&self._internal_struct, index_md, index_ic, first_line, ic_suffix)==_FAILURE_:
            free(first_line)
            free(ic_suffix)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_first_line = <bytes> first_line

        string_ic_suffix = <bytes> ic_suffix

        free(first_line)
        free(ic_suffix)
        return string_first_line, string_ic_suffix



# -------------------------- primordial structure --------------------------
cdef class Pm:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef primordial _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef primordial* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            primordial_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("primordial is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("primordial is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving

    # Define all pointers to C structs/python modules that this specific module depends on
    cdef perturbations* _ptr_to_pt
    cdef Pt _pt_instance # For python reference counting

    # Define the __cinit__ that allocates all C struct/python module pointers
    def __cinit__(self, Pt pt_instance):
        self._pt_instance = pt_instance
        self._ptr_to_pt = pt_instance.struct_ptr()

    # First, all enum entries related to this structure

    @property
    def analytic_Pk(self):
        return analytic_Pk
    @property
    def two_scales(self):
        return two_scales
    @property
    def inflation_V(self):
        return inflation_V
    @property
    def inflation_H(self):
        return inflation_H
    @property
    def inflation_V_end(self):
        return inflation_V_end
    @property
    def external_Pk(self):
        return external_Pk

    @property
    def linear(self):
        return linear
    @property
    def logarithmic(self):
        return logarithmic

    @property
    def polynomial(self):
        return polynomial
    @property
    def natural(self):
        return natural
    @property
    def higgs_inflation(self):
        return higgs_inflation

    @property
    def _aH_(self):
        return _aH_
    @property
    def _phi_(self):
        return _phi_
    @property
    def _end_inflation_(self):
        return _end_inflation_
    @property
    def _a_(self):
        return _a_

    @property
    def backward(self):
        return backward
    @property
    def forward(self):
        return forward

    @property
    def conformal(self):
        return conformal
    @property
    def proper(self):
        return proper

    @property
    def N_star(self):
        return N_star
    @property
    def ln_aH_ratio(self):
        return ln_aH_ratio
    @property
    def ln_aH_ratio_auto(self):
        return ln_aH_ratio_auto

    @property
    def numerical(self):
        return numerical
    @property
    def analytical(self):
        return analytical

    # Second, all single-valued fields of this structure

    @property
    def k_pivot(self):
        return self._internal_struct.k_pivot
    @property
    def has_k_max_for_primordial_pk(self):
        return self._internal_struct.has_k_max_for_primordial_pk
    @property
    def k_max_for_primordial_pk(self):
        return self._internal_struct.k_max_for_primordial_pk
    @property
    def primordial_spec_type(self):
        return self._internal_struct.primordial_spec_type
    @property
    def A_s(self):
        return self._internal_struct.A_s
    @property
    def n_s(self):
        return self._internal_struct.n_s
    @property
    def alpha_s(self):
        return self._internal_struct.alpha_s
    @property
    def beta_s(self):
        return self._internal_struct.beta_s
    @property
    def r(self):
        return self._internal_struct.r
    @property
    def n_t(self):
        return self._internal_struct.n_t
    @property
    def alpha_t(self):
        return self._internal_struct.alpha_t
    @property
    def r_v(self):
        return self._internal_struct.r_v
    @property
    def n_v(self):
        return self._internal_struct.n_v
    @property
    def alpha_v(self):
        return self._internal_struct.alpha_v
    @property
    def f_bi(self):
        return self._internal_struct.f_bi
    @property
    def n_bi(self):
        return self._internal_struct.n_bi
    @property
    def alpha_bi(self):
        return self._internal_struct.alpha_bi
    @property
    def f_cdi(self):
        return self._internal_struct.f_cdi
    @property
    def n_cdi(self):
        return self._internal_struct.n_cdi
    @property
    def alpha_cdi(self):
        return self._internal_struct.alpha_cdi
    @property
    def f_nid(self):
        return self._internal_struct.f_nid
    @property
    def n_nid(self):
        return self._internal_struct.n_nid
    @property
    def alpha_nid(self):
        return self._internal_struct.alpha_nid
    @property
    def f_niv(self):
        return self._internal_struct.f_niv
    @property
    def n_niv(self):
        return self._internal_struct.n_niv
    @property
    def alpha_niv(self):
        return self._internal_struct.alpha_niv
    @property
    def c_ad_bi(self):
        return self._internal_struct.c_ad_bi
    @property
    def n_ad_bi(self):
        return self._internal_struct.n_ad_bi
    @property
    def alpha_ad_bi(self):
        return self._internal_struct.alpha_ad_bi
    @property
    def c_ad_cdi(self):
        return self._internal_struct.c_ad_cdi
    @property
    def n_ad_cdi(self):
        return self._internal_struct.n_ad_cdi
    @property
    def alpha_ad_cdi(self):
        return self._internal_struct.alpha_ad_cdi
    @property
    def c_ad_nid(self):
        return self._internal_struct.c_ad_nid
    @property
    def n_ad_nid(self):
        return self._internal_struct.n_ad_nid
    @property
    def alpha_ad_nid(self):
        return self._internal_struct.alpha_ad_nid
    @property
    def c_ad_niv(self):
        return self._internal_struct.c_ad_niv
    @property
    def n_ad_niv(self):
        return self._internal_struct.n_ad_niv
    @property
    def alpha_ad_niv(self):
        return self._internal_struct.alpha_ad_niv
    @property
    def c_bi_cdi(self):
        return self._internal_struct.c_bi_cdi
    @property
    def n_bi_cdi(self):
        return self._internal_struct.n_bi_cdi
    @property
    def alpha_bi_cdi(self):
        return self._internal_struct.alpha_bi_cdi
    @property
    def c_bi_nid(self):
        return self._internal_struct.c_bi_nid
    @property
    def n_bi_nid(self):
        return self._internal_struct.n_bi_nid
    @property
    def alpha_bi_nid(self):
        return self._internal_struct.alpha_bi_nid
    @property
    def c_bi_niv(self):
        return self._internal_struct.c_bi_niv
    @property
    def n_bi_niv(self):
        return self._internal_struct.n_bi_niv
    @property
    def alpha_bi_niv(self):
        return self._internal_struct.alpha_bi_niv
    @property
    def c_cdi_nid(self):
        return self._internal_struct.c_cdi_nid
    @property
    def n_cdi_nid(self):
        return self._internal_struct.n_cdi_nid
    @property
    def alpha_cdi_nid(self):
        return self._internal_struct.alpha_cdi_nid
    @property
    def c_cdi_niv(self):
        return self._internal_struct.c_cdi_niv
    @property
    def n_cdi_niv(self):
        return self._internal_struct.n_cdi_niv
    @property
    def alpha_cdi_niv(self):
        return self._internal_struct.alpha_cdi_niv
    @property
    def c_nid_niv(self):
        return self._internal_struct.c_nid_niv
    @property
    def n_nid_niv(self):
        return self._internal_struct.n_nid_niv
    @property
    def alpha_nid_niv(self):
        return self._internal_struct.alpha_nid_niv
    @property
    def potential(self):
        return self._internal_struct.potential
    @property
    def V0(self):
        return self._internal_struct.V0
    @property
    def V1(self):
        return self._internal_struct.V1
    @property
    def V2(self):
        return self._internal_struct.V2
    @property
    def V3(self):
        return self._internal_struct.V3
    @property
    def V4(self):
        return self._internal_struct.V4
    @property
    def H0(self):
        return self._internal_struct.H0
    @property
    def H1(self):
        return self._internal_struct.H1
    @property
    def H2(self):
        return self._internal_struct.H2
    @property
    def H3(self):
        return self._internal_struct.H3
    @property
    def H4(self):
        return self._internal_struct.H4
    @property
    def phi_end(self):
        return self._internal_struct.phi_end
    @property
    def phi_pivot_method(self):
        return self._internal_struct.phi_pivot_method
    @property
    def phi_pivot_target(self):
        return self._internal_struct.phi_pivot_target
    @property
    def behavior(self):
        return self._internal_struct.behavior
    @property
    def custom1(self):
        return self._internal_struct.custom1
    @property
    def custom2(self):
        return self._internal_struct.custom2
    @property
    def custom3(self):
        return self._internal_struct.custom3
    @property
    def custom4(self):
        return self._internal_struct.custom4
    @property
    def custom5(self):
        return self._internal_struct.custom5
    @property
    def custom6(self):
        return self._internal_struct.custom6
    @property
    def custom7(self):
        return self._internal_struct.custom7
    @property
    def custom8(self):
        return self._internal_struct.custom8
    @property
    def custom9(self):
        return self._internal_struct.custom9
    @property
    def custom10(self):
        return self._internal_struct.custom10
    @property
    def md_size(self):
        return self._internal_struct.md_size
    @property
    def lnk_size(self):
        return self._internal_struct.lnk_size
    @property
    def index_in_a(self):
        return self._internal_struct.index_in_a
    @property
    def index_in_phi(self):
        return self._internal_struct.index_in_phi
    @property
    def index_in_dphi(self):
        return self._internal_struct.index_in_dphi
    @property
    def index_in_ksi_re(self):
        return self._internal_struct.index_in_ksi_re
    @property
    def index_in_ksi_im(self):
        return self._internal_struct.index_in_ksi_im
    @property
    def index_in_dksi_re(self):
        return self._internal_struct.index_in_dksi_re
    @property
    def index_in_dksi_im(self):
        return self._internal_struct.index_in_dksi_im
    @property
    def index_in_ah_re(self):
        return self._internal_struct.index_in_ah_re
    @property
    def index_in_ah_im(self):
        return self._internal_struct.index_in_ah_im
    @property
    def index_in_dah_re(self):
        return self._internal_struct.index_in_dah_re
    @property
    def index_in_dah_im(self):
        return self._internal_struct.index_in_dah_im
    @property
    def in_bg_size(self):
        return self._internal_struct.in_bg_size
    @property
    def in_size(self):
        return self._internal_struct.in_size
    @property
    def phi_pivot(self):
        return self._internal_struct.phi_pivot
    @property
    def phi_min(self):
        return self._internal_struct.phi_min
    @property
    def phi_max(self):
        return self._internal_struct.phi_max
    @property
    def phi_stop(self):
        return self._internal_struct.phi_stop
    @property
    def primordial_verbose(self):
        return self._internal_struct.primordial_verbose
    @property
    def number_of_titles(self):
        return self._internal_struct.number_of_titles
    @property
    def data_size(self):
        return self._internal_struct.data_size
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def primordial_spectrum_at_k(self, int index_md, linear_or_logarithmic mode, double k):
        self._check()

        cdef double pk

        if primordial_spectrum_at_k(&self._internal_struct, index_md, mode, k, &pk)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return pk


    def primordial_output_titles(self):
        self._check()

        cdef char *titles
        titles = <char*>calloc(_MAXTITLESTRINGLENGTH_, sizeof(char))

        if primordial_output_titles(self._ptr_to_pt, &self._internal_struct, titles)==_FAILURE_:
            free(titles)
            raise CosmoSevereError(self._internal_struct.error_message)

        string_titles = <bytes> titles

        free(titles)
        return string_titles


    def primordial_output_data(self):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_data = np.zeros((self._internal_struct.data_size), 'float64')

        if primordial_output_data(self._ptr_to_pt, &self._internal_struct, <double *> array_data.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_data



# -------------------------- fourier structure --------------------------
cdef class Fo:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef fourier _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef fourier* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            fourier_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("fourier is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("fourier is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving

    # Define all pointers to C structs/python modules that this specific module depends on
    cdef background* _ptr_to_ba
    cdef Ba _ba_instance # For python reference counting
    cdef primordial* _ptr_to_pm
    cdef Pm _pm_instance # For python reference counting
    cdef precision* _ptr_to_pr
    cdef Pr _pr_instance # For python reference counting

    # Define the __cinit__ that allocates all C struct/python module pointers
    def __cinit__(self, Ba ba_instance,Pm pm_instance,Pr pr_instance):
        self._ba_instance = ba_instance
        self._ptr_to_ba = ba_instance.struct_ptr()
        self._pm_instance = pm_instance
        self._ptr_to_pm = pm_instance.struct_ptr()
        self._pr_instance = pr_instance
        self._ptr_to_pr = pr_instance.struct_ptr()

    # First, all enum entries related to this structure

    @property
    def nl_none(self):
        return nl_none
    @property
    def nl_halofit(self):
        return nl_halofit
    @property
    def nl_HMcode(self):
        return nl_HMcode

    @property
    def pk_linear(self):
        return pk_linear
    @property
    def pk_nonlinear(self):
        return pk_nonlinear
    @property
    def pk_numerical_nowiggle(self):
        return pk_numerical_nowiggle
    @property
    def pk_analytic_nowiggle(self):
        return pk_analytic_nowiggle

    @property
    def extrap_zero(self):
        return extrap_zero
    @property
    def extrap_only_max(self):
        return extrap_only_max
    @property
    def extrap_only_max_units(self):
        return extrap_only_max_units
    @property
    def extrap_max_scaled(self):
        return extrap_max_scaled
    @property
    def extrap_hmcode(self):
        return extrap_hmcode
    @property
    def extrap_user_defined(self):
        return extrap_user_defined

    @property
    def hmcode_emu_dmonly(self):
        return hmcode_emu_dmonly
    @property
    def hmcode_owls_dmonly(self):
        return hmcode_owls_dmonly
    @property
    def hmcode_owls_ref(self):
        return hmcode_owls_ref
    @property
    def hmcode_owls_agn(self):
        return hmcode_owls_agn
    @property
    def hmcode_owls_dblim(self):
        return hmcode_owls_dblim
    @property
    def hmcode_user_defined(self):
        return hmcode_user_defined

    @property
    def hmcode_version_2015(self):
        return hmcode_version_2015
    @property
    def hmcode_version_2020(self):
        return hmcode_version_2020
    @property
    def hmcode_version_2020_unfitted(self):
        return hmcode_version_2020_unfitted
    @property
    def hmcode_version_2020_baryonic(self):
        return hmcode_version_2020_baryonic

    @property
    def out_sigma(self):
        return out_sigma
    @property
    def out_sigma_prime(self):
        return out_sigma_prime
    @property
    def out_sigma_disp(self):
        return out_sigma_disp

    # Second, all single-valued fields of this structure

    @property
    def method(self):
        return self._internal_struct.method
    @property
    def extrapolation_method(self):
        return self._internal_struct.extrapolation_method
    @property
    def feedback(self):
        return self._internal_struct.feedback
    @property
    def hm_version(self):
        return self._internal_struct.hm_version
    @property
    def c_min(self):
        return self._internal_struct.c_min
    @property
    def eta_0(self):
        return self._internal_struct.eta_0
    @property
    def z_infinity(self):
        return self._internal_struct.z_infinity
    @property
    def has_pk_eq(self):
        return self._internal_struct.has_pk_eq
    @property
    def nk_wiggle(self):
        return self._internal_struct.nk_wiggle
    @property
    def log10T_heat_hmcode(self):
        return self._internal_struct.log10T_heat_hmcode
    @property
    def has_pk_analytic_nowiggle(self):
        return self._internal_struct.has_pk_analytic_nowiggle
    @property
    def has_pk_numerical_nowiggle(self):
        return self._internal_struct.has_pk_numerical_nowiggle
    @property
    def index_md_scalars(self):
        return self._internal_struct.index_md_scalars
    @property
    def ic_size(self):
        return self._internal_struct.ic_size
    @property
    def ic_ic_size(self):
        return self._internal_struct.ic_ic_size
    @property
    def has_pk_m(self):
        return self._internal_struct.has_pk_m
    @property
    def has_pk_cb(self):
        return self._internal_struct.has_pk_cb
    @property
    def index_pk_m(self):
        return self._internal_struct.index_pk_m
    @property
    def index_pk_cb(self):
        return self._internal_struct.index_pk_cb
    @property
    def index_pk_total(self):
        return self._internal_struct.index_pk_total
    @property
    def index_pk_cluster(self):
        return self._internal_struct.index_pk_cluster
    @property
    def pk_size(self):
        return self._internal_struct.pk_size
    @property
    def has_pk_matter(self):
        return self._internal_struct.has_pk_matter
    @property
    def k_size(self):
        return self._internal_struct.k_size
    @property
    def k_size_pk(self):
        return self._internal_struct.k_size_pk
    @property
    def ln_tau_size(self):
        return self._internal_struct.ln_tau_size
    @property
    def ln_tau_size_nl(self):
        return self._internal_struct.ln_tau_size_nl
    @property
    def k_size_extra(self):
        return self._internal_struct.k_size_extra
    @property
    def tau_size(self):
        return self._internal_struct.tau_size
    @property
    def index_tau_min_nl(self):
        return self._internal_struct.index_tau_min_nl
    @property
    def index_pk_eq_w(self):
        return self._internal_struct.index_pk_eq_w
    @property
    def index_pk_eq_Omega_m(self):
        return self._internal_struct.index_pk_eq_Omega_m
    @property
    def pk_eq_size(self):
        return self._internal_struct.pk_eq_size
    @property
    def pk_eq_tau_size(self):
        return self._internal_struct.pk_eq_tau_size
    @property
    def fourier_verbose(self):
        return self._internal_struct.fourier_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Third, only the relevant array-valued fields of this structure
    # we only include those declared in array_properties.yaml

    @property
    def k(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.k_size]> self._internal_struct.k).copy()

    @property
    def ln_tau(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.ln_tau_size]> self._internal_struct.ln_tau).copy()

    @property
    def tau(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.tau_size]> self._internal_struct.tau).copy()

    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def fourier_pk_at_z(self, linear_or_logarithmic mode, pk_outputs pk_output, double z, int index_pk):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk = np.zeros((self._internal_struct.k_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_ic = np.zeros((self._internal_struct.k_size*self._internal_struct.ic_ic_size), 'float64')

        if fourier_pk_at_z(self._ptr_to_ba, &self._internal_struct, mode, pk_output, z, index_pk, <double *> array_out_pk.data, <double *> array_out_pk_ic.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_out_pk, array_out_pk_ic


    def fourier_pks_at_z(self, linear_or_logarithmic mode, pk_outputs pk_output, double z):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk = np.zeros((self._internal_struct.k_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_ic = np.zeros((self._internal_struct.k_size*self._internal_struct.ic_ic_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_cb = np.zeros((self._internal_struct.k_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_cb_ic = np.zeros((self._internal_struct.k_size*self._internal_struct.ic_ic_size), 'float64')

        if fourier_pks_at_z(self._ptr_to_ba, &self._internal_struct, mode, pk_output, z, <double *> array_out_pk.data, <double *> array_out_pk_ic.data, <double *> array_out_pk_cb.data, <double *> array_out_pk_cb_ic.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_out_pk, array_out_pk_ic, array_out_pk_cb, array_out_pk_cb_ic


    def fourier_pk_at_k_and_z(self, pk_outputs pk_output, double k, double z, int index_pk):
        self._check()

        cdef double out_pk
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_ic = np.zeros((self._internal_struct.ic_ic_size), 'float64')

        if fourier_pk_at_k_and_z(self._ptr_to_ba, self._ptr_to_pm, &self._internal_struct, pk_output, k, z, index_pk, &out_pk, <double *> array_out_pk_ic.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return out_pk, array_out_pk_ic


    def fourier_pks_at_k_and_z(self, pk_outputs pk_output, double k, double z):
        self._check()

        cdef double out_pk
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_ic = np.zeros((self._internal_struct.ic_ic_size), 'float64')
        cdef double out_pk_cb
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_cb_ic = np.zeros((self._internal_struct.ic_ic_size), 'float64')

        if fourier_pks_at_k_and_z(self._ptr_to_ba, self._ptr_to_pm, &self._internal_struct, pk_output, k, z, &out_pk, <double *> array_out_pk_ic.data, &out_pk_cb, <double *> array_out_pk_cb_ic.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return out_pk, array_out_pk_ic, out_pk_cb, array_out_pk_cb_ic


    def fourier_pks_at_kvec_and_zvec(self, pk_outputs pk_output, np.ndarray[double, ndim=1, mode='c'] kvec, int kvec_size, np.ndarray[double, ndim=1, mode='c'] zvec, int zvec_size):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk = np.zeros((kvec_size*zvec_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_out_pk_cb = np.zeros((kvec_size*zvec_size), 'float64')

        if fourier_pks_at_kvec_and_zvec(self._ptr_to_ba, &self._internal_struct, pk_output, <double *> kvec.data, kvec_size, <double *> zvec.data, zvec_size, <double *> array_out_pk.data, <double *> array_out_pk_cb.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_out_pk, array_out_pk_cb


    def fourier_sigmas_at_z(self, double R, double z, int index_pk, out_sigmas sigma_output):
        self._check()

        cdef double result

        if fourier_sigmas_at_z(self._ptr_to_pr, self._ptr_to_ba, &self._internal_struct, R, z, index_pk, sigma_output, &result)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return result


    def fourier_pk_tilt_at_k_and_z(self, pk_outputs pk_output, double k, double z, int index_pk):
        self._check()

        cdef double pk_tilt

        if fourier_pk_tilt_at_k_and_z(self._ptr_to_ba, self._ptr_to_pm, &self._internal_struct, pk_output, k, z, index_pk, &pk_tilt)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return pk_tilt


    def fourier_k_nl_at_z(self, double z):
        self._check()

        cdef double k_nl
        cdef double k_nl_cb

        if fourier_k_nl_at_z(self._ptr_to_ba, &self._internal_struct, z, &k_nl, &k_nl_cb)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return k_nl, k_nl_cb



# -------------------------- transfer structure --------------------------
cdef class Tr:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef transfer _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef transfer* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            transfer_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("transfer is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("transfer is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    @property
    def window_none(self):
        return window_none
    @property
    def window_cmb_lensing(self):
        return window_cmb_lensing
    @property
    def window_selection(self):
        return window_selection
    @property
    def window_integrated(self):
        return window_integrated

    @property
    def sampling_from_perturbations(self):
        return sampling_from_perturbations
    @property
    def sampling_uniform(self):
        return sampling_uniform
    @property
    def sampling_logarithmic(self):
        return sampling_logarithmic

    @property
    def transfer_set_zero(self):
        return transfer_set_zero
    @property
    def transfer_limber_approximation(self):
        return transfer_limber_approximation
    @property
    def transfer_line_of_sight(self):
        return transfer_line_of_sight

    @property
    def HERMITE3(self):
        return HERMITE3
    @property
    def HERMITE4(self):
        return HERMITE4
    @property
    def HERMITE6(self):
        return HERMITE6

    # Second, all single-valued fields of this structure

    @property
    def lcmb_rescale(self):
        return self._internal_struct.lcmb_rescale
    @property
    def lcmb_tilt(self):
        return self._internal_struct.lcmb_tilt
    @property
    def lcmb_pivot(self):
        return self._internal_struct.lcmb_pivot
    @property
    def selection_bias(self):
        return self._internal_struct.selection_bias
    @property
    def selection_magnification_bias(self):
        return self._internal_struct.selection_magnification_bias
    @property
    def has_nz_file(self):
        return self._internal_struct.has_nz_file
    @property
    def has_nz_analytic(self):
        return self._internal_struct.has_nz_analytic
    @property
    def nz_size(self):
        return self._internal_struct.nz_size
    @property
    def has_nz_evo_file(self):
        return self._internal_struct.has_nz_evo_file
    @property
    def has_nz_evo_analytic(self):
        return self._internal_struct.has_nz_evo_analytic
    @property
    def nz_evo_size(self):
        return self._internal_struct.nz_evo_size
    @property
    def selection_file_z_size(self):
        return self._internal_struct.selection_file_z_size
    @property
    def selection_z_min(self):
        return self._internal_struct.selection_z_min
    @property
    def selection_z_max(self):
        return self._internal_struct.selection_z_max
    @property
    def has_cls(self):
        return self._internal_struct.has_cls
    @property
    def md_size(self):
        return self._internal_struct.md_size
    @property
    def index_tt_t0(self):
        return self._internal_struct.index_tt_t0
    @property
    def index_tt_t1(self):
        return self._internal_struct.index_tt_t1
    @property
    def index_tt_t2(self):
        return self._internal_struct.index_tt_t2
    @property
    def index_tt_e(self):
        return self._internal_struct.index_tt_e
    @property
    def index_tt_b(self):
        return self._internal_struct.index_tt_b
    @property
    def index_tt_lcmb(self):
        return self._internal_struct.index_tt_lcmb
    @property
    def index_tt_density(self):
        return self._internal_struct.index_tt_density
    @property
    def index_tt_lensing(self):
        return self._internal_struct.index_tt_lensing
    @property
    def index_tt_rsd(self):
        return self._internal_struct.index_tt_rsd
    @property
    def index_tt_d0(self):
        return self._internal_struct.index_tt_d0
    @property
    def index_tt_d1(self):
        return self._internal_struct.index_tt_d1
    @property
    def index_tt_nc_lens(self):
        return self._internal_struct.index_tt_nc_lens
    @property
    def index_tt_nc_g1(self):
        return self._internal_struct.index_tt_nc_g1
    @property
    def index_tt_nc_g2(self):
        return self._internal_struct.index_tt_nc_g2
    @property
    def index_tt_nc_g3(self):
        return self._internal_struct.index_tt_nc_g3
    @property
    def index_tt_nc_g4(self):
        return self._internal_struct.index_tt_nc_g4
    @property
    def index_tt_nc_g5(self):
        return self._internal_struct.index_tt_nc_g5
    @property
    def index_tt_vector_t1(self):
        return self._internal_struct.index_tt_vector_t1
    @property
    def index_tt_vector_b(self):
        return self._internal_struct.index_tt_vector_b
    @property
    def tau_size_max(self):
        return self._internal_struct.tau_size_max
    @property
    def selection_tau_min(self):
        return self._internal_struct.selection_tau_min
    @property
    def selection_tau_mean(self):
        return self._internal_struct.selection_tau_mean
    @property
    def selection_tau_max(self):
        return self._internal_struct.selection_tau_max
    @property
    def l_size_max(self):
        return self._internal_struct.l_size_max
    @property
    def angular_rescaling(self):
        return self._internal_struct.angular_rescaling
    @property
    def index_q_flat_approximation(self):
        return self._internal_struct.index_q_flat_approximation
    @property
    def do_lcmb_full_limber(self):
        return self._internal_struct.do_lcmb_full_limber
    @property
    def transfer_verbose(self):
        return self._internal_struct.transfer_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def transfer_functions_at_q(self, int index_md, int index_ic, int index_type, int index_l, double q):
        self._check()

        cdef double ptransfer_local

        if transfer_functions_at_q(&self._internal_struct, index_md, index_ic, index_type, index_l, q, &ptransfer_local)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return ptransfer_local



# -------------------------- harmonic structure --------------------------
cdef class Hr:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef harmonic _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef harmonic* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            harmonic_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("harmonic is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("harmonic is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving

    # Define all pointers to C structs/python modules that this specific module depends on
    cdef background* _ptr_to_ba
    cdef Ba _ba_instance # For python reference counting

    # Define the __cinit__ that allocates all C struct/python module pointers
    def __cinit__(self, Ba ba_instance):
        self._ba_instance = ba_instance
        self._ptr_to_ba = ba_instance.struct_ptr()

    # First, all enum entries related to this structure

    # Second, all single-valued fields of this structure

    @property
    def non_diag(self):
        return self._internal_struct.non_diag
    @property
    def md_size(self):
        return self._internal_struct.md_size
    @property
    def index_md_scalars(self):
        return self._internal_struct.index_md_scalars
    @property
    def has_tt(self):
        return self._internal_struct.has_tt
    @property
    def has_ee(self):
        return self._internal_struct.has_ee
    @property
    def has_te(self):
        return self._internal_struct.has_te
    @property
    def has_bb(self):
        return self._internal_struct.has_bb
    @property
    def has_pp(self):
        return self._internal_struct.has_pp
    @property
    def has_tp(self):
        return self._internal_struct.has_tp
    @property
    def has_ep(self):
        return self._internal_struct.has_ep
    @property
    def has_dd(self):
        return self._internal_struct.has_dd
    @property
    def has_td(self):
        return self._internal_struct.has_td
    @property
    def has_pd(self):
        return self._internal_struct.has_pd
    @property
    def has_ll(self):
        return self._internal_struct.has_ll
    @property
    def has_tl(self):
        return self._internal_struct.has_tl
    @property
    def has_dl(self):
        return self._internal_struct.has_dl
    @property
    def index_ct_tt(self):
        return self._internal_struct.index_ct_tt
    @property
    def index_ct_ee(self):
        return self._internal_struct.index_ct_ee
    @property
    def index_ct_te(self):
        return self._internal_struct.index_ct_te
    @property
    def index_ct_bb(self):
        return self._internal_struct.index_ct_bb
    @property
    def index_ct_pp(self):
        return self._internal_struct.index_ct_pp
    @property
    def index_ct_tp(self):
        return self._internal_struct.index_ct_tp
    @property
    def index_ct_ep(self):
        return self._internal_struct.index_ct_ep
    @property
    def index_ct_dd(self):
        return self._internal_struct.index_ct_dd
    @property
    def index_ct_td(self):
        return self._internal_struct.index_ct_td
    @property
    def index_ct_pd(self):
        return self._internal_struct.index_ct_pd
    @property
    def index_ct_ll(self):
        return self._internal_struct.index_ct_ll
    @property
    def index_ct_tl(self):
        return self._internal_struct.index_ct_tl
    @property
    def index_ct_dl(self):
        return self._internal_struct.index_ct_dl
    @property
    def d_size(self):
        return self._internal_struct.d_size
    @property
    def ct_size(self):
        return self._internal_struct.ct_size
    @property
    def l_size_max(self):
        return self._internal_struct.l_size_max
    @property
    def l_max_tot(self):
        return self._internal_struct.l_max_tot
    @property
    def harmonic_verbose(self):
        return self._internal_struct.harmonic_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Third, only the relevant array-valued fields of this structure
    # we only include those declared in array_properties.yaml

    @property
    def ic_ic_ct_size(self):
        self._check()
        return np.asarray(<int[:self._internal_struct.md_size]> self._internal_struct.ic_ic_ct_size).copy()

    @property
    def l_max_ct(self):
        self._check()
        cdef int size_dim1, size_dim2
        cdef int index_dim1, index_dim2
        size_dim1 = self._internal_struct.md_size
        size_dim2 = self._internal_struct.ct_size
        cdef np.ndarray[int, ndim=2] arr = np.zeros((size_dim1, size_dim2), dtype=np.intc)
        for index_dim1 in range(self._internal_struct.md_size):
            for index_dim2 in range(self._internal_struct.ct_size):
                arr[index_dim1, index_dim2] = self._internal_struct.l_max_ct[index_dim1][index_dim2]
        return arr

    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def harmonic_cl_at_l(self, double l):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_cl = np.zeros((self._internal_struct.ct_size), 'float64')
        list_cl_md = [
            np.zeros(self._internal_struct.ct_size, 'float64', order='C')
            for index1 in range(self._internal_struct.md_size)
        ]

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] arr_view_cl_md
        cdef double** cl_md = <double**> calloc(self._internal_struct.md_size,sizeof(double*))
        for index1 in range(self._internal_struct.md_size):
            arr_view_cl_md = list_cl_md[index1]
            cl_md[index1] = <double*> arr_view_cl_md.data

        list_cl_md_ic = [
            np.zeros(self._internal_struct.ic_ic_ct_size[index1], 'float64', order='C')
            for index1 in range(self._internal_struct.md_size)
        ]

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] arr_view_cl_md_ic
        cdef double** cl_md_ic = <double**> calloc(self._internal_struct.md_size,sizeof(double*))
        for index1 in range(self._internal_struct.md_size):
            arr_view_cl_md_ic = list_cl_md_ic[index1]
            cl_md_ic[index1] = <double*> arr_view_cl_md_ic.data


        if harmonic_cl_at_l(&self._internal_struct, l, <double *> array_cl.data, cl_md, cl_md_ic)==_FAILURE_:
            free(cl_md)
            free(cl_md_ic)
            raise CosmoSevereError(self._internal_struct.error_message)

        free(cl_md)
        free(cl_md_ic)
        return array_cl, list_cl_md, list_cl_md_ic


    def harmonic_cl_table(self, int lmax):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_cl_tot_table = np.zeros(((lmax+1)*self._internal_struct.ct_size), 'float64')

        if harmonic_cl_table(&self._internal_struct, lmax, <double *> array_cl_tot_table.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_cl_tot_table


    def harmonic_fast_pk_at_kvec_and_zvec(self, np.ndarray[double, ndim=1, mode='c'] kvec, int kvec_size, np.ndarray[double, ndim=1, mode='c'] zvec, int zvec_size, int nonlinear):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pk_tot_out = np.zeros((kvec_size*zvec_size), 'float64')
        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_pk_cb_tot_out = np.zeros((kvec_size*zvec_size), 'float64')

        if harmonic_fast_pk_at_kvec_and_zvec(self._ptr_to_ba, &self._internal_struct, <double *> kvec.data, kvec_size, <double *> zvec.data, zvec_size, <double *> array_pk_tot_out.data, <double *> array_pk_cb_tot_out.data, nonlinear)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_pk_tot_out, array_pk_cb_tot_out



# -------------------------- lensing structure --------------------------
cdef class Le:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef lensing _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef lensing* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            lensing_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("lensing is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("lensing is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    # Second, all single-valued fields of this structure

    @property
    def has_lensed_cls(self):
        return self._internal_struct.has_lensed_cls
    @property
    def has_tt(self):
        return self._internal_struct.has_tt
    @property
    def has_ee(self):
        return self._internal_struct.has_ee
    @property
    def has_te(self):
        return self._internal_struct.has_te
    @property
    def has_bb(self):
        return self._internal_struct.has_bb
    @property
    def has_pp(self):
        return self._internal_struct.has_pp
    @property
    def has_tp(self):
        return self._internal_struct.has_tp
    @property
    def has_dd(self):
        return self._internal_struct.has_dd
    @property
    def has_td(self):
        return self._internal_struct.has_td
    @property
    def has_ll(self):
        return self._internal_struct.has_ll
    @property
    def has_tl(self):
        return self._internal_struct.has_tl
    @property
    def index_lt_tt(self):
        return self._internal_struct.index_lt_tt
    @property
    def index_lt_ee(self):
        return self._internal_struct.index_lt_ee
    @property
    def index_lt_te(self):
        return self._internal_struct.index_lt_te
    @property
    def index_lt_bb(self):
        return self._internal_struct.index_lt_bb
    @property
    def index_lt_pp(self):
        return self._internal_struct.index_lt_pp
    @property
    def index_lt_tp(self):
        return self._internal_struct.index_lt_tp
    @property
    def index_lt_dd(self):
        return self._internal_struct.index_lt_dd
    @property
    def index_lt_td(self):
        return self._internal_struct.index_lt_td
    @property
    def index_lt_ll(self):
        return self._internal_struct.index_lt_ll
    @property
    def index_lt_tl(self):
        return self._internal_struct.index_lt_tl
    @property
    def lt_size(self):
        return self._internal_struct.lt_size
    @property
    def l_unlensed_max(self):
        return self._internal_struct.l_unlensed_max
    @property
    def l_lensed_max(self):
        return self._internal_struct.l_lensed_max
    @property
    def l_size(self):
        return self._internal_struct.l_size
    @property
    def lensing_verbose(self):
        return self._internal_struct.lensing_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Finally, any functions this module 
    # has in the underlying C code that can be externally called

    def lensing_cl_at_l(self, int l):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_cl_lensed = np.zeros((self._internal_struct.lt_size), 'float64')

        if lensing_cl_at_l(&self._internal_struct, l, <double *> array_cl_lensed.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_cl_lensed


    def lensing_cl_table(self, int lmax):
        self._check()

        cdef np.ndarray[DTYPE_t, ndim=1, mode='c'] array_cl_tot_table = np.zeros(((lmax+1)*self._internal_struct.lt_size), 'float64')

        if lensing_cl_table(&self._internal_struct, lmax, <double *> array_cl_tot_table.data)==_FAILURE_:
            raise CosmoSevereError(self._internal_struct.error_message)

        return array_cl_tot_table



# -------------------------- distortions structure --------------------------
cdef class Sd:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef distortions _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef distortions* struct_ptr(self):
        return &self._internal_struct

    # Set by set() when the parameters changed after the last compute()
    cdef bint _out_of_date

    # It is important that the freeing gives no exception
    # It will call the underlying free on the C structure
    cdef void _free(self) noexcept:
        if self._internal_struct.is_allocated:
            distortions_free(&self._internal_struct)

    # The dealloc just calls the self._free
    def __dealloc__(self):
        self._free()

    # If we access an array property, we will want to check that
    # the underlying C structure is still alive (as otherwise this is a memory access issue)
    cdef int _check(self) except -1:
        if not self._internal_struct.is_allocated:
            raise CosmoSevereError("distortions is not computed: call compute()")
        if self._out_of_date:
            raise CosmoSevereError("distortions is out of date: set() changed the parameters, call compute()")
        return 0

    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    @property
    def bra_sharp_sharp(self):
        return bra_sharp_sharp
    @property
    def bra_sharp_soft(self):
        return bra_sharp_soft
    @property
    def bra_soft_soft(self):
        return bra_soft_soft
    @property
    def bra_soft_soft_cons(self):
        return bra_soft_soft_cons
    @property
    def bra_exact(self):
        return bra_exact

    @property
    def sd_reio_Nozawa(self):
        return sd_reio_Nozawa
    @property
    def sd_reio_Chluba(self):
        return sd_reio_Chluba

    # Second, all single-valued fields of this structure

    @property
    def sd_branching_approx(self):
        return self._internal_struct.sd_branching_approx
    @property
    def sd_PCA_size(self):
        return self._internal_struct.sd_PCA_size
    @property
    def sd_detector_nu_min(self):
        return self._internal_struct.sd_detector_nu_min
    @property
    def sd_detector_nu_max(self):
        return self._internal_struct.sd_detector_nu_max
    @property
    def sd_detector_nu_delta(self):
        return self._internal_struct.sd_detector_nu_delta
    @property
    def sd_detector_bin_number(self):
        return self._internal_struct.sd_detector_bin_number
    @property
    def sd_detector_delta_Ic(self):
        return self._internal_struct.sd_detector_delta_Ic
    @property
    def sd_reio_type(self):
        return self._internal_struct.sd_reio_type
    @property
    def sd_add_y(self):
        return self._internal_struct.sd_add_y
    @property
    def sd_add_mu(self):
        return self._internal_struct.sd_add_mu
    @property
    def z_muy(self):
        return self._internal_struct.z_muy
    @property
    def z_th(self):
        return self._internal_struct.z_th
    @property
    def z_min(self):
        return self._internal_struct.z_min
    @property
    def z_max(self):
        return self._internal_struct.z_max
    @property
    def z_size(self):
        return self._internal_struct.z_size
    @property
    def z_delta(self):
        return self._internal_struct.z_delta
    @property
    def x_min(self):
        return self._internal_struct.x_min
    @property
    def x_max(self):
        return self._internal_struct.x_max
    @property
    def x_delta(self):
        return self._internal_struct.x_delta
    @property
    def x_size(self):
        return self._internal_struct.x_size
    @property
    def x_to_nu(self):
        return self._internal_struct.x_to_nu
    @property
    def DI_units(self):
        return self._internal_struct.DI_units
    @property
    def index_type_g(self):
        return self._internal_struct.index_type_g
    @property
    def index_type_mu(self):
        return self._internal_struct.index_type_mu
    @property
    def index_type_y(self):
        return self._internal_struct.index_type_y
    @property
    def index_type_PCA(self):
        return self._internal_struct.index_type_PCA
    @property
    def type_size(self):
        return self._internal_struct.type_size
    @property
    def epsilon(self):
        return self._internal_struct.epsilon
    @property
    def Drho_over_rho(self):
        return self._internal_struct.Drho_over_rho
    @property
    def br_exact_Nz(self):
        return self._internal_struct.br_exact_Nz
    @property
    def E_vec_size(self):
        return self._internal_struct.E_vec_size
    @property
    def PCA_Nnu(self):
        return self._internal_struct.PCA_Nnu
    @property
    def S_vec_size(self):
        return self._internal_struct.S_vec_size
    @property
    def has_distortions(self):
        return self._internal_struct.has_distortions
    @property
    def has_user_defined_detector(self):
        return self._internal_struct.has_user_defined_detector
    @property
    def has_user_defined_name(self):
        return self._internal_struct.has_user_defined_name
    @property
    def has_detector_file(self):
        return self._internal_struct.has_detector_file
    @property
    def has_SZ_effect(self):
        return self._internal_struct.has_SZ_effect
    @property
    def include_only_exotic(self):
        return self._internal_struct.include_only_exotic
    @property
    def include_g_distortion(self):
        return self._internal_struct.include_g_distortion
    @property
    def has_noninjected(self):
        return self._internal_struct.has_noninjected
    @property
    def distortions_verbose(self):
        return self._internal_struct.distortions_verbose
    @property
    def is_allocated(self):
        return self._internal_struct.is_allocated
    @property
    def error_message(self):
        return self._internal_struct.error_message


    # Third, only the relevant array-valued fields of this structure
    # we only include those declared in array_properties.yaml

    @property
    def sd_parameter_table(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.type_size]> self._internal_struct.sd_parameter_table).copy()

    @property
    def DI(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.x_size]> self._internal_struct.DI).copy()

    @property
    def x(self):
        self._check()
        return np.asarray(<DTYPE_t[:self._internal_struct.x_size]> self._internal_struct.x).copy()

# -------------------------- output structure --------------------------
cdef class Op:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef output _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef output* struct_ptr(self):
        return &self._internal_struct


    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    # Second, all single-valued fields of this structure

    @property
    def root(self):
        return self._internal_struct.root
    @property
    def z_pk_num(self):
        return self._internal_struct.z_pk_num
    @property
    def z_pk(self):
        return self._internal_struct.z_pk
    @property
    def write_header(self):
        return self._internal_struct.write_header
    @property
    def output_format(self):
        return self._internal_struct.output_format
    @property
    def write_background(self):
        return self._internal_struct.write_background
    @property
    def write_thermodynamics(self):
        return self._internal_struct.write_thermodynamics
    @property
    def write_perturbations(self):
        return self._internal_struct.write_perturbations
    @property
    def write_primordial(self):
        return self._internal_struct.write_primordial
    @property
    def write_exotic_injection(self):
        return self._internal_struct.write_exotic_injection
    @property
    def write_noninjection(self):
        return self._internal_struct.write_noninjection
    @property
    def write_distortions(self):
        return self._internal_struct.write_distortions
    @property
    def output_verbose(self):
        return self._internal_struct.output_verbose
    @property
    def error_message(self):
        return self._internal_struct.error_message


# -------------------------- precision structure --------------------------
cdef class Pr:
    # We begin by writing the bookkeeping for the python/C structure interleaving

    # The actual underlying wrapped C structure
    cdef precision _internal_struct
    # Return a genuine C pointer to the underlying C struct
    cdef precision* struct_ptr(self):
        return &self._internal_struct


    # Done with the bookkeeping for the python/C structure interleaving


    # First, all enum entries related to this structure

    @property
    def rk(self):
        return rk
    @property
    def ndf15(self):
        return ndf15
    @property
    def rkdp45(self):
        return rkdp45

    @property
    def delta_m_squared(self):
        return delta_m_squared
    @property
    def delta_tot_squared(self):
        return delta_tot_squared
    @property
    def delta_bc_squared(self):
        return delta_bc_squared
    @property
    def delta_tot_from_poisson_squared(self):
        return delta_tot_from_poisson_squared

    @property
    def class_format(self):
        return class_format
    @property
    def camb_format(self):
        return camb_format

    # Second, all single-valued fields of this structure

    @property
    def a_ini_over_a_today_default(self):
        return self._internal_struct.a_ini_over_a_today_default
    @property
    def background_Nloga(self):
        return self._internal_struct.background_Nloga
    @property
    def background_evolver(self):
        return self._internal_struct.background_evolver
    @property
    def tol_background_integration(self):
        return self._internal_struct.tol_background_integration
    @property
    def background_integration_stepsize(self):
        return self._internal_struct.background_integration_stepsize
    @property
    def tol_initial_Omega_r(self):
        return self._internal_struct.tol_initial_Omega_r
    @property
    def tol_M_ncdm(self):
        return self._internal_struct.tol_M_ncdm
    @property
    def tol_ncdm(self):
        return self._internal_struct.tol_ncdm
    @property
    def tol_ncdm_synchronous(self):
        return self._internal_struct.tol_ncdm_synchronous
    @property
    def tol_ncdm_newtonian(self):
        return self._internal_struct.tol_ncdm_newtonian
    @property
    def tol_ncdm_bg(self):
        return self._internal_struct.tol_ncdm_bg
    @property
    def tol_ncdm_initial_w(self):
        return self._internal_struct.tol_ncdm_initial_w
    @property
    def tol_tau_eq(self):
        return self._internal_struct.tol_tau_eq
    @property
    def Omega0_cdm_min_synchronous(self):
        return self._internal_struct.Omega0_cdm_min_synchronous
    @property
    def tol_shooting_deltax(self):
        return self._internal_struct.tol_shooting_deltax
    @property
    def tol_shooting_deltaF(self):
        return self._internal_struct.tol_shooting_deltaF
    @property
    def tol_shooting_deltax_rel(self):
        return self._internal_struct.tol_shooting_deltax_rel
    @property
    def tol_fraction_accuracy(self):
        return self._internal_struct.tol_fraction_accuracy
    @property
    def M_nfsm_threshold(self):
        return self._internal_struct.M_nfsm_threshold
    @property
    def sBBN_file(self):
        return self._internal_struct.sBBN_file
    @property
    def thermo_z_initial(self):
        return self._internal_struct.thermo_z_initial
    @property
    def thermo_z_initial_if_idm(self):
        return self._internal_struct.thermo_z_initial_if_idm
    @property
    def thermo_z_linear(self):
        return self._internal_struct.thermo_z_linear
    @property
    def thermo_Nz_lin(self):
        return self._internal_struct.thermo_Nz_lin
    @property
    def thermo_Nz_log(self):
        return self._internal_struct.thermo_Nz_log
    @property
    def thermo_evolver(self):
        return self._internal_struct.thermo_evolver
    @property
    def tol_thermo_integration(self):
        return self._internal_struct.tol_thermo_integration
    @property
    def thermo_integration_stepsize(self):
        return self._internal_struct.thermo_integration_stepsize
    @property
    def thermo_rate_smoothing_radius(self):
        return self._internal_struct.thermo_rate_smoothing_radius
    @property
    def z_end_reco_test(self):
        return self._internal_struct.z_end_reco_test
    @property
    def primordial_black_hole_Nz(self):
        return self._internal_struct.primordial_black_hole_Nz
    @property
    def noninjection_Nz_log(self):
        return self._internal_struct.noninjection_Nz_log
    @property
    def noninjection_Nk_acc_diss(self):
        return self._internal_struct.noninjection_Nk_acc_diss
    @property
    def k_min_acc_diss(self):
        return self._internal_struct.k_min_acc_diss
    @property
    def k_max_acc_diss(self):
        return self._internal_struct.k_max_acc_diss
    @property
    def z_wkb_acc_diss(self):
        return self._internal_struct.z_wkb_acc_diss
    @property
    def recfast_Heswitch(self):
        return self._internal_struct.recfast_Heswitch
    @property
    def recfast_fudge_He(self):
        return self._internal_struct.recfast_fudge_He
    @property
    def recfast_Hswitch(self):
        return self._internal_struct.recfast_Hswitch
    @property
    def recfast_fudge_H(self):
        return self._internal_struct.recfast_fudge_H
    @property
    def recfast_delta_fudge_H(self):
        return self._internal_struct.recfast_delta_fudge_H
    @property
    def recfast_AGauss1(self):
        return self._internal_struct.recfast_AGauss1
    @property
    def recfast_AGauss2(self):
        return self._internal_struct.recfast_AGauss2
    @property
    def recfast_zGauss1(self):
        return self._internal_struct.recfast_zGauss1
    @property
    def recfast_zGauss2(self):
        return self._internal_struct.recfast_zGauss2
    @property
    def recfast_wGauss1(self):
        return self._internal_struct.recfast_wGauss1
    @property
    def recfast_wGauss2(self):
        return self._internal_struct.recfast_wGauss2
    @property
    def recfast_z_He_1(self):
        return self._internal_struct.recfast_z_He_1
    @property
    def recfast_delta_z_He_1(self):
        return self._internal_struct.recfast_delta_z_He_1
    @property
    def recfast_z_He_2(self):
        return self._internal_struct.recfast_z_He_2
    @property
    def recfast_delta_z_He_2(self):
        return self._internal_struct.recfast_delta_z_He_2
    @property
    def recfast_z_He_3(self):
        return self._internal_struct.recfast_z_He_3
    @property
    def recfast_delta_z_He_3(self):
        return self._internal_struct.recfast_delta_z_He_3
    @property
    def recfast_z_early_H_recombination(self):
        return self._internal_struct.recfast_z_early_H_recombination
    @property
    def recfast_delta_z_early_H_recombination(self):
        return self._internal_struct.recfast_delta_z_early_H_recombination
    @property
    def recfast_z_full_H_recombination(self):
        return self._internal_struct.recfast_z_full_H_recombination
    @property
    def recfast_delta_z_full_H_recombination(self):
        return self._internal_struct.recfast_delta_z_full_H_recombination
    @property
    def recfast_delta_z_reio(self):
        return self._internal_struct.recfast_delta_z_reio
    @property
    def recfast_x_He0_trigger(self):
        return self._internal_struct.recfast_x_He0_trigger
    @property
    def recfast_x_He0_trigger2(self):
        return self._internal_struct.recfast_x_He0_trigger2
    @property
    def recfast_x_He0_trigger_delta(self):
        return self._internal_struct.recfast_x_He0_trigger_delta
    @property
    def recfast_x_H0_trigger(self):
        return self._internal_struct.recfast_x_H0_trigger
    @property
    def recfast_x_H0_trigger2(self):
        return self._internal_struct.recfast_x_H0_trigger2
    @property
    def recfast_x_H0_trigger_delta(self):
        return self._internal_struct.recfast_x_H0_trigger_delta
    @property
    def recfast_z_switch_late(self):
        return self._internal_struct.recfast_z_switch_late
    @property
    def hyrec_path(self):
        return self._internal_struct.hyrec_path
    @property
    def reionization_z_start_max(self):
        return self._internal_struct.reionization_z_start_max
    @property
    def reionization_sampling(self):
        return self._internal_struct.reionization_sampling
    @property
    def reionization_optical_depth_tol(self):
        return self._internal_struct.reionization_optical_depth_tol
    @property
    def reionization_start_factor(self):
        return self._internal_struct.reionization_start_factor
    @property
    def chi_z_Galli(self):
        return self._internal_struct.chi_z_Galli
    @property
    def z_start_chi_approx(self):
        return self._internal_struct.z_start_chi_approx
    @property
    def k_min_tau0(self):
        return self._internal_struct.k_min_tau0
    @property
    def k_max_tau0_over_l_max(self):
        return self._internal_struct.k_max_tau0_over_l_max
    @property
    def k_max_tau0_above_l_max(self):
        return self._internal_struct.k_max_tau0_above_l_max
    @property
    def k_step_sub(self):
        return self._internal_struct.k_step_sub
    @property
    def k_step_super(self):
        return self._internal_struct.k_step_super
    @property
    def k_step_transition(self):
        return self._internal_struct.k_step_transition
    @property
    def k_step_super_reduction(self):
        return self._internal_struct.k_step_super_reduction
    @property
    def k_per_decade_for_pk(self):
        return self._internal_struct.k_per_decade_for_pk
    @property
    def idmdr_boost_k_per_decade_for_pk(self):
        return self._internal_struct.idmdr_boost_k_per_decade_for_pk
    @property
    def k_per_decade_for_bao(self):
        return self._internal_struct.k_per_decade_for_bao
    @property
    def k_bao_center(self):
        return self._internal_struct.k_bao_center
    @property
    def k_bao_width(self):
        return self._internal_struct.k_bao_width
    @property
    def start_small_k_at_tau_c_over_tau_h(self):
        return self._internal_struct.start_small_k_at_tau_c_over_tau_h
    @property
    def start_large_k_at_tau_h_over_tau_k(self):
        return self._internal_struct.start_large_k_at_tau_h_over_tau_k
    @property
    def start_vectors_at_omega_tau(self):
        return self._internal_struct.start_vectors_at_omega_tau
    @property
    def start_isocurvature_at_omega_tau(self):
        return self._internal_struct.start_isocurvature_at_omega_tau
    @property
    def tight_coupling_trigger_tau_c_over_tau_h(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_h
    @property
    def tight_coupling_trigger_tau_c_over_tau_k(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_k
    @property
    def tight_coupling_trigger_tau_c_over_tau_h_ten(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_h_ten
    @property
    def tight_coupling_trigger_tau_c_over_tau_k_ten(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_k_ten
    @property
    def tight_coupling_trigger_tau_c_over_tau_h_vec(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_h_vec
    @property
    def tight_coupling_trigger_tau_c_over_tau_k_vec(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_k_vec
    @property
    def tight_coupling_trigger_tau_c_over_tau_dmu_idm_g(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_dmu_idm_g
    @property
    def tight_coupling_trigger_tau_c_over_tau_R_idm_b(self):
        return self._internal_struct.tight_coupling_trigger_tau_c_over_tau_R_idm_b
    @property
    def start_sources_at_tau_c_over_tau_h(self):
        return self._internal_struct.start_sources_at_tau_c_over_tau_h
    @property
    def tight_coupling_approximation(self):
        return self._internal_struct.tight_coupling_approximation
    @property
    def idm_dr_tight_coupling_trigger_tau_c_over_tau_k(self):
        return self._internal_struct.idm_dr_tight_coupling_trigger_tau_c_over_tau_k
    @property
    def idm_dr_tight_coupling_trigger_tau_c_over_tau_h(self):
        return self._internal_struct.idm_dr_tight_coupling_trigger_tau_c_over_tau_h
    @property
    def l_max_g(self):
        return self._internal_struct.l_max_g
    @property
    def l_max_pol_g(self):
        return self._internal_struct.l_max_pol_g
    @property
    def l_max_dr(self):
        return self._internal_struct.l_max_dr
    @property
    def l_max_ur(self):
        return self._internal_struct.l_max_ur
    @property
    def l_max_idr(self):
        return self._internal_struct.l_max_idr
    @property
    def l_max_ncdm(self):
        return self._internal_struct.l_max_ncdm
    @property
    def l_max_g_vec(self):
        return self._internal_struct.l_max_g_vec
    @property
    def l_max_pol_g_vec(self):
        return self._internal_struct.l_max_pol_g_vec
    @property
    def l_max_ur_vec(self):
        return self._internal_struct.l_max_ur_vec
    @property
    def l_max_g_ten(self):
        return self._internal_struct.l_max_g_ten
    @property
    def l_max_pol_g_ten(self):
        return self._internal_struct.l_max_pol_g_ten
    @property
    def l_max_ur_ten(self):
        return self._internal_struct.l_max_ur_ten
    @property
    def curvature_ini(self):
        return self._internal_struct.curvature_ini
    @property
    def entropy_ini(self):
        return self._internal_struct.entropy_ini
    @property
    def gw_ini(self):
        return self._internal_struct.gw_ini
    @property
    def perturbations_integration_stepsize(self):
        return self._internal_struct.perturbations_integration_stepsize
    @property
    def perturbations_sampling_stepsize(self):
        return self._internal_struct.perturbations_sampling_stepsize
    @property
    def perturbations_sampling_boost_above_age_fraction(self):
        return self._internal_struct.perturbations_sampling_boost_above_age_fraction
    @property
    def tol_perturbations_integration(self):
        return self._internal_struct.tol_perturbations_integration
    @property
    def c_gamma_k_H_square_max(self):
        return self._internal_struct.c_gamma_k_H_square_max
    @property
    def tol_tau_approx(self):
        return self._internal_struct.tol_tau_approx
    @property
    def radiation_streaming_approximation(self):
        return self._internal_struct.radiation_streaming_approximation
    @property
    def radiation_streaming_trigger_tau_over_tau_k(self):
        return self._internal_struct.radiation_streaming_trigger_tau_over_tau_k
    @property
    def radiation_streaming_trigger_tau_c_over_tau(self):
        return self._internal_struct.radiation_streaming_trigger_tau_c_over_tau
    @property
    def idr_streaming_approximation(self):
        return self._internal_struct.idr_streaming_approximation
    @property
    def idr_streaming_trigger_tau_over_tau_k(self):
        return self._internal_struct.idr_streaming_trigger_tau_over_tau_k
    @property
    def idr_streaming_trigger_tau_c_over_tau(self):
        return self._internal_struct.idr_streaming_trigger_tau_c_over_tau
    @property
    def ur_fluid_approximation(self):
        return self._internal_struct.ur_fluid_approximation
    @property
    def ur_fluid_trigger_tau_over_tau_k(self):
        return self._internal_struct.ur_fluid_trigger_tau_over_tau_k
    @property
    def ncdm_fluid_approximation(self):
        return self._internal_struct.ncdm_fluid_approximation
    @property
    def ncdm_fluid_trigger_tau_over_tau_k(self):
        return self._internal_struct.ncdm_fluid_trigger_tau_over_tau_k
    @property
    def neglect_CMB_sources_below_visibility(self):
        return self._internal_struct.neglect_CMB_sources_below_visibility
    @property
    def evolver(self):
        return self._internal_struct.evolver
    @property
    def k_per_decade_primordial(self):
        return self._internal_struct.k_per_decade_primordial
    @property
    def primordial_inflation_ratio_min(self):
        return self._internal_struct.primordial_inflation_ratio_min
    @property
    def primordial_inflation_ratio_max(self):
        return self._internal_struct.primordial_inflation_ratio_max
    @property
    def primordial_inflation_phi_ini_maxit(self):
        return self._internal_struct.primordial_inflation_phi_ini_maxit
    @property
    def primordial_inflation_pt_stepsize(self):
        return self._internal_struct.primordial_inflation_pt_stepsize
    @property
    def primordial_inflation_bg_stepsize(self):
        return self._internal_struct.primordial_inflation_bg_stepsize
    @property
    def primordial_inflation_tol_integration(self):
        return self._internal_struct.primordial_inflation_tol_integration
    @property
    def primordial_inflation_attractor_precision_pivot(self):
        return self._internal_struct.primordial_inflation_attractor_precision_pivot
    @property
    def primordial_inflation_attractor_precision_initial(self):
        return self._internal_struct.primordial_inflation_attractor_precision_initial
    @property
    def primordial_inflation_attractor_maxit(self):
        return self._internal_struct.primordial_inflation_attractor_maxit
    @property
    def primordial_inflation_tol_curvature(self):
        return self._internal_struct.primordial_inflation_tol_curvature
    @property
    def primordial_inflation_aH_ini_target(self):
        return self._internal_struct.primordial_inflation_aH_ini_target
    @property
    def primordial_inflation_end_dphi(self):
        return self._internal_struct.primordial_inflation_end_dphi
    @property
    def primordial_inflation_end_logstep(self):
        return self._internal_struct.primordial_inflation_end_logstep
    @property
    def primordial_inflation_small_epsilon(self):
        return self._internal_struct.primordial_inflation_small_epsilon
    @property
    def primordial_inflation_small_epsilon_tol(self):
        return self._internal_struct.primordial_inflation_small_epsilon_tol
    @property
    def primordial_inflation_extra_efolds(self):
        return self._internal_struct.primordial_inflation_extra_efolds
    @property
    def l_linstep(self):
        return self._internal_struct.l_linstep
    @property
    def l_logstep(self):
        return self._internal_struct.l_logstep
    @property
    def hyper_x_min(self):
        return self._internal_struct.hyper_x_min
    @property
    def hyper_sampling_flat(self):
        return self._internal_struct.hyper_sampling_flat
    @property
    def hyper_sampling_curved_low_nu(self):
        return self._internal_struct.hyper_sampling_curved_low_nu
    @property
    def hyper_sampling_curved_high_nu(self):
        return self._internal_struct.hyper_sampling_curved_high_nu
    @property
    def hyper_nu_sampling_step(self):
        return self._internal_struct.hyper_nu_sampling_step
    @property
    def hyper_phi_min_abs(self):
        return self._internal_struct.hyper_phi_min_abs
    @property
    def hyper_x_tol(self):
        return self._internal_struct.hyper_x_tol
    @property
    def hyper_flat_approximation_nu(self):
        return self._internal_struct.hyper_flat_approximation_nu
    @property
    def q_linstep(self):
        return self._internal_struct.q_linstep
    @property
    def q_logstep_spline(self):
        return self._internal_struct.q_logstep_spline
    @property
    def q_logstep_open(self):
        return self._internal_struct.q_logstep_open
    @property
    def q_logstep_trapzd(self):
        return self._internal_struct.q_logstep_trapzd
    @property
    def q_numstep_transition(self):
        return self._internal_struct.q_numstep_transition
    @property
    def q_logstep_limber(self):
        return self._internal_struct.q_logstep_limber
    @property
    def k_max_limber_over_l_max_scalars(self):
        return self._internal_struct.k_max_limber_over_l_max_scalars
    @property
    def transfer_neglect_delta_k_S_t0(self):
        return self._internal_struct.transfer_neglect_delta_k_S_t0
    @property
    def transfer_neglect_delta_k_S_t1(self):
        return self._internal_struct.transfer_neglect_delta_k_S_t1
    @property
    def transfer_neglect_delta_k_S_t2(self):
        return self._internal_struct.transfer_neglect_delta_k_S_t2
    @property
    def transfer_neglect_delta_k_S_e(self):
        return self._internal_struct.transfer_neglect_delta_k_S_e
    @property
    def transfer_neglect_l_half_S_t0(self):
        return self._internal_struct.transfer_neglect_l_half_S_t0
    @property
    def transfer_neglect_l_half_S_t1(self):
        return self._internal_struct.transfer_neglect_l_half_S_t1
    @property
    def transfer_neglect_l_half_S_t2(self):
        return self._internal_struct.transfer_neglect_l_half_S_t2
    @property
    def transfer_neglect_l_half_S_e(self):
        return self._internal_struct.transfer_neglect_l_half_S_e
    @property
    def transfer_neglect_delta_k_V_t1(self):
        return self._internal_struct.transfer_neglect_delta_k_V_t1
    @property
    def transfer_neglect_delta_k_V_t2(self):
        return self._internal_struct.transfer_neglect_delta_k_V_t2
    @property
    def transfer_neglect_delta_k_V_e(self):
        return self._internal_struct.transfer_neglect_delta_k_V_e
    @property
    def transfer_neglect_delta_k_V_b(self):
        return self._internal_struct.transfer_neglect_delta_k_V_b
    @property
    def transfer_neglect_delta_k_T_t2(self):
        return self._internal_struct.transfer_neglect_delta_k_T_t2
    @property
    def transfer_neglect_delta_k_T_e(self):
        return self._internal_struct.transfer_neglect_delta_k_T_e
    @property
    def transfer_neglect_delta_k_T_b(self):
        return self._internal_struct.transfer_neglect_delta_k_T_b
    @property
    def transfer_neglect_late_source(self):
        return self._internal_struct.transfer_neglect_late_source
    @property
    def l_switch_limber(self):
        return self._internal_struct.l_switch_limber
    @property
    def l_switch_limber_for_nc_local_over_z(self):
        return self._internal_struct.l_switch_limber_for_nc_local_over_z
    @property
    def l_switch_limber_for_nc_los_over_z(self):
        return self._internal_struct.l_switch_limber_for_nc_los_over_z
    @property
    def selection_cut_at_sigma(self):
        return self._internal_struct.selection_cut_at_sigma
    @property
    def selection_sampling(self):
        return self._internal_struct.selection_sampling
    @property
    def selection_sampling_bessel(self):
        return self._internal_struct.selection_sampling_bessel
    @property
    def selection_sampling_bessel_los(self):
        return self._internal_struct.selection_sampling_bessel_los
    @property
    def selection_sampling_bessel_min(self):
        return self._internal_struct.selection_sampling_bessel_min
    @property
    def selection_tophat_edge(self):
        return self._internal_struct.selection_tophat_edge
    @property
    def cmb_lensing_sampling_factor(self):
        return self._internal_struct.cmb_lensing_sampling_factor
    @property
    def cmb_lensing_sampling_fraction(self):
        return self._internal_struct.cmb_lensing_sampling_fraction
    @property
    def sigma_k_per_decade(self):
        return self._internal_struct.sigma_k_per_decade
    @property
    def nonlinear_min_k_max(self):
        return self._internal_struct.nonlinear_min_k_max
    @property
    def k_max_for_pk_sigma8_min(self):
        return self._internal_struct.k_max_for_pk_sigma8_min
    @property
    def k_max_for_pk_sigma8_max(self):
        return self._internal_struct.k_max_for_pk_sigma8_max
    @property
    def halofit_min_k_nonlinear(self):
        return self._internal_struct.halofit_min_k_nonlinear
    @property
    def halofit_k_per_decade(self):
        return self._internal_struct.halofit_k_per_decade
    @property
    def halofit_sigma_precision(self):
        return self._internal_struct.halofit_sigma_precision
    @property
    def halofit_tol_sigma(self):
        return self._internal_struct.halofit_tol_sigma
    @property
    def pk_eq_z_max(self):
        return self._internal_struct.pk_eq_z_max
    @property
    def pk_eq_Nzlog(self):
        return self._internal_struct.pk_eq_Nzlog
    @property
    def pk_eq_tol(self):
        return self._internal_struct.pk_eq_tol
    @property
    def hmcode_max_k_extra(self):
        return self._internal_struct.hmcode_max_k_extra
    @property
    def hmcode_tol_sigma(self):
        return self._internal_struct.hmcode_tol_sigma
    @property
    def n_hmcode_tables(self):
        return self._internal_struct.n_hmcode_tables
    @property
    def rmin_for_sigtab(self):
        return self._internal_struct.rmin_for_sigtab
    @property
    def rmax_for_sigtab(self):
        return self._internal_struct.rmax_for_sigtab
    @property
    def ainit_for_growtab(self):
        return self._internal_struct.ainit_for_growtab
    @property
    def amax_for_growtab(self):
        return self._internal_struct.amax_for_growtab
    @property
    def nsteps_for_p1h_integral(self):
        return self._internal_struct.nsteps_for_p1h_integral
    @property
    def mmin_for_p1h_integral(self):
        return self._internal_struct.mmin_for_p1h_integral
    @property
    def mmax_for_p1h_integral(self):
        return self._internal_struct.mmax_for_p1h_integral
    @property
    def accurate_lensing(self):
        return self._internal_struct.accurate_lensing
    @property
    def num_mu_minus_lmax(self):
        return self._internal_struct.num_mu_minus_lmax
    @property
    def delta_l_max(self):
        return self._internal_struct.delta_l_max
    @property
    def tol_gauss_legendre(self):
        return self._internal_struct.tol_gauss_legendre
    @property
    def non_accurate_lensing_boundary(self):
        return self._internal_struct.non_accurate_lensing_boundary
    @property
    def lensing_C0_order(self):
        return self._internal_struct.lensing_C0_order
    @property
    def lensing_C2_order(self):
        return self._internal_struct.lensing_C2_order
    @property
    def sd_z_min(self):
        return self._internal_struct.sd_z_min
    @property
    def sd_z_max(self):
        return self._internal_struct.sd_z_max
    @property
    def sd_z_size(self):
        return self._internal_struct.sd_z_size
    @property
    def sd_x_min(self):
        return self._internal_struct.sd_x_min
    @property
    def sd_x_max(self):
        return self._internal_struct.sd_x_max
    @property
    def sd_x_size(self):
        return self._internal_struct.sd_x_size
    @property
    def tol_sd_detector(self):
        return self._internal_struct.tol_sd_detector
    @property
    def sd_external_path(self):
        return self._internal_struct.sd_external_path
    @property
    def smallest_allowed_variation(self):
        return self._internal_struct.smallest_allowed_variation
    @property
    def base_path(self):
        return self._internal_struct.base_path
    @property
    def error_message(self):
        return self._internal_struct.error_message

