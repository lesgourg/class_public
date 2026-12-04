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


