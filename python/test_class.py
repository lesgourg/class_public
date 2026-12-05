"""
.. module:: test_class
    :synopsis: python script for testing CLASS using nose
.. moduleauthor:: Benjamin Audren <benjamin.audren@gmail.com>
.. credits:: Benjamin Audren, Thomas Tram
.. version:: 1.0

This is a python script for testing CLASS and its wrapper Classy using nose.
To run the test suite, type
nosetests test_class.py
If you want to extract the problematic input parameters at a later stage,
you should type
nosetests test_class.py 1>stdoutfile 2>stderrfile
and then use the python script extract_errors.py on the stderrfile.

When adding a new input parameter to CLASS (by modifying input.c), you
should also include tests of this new input. You will be in one of the
two cases:
1:  The new input is supposed to be compatible with any existing input.
    This is the standard case when adding a new species for instance.
2:  The new input is incompatible with one of the existing inputs. This
    would be the case if you have added (or just want to test) some other
    value of an already defined parameter. (Maybe you have allowed for
    negative mass neutrinos and you want to test CLASS using a negative mass.)

In case 1, you must add an entry in the CLASS_INPUT dictionary:
CLASS_INPUT['Mnu'] = (
    [{'N_eff': 0.0, 'N_ncdm': 1, 'm_ncdm': 0.06, 'deg_ncdm': 3.0},
     {'N_eff': 1.5, 'N_ncdm': 1, 'm_ncdm': 0.03, 'deg_ncdm': 1.5}],
    'normal')
The key 'Mnu' is not being used in the code, so its purpose is just to
describe the entry to the reader.
the value is a 2-tuple where the first entry [{},{},...,{}] is an array of
dictionaries containg the actual input to CLASS. The second entry is a keyword
which can be either 'normal' or 'power'. It tells the script how this input
will be combined with other inputs.

What does 'normal' and 'power' mean?
If an entry has the 'power' keyword, it will be combined with any other entry.
If an entry has the 'normal' keyword, it will not be combined with any other
entry having the 'normal' keyword, but it will be combined with all entries
carrying the 'power keyword.
Beware that the number of tests grow a lot when using the 'power' keyword.

In case 2, you should find the relevant entry and just add a new dictionary
to the array. E.g. if you want to test some negative mass model you should add
{'N_ncdm': 1, 'm_ncdm': -0.1, 'deg_ncdm': 1.0}

How are default parameters handled?
Any input array implicitly contains the empty dictionary. That means that if
Omega_k:0.0 is the default value, writing
CLASS_INPUT['Curvature'] = (
    [{'Omega_k': 0.01},
     {'Omega_k': -0.01}],
    'normal')
will test the default value Omega_k=0.0 along with the two specified models.

How to deal with inconsistent input?
Sometimes a specific feature requires the presence of another input parameter.
For instance, if we ask for tensor modes we must have temperature and/or
polarisation in the output. If not, CLASS is supposed to fail during the
evaluation of the input module and return an error message. This fail is the
correct behaviour of CLASS. To implement such a case, modify the function
has_incompatible_input(self)

Comparing output: When the flag 'COMPARE_OUTPUT_GAUGE' is set to true, the code will
rerun CLASS for each case under Newtonian gauge and then compare Cl's and
matter power spectrum. If the two are not close enough, it will generate a
PDF plot of this and save it in the 'fail' folder.

When the flag 'COMPARE_OUTPUT_REF' is set to true, the code compares each case
with a reference version installed as 'classyref'. Cases using an input parameter
that the reference does not know yet (listed in INPUT_NOT_IN_REFERENCE) are not
compared.
"""
from __future__ import print_function
import matplotlib as mpl
mpl.use('Agg')

import itertools
import matplotlib.pyplot as plt
import numpy as np
import os
import shutil
import sys
import tempfile
import unittest

# These lines ensure that the script first tries to use the classy version
# installed by pip rather than searching for a package in the python/ directory
_here = os.path.dirname(os.path.realpath(__file__))
_original_path = sys.path.copy()
try:
    sys.path = [p for p in sys.path if p and p != _here]
    import classy
finally:
    sys.path = _original_path

from classy import Class
from classy import CosmoSevereError
from classy import CosmoComputationError
from math import log10
from matplotlib.offsetbox import AnchoredText
from nose.plugins.attrib import attr
from parameterized import parameterized

# Customise test by reading environment variables
CLASS_VERBOSE = bool(int(os.getenv('CLASS_VERBOSE', '0'))) # Print output from CLASS?
COMPARE_OUTPUT_GAUGE = bool(int(os.getenv('COMPARE_OUTPUT_GAUGE', '0'))) # Compare synchronous and Newtonian gauge outputs?
COMPARE_OUTPUT_REF = bool(int(os.getenv('COMPARE_OUTPUT_REF', '0'))) # Compare classy with classyref?
POWER_ALL = bool(int(os.getenv('POWER_ALL', '0'))) # Combine every extension with each other? (Very slow!)
VALGRIND_MODE = bool(int(os.getenv('VALGRIND_MODE', '0')))

TEST_LEVEL = int(os.getenv('TEST_LEVEL', '0')) # 0 <= TEST_LEVEL <= 3

if COMPARE_OUTPUT_REF:
    # No silent fallback: without classyref, COMPARE_OUTPUT_REF=1 would test nothing.
    try:
        import classyref
    except ImportError as err:
        raise ImportError("COMPARE_OUTPUT_REF=1 needs the reference version installed as 'classyref'") from err
# Define bounds on the relative and absolute errors of C(l) and P(k)
# between reference, Newtonian and Synchronous gauge
COMPARE_CL_RELATIVE_ERROR = 3e-3
COMPARE_CL_RELATIVE_ERROR_GAUGE = 5*3e-3
COMPARE_CL_ABSOLUTE_ERROR = 1e-20
COMPARE_PK_RELATIVE_ERROR = 1e-2
COMPARE_PK_RELATIVE_ERROR_GAUGE = 5*1e-2
COMPARE_PK_ABSOLUTE_ERROR = 1e-20
COMPARE_SHOOTING_RELATIVE_ERROR = 1e-5

# Input parameters which may not exist yet in the reference version
# (classyref), because they are introduced by the version being tested.
# Scenarios using them are not compared with the reference. This list
# can be emptied once the reference contains these parameters.
INPUT_NOT_IN_REFERENCE = ['selection_file']

# Example file of tabulated selection functions (see explanatory.ini)
SELECTION_FILE = os.path.join(os.path.dirname(os.path.realpath(__file__)), '..', 'myselection_bins.dat')

# Dictionary of models to test the wrapper against. Each of these scenario will
# be run against all the possible output choices (nothing, tCl, mPk, etc...),
# with or without non-linearities.
# Never input the default value, as this will be **automatically** tested
# against. Indeed, when not specifying a field, CLASS takes the default input.
CLASS_INPUT = {}

# power = compare ALL settings with each of the entries
# normal = compare only the power settings with this entry
# onlyfull = compare only for 'full' output settings (see below)

CLASS_INPUT['Output_spectra'] = (
    [{'output': 'mPk', 'P_k_max_1/Mpc': 2},
     {'output': 'tCl'},
     {'output': 'tCl pCl lCl'},
     {'output': 'mPk tCl lCl', 'P_k_max_1/Mpc': 2},
     {'output': 'nCl sCl'},
     {'output': 'tCl pCl nCl sCl'}],
    'power')

CLASS_INPUT['Nonlinear'] = (
    [{'non_linear': 'halofit'},
    {'non_linear': 'hmcode'}],
    'power')

CLASS_INPUT['Lensing'] = (
    [{'lensing': 'yes'}],
    'power')

if TEST_LEVEL > 0:
    CLASS_INPUT['Mnu'] = (
        [{'N_ur': 0.0, 'N_ncdm': 1, 'm_ncdm': 0.06, 'deg_ncdm': 3.0},
        {'N_ur': 1.5, 'N_ncdm': 1, 'm_ncdm': 0.03, 'deg_ncdm': 1.5}],
        'normal')

    CLASS_INPUT['Selection'] = (
        [{'selection': 'tabulated', 'selection_file': SELECTION_FILE,
          'selection_bias': '1., 1.5, 2.', 'non_diagonal': 2}],
        'normal')

if TEST_LEVEL > 1:
    CLASS_INPUT['Curvature'] = (
        [{'Omega_k': 0.01},
        {'Omega_k': -0.01}],
        'normal')

    CLASS_INPUT['Hierarchies'] = (
        [{'hierarchy': 'tam'}],
        'normal')

    CLASS_INPUT['modes'] = (
        [{'modes': 't'},
         {'modes': 'v'},
         {'modes': 's, v, t'}],
        'normal')

    CLASS_INPUT['Tensor_method'] = (
        [{'tensor method': 'exact'},
        {'tensor method': 'photons'}],
        'onlyfull')

    CLASS_INPUT['Vector_method'] = (
        [{'vector_method': 'exact'}],
        'onlyfull')

if TEST_LEVEL > 2:
    CLASS_INPUT['Isocurvature_modes'] = (
        [{'ic': 'ad,nid,cdi', 'c_ad_cdi': -0.5}],
        'onlyfull')

    CLASS_INPUT['Scalar_field'] = (
        [{'Omega_scf': 0.1, 'attractor_ic_scf': 'yes',
        'scf_parameters': '10, 0, 0, 0'}],
        'onlyfull')

    CLASS_INPUT['Inflation'] = (
        [{'Pk_ini_type': 'inflation_V'},
        {'Pk_ini_type': 'inflation_H'}],
        'onlyfull')

    CLASS_INPUT['Shooting'] = (
        [{'sigma8': 0.8},
        {'S8': 0.8},
        {'theta_s_100': 1.04},
        {'Neff': 4.0},
        {'Neff': 2.0},
        {'Neff': 2.0,'N_ncdm':1,'m_ncdm':0.06},
        {'Neff': 3.0,'N_ncdm':1,'m_ncdm':0.06},
        {'Neff': 4.0,'N_ncdm':1,'m_ncdm':0.06},
        {'Neff': 4.0,'N_ncdm':1,'m_ncdm':0.06, 'theta_s_100':1.04,'sigma8':0.8},
        {'Neff': 4.0,'N_ncdm':1,'m_ncdm':0.06, 'theta_s_100':1.04,'S8':0.8},
        {'tau_reio':0.05}
        ],
        'onlyfull')
# TODO :: possibly another one with nonlinear=hmcode in the future, but for now this is more stable
FULL_SETTINGS = {'output':'mPk mTk vTk tCl pCl lCl sCl nCl','P_k_max_1/Mpc': 2,'lensing':'yes','modes':'s,t'}

if POWER_ALL:
    for k, v in CLASS_INPUT.items():
        models, state = v
        CLASS_INPUT[k] = (models, 'power')
if VALGRIND_MODE:
    for k, v in CLASS_INPUT.items():
        if k == 'Output_spectra':
            continue
        models, state = v
        CLASS_INPUT[k] = (models, 'normal')

INPUTPOWER = []
INPUTNORMAL = [{}]
INPUTONLYFULL = [{}]
for key, value in list(CLASS_INPUT.items()):
    models, state = value
    if state == 'power':
        INPUTPOWER.append([{}]+models)
    elif state == 'onlyfull':
        INPUTONLYFULL.extend(models)
    else:
        INPUTNORMAL.extend(models)

    PRODPOWER = list(itertools.product(*INPUTPOWER))

    DICTARRAY = []
    for normelem in INPUTNORMAL:
        for powelem in PRODPOWER:  # itertools.product(*modpower):
            temp_dict = normelem.copy()
            for elem in powelem:
                temp_dict.update(elem)
            DICTARRAY.append(temp_dict)

    for onlyfull in INPUTONLYFULL:
        temp_dict = onlyfull.copy()
        temp_dict.update(FULL_SETTINGS)
        DICTARRAY.append(temp_dict)

TUPLE_ARRAY = []
for e in DICTARRAY:
    TUPLE_ARRAY.append((e, ))


def powerset(iterable):
    xs = list(iterable)
    # note we return an iterator rather than a list
    return itertools.chain.from_iterable(
        itertools.combinations(xs, n) for n in range(1, len(xs)+1))

def custom_name_func(testcase_func, param_num, param):
    special_keys = ['N_ncdm','Pk_ini_type','ic','Neff','sigma8','S8','theta_s_100','tau_reio','selection']
    somekeys = []
    for key in param.args[0]:
        if key in special_keys:
            somekeys.append(key)
        elif 'mega' in key:
            somekeys.append(key)

    res = '{}_{:04d}_{}'.format(
        testcase_func.__name__,
        param_num,
        parameterized.to_safe_name('_'.join(somekeys))
    )
    return res.strip('_')

class TestClass(unittest.TestCase):
    """
    Testing Class and its wrapper classy on different cosmologies

    To run it, do
    ~] nosetest test_class.py

    It will run many times Class, on different cosmological scenarios, and
    everytime testing for different output possibilities (none asked, only mPk,
    etc..)

    """
    @classmethod
    def setUpClass(cls):
        cls.faulty_figs_path = os.path.join(
            os.path.sep.join(os.path.realpath(__file__).split(
                os.path.sep)[:-1]),
            'faulty_figs')

        if os.path.isdir(cls.faulty_figs_path):
            shutil.rmtree(cls.faulty_figs_path)

        os.mkdir(cls.faulty_figs_path)

    @classmethod
    def tearDownClass(cls):
        pass

    def setUp(self):
        """
        set up data used in the tests.
        setUp is called before each test function execution.
        """
        self.cosmo = Class()
        self.cosmo_newt = Class()

        if CLASS_VERBOSE:
            self.verbose = {
                'input_verbose': 1,
                'background_verbose': 1,
                'thermodynamics_verbose': 1,
                'perturbations_verbose': 1,
                'transfer_verbose': 1,
                'primordial_verbose': 1,
                'harmonic_verbose': 1,
                'fourier_verbose': 1,
                'lensing_verbose': 1,
                'distortions_verbose': 1,
                'output_verbose': 1,
            }
        else:
            self.verbose = {}
        self.scenario = {}

    def tearDown(self):
        self.cosmo.struct_cleanup()
        self.cosmo.empty()
        self.cosmo = 0
        self.cosmo_newt.struct_cleanup()
        self.cosmo_newt.empty()
        self.cosmo_newt = 0
        del self.scenario

    def poormansname(self, somedict):
        string = "_".join(
            [k+'='+str(v)
             for k, v in list(somedict.items())])
        string = string.replace('/', '%')
        string = string.replace(',', '')
        string = string.replace(' ', '')
        return string

    @parameterized.expand(TUPLE_ARRAY, doc_func=custom_name_func, custom_name_func=custom_name_func)
    @attr('dump_ini_files')
    def test_Valgrind(self, inputdict):
        """Dump files"""
        self.scenario.update(inputdict)
        self.name = self._testMethodName
        if self.has_incompatible_input():
            return
        path = os.path.join(self.faulty_figs_path, self.name)
        self.store_ini_file(path)
        self.scenario.update({'gauge':'Newtonian'})
        self.store_ini_file(path + 'N')

    @parameterized.expand(TUPLE_ARRAY, doc_func=custom_name_func, custom_name_func=custom_name_func)
    @attr('test_scenario')
    def test_scenario(self, inputdict):
        """Test scenario"""
        self.scenario.update(inputdict)
        self.name = self._testMethodName
        self.cosmo.set(dict(itertools.chain(self.verbose.items(), self.scenario.items())))

        cl_dict = {
            'tCl': ['tt'],
            'lCl': ['pp'],
            'pCl': ['ee', 'bb'],
            'nCl': ['dd'],
            'sCl': ['ll'],
        }

        # 'lensing' is always set to yes. Therefore, trying to compute 'tCl' or
        # 'pCl' will fail except if we also ask for 'lCl'.
        if self.has_incompatible_input():
            self.assertRaises(CosmoSevereError, self.cosmo.compute)
            return
        else:
            self.cosmo.compute()

        self.assertTrue(
            self.cosmo.state,
            "Class failed to go through all __init__ methods")
        # Depending
        if 'output' in self.scenario:
            # Positive tests of raw cls
            output = self.scenario['output']
            for elem in output.split():
                if elem in cl_dict:
                    for cl_type in cl_dict[elem]:
                        is_density_cl = (elem == 'nCl' or elem == 'sCl')
                        if is_density_cl:
                            cl = self.cosmo.density_cl(100)
                        else:
                            cl = self.cosmo.raw_cl(100)
                        if is_density_cl:
                          self.assertIsNotNone(cl, "density_cl returned nothing")
                          if cl_type=='ell':
                            cl_length = np.shape(cl[cl_type])[0]
                            self.assertEqual(cl_length, 101, "density_cl returned wrong ell size")
                            continue
                          for val in cl[cl_type]:
                            cl_length = np.shape(cl[cl_type][val])[0]
                            self.assertEqual(cl_length, 101, "density_cl returned wrong size")
                        else:
                          cl_length = np.shape(cl[cl_type])[0]
                          self.assertIsNotNone(cl, "raw_cl returned nothing")
                          self.assertEqual(cl_length, 101, "raw_cl returned wrong size")
                if elem == 'mPk':
                    pk = self.cosmo.get_pk_all(0.1, 0)
                    self.assertIsNotNone(pk, "pk returned nothing")
            # Negative tests of output functions
            if not any([elem in cl_dict for elem in output.split()]):
                # testing absence of any Cl
                self.assertRaises(CosmoSevereError, self.cosmo.raw_cl, 100)
            if 'mPk' not in output.split():
                # testing absence of mPk
                self.assertRaises(CosmoSevereError, self.cosmo.get_pk_all, 0.1, 0)

        # Without output, CLASS computes no perturbations and does not read
        # 'gauge' (unread input is an error), so there is no Newtonian run.
        has_perturbations = bool(self.scenario.get('output', '').split())

        if has_perturbations and (COMPARE_OUTPUT_REF or COMPARE_OUTPUT_GAUGE):
            # Now compute same scenario in Newtonian gauge
            self.cosmo_newt.set(
                dict(list(self.verbose.items())+list(self.scenario.items())))
            self.cosmo_newt.set({'gauge': 'newtonian'})
            self.cosmo_newt.compute()

        if has_perturbations and COMPARE_OUTPUT_GAUGE:
            # Compare synchronous and Newtonian gauge
            self.assertTrue(
                self.cosmo_newt.state,
                "Class failed to go through all __init__ methods in Newtonian gauge")

            self.compare_output(self.cosmo, "Synchronous", self.cosmo_newt, 'Newtonian', COMPARE_CL_RELATIVE_ERROR_GAUGE, COMPARE_PK_RELATIVE_ERROR_GAUGE)

        if COMPARE_OUTPUT_REF and not any(key in self.scenario for key in INPUT_NOT_IN_REFERENCE):
            # Compute reference models in both gauges and compare
            cosmo_ref = classyref.Class()
            cosmo_ref.set(self.cosmo.pars)
            cosmo_ref.compute()
            status = self.compare_output(cosmo_ref, "Reference", self.cosmo, 'Synchronous', COMPARE_CL_RELATIVE_ERROR, COMPARE_PK_RELATIVE_ERROR)
            assert status, 'Reference comparison failed in Synchronous gauge!'

            if has_perturbations:
                cosmo_ref = classyref.Class()
                cosmo_ref.set(self.cosmo_newt.pars)
                cosmo_ref.compute()
                status = self.compare_output(cosmo_ref, "Reference", self.cosmo_newt, 'Newtonian', COMPARE_CL_RELATIVE_ERROR, COMPARE_PK_RELATIVE_ERROR)
                assert status, 'Reference comparison failed in Newtonian gauge!'

    @parameterized.expand([
        ('lambda_0p3_guess_below', 0.3, 1.e-9),
        ('lambda_1_guess_below', 1.0, 1.e-9),
        ('lambda_1p5_guess_below', 1.5, 1.e-9),
        ('lambda_1p5_guess_close', 1.5, 1.e-7),
    ])
    @attr('test_scenario')
    def test_scf_amplitude_shooting(self, name, slope, guess):
        """Check that shooting for the amplitude A of V = exp(-lambda phi) [phi^100 + A] reaches Omega_scf, so that H(z=0) = H0"""
        # The root is A ~ 1e-7, while the user's guess with dxdy = 1 brackets it in [guess, ~1]
        self.cosmo.set({'h': 0.67, 'Omega_scf': 0.69, 'attractor_ic_scf': 'no', 'scf_tuning_index': 2,
                        'scf_parameters': '%g, 100., %g, 0., 0., 0.' % (slope, guess)})
        self.cosmo.compute(level=['background'])
        H0 = self.cosmo.h()*1.e5/2.99792458e8
        background = self.cosmo.get_background()
        self.assertLess(abs(background['(.)rho_scf'][-1]/H0**2/0.69-1.), COMPARE_SHOOTING_RELATIVE_ERROR)
        self.assertLess(abs(self.cosmo.Hubble(0)/H0-1.), COMPARE_SHOOTING_RELATIVE_ERROR)

    @attr('test_scenario')
    def test_failed_shooting_is_a_computation_error(self):
        """Check that a theta_s that cannot be reached raises CosmoComputationError, also when the input is read again with the unknown of the failed shooting"""
        # Omega_m and omega_b are converted with h: a failed shooting must not hand over h = 0
        self.cosmo.set({'100*theta_s': 5., 'Omega_m': 0.3, 'omega_b': 0.022})
        with self.assertRaises(CosmoComputationError):
            self.cosmo.compute(level=['background'])

    @attr('test_scenario')
    def test_numjac_nan_column(self):
        """Check that derivatives that are NaN in every component stop the stiff integrator with an error, not a segmentation fault"""
        # V = exp(-lambda phi) [(phi - B)^alpha + A] is NaN for phi < B when alpha = 0.5: phi starts at 0 < B = 1
        self.cosmo.set({'Omega_scf': 0.69, 'attractor_ic_scf': 'no', 'scf_tuning_index': 2,
                        'scf_parameters': '0., 0.5, 1e-7, 1., 0., 0.'})
        with self.assertRaises(CosmoComputationError) as context:
            self.cosmo.compute(level=['background'])
        self.assertIn('numerical jacobian is NaN in every row', str(context.exception))

    @parameterized.expand([
        ('ragged_columns', '0.0 1.0 0.0\n0.5 2.0 1.0\n1.0 0.0\n'),
        ('decreasing_z', '0.0 1.0\n0.5 2.0\n0.4 0.0\n'),
        ('negative_dNdz', '0.0 1.0\n0.5 -2.0\n1.0 0.0\n'),
        ('empty_bin', '0.0 1.0 0.0\n0.5 2.0 0.0\n1.0 0.0 0.0\n'),
        ('unordered_bins', '0.0 0.0 1.0\n0.5 1.0 2.0\n1.0 2.0 0.0\n'),
        ('single_column', '0.0\n0.5\n1.0\n'),
        ('too_long_line', '0.0 1.0\n0.5 ' + '0'*9000 + '1.0\n1.0 0.0\n'),
    ])
    @attr('test_scenario')
    def test_selection_file_malformed(self, name, content):
        """Check that malformed files of tabulated selection functions are rejected"""
        with tempfile.NamedTemporaryFile(mode='w', suffix='.dat', delete=False) as f:
            f.write(content)
            filename = f.name
        try:
            self.cosmo.set({'output': 'nCl', 'l_max_lss': 100,
                            'selection': 'tabulated', 'selection_file': filename})
            self.assertRaises(CosmoSevereError, self.cosmo.compute)
        finally:
            os.remove(filename)

    @attr('test_scenario')
    def test_selection_file_inconsistent_input(self):
        """Check that tabulated selection functions cannot be combined with dNdz_selection, and need a file"""
        self.cosmo.set({'output': 'nCl', 'l_max_lss': 100,
                        'selection': 'tabulated', 'selection_file': SELECTION_FILE,
                        'dNdz_selection': 'analytic'})
        self.assertRaises(CosmoSevereError, self.cosmo.compute)
        self.cosmo.struct_cleanup()
        self.cosmo.empty()
        self.cosmo.set({'output': 'nCl', 'l_max_lss': 100, 'selection': 'tabulated'})
        self.assertRaises(CosmoSevereError, self.cosmo.compute)
        self.cosmo.struct_cleanup()
        self.cosmo.empty()
        self.cosmo.set({'output': 'nCl', 'l_max_lss': 100,
                        'selection': 'tabulated', 'selection_file': '/nonexistent/selection.dat'})
        self.assertRaises(CosmoSevereError, self.cosmo.compute)

    @attr('test_scenario')
    def test_cmb_tt_at_small_l_max(self):
        """Check that the TT spectrum up to l = 200 is the same for l_max_scalars = 200 and l_max_scalars = 1000"""
        self.cosmo.set({'output': 'tCl', 'l_max_scalars': 200})
        self.cosmo.compute()
        tt_200 = self.cosmo.raw_cl(200)['tt'][2:]
        self.cosmo_newt.set({'output': 'tCl', 'l_max_scalars': 1000})
        self.cosmo_newt.compute()
        tt_1000 = self.cosmo_newt.raw_cl(200)['tt'][2:]
        self.assertLess(np.max(np.abs(tt_200/tt_1000-1.)), 1.e-3)

    @attr('test_scenario')
    def test_evolver_choice(self):
        """Check that decaying dark matter gets the evolver ndf15 and LambdaCDM rkdp45, whatever the same Class object computed before"""
        lcdm = {'output': 'mPk', 'P_k_max_1/Mpc': 2}
        dcdm = dict(lcdm, Omega_dcdmdr=0.05, Gamma_dcdm=100.)
        # Decaying dark matter in a new Class object: the default must be ndf15 (evolver = 1)
        self.cosmo.set(dcdm)
        self.cosmo.compute()
        self.cosmo_newt.set(dict(dcdm, evolver=1))
        self.cosmo_newt.compute()
        self.assertLess(abs(self.cosmo.sigma8()/self.cosmo_newt.sigma8()-1.), 1.e-7)
        # LambdaCDM in the Class object that computed decaying dark matter: the default must be rkdp45 (evolver = 2)
        self.cosmo.struct_cleanup()
        self.cosmo.empty()
        self.cosmo.set(lcdm)
        self.cosmo.compute()
        self.cosmo_newt.struct_cleanup()
        self.cosmo_newt.empty()
        self.cosmo_newt.set(dict(lcdm, evolver=2))
        self.cosmo_newt.compute()
        self.assertLess(abs(self.cosmo.sigma8()/self.cosmo_newt.sigma8()-1.), 1.e-7)

    @parameterized.expand([
        ('optimal', 'optimal'),
        ('tam', 'tam'),
    ])
    @attr('test_scenario')
    def test_tensors_in_closed_universe(self, name, hierarchy):
        """Check that tensor modes run in a closed universe, where q_max is below the flat approximation"""
        self.cosmo.set({'output': 'tCl pCl', 'modes': 't', 'r': 0.1, 'l_max_tensors': 600,
                        'Omega_k': -0.01, 'hierarchy': hierarchy})
        self.cosmo.compute()
        cl = self.cosmo.raw_cl()
        for spectrum in ['tt', 'ee', 'bb']:
            self.assertTrue(np.all(np.isfinite(cl[spectrum][2:])))
            self.assertTrue(np.all(cl[spectrum][2:] > 0.))

    @parameterized.expand([
        ('iso_optimal', {'ic_v': 'iso'}),
        ('oct_optimal', {'ic_v': 'oct'}),
        ('iso_tam', {'ic_v': 'iso', 'hierarchy': 'tam'}),
        ('oct_tam', {'ic_v': 'oct', 'hierarchy': 'tam'}),
        ('oct_tam_open', {'ic_v': 'oct', 'hierarchy': 'tam', 'Omega_k': 0.05}),
        ('oct_tam_closed', {'ic_v': 'oct', 'hierarchy': 'tam', 'Omega_k': -0.05}),
        # Both gauges must use the same momentum bins of the ncdm
        ('oct_ncdm_exact', {'ic_v': 'oct', 'N_ur': 2.0328, 'N_ncdm': 1, 'm_ncdm': 0.5,
                            'vector_method': 'exact',
                            'tol_ncdm_synchronous': 1.e-5, 'tol_ncdm_newtonian': 1.e-5}),
    ])
    @attr('test_scenario')
    def test_vector_gauge_invariance(self, name, settings):
        """Check that the vector C_l are the same in the synchronous and the Newtonian gauge"""
        settings = dict(settings, output='tCl pCl', modes='v')
        self.cosmo.set(dict(settings, gauge='synchronous'))
        self.cosmo.compute()
        self.cosmo_newt.set(dict(settings, gauge='newtonian'))
        self.cosmo_newt.compute()
        cl_sync = self.cosmo.raw_cl()
        cl_newt = self.cosmo_newt.raw_cl()
        for spectrum in ['tt', 'ee', 'bb']:
            self.assertLess(np.max(np.abs(cl_newt[spectrum][2:]/cl_sync[spectrum][2:]-1.)),
                            COMPARE_CL_RELATIVE_ERROR, spectrum)

    def has_incompatible_input(self):

        should_fail = False

        # If we have tensor modes, we must have one tensor observable,
        # either tCl or pCl.
        if has_tensor(self.scenario):
            if 'output' not in self.scenario:
                should_fail = True
            else:
                output = self.scenario['output'].split()
                if 'tCl' not in output and 'pCl' not in output:
                    should_fail = True

        #idem for vectors
        if has_vector(self.scenario):
            if 'output' not in self.scenario:
                should_fail = True
            else:
                output = self.scenario['output'].split()
                if 'tCl' not in output and 'pCl' not in output:
                    should_fail = True

        # If we have specified lensing, we must have lCl in output,
        # otherwise lensing will not be read (which is an error).
        if 'lensing' in self.scenario:
            if 'output' not in self.scenario:
                should_fail = True
            else:
                output = self.scenario['output'].split()
                if 'lCl' not in output:
                    should_fail = True
                elif 'tCl' not in output and 'pCl' not in output:
                    should_fail = True

        # If we have specified a tensor method, we must have tensors.
        if 'tensor method' in self.scenario:
            if not has_tensor(self.scenario):
                should_fail = True

        # If we have specified a vector method, we must have vectors.
        if 'vector_method' in self.scenario:
            if not has_vector(self.scenario):
                should_fail = True

        # If we have specified non linear, we must have some form of
        # perturbations output.
        if 'non_linear' in self.scenario:
            if 'output' not in self.scenario:
                should_fail = True

        # If we ask for Cl's of lensing potential, number counts or cosmic shear, we must have scalar modes.
        # The same applies to density and velocity transfer functions and the matter power spectrum:
        if 'output' in self.scenario and 'modes' in self.scenario and self.scenario['modes'].find('s') == -1:
            requested_output_types = set(self.scenario['output'].split())
            for scalar_output_type in ['lCl', 'nCl', 'dCl', 'sCl', 'mPk', 'dTk', 'mTk', 'vTk']:
                if scalar_output_type in requested_output_types:
                    should_fail = True
                    break

        # If we specify initial conditions (for scalar modes), we must have
        # perturbations and scalar modes.
        if 'ic' in self.scenario:
            if 'modes' in self.scenario and self.scenario['modes'].find('s') == -1:
                should_fail = True
            if 'output' not in self.scenario:
                should_fail = True

        # If we use inflation module, we must have scalar modes,
        # tensor modes, no vector modes and we should only have adiabatic IC:
        if 'Pk_ini_type' in self.scenario and self.scenario['Pk_ini_type'].find('inflation') != -1:
            if 'modes' not in self.scenario:
                should_fail = True
            else:
                if self.scenario['modes'].find('s') == -1:
                    should_fail = True
                if self.scenario['modes'].find('v') != -1:
                    should_fail = True
                if self.scenario['modes'].find('t') == -1:
                    should_fail = True
            if 'ic' in self.scenario and self.scenario['ic'].find('i') != -1:
                should_fail = True
            if 'non_linear' in self.scenario and self.scenario['non_linear'].find('hmcode') != -1:
                should_fail = True

        # If we have specified a hierarchy, we must have some form of perturbations output.
        if 'hierarchy' in self.scenario:
            if 'output' not in self.scenario:
                should_fail = True

        # If we have specified selection functions, we must have number count
        # or galaxy lensing Cl's, otherwise they will not be read (which is an error).
        if 'selection' in self.scenario:
            if 'output' not in self.scenario:
                should_fail = True
            else:
                output = self.scenario['output'].split()
                if not any(elem in output for elem in ['nCl', 'dCl', 'sCl']):
                    should_fail = True

        return should_fail

    def compare_output(self, reference, reference_name, candidate, candidate_name, rtol_cl, rtol_pk):
        status_pass = True
        for elem in ['raw_cl', 'lensed_cl']:
            # Try to get the elem, but if they were not computed, a
            # CosmoComputeError should be raised. In this case, ignore the
            # whole block.
            try:
                to_test = getattr(candidate, elem)()
            except CosmoSevereError:
                continue
            ref = getattr(reference, elem)()
            for key, value in list(ref.items()):
                if key != 'ell':
                    # For all self spectra, try to compare allclose
                    if key[0] == key[1]:
                        # If it is a 'dd' or 'll', it is a dictionary.
                        if isinstance(value, dict):
                            for subkey in value:
                                try:
                                    np.testing.assert_allclose(
                                        value[subkey],
                                        to_test[key][subkey],
                                        rtol=rtol_cl,
                                        atol=COMPARE_CL_ABSOLUTE_ERROR)
                                except AssertionError:
                                    self.cl_faulty_plot(elem + "_" + key, value[subkey][2:], reference_name, to_test[key][subkey][2:], candidate_name, rtol_cl)
                                except TypeError:
                                    self.cl_faulty_plot(elem + "_" + key, value[subkey][2:], reference_name, to_test[key][subkey][2:], candidate_name, rtol_cl)
                        else:
                            try:
                                np.testing.assert_allclose(
                                    value,
                                    to_test[key],
                                    rtol=rtol_cl,
                                    atol=COMPARE_CL_ABSOLUTE_ERROR)
                            except (AssertionError, TypeError) as e:
                                self.cl_faulty_plot(elem + "_" + key, value[2:], reference_name, to_test[key][2:], candidate_name, rtol_cl)
                                status_pass = False
                    # For cross-spectra, as there can be zero-crossing, we
                    # instead compare the difference.
                    else:
                        # First, we multiply each array by the biggest value
                        norm = max(
                            np.abs(value).max(), np.abs(to_test[key]).max())
                        value *= norm
                        to_test[key] *= norm
                        try:
                            np.testing.assert_array_almost_equal(
                                value, to_test[key], decimal=3)
                        except AssertionError:
                            self.cl_faulty_plot(elem + "_" + key, value[2:], reference_name, to_test[key][2:], candidate_name, rtol_cl)
                            status_pass = False

        if 'output' in self.scenario:
            if self.scenario['output'].find('mPk') != -1:
                # testing equality of Pk
                k = np.logspace(-2, log10(self.scenario['P_k_max_1/Mpc']), 50)
                reference_pk = np.array([reference.get_pk_all(elem, 0) for elem in k])
                candidate_pk = np.array([candidate.get_pk_all(elem, 0) for elem in k])
                try:
                    np.testing.assert_allclose(
                        reference_pk,
                        candidate_pk,
                        rtol=rtol_pk,
                        atol=COMPARE_PK_ABSOLUTE_ERROR)
                except AssertionError:
                    self.pk_faulty_plot(k, reference_pk, reference_name, candidate_pk, candidate_name, rtol_pk)
                    status_pass = False

        if 'output' in self.scenario and self.scenario['output'].find('mPk') != -1:
            ref_sigma8 = reference.sigma8()
            can_sigma8 = candidate.sigma8()
            ref_sigma = reference.sigma(8, 0, h_units=True)
            can_sigma = candidate.sigma(8, 0, h_units=True)
            try:
                np.testing.assert_allclose([ref_sigma8, ref_sigma, can_sigma8],
                                           [can_sigma8, can_sigma, can_sigma],
                                           rtol=rtol_pk,
                                           atol=COMPARE_PK_ABSOLUTE_ERROR)
            except AssertionError:
                status_pass = False

        if 'sigma8' in self.scenario:
            if not np.isclose(self.scenario['sigma8'], candidate.sigma8(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False
            if not np.isclose(candidate.sigma8(), reference.sigma8(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False

        if 'Neff' in self.scenario:
            if not np.isclose(self.scenario['Neff'], candidate.Neff(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False
            if not np.isclose(candidate.Neff(), reference.Neff(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False

        if 'theta_s_100' in self.scenario:
            if not np.isclose(self.scenario['theta_s_100'], candidate.theta_s_100(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False
            if not np.isclose(candidate.theta_s_100(), reference.theta_s_100(), rtol=COMPARE_SHOOTING_RELATIVE_ERROR, atol=0):
              status_pass = False
        return status_pass

    def store_ini_file(self, path):
        parameters = dict(list(self.verbose.items()) + list(self.scenario.items()))
        with open(path + '.ini', 'w') as param_file:
            param_file.write('# ' + str(parameters) + '\n')
            if len(parameters) == 0:
                # CLASS complains if the .ini file does not do anything.
                param_file.write('write warnings = yes\n')
            for key, value in list(parameters.items()):
                param_file.write(key + " = " + str(value)+ '\n')

    def cl_faulty_plot(self, cl_type, reference, reference_name, candidate, candidate_name, rtol):
        path = os.path.join(self.faulty_figs_path, self.name)
        fig, axes = plt.subplots(2, 1, sharex=True)
        ell = np.arange(max(np.shape(candidate))) + 2
        factor = ell*(ell + 1)/(2*np.pi) if cl_type[-2:] != 'pp' else ell**5
        axes[0].plot(ell, factor*reference, label=reference_name)
        axes[0].plot(ell, factor*candidate, label=candidate_name)
        axes[1].semilogy(ell, 100*abs(candidate/reference - 1), label=cl_type)
        axes[1].axhline(y=100*rtol, color='k', ls='--')

        axes[-1].set_xlabel(r'$\ell$')
        if cl_type[-2:] == 'pp':
            axes[0].set_ylabel(r'$\ell^5 C_\ell^\mathrm{{{_cl_type}}}$'.format(_cl_type=cl_type[-2:].upper()))
        else:
            axes[0].set_ylabel(r'$\ell(\ell + 1)/(2\pi)C_\ell^\mathrm{{{_cl_type}}}$'.format(_cl_type=cl_type[-2:].upper()))
        axes[1].set_ylabel('Relative error [%]')

        for ax in axes:
            ax.legend(loc='upper right')

        fig.tight_layout()
        fname = '{}_{}_{}_vs_{}.pdf'.format(path, cl_type, reference_name, candidate_name)
        fig.savefig(fname, bbox_inches='tight')
        plt.close(fig)

        # Store parameters (contained in self.scenario) to text file
        self.store_ini_file(path)

    def pk_faulty_plot(self, k, reference, reference_name, candidate, candidate_name, rtol):
        path = os.path.join(self.faulty_figs_path, self.name)

        fig, axes = plt.subplots(2, 1, sharex=True)
        axes[0].loglog(k, k**1.5*reference, label=reference_name)
        axes[0].loglog(k, k**1.5*candidate, label=candidate_name)
        axes[0].legend(loc='upper right')

        axes[1].loglog(k, 100*np.abs(candidate/reference - 1))
        axes[1].axhline(y=100*rtol, color='k', ls='--')

        axes[-1].set_xlabel(r'$k\quad [\mathrm{Mpc}^{-1}]$')
        axes[0].set_ylabel(r'$k^\frac{3}{2}P(k)$')
        axes[1].set_ylabel(r'Relative error [%]')

        fig.tight_layout()
        fname = path + '_pk_{}_vs_{}.pdf'.format(reference_name, candidate_name)
        fig.savefig(fname, bbox_inches='tight')
        plt.close(fig)

        # Store parameters (contained in self.scenario) to text file
        self.store_ini_file(path)

def has_tensor(input_dict):
    if 'modes' in input_dict:
        if input_dict['modes'].find('t') != -1:
            return True
    else:
        return False
    return False

def has_vector(input_dict):
    if 'modes' in input_dict:
        if input_dict['modes'].find('v') != -1:
            return True
    else:
        return False
    return False

if __name__ == '__main__':
    toto = TestClass()
    unittest.main()
