import importlib.resources
import io
import logging
import sys
from functools import lru_cache

import pytest
from numpy import arange, array, exp, full_like, linspace, pi, sin

import diffpy.srfit.equation.literals as literals
from diffpy.srfit import (
    FitContribution,
    FitHook,
    FitRecipe,
    Profile,
    ProfileGenerator,
    SimpleRecipe,
)
from diffpy.srfit.fitbase.parameter import ParameterProxy

logger = logging.getLogger(__name__)


@lru_cache()
def has_sas():
    try:
        import sas
        import sasmodels

        del sas
        del sasmodels
        return True
    except ImportError:
        return False


# diffpy.structure
@lru_cache()
def has_diffpy_structure():
    try:
        import diffpy.structure as m

        del m
        return True
    except ImportError:
        return False
        logger.warning(
            "Cannot import diffpy.structure, Structure tests skipped."
        )


@lru_cache()
def has_pyobjcryst():
    try:
        import pyobjcryst as m

        del m
        return True
    except ImportError:
        return False
        logger.warning("Cannot import pyobjcryst, pyobjcryst tests skipped.")


# diffpy.srreal


@lru_cache()
def has_diffpy_srreal():
    try:
        import diffpy.srreal.pdfcalculator as m

        del m
        return True
    except ImportError:
        return False
        logger.warning("Cannot import diffpy.srreal, PDF tests skipped.")


@pytest.fixture(scope="session")
def sas_available():
    return has_sas()


@pytest.fixture(scope="session")
def diffpy_srreal_available():
    return has_diffpy_srreal()


@pytest.fixture(scope="session")
def pyobjcryst_available():
    return has_pyobjcryst()


@pytest.fixture(scope="session")
def datafile():
    """Fixture to load a test data file from the testdata package
    directory."""

    def _datafile(filename):
        return importlib.resources.files("tests.testdata").joinpath(filename)

    return _datafile


@pytest.fixture(scope="session")
def make_args():
    def _makeArgs(num):
        args = []
        for i in range(num):
            j = i + 1
            args.append(literals.Argument(name="v%i" % j, value=j))
        return args

    return _makeArgs


@pytest.fixture(scope="session")
def find_builders_with_observers():
    def _find_builders_with_observers():
        """Return the names of global builders whose literal has
        observers.

        A global builder lives for the whole session, so an observer
        attached to it keeps that observer's equation alive forever.
        Call this at the end of a test; the result should be empty.
        """
        from diffpy.srfit.equation.builder import _builders

        builders_with_observers = [
            name
            for name, builder in _builders.items()
            if builder.literal and builder.literal._observers
        ]
        return builders_with_observers

    return _find_builders_with_observers


@pytest.fixture(scope="session")
def capturestdout():
    def _capturestdout(f, *args, **kwargs):
        """Capture the standard output from a call of function f."""
        savestdout = sys.stdout
        fp = io.StringIO()
        try:
            sys.stdout = fp
            f(*args, **kwargs)
        finally:
            sys.stdout = savestdout
        return fp.getvalue()

    return _capturestdout


@pytest.fixture(scope="function")
def build_recipes_one_contribution():
    """Helper to build a simple recipe.

    Two identical recipes are returned if needed.
    """
    x = linspace(0, pi, 11)
    y = sin(x)

    profile1 = Profile()
    profile1.set_observed_profile(x, y)
    contribution1 = FitContribution("c1")
    contribution1.set_profile(profile1)
    contribution1.set_equation("amplitude*sin(wave_number*x + phase_shift)")
    recipe1 = FitRecipe()
    recipe1.add_contribution(contribution1)
    recipe1.add_variable(contribution1.amplitude, 4)
    recipe1.add_variable(contribution1.wave_number, 3)
    recipe1.add_variable(contribution1.phase_shift, 2)

    profile2 = Profile()
    profile2.set_observed_profile(x, y)
    contribution2 = FitContribution("c2")
    contribution2.set_profile(profile2)
    contribution2.set_equation("amplitude*sin(wave_number*x + phase_shift)")
    recipe2 = FitRecipe()
    recipe2.add_contribution(contribution2)
    recipe2.add_variable(contribution2.amplitude, 4)
    recipe2.add_variable(contribution2.wave_number, 3)
    recipe2.add_variable(contribution2.phase_shift, 2)
    return recipe1, recipe2


@pytest.fixture(scope="function")
def build_recipe_two_contributions():
    """Helper to build a recipe with two physically related
    contributions."""
    profile1 = Profile()
    x = linspace(0, pi, 51)
    y1 = sin(x)  # amplitude=1, freq=1
    profile1.set_observed_profile(x, y1)

    contribution1 = FitContribution("c1")
    contribution1.set_profile(profile1)
    contribution1.set_equation("A*sin(k*x + c)")

    profile2 = Profile()
    y2 = 0.5 * sin(2 * x)  # amplitude=0.5, freq=2
    profile2.set_observed_profile(x, y2)

    contribution2 = FitContribution("c2")
    contribution2.set_profile(profile2)
    contribution2.set_equation("B*sin(m*x + d)")

    recipe = FitRecipe()
    recipe.add_contribution(contribution1)
    recipe.add_contribution(contribution2)

    # Add variables with reasonable initial guesses
    recipe.add_variable(contribution1.A, 0.8)
    recipe.add_variable(contribution1.k, 1.0)
    recipe.add_variable(contribution1.c, 0.1)

    recipe.add_variable(contribution2.B, 0.4)
    recipe.add_variable(contribution2.m, 2.0)
    recipe.add_variable(contribution2.d, 0.1)

    # ---- Meaningful constraints ----
    recipe.add_constraint(contribution2.m, "2*k")
    recipe.add_constraint(contribution2.d, contribution1.c)
    recipe.add_constraint(contribution2.B, "0.5*A")
    recipe.add_soft_bounds(contribution1.A, 0.5, 1.5)
    recipe.add_soft_bounds(contribution1.k, 0.8, 1.2)

    return recipe


@pytest.fixture
def two_sample_decay_recipe():
    """Return a recipe fitting the decays of two samples that share one
    rate constant.

    Each contribution, ``sample_A`` and ``sample_B`` (weight 0.5), fits
    ``A*exp(-k*t) + b`` to a noiseless decay on 41 points in [0, 20]
    with uncertainties of 0.05. The data have ``k = 0.35``, ``A = 3`` and
    ``b = 0.2`` for sample A, and ``A = 1.5`` and ``b = 0.5`` for sample
    B. The variables start away from these values and are added in this
    order: ``A_B = 1.4`` (untagged), ``k = 0.3`` (tagged "shared"),
    ``A_A = 2.8`` and ``b_A = 0.25`` (tagged "sample A"), and
    ``b_B = 0.5``, which is fixed. Sample B's rate is constrained to
    ``k``. The default PrintFitHook is silenced.
    """
    t = linspace(0, 20, 41)
    profile_a = Profile()
    profile_a.set_observed_profile(
        t, 3 * exp(-0.35 * t) + 0.2, full_like(t, 0.05)
    )
    sample_a = FitContribution("sample_A")
    sample_a.set_profile(profile_a, xname="t")
    sample_a.set_equation("A*exp(-k*t) + b")
    profile_b = Profile()
    profile_b.set_observed_profile(
        t, 1.5 * exp(-0.35 * t) + 0.5, full_like(t, 0.05)
    )
    sample_b = FitContribution("sample_B")
    sample_b.set_profile(profile_b, xname="t")
    sample_b.set_equation("A*exp(-k*t) + b")
    recipe = FitRecipe()
    recipe.fithooks[0].verbose = 0
    recipe.add_contribution(sample_a)
    recipe.add_contribution(sample_b, weight=0.5)
    recipe.add_variable(sample_b.A, 1.4, name="A_B")
    recipe.add_variable(sample_a.k, 0.3, name="k", tag="shared")
    recipe.add_constraint(sample_b.k, "k")
    recipe.add_variable(sample_a.A, 2.8, name="A_A", tag="sample A")
    recipe.add_variable(sample_a.b, 0.25, name="b_A", tag="sample A")
    recipe.add_variable(sample_b.b, 0.5, name="b_B", fixed=True)
    return recipe


@pytest.fixture
def short_decay_recipe():
    """Return a recipe fitting a decay measured only until it is about
    to level off.

    The contribution ``decay`` fits ``A*exp(-k*t) + b`` to the noiseless
    decay with ``A = 3``, ``k = 0.35`` and ``b = 0.2`` on 41 points in
    [0, 10]. The uncertainties are 0.05, except for the last three
    points, whose uncertainties are zero. The untagged variables start at
    ``A = 2.8``, ``k = 0.3`` and ``b = 0.25``. The default PrintFitHook is
    silenced.
    """
    t = linspace(0, 10, 41)
    dy = full_like(t, 0.05)
    dy[-3:] = 0
    profile = Profile()
    profile.set_observed_profile(t, 3 * exp(-0.35 * t) + 0.2, dy)
    contribution = FitContribution("decay")
    contribution.set_profile(profile, xname="t")
    contribution.set_equation("A*exp(-k*t) + b")
    recipe = FitRecipe()
    recipe.fithooks[0].verbose = 0
    recipe.add_contribution(contribution)
    recipe.add_variable(contribution.A, 2.8)
    recipe.add_variable(contribution.k, 0.3)
    recipe.add_variable(contribution.b, 0.25)
    return recipe


@pytest.fixture
def plain_terminal(monkeypatch):
    """Make rich print the same plain tables on every machine.

    rich reads the console width and the color settings from the
    environment, so the printed tables could differ from the expected
    ones depending on where the tests run. ``COLUMNS`` is set to 100
    because rich would otherwise squeeze or wrap the tables in a narrow
    terminal. ``FORCE_COLOR`` and ``TTY_COMPATIBLE`` are removed because
    some CI setups and shell profiles set them, which would make rich
    add color codes to the tables.
    """
    monkeypatch.setenv("COLUMNS", "100")
    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.delenv("TTY_COMPATIBLE", raising=False)


@pytest.fixture
def color_terminal(monkeypatch):
    """Make rich print in the same 16 colors on every machine.

    rich reads the console width and the color settings from the
    environment, and pytest's captured output isn't a terminal, so rich
    would print no colors at all. ``COLUMNS`` is set to 100 so that the
    tables aren't squeezed in a narrow terminal. ``FORCE_COLOR`` makes
    rich print colors. ``TERM`` is set to "xterm" and ``COLORTERM`` is
    removed so that rich uses the basic 16 colors, in which red is
    ``\\x1b[31m``, rather than the codes of a 256-color or true-color
    terminal. ``NO_COLOR`` is removed because it would turn the colors
    off.
    """
    monkeypatch.setenv("COLUMNS", "100")
    monkeypatch.setenv("FORCE_COLOR", "1")
    monkeypatch.setenv("TERM", "xterm")
    monkeypatch.delenv("COLORTERM", raising=False)
    monkeypatch.delenv("NO_COLOR", raising=False)


@pytest.fixture(scope="session")
def as_list():
    def _as_list(values):
        """Unavailable uncertainties are None rather than an array."""
        return None if values is None else values.tolist()

    return _as_list


@pytest.fixture(scope="function")
def build_recipe_with_uncertainty():
    """Helper to build a sine recipe on 21 points in [0, pi] whose
    profile carries the observed uncertainties ``dyobs``.

    The observed profile is a noiseless sine, so a refinement recovers
    ``A=1``, ``k=1`` and ``c=0`` regardless of how it is weighted.
    """

    def _build_recipe(dyobs):
        xobs = linspace(0, pi, 21)
        yobs = sin(xobs)
        profile = Profile()
        profile.set_observed_profile(xobs, yobs, dyobs)
        contribution = FitContribution("c1")
        contribution.set_profile(profile)
        contribution.set_equation("A*sin(k*x + c)")
        recipe = FitRecipe()
        recipe.fithooks[0].verbose = 0
        recipe.add_contribution(contribution)
        recipe.add_variable(contribution.A, 0.8)
        recipe.add_variable(contribution.k, 1.2)
        recipe.add_variable(contribution.c, 0.1)
        return recipe, profile

    return _build_recipe


@pytest.fixture
def temp_data_files(tmp_path):
    """
    Temporary directory containing:
    - gr_file.gr
    - dat_file.dat
    - cgr_file.cgr
    - fit_results.res
    """
    data = "\n".join(
        [
            "1.0 2.0",
            "1.1 2.1",
            "1.2 2.2",
            "",
        ]
    )

    (tmp_path / "gr_file.gr").write_text(data)
    (tmp_path / "dat_file.dat").write_text(data)
    (tmp_path / "cgr_file.cgr").write_text(data)

    results = "\n".join(
        [
            "Results written: Wed Feb 25 15:14:58 2026",
            "produced by cadenmyers",
            "",
            "Some quantities invalid due to missing profile uncertainty",
            "Overall (Chi2 and Reduced Chi2 invalid)",
            "------------------------------------------------------------------------------",  # noqa
            "Residual       0.00000000",
            "Contributions  0.00000000",
            "Restraints     0.00000000",
            "Chi2           0.00000000",
            "Reduced Chi2   0.00000000",
            "Rw             0.00000000",
            "",
            "Variables (Uncertainties invalid)",
            "------------------------------------------------------------------------------",  # noqa
            "amplitude    1.00000000e+00 +/- 4.82804000e-01",
            "phase_shift  -1.61291146e-18 +/- 1.00000000e+00",
            "wave_number  1.00000000e+00 +/- 2.17496687e-01",
            "",
            "Variable Correlations greater than 25% (Correlations invalid)",
            "------------------------------------------------------------------------------",  # noqa
            "No correlations greater than 25%",
            "",
        ]
    )

    (tmp_path / "fit_results.res").write_text(results)

    yield tmp_path


@pytest.fixture
def parser_datafiles(tmp_path):
    """Create temporary data files with different column layouts."""
    metadata = "\n".join(
        [
            "# xPDFsuite Configuration #",
            "[PDF]",
            "wavelength = 0.1",
            "dataformat = QA",
            "inputfile = input.iq",
            "backgroundfile = backgroundfile.iq",
            "mode = xray",
            "bgscale = 1.0",
            "composition = TiSe2",
            "outputtype = gr",
            "qmaxinst = 25.0",
            "qmin = 0.1",
            "qmax = 25.0",
            "rmax = 140.0",
            "rmin = 0.0",
            "rstep = 0.01",
            "rpoly = 0.7",
            "",
            "[Misc]",
            "inputdir = /my/data/dir",
            "savedir = /my/save/dir",
            "backgroundfilefull = /my/data/dir/backgroundfile.iq",
            "",
            "#### start data",
            "#S 1",
            "",
        ]
    )

    (tmp_path / "four_col.gr").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dr($\AA$) dG($\AA^{-2}$)",
                "1.0 2.0 0.1 0.2",
                "1.1 2.1 0.3 0.4",
                "1.2 2.2 0.5 0.6",
                "",
            ]
        )
    )

    (tmp_path / "three_col.dat").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dG($\AA^{-2}$)",
                "1.0 2.0 0.2",
                "1.1 2.1 0.4",
                "1.2 2.2 0.6",
                "",
            ]
        )
    )

    (tmp_path / "two_col.txt").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$)",
                "1.0 2.0",
                "1.1 2.1",
                "1.2 2.2",
                "",
            ]
        )
    )

    (tmp_path / "four_col_reordered.txt").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$) dr($\AA$) G($\AA^{-2}$) dG($\AA^{-2}$)",
                "1.0 0.1 2.0 0.2",
                "1.1 0.3 2.1 0.4",
                "1.2 0.5 2.2 0.6",
                "",
            ]
        )
    )

    (tmp_path / "four_col_nan_inf.gr").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dr($\AA$) dG($\AA^{-2}$)",
                "1.0 2.0 nan inf",
                "1.1 2.1 inf 1",
                "1.2 2.2 nan nan",
                "",
            ]
        )
    )

    (tmp_path / "three_col_zero_dy.dat").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dG($\AA^{-2}$)",
                "1.0 2.0 0.2",
                "1.1 2.1 0.0",
                "1.2 2.2 0.6",
                "",
            ]
        )
    )

    (tmp_path / "four_col_zero_dx.gr").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dr($\AA$) dG($\AA^{-2}$)",
                "1.0 2.0 0.0 0.2",
                "1.1 2.1 0.0 0.4",
                "1.2 2.2 0.0 0.6",
                "",
            ]
        )
    )

    (tmp_path / "one_col.gr").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)",
                "1.0",
                "1.1",
                "1.2",
                "",
            ]
        )
    )

    (tmp_path / "five_col.gr").write_text(
        metadata
        + "\n".join(
            [
                r"#L r($\AA$)  G($\AA^{-2}$) dr($\AA$) dG($\AA^{-2}$) extra",
                "1.0 2.0 0.1 0.2 9.9",
                "1.1 2.1 0.3 0.4 9.8",
                "1.2 2.2 0.5 0.6 9.7",
                "",
            ]
        )
    )

    yield tmp_path


@pytest.fixture
def reset_characteristic_function_warnings():
    """Clear the record of already-issued non-physical input warnings.

    The characteristic functions warn only once per process for each
    distinct non-physical input so that a refinement loop does not flood
    the user with repeated messages. Tests that assert on the warning
    must start and finish with a clean record.
    """
    from diffpy.srfit.pdf.characteristicfunctions import _warned_non_physical

    _warned_non_physical.clear()
    yield
    _warned_non_physical.clear()


@pytest.fixture
def tag_manager():
    from diffpy.srfit.util.tagmanager import TagManager

    manager = TagManager()
    manager.silent = False
    manager.tag(3, "3", "number")
    manager.tag(4, "4", "number")
    return manager


@pytest.fixture(scope="session")
def build_sine_recipe():
    """Return a function that builds a recipe fitting a sine profile.

    The recipe holds the contribution ``cont`` with the equation
    ``A*sin(k*x + c)``, where ``A=1``, ``k=1`` and ``c=0``, fitted to
    ``sin(x)`` on ten points in [0, pi]. The calculated profile matches
    the observed profile exactly, so the residual is zero. The recipe
    has no variables and its default PrintFitHook is silenced.
    """

    def _build_sine_recipe():
        xobs = linspace(0, pi, 10)
        profile = Profile()
        profile.set_observed_profile(xobs, sin(xobs))
        contribution = FitContribution("cont")
        contribution.set_profile(profile)
        contribution.set_equation("A*sin(k*x + c)")
        contribution.A.set_value(1)
        contribution.k.set_value(1)
        contribution.c.set_value(0)
        recipe = FitRecipe("recipe")
        recipe.fithooks[0].verbose = 0
        recipe.add_contribution(contribution)
        return recipe

    return _build_sine_recipe


@pytest.fixture(scope="session")
def make_parameters_with_factory():
    def _make_parameters_with_factory():
        """Return the Parameters p1 = 1 and p2 = 2 and an EquationFactory
        that has both registered under their names.

        Each call returns new objects, so a test can build the same
        setup twice.
        """
        from diffpy.srfit.equation.builder import EquationFactory
        from diffpy.srfit.fitbase.parameter import Parameter

        p1 = Parameter("p1", 1)
        p2 = Parameter("p2", 2)
        factory = EquationFactory()
        factory.register_argument("p1", p1)
        factory.register_argument("p2", p2)
        return p1, p2, factory

    return _make_parameters_with_factory


@pytest.fixture
def observed_profile():
    """Return a profile observed at x = 2, 2.5, ..., 9.5 with y = dy =
    x."""
    xobs = arange(2, 9.6, 0.5)
    profile = Profile()
    profile.set_observed_profile(xobs, array(xobs), array(xobs))
    return profile


@pytest.fixture
def generator_and_profile():
    """Return a generator named "test" and its profile, whose
    calculation points are x = 0, 0.1, ..., 9.9."""
    generator = ProfileGenerator("test")
    profile = Profile()
    profile.set_calculation_points(arange(0, 10, 0.1))
    generator.set_profile(profile)
    return generator, profile


@pytest.fixture
def sine_recipe_with_variables(build_sine_recipe):
    """Return the sine recipe with the variables A=2 (tagged "tagA"),
    k=1 (tagged "tagk"), c=0 and the new variable B=0, in that order."""
    recipe = build_sine_recipe()
    recipe.add_variable(recipe.cont.A, 2, tag="tagA")
    recipe.add_variable(recipe.cont.k, 1, tag="tagk")
    recipe.add_variable(recipe.cont.c, 0)
    recipe.create_new_variable("B", 0)
    return recipe


@pytest.fixture
def linear_recipe():
    """Return a SimpleRecipe fitting y = 2*x + 1 with A*x + B.

    The variables start at the exact solution A=2.0 and B=1.0, and the
    default PrintFitHook is silenced.
    """
    recipe = SimpleRecipe()
    recipe.fithooks[0].verbose = 0
    xobs = linspace(0, 1, 5)
    recipe.set_observed_profile(xobs, 2 * xobs + 1)
    recipe.set_equation("A*x + B")
    recipe.A.set_value(2.0)
    recipe.B.set_value(1.0)
    return recipe


class FitHookCounter(FitHook):
    """Count the residual calls a fit hook is told about, in
    ``precall_count`` and ``postcall_count``."""

    def __init__(self):
        self.precall_count = 0
        self.postcall_count = 0

    def precall(self, recipe):
        self.precall_count += 1

    def postcall(self, recipe, chiv):
        self.postcall_count += 1


@pytest.fixture
def fit_hook_counter():
    """Return a fit hook that counts its precall and postcall calls."""
    return FitHookCounter()


class LineGenerator(ProfileGenerator):
    """Calculate a straight line, slope * x + intercept.

    The slope starts at 3 and the intercept at 1. It counts its
    calculations in ``call_count`` and records the slope of each in
    ``calculated_slopes``. It gives no derivatives, so
    FitRecipe.compute_jacobian falls back to finite differences for its
    Parameters.
    """

    def __init__(self, name="line"):
        ProfileGenerator.__init__(self, name)
        self._new_parameter("slope", 3.0)
        self._new_parameter("intercept", 1.0)
        self.call_count = 0
        self.calculated_slopes = []

    def __call__(self, x):
        self.call_count += 1
        self.calculated_slopes.append(self.slope.value)
        line = self.slope.value * x + self.intercept.value
        return line


class LineGeneratorWithDerivatives(LineGenerator):
    """Calculate a straight line and give its derivatives, x for the
    slope and 1 for the intercept."""

    def compute_derivatives(self, x, parameters):
        all_derivatives = {self.slope: x, self.intercept: 1.0 + 0 * x}
        derivatives = {}
        for parameter in parameters:
            derivatives[parameter] = all_derivatives[parameter]
        return derivatives


class LineGeneratorWithSlopeDerivative(LineGenerator):
    """Calculate a straight line and give the slope's derivative
    only."""

    def compute_derivatives(self, x, parameters):
        derivatives = {}
        if self.slope in parameters:
            derivatives[self.slope] = x
        return derivatives


def _build_line_recipe(generator, dy=(1.0, 1.0, 1.0)):
    """Return a recipe fitting ``scale * line + background`` with the
    line generator.

    The contribution ``data`` has 3 points at x = 0, 1, 2 with y = 1, 2,
    2 and the uncertainties ``dy``. The variables ``scale = 2`` and
    ``background = 0.5`` are added, so with the generator's slope 3 and
    intercept 1 the line is [1, 4, 7]. The default PrintFitHook is
    silenced.
    """
    profile = Profile()
    profile.set_observed_profile(
        array([0.0, 1.0, 2.0]), array([1.0, 2.0, 2.0]), array(dy)
    )
    contribution = FitContribution("data")
    contribution.set_profile(profile)
    contribution.add_profile_generator(generator)
    contribution.set_equation("scale * line + background")
    recipe = FitRecipe()
    recipe.fithooks[0].verbose = 0
    recipe.add_contribution(contribution)
    recipe.add_variable(contribution.scale, 2.0)
    recipe.add_variable(contribution.background, 0.5)
    return recipe


@pytest.fixture
def line_recipe():
    """Return the line recipe with a generator that gives its
    derivatives, and the slope and intercept free, after the scale and
    background."""
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    return recipe


@pytest.fixture
def line_recipe_without_derivatives():
    """Return the line recipe of ``line_recipe``, with a generator that
    gives no derivatives."""
    generator = LineGenerator()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    return recipe


@pytest.fixture
def line_recipe_with_slope_derivative():
    """Return the line recipe of ``line_recipe``, with a generator that
    gives only the slope's derivative."""
    generator = LineGeneratorWithSlopeDerivative()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    return recipe


@pytest.fixture
def line_recipe_with_constrained_slope():
    """Return the line recipe with the slope constrained to ``2 * w +
    1``.

    The free variables are ``scale``, ``background`` and the new
    variable ``w = 1``, so the slope is 3. The intercept stays 1.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.create_new_variable("w", 1.0)
    recipe.add_constraint(generator.slope, "2 * w + 1")
    return recipe


@pytest.fixture
def line_recipe_with_chained_constraints():
    """Return the line recipe with the intercept constrained through
    another constrained parameter.

    The intercept is ``offset + c``, and ``offset`` is itself
    constrained to ``0.5 * c + 0.25``, so the intercept is ``1.5 * c +
    0.25``. The free variables are ``scale``, ``background`` and the new
    variable ``c = 0.5``, so the intercept is 1. The slope stays 3.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.create_new_variable("c", 0.5)
    recipe.create_new_variable("offset", 0.0)
    recipe.add_constraint("offset", "0.5 * c + 0.25")
    recipe.add_constraint(generator.intercept, "offset + c")
    return recipe


@pytest.fixture
def line_recipe_with_constrained_variable():
    """Return the line recipe whose free slope is also constrained.

    The slope is added as a variable, then its Parameter is constrained
    to ``2 * w + 1`` with the new variable ``w = 1``. The free variables
    are ``scale``, ``background``, ``slope`` and ``w``. The intercept
    stays 1.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.create_new_variable("w", 1.0)
    recipe.add_constraint(generator.slope, "2 * w + 1")
    return recipe


@pytest.fixture
def line_recipe_with_background_on_slope_alias():
    """Return ``line_recipe`` with the background constrained to a
    second proxy of the slope, ``gradient``.

    The free variables are those of ``line_recipe``, and the background
    is 3, the slope's value.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    gradient = ParameterProxy("gradient", generator.slope)
    recipe.add_constraint(recipe.data.background, gradient)
    return recipe


@pytest.fixture
def line_recipe_with_generator_slope_alias():
    """Return ``line_recipe_with_background_on_slope_alias``, with the
    generator holding ``gradient`` next to its slope, as structure
    parameter sets do for names such as ``occ``."""
    generator = LineGeneratorWithDerivatives()
    gradient = ParameterProxy("gradient", generator.slope)
    generator.add_parameter(gradient)
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    recipe.add_constraint(recipe.data.background, gradient)
    return recipe


@pytest.fixture
def line_recipe_with_background_on_scaled_slope():
    """Return ``line_recipe`` with the background constrained to
    ``double_slope``, a proxy of the slope with the factor 2.

    The free variables are those of ``line_recipe``, and the background
    is 6, twice the slope's value.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    double_slope = ParameterProxy("double_slope", generator.slope, factor=2.0)
    recipe.add_constraint(recipe.data.background, double_slope)
    return recipe


@pytest.fixture
def line_recipe_with_generator_scaled_slope():
    """Return ``line_recipe_with_background_on_scaled_slope``, with the
    generator holding ``double_slope`` next to its slope, as structure
    parameter sets hold ``Biso`` next to ``Uiso``."""
    generator = LineGeneratorWithDerivatives()
    double_slope = ParameterProxy("double_slope", generator.slope, factor=2.0)
    generator.add_parameter(double_slope)
    recipe = _build_line_recipe(generator)
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    recipe.add_constraint(recipe.data.background, double_slope)
    return recipe


@pytest.fixture
def line_recipe_with_free_scaled_slope():
    """Return the line recipe with ``double_slope``, a proxy of the
    slope with the factor 2, free in place of the slope.

    The free variables are ``scale``, ``background``, ``double_slope``
    (6) and ``intercept``.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    double_slope = ParameterProxy("double_slope", generator.slope, factor=2.0)
    recipe.add_variable(double_slope)
    recipe.add_variable(generator.intercept)
    return recipe


@pytest.fixture
def line_recipe_with_relative_residual(line_recipe):
    """Return ``line_recipe`` with the relative residual equation
    "resv", (eq - y) / sum(y**2)**0.5, where sum(y**2)**0.5 is 3."""
    line_recipe.data.set_residual_equation("resv")
    return line_recipe


def _tilt(x, k):
    tilt = k * x
    return tilt


@pytest.fixture
def line_recipe_with_python_function():
    """Return the line recipe with a registered Python function added,
    ``tilt = k * x``.

    The equation is ``scale * line + background + tilt``, and the free
    variables are those of ``line_recipe`` and ``k = 0.5``.
    """
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator)
    contribution = recipe.data
    contribution.register_function(_tilt, name="tilt", argnames=["x", "k"])
    contribution.set_equation("scale * line + background + tilt")
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    recipe.add_variable(contribution.k, 0.5)
    return recipe


@pytest.fixture
def line_recipe_with_point_without_weight():
    """Return the line recipe of ``line_recipe``, whose last point has
    an uncertainty of 0 and so no weight."""
    generator = LineGeneratorWithDerivatives()
    recipe = _build_line_recipe(generator, dy=(1.0, 1.0, 0.0))
    recipe.add_variable(generator.slope)
    recipe.add_variable(generator.intercept)
    return recipe


@pytest.fixture
def line_recipe_with_broken_restraint(line_recipe):
    """Return ``line_recipe`` with the slope restrained to [0, 2], so
    the slope of 3 breaks it by 1."""
    line_recipe.add_soft_bounds("slope", lower_bound=0.0, upper_bound=2.0)
    return line_recipe


@pytest.fixture
def line_recipe_with_broken_scaled_restraint(line_recipe):
    """Return ``line_recipe`` with the slope restrained to [0, 2],
    scaled by the chi^2 per point, so the slope of 3 breaks it by 1."""
    line_recipe.add_soft_bounds(
        "slope", lower_bound=0.0, upper_bound=2.0, scaled=True
    )
    return line_recipe


def _build_line_contribution(name, equation):
    """Return a contribution fitting the equation to 3 points at x = 0,
    1, 2 with y = 1, 2, 2 and uncertainties of 1."""
    profile = Profile()
    profile.set_observed_profile(
        array([0.0, 1.0, 2.0]), array([1.0, 2.0, 2.0]), array([1.0, 1.0, 1.0])
    )
    contribution = FitContribution(name)
    contribution.set_profile(profile)
    contribution.set_equation(equation)
    return contribution


@pytest.fixture
def two_lines_recipe():
    """Return a recipe fitting two contributions that share a slope, with
    no generator.

    Both have 3 points at x = 0, 1, 2 with y = 1, 2, 2 and uncertainties
    of 1. ``first`` fits ``a * x + d`` and ``second``, weighted by 0.5,
    fits ``a * x + c``. The variable ``a = 2`` is first's slope, and
    second's slope is constrained to it. The free variables are ``a`` and
    ``c = 0.5``; ``d = 0`` is a fixed variable. The default PrintFitHook
    is silenced.
    """
    first = _build_line_contribution("first", "a * x + d")
    second = _build_line_contribution("second", "a * x + c")
    recipe = FitRecipe()
    recipe.fithooks[0].verbose = 0
    recipe.add_contribution(first)
    recipe.add_contribution(second, weight=0.5)
    recipe.add_variable(first.a, 2.0)
    recipe.add_constraint(second.a, "a")
    recipe.add_variable(second.c, 0.5)
    recipe.add_variable(first.d, 0.0, fixed=True)
    return recipe
