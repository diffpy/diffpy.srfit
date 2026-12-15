#!/usr/bin/env python
##############################################################################
#
# diffpy.srfit      by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2010 The Trustees of Columbia University
#                   in the City of New York.  All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE_DANSE.txt for license information.
#
##############################################################################
"""Tests for the visitors module."""

import numpy
import pytest

import diffpy.srfit.equation.literals as literals
import diffpy.srfit.equation.visitors as visitors
from diffpy.srfit.equation import Equation
from diffpy.srfit.equation.builder import EquationFactory
from diffpy.srfit.equation.visitors.visitor import Visitor


def _build_tree(make_args):
    """Build (v1+v3)*(v4-v2) with v1=1, v2=2, v3=3 and v4=4, which is 8.

    Also return v5=5, which is not part of the tree.
    """
    v1, v2, v3, v4, v5 = make_args(5)
    plus = literals.AdditionOperator()
    plus.add_literal(v1)
    plus.add_literal(v3)
    minus = literals.SubtractionOperator()
    minus.add_literal(v4)
    minus.add_literal(v2)
    mult = literals.MultiplicationOperator()
    mult.add_literal(plus)
    mult.add_literal(minus)
    parts = {
        "v1": v1,
        "v2": v2,
        "v3": v3,
        "v4": v4,
        "v5": v5,
        "plus": plus,
        "minus": minus,
    }
    return mult, parts


# The Validator counts the problems in (v1+v3)*(v4-...). Each problem is an
# operator with the wrong number of literals, or an operator missing its
# name, symbol or operation.
@pytest.mark.parametrize(
    "input_minus_literals, input_plus_missing, expected_error_count",
    [
        # C1: minus has one of its two literals, and plus has no name,
        # symbol or operation.
        # Expected: 4 errors.
        (["v4"], ["name", "symbol", "operation"], 4),
        # C2: minus is complete, and plus has no name, symbol or operation.
        # Expected: 3 errors.
        (["v4", "v3"], ["name", "symbol", "operation"], 3),
        # C3: minus is complete, and plus has no symbol or operation.
        # Expected: 2 errors.
        (["v4", "v3"], ["symbol", "operation"], 2),
        # C4: minus is complete, and plus has no operation.
        # Expected: 1 error.
        (["v4", "v3"], ["operation"], 1),
        # C5: Every operator is complete.
        # Expected: No errors.
        (["v4", "v3"], [], 0),
        # C6: minus has three literals but takes two.
        # Expected: 1 error.
        (["v4", "v3", "v1"], [], 1),
    ],
)
def test_validator(
    make_args, input_minus_literals, input_plus_missing, expected_error_count
):
    v1, v2, v3, v4 = make_args(4)
    arguments = {"v1": v1, "v2": v2, "v3": v3, "v4": v4}
    plus = literals.AdditionOperator()
    plus.add_literal(v1)
    plus.add_literal(v3)
    for attribute in input_plus_missing:
        setattr(plus, attribute, None)
    minus = literals.SubtractionOperator()
    for name in input_minus_literals:
        minus.add_literal(arguments[name])
    mult = literals.MultiplicationOperator()
    mult.add_literal(plus)
    mult.add_literal(minus)
    validator = visitors.Validator()
    mult.identify(validator)
    actual_error_count = len(validator.errors)
    assert actual_error_count == expected_error_count


def test_validator_reset(make_args):
    # C1: A Validator checks a broken tree, is reset, and checks a valid
    # tree.
    # Expected: The errors from the first check are cleared.
    mult, parts = _build_tree(make_args)
    parts["plus"].operation = None
    validator = visitors.Validator()
    mult.identify(validator)
    parts["plus"].operation = numpy.add
    validator.reset()
    mult.identify(validator)
    actual_errors = validator.errors
    expected_errors = []
    assert actual_errors == expected_errors


# get_args returns every Argument in a literal.
@pytest.mark.parametrize(
    "input_literal, expected_arg_names",
    [
        # C1: The tree (v1+v3)*(v4-v2).
        # Expected: v1, v2, v3 and v4.
        ("tree", ["v1", "v2", "v3", "v4"]),
        # C2: The single argument v1.
        # Expected: v1 only.
        ("v1", ["v1"]),
    ],
)
def test_get_args(make_args, input_literal, expected_arg_names):
    mult, parts = _build_tree(make_args)
    literal = mult if input_literal == "tree" else parts[input_literal]
    actual_arg_names = sorted(arg.name for arg in visitors.get_args(literal))
    assert actual_arg_names == expected_arg_names


def test_swap_argument(make_args):
    # C1: The tree is evaluated, then v2 is swapped for v5.
    # Expected: The cached value is cleared, minus now observes v5 instead
    # of v2, the arguments are v1, v3, v4 and v5, and the value is
    # (1+3)*(4-5) = -4.
    mult, parts = _build_tree(make_args)
    v2, v5, minus = parts["v2"], parts["v5"], parts["minus"]
    mult.get_value()
    visitors.swap(mult, v2, v5)
    actual_cached_value = mult._value
    expected_cached_value = None
    assert actual_cached_value == expected_cached_value
    actual_observed = (
        v2.has_observer(minus._flush),
        v5.has_observer(minus._flush),
    )
    expected_observed = (False, True)
    assert actual_observed == expected_observed
    actual_arg_names = sorted(arg.name for arg in visitors.get_args(mult))
    expected_arg_names = ["v1", "v3", "v4", "v5"]
    assert actual_arg_names == expected_arg_names
    actual_value = mult.value
    expected_value = -4
    assert actual_value == expected_value


def test_swap_operator(make_args):
    # C1: The tree is evaluated, then minus is swapped for an empty add
    # operator, which is then given v4 and v5.
    # Expected: The cached value is cleared, mult now observes the new
    # operator instead of minus, there is no value until the new operator
    # has its literals, and then the value is (1+3)*(4+5) = 36.
    mult, parts = _build_tree(make_args)
    minus = parts["minus"]
    mult.get_value()
    plus2 = literals.AdditionOperator()
    visitors.swap(mult, minus, plus2)
    actual_cached_value = mult._value
    expected_cached_value = None
    assert actual_cached_value == expected_cached_value
    actual_observed = (
        minus.has_observer(mult._flush),
        plus2.has_observer(mult._flush),
    )
    expected_observed = (False, True)
    assert actual_observed == expected_observed
    with pytest.raises(TypeError):
        mult.get_value()
    plus2.add_literal(parts["v4"])
    plus2.add_literal(parts["v5"])
    actual_value = mult.value
    expected_value = 36
    assert actual_value == expected_value


# get_expression writes a literal as an equation string. Embedded
# equations whose names match eqskip are written by name.
@pytest.mark.parametrize(
    "input_eqskip, expected_expression",
    [
        # C1: No eqskip is given.
        # Expected: The embedded equation "inner" is written out in full.
        (None, "(((v1 + v3) * (v4 - v2)) + v5)"),
        # C2: eqskip matches the name of the embedded equation.
        # Expected: The embedded equation is written as "inner".
        ("inner", "(inner + v5)"),
        # C3: eqskip does not match the name of the embedded equation.
        # Expected: The embedded equation is written out in full.
        ("other", "(((v1 + v3) * (v4 - v2)) + v5)"),
    ],
)
def test_get_expression(make_args, input_eqskip, expected_expression):
    mult, parts = _build_tree(make_args)
    top = literals.AdditionOperator()
    top.add_literal(Equation("inner", mult))
    top.add_literal(parts["v5"])
    actual_expression = visitors.get_expression(top, eqskip=input_eqskip)
    assert actual_expression == expected_expression


def test_pretty_print(make_args, capsys):
    # C1: The tree (v1+v3)*(v4-v2) is printed.
    # Expected: Its expression is printed on one line.
    mult, _ = _build_tree(make_args)
    visitors.pretty_print(mult)
    actual_output = capsys.readouterr().out
    expected_output = "((v1 + v3) * (v4 - v2))\n"
    assert actual_output == expected_output


# The Visitor base class leaves arguments and operators to its subclasses,
# and treats an equation as an operator.
@pytest.mark.parametrize(
    "input_method, expected_error",
    [
        # C1: on_argument is called on the base class.
        # Expected: A NotImplementedError is raised.
        ("on_argument", NotImplementedError),
        # C2: on_operator is called on the base class.
        # Expected: A NotImplementedError is raised.
        ("on_operator", NotImplementedError),
    ],
)
def test_visitor_base_bad(make_args, input_method, expected_error):
    visitor = Visitor()
    with pytest.raises(expected_error):
        getattr(visitor, input_method)(make_args(1)[0])


def test_visitor_on_equation_uses_on_operator(make_args):
    # C1: on_equation is called on a visitor that only defines
    # on_operator.
    # Expected: The equation is passed to on_operator.
    class OperatorRecorder(Visitor):
        def on_operator(self, op):
            return op

    mult, _ = _build_tree(make_args)
    equation = Equation("eq", mult)
    actual_visited = OperatorRecorder().on_equation(equation)
    assert actual_visited is equation


def _register_arguments(factory, input_argument_values):
    """Register an Argument with each value under its name."""
    for name, value in input_argument_values.items():
        argument = literals.Argument(name=name, value=value)
        factory.register_argument(name, argument)


def _cube(value):
    return value**3


def _get_seed_tangents(factory, input_seed_tangents):
    """Return the seed tangents keyed by the Literals with those
    names."""
    seed_tangents = {}
    for name, seed in input_seed_tangents.items():
        seed_tangents[factory.builders[name].literal] = seed
    return seed_tangents


@pytest.mark.parametrize(
    "equation_string, input_argument_values, input_seed_tangents, "
    "expected_tangent",
    [
        # Test the derivative of an equation with respect to the free
        # variables (columns) its seeded arguments depend on
        # C1: The equation adds or subtracts two arguments that are free
        # variables 0 and 1.
        # Expected: The columns are 1 and 1 for a sum, 1 and -1 for a
        # difference.
        pytest.param(
            "a + b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: 1.0, 1: 1.0},
            id="sum",
        ),
        pytest.param(
            "a - b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: 1.0, 1: -1.0},
            id="difference",
        ),
        # C2: The equation multiplies two free variables.
        # Expected: Each column is the other argument's value.
        pytest.param(
            "a * b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: 3.0, 1: 0.5},
            id="product",
        ),
        # C3: The equation divides one free variable by another.
        # Expected: The columns are 1/b and -a/b**2.
        pytest.param(
            "a / b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: 1 / 3.0, 1: -0.5 / 3.0**2},
            id="quotient",
        ),
        # C4: The equation raises a free variable to a constant power.
        # Expected: The column is 3 * a**2.
        pytest.param(
            "a**3",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 3 * 0.5**2},
            id="constant-exponent",
        ),
        # C5: The equation raises a constant to a free-variable power.
        # Expected: The column is 2**a * log(2).
        pytest.param(
            "2**a",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 2**0.5 * numpy.log(2)},
            id="constant-base",
        ),
        # C6: The equation raises one free variable to the power of
        # another.
        # Expected: The columns are b * a**(b - 1) and a**b * log(a).
        pytest.param(
            "a**b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: 3.0 * 0.5**2, 1: 0.5**3 * numpy.log(0.5)},
            id="variable-exponent",
        ),
        # C7: The equation negates a free variable.
        # Expected: The column is -1.
        pytest.param(
            "-a",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: -1.0},
            id="negation",
        ),
        # C8: The equation applies a supported NumPy function to a free
        # variable a = 0.5.
        # Expected: The column is the function's derivative at 0.5.
        pytest.param(
            "exp(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: numpy.exp(0.5)},
            id="exp",
        ),
        pytest.param(
            "log(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / 0.5},
            id="log",
        ),
        pytest.param(
            "log10(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / (0.5 * numpy.log(10))},
            id="log10",
        ),
        pytest.param(
            "sqrt(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 0.5 / numpy.sqrt(0.5)},
            id="sqrt",
        ),
        pytest.param(
            "sin(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: numpy.cos(0.5)},
            id="sin",
        ),
        pytest.param(
            "cos(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: -numpy.sin(0.5)},
            id="cos",
        ),
        pytest.param(
            "tan(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / numpy.cos(0.5) ** 2},
            id="tan",
        ),
        pytest.param(
            "arcsin(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / numpy.sqrt(1 - 0.5**2)},
            id="arcsin",
        ),
        pytest.param(
            "arccos(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: -1 / numpy.sqrt(1 - 0.5**2)},
            id="arccos",
        ),
        pytest.param(
            "arctan(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / (1 + 0.5**2)},
            id="arctan",
        ),
        pytest.param(
            "sinh(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: numpy.cosh(0.5)},
            id="sinh",
        ),
        pytest.param(
            "cosh(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: numpy.sinh(0.5)},
            id="cosh",
        ),
        pytest.param(
            "tanh(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1 / numpy.cosh(0.5) ** 2},
            id="tanh",
        ),
        pytest.param(
            "abs(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 1.0},
            id="abs",
        ),
        pytest.param(
            "square(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: 2 * 0.5},
            id="square",
        ),
        pytest.param(
            "reciprocal(a)",
            {"a": 0.5},
            {"a": {0: 1.0}},
            {0: -1 / 0.5**2},
            id="reciprocal",
        ),
        # C9: A free variable scales a profile x, and another free
        # variable is added as a background.
        # Expected: The scale's column is x, and the background's column
        # is 1 at every point.
        pytest.param(
            "a * x + b",
            {"a": 0.5, "b": 3.0, "x": numpy.array([1.0, 2.0, 3.0])},
            {"a": {0: 1.0}, "b": {1: 1.0}},
            {0: numpy.array([1.0, 2.0, 3.0]), 1: 1.0},
            id="scaled-profile",
        ),
        # C10: The equation sums a profile x scaled by a free variable.
        # Expected: The column is the sum of x.
        pytest.param(
            "sum(a * x)",
            {"a": 0.5, "x": numpy.array([1.0, 2.0, 3.0])},
            {"a": {0: 1.0}},
            {0: 6.0},
            id="sum-of-profile",
        ),
        # C11: A user constrains two parameters of the equation to the same
        # free variable.
        # Expected: Both arguments' derivatives add up in that one column.
        pytest.param(
            "a * b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}, "b": {0: 1.0}},
            {0: 3.0 + 0.5},
            id="shared-column",
        ),
        # C12: A user constrains a to 2 * k + 1 with k free, so a's seed is
        # 2 in k's column.
        # Expected: The column is 2 * b.
        pytest.param(
            "a * b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 2.0}},
            {0: 2.0 * 3.0},
            id="constrained-argument",
        ),
        # C13: One argument of the equation is fixed (not seeded).
        # Expected: It has no column, and the free variable's column treats
        # it as a constant.
        pytest.param(
            "a + b",
            {"a": 0.5, "b": 3.0},
            {"a": {0: 1.0}},
            {0: 1.0},
            id="fixed-argument",
        ),
    ],
)
def test_differentiate(
    equation_string,
    input_argument_values,
    input_seed_tangents,
    expected_tangent,
):
    # Build the equation and seed its free variables
    factory = EquationFactory()
    _register_arguments(factory, input_argument_values)
    equation = factory.make_equation(equation_string)
    seed_tangents = _get_seed_tangents(factory, input_seed_tangents)
    # Differentiate and compare column by column
    actual_tangent, actual_unresolved_columns = visitors.differentiate(
        equation, seed_tangents
    )
    assert actual_tangent.keys() == expected_tangent.keys()
    for column, expected_column in expected_tangent.items():
        assert numpy.allclose(actual_tangent[column], expected_column)
    assert actual_unresolved_columns == set()


def test_differentiate_seeded_operator():
    # Test that a seeded operator's seed is used instead of differentiating
    # below it, as FitRecipe does for a profile generator
    # C1: A user's registered Python function g(b) = b**3, which has no
    # derivative rule, is seeded with 5 in b's column, and the equation is
    # a * g.
    # Expected: a's column is g's value, 27, and b's column is a times the
    # seed, 2.5. No column is unresolved.
    factory = EquationFactory()
    _register_arguments(factory, {"a": 0.5, "b": 3.0})
    factory.register_function("g", _cube, ["b"])
    equation = factory.make_equation("a * g")
    seed_tangents = _get_seed_tangents(factory, {"a": {0: 1.0}, "g": {1: 5.0}})
    actual_tangent, actual_unresolved_columns = visitors.differentiate(
        equation, seed_tangents
    )
    expected_tangent = {0: 27.0, 1: 0.5 * 5.0}
    assert actual_tangent.keys() == expected_tangent.keys()
    for column, expected_column in expected_tangent.items():
        assert numpy.allclose(actual_tangent[column], expected_column)
    assert actual_unresolved_columns == set()


def test_differentiate_registered_string_function():
    # Test differentiating through a function a user registered from a
    # string, which is an Equation inside the equation
    # C1: A user registers f = a**2 and the equation is 3 * f, with a = 0.5
    # free.
    # Expected: The column is 3 * 2 * a = 3.
    factory = EquationFactory()
    _register_arguments(factory, {"a": 0.5})
    string_function = factory.make_equation("a**2")
    factory.register_operator("f", string_function)
    equation = factory.make_equation("3 * f")
    seed_tangents = _get_seed_tangents(factory, {"a": {0: 1.0}})
    actual_tangent, actual_unresolved_columns = visitors.differentiate(
        equation, seed_tangents
    )
    expected_tangent = {0: 3.0}
    assert actual_tangent.keys() == expected_tangent.keys()
    assert numpy.allclose(actual_tangent[0], expected_tangent[0])
    assert actual_unresolved_columns == set()


def test_differentiate_reused_string_function():
    # Test that a string function used more than once is differentiated
    # once, so nested reuse doesn't take exponential time
    # C1: A user registers f1 = a + a, then each of 30 functions adds the
    # previous one to itself, f2 = f1 + f1 and so on, with a = 0.5 free.
    # Expected: The column is 2**30. Differentiating every use separately
    # would take 2**30 visits and never finish.
    factory = EquationFactory()
    _register_arguments(factory, {"a": 0.5})
    previous_name = "a"
    for level in range(1, 31):
        function_name = f"f{level}"
        string_function = factory.make_equation(
            f"{previous_name} + {previous_name}"
        )
        factory.register_operator(function_name, string_function)
        previous_name = function_name
    equation = factory.make_equation(previous_name)
    seed_tangents = _get_seed_tangents(factory, {"a": {0: 1.0}})
    actual_tangent, actual_unresolved_columns = visitors.differentiate(
        equation, seed_tangents
    )
    expected_tangent = {0: 2.0**30}
    assert actual_tangent.keys() == expected_tangent.keys()
    assert numpy.allclose(actual_tangent[0], expected_tangent[0])
    assert actual_unresolved_columns == set()


@pytest.mark.parametrize(
    "equation_string, expected_tangent, expected_unresolved_columns",
    [
        # Test that columns reaching an operator with no derivative rule are
        # reported as unresolved and left out of the tangent, with a = 0.5
        # and b = 3 free (columns 0 and 1) and x a profile
        # C1: A user scales x by a and adds x convolved with a kernel of
        # free width b.
        # Expected: a's column is x, and b's column is unresolved.
        pytest.param(
            "a * x + convolve(x, b * x)",
            {0: numpy.array([1.0, 2.0, 3.0])},
            {1},
            id="convolve",
        ),
        # C2: A user scales x by a and adds their registered Python function
        # g of b.
        # Expected: a's column is x, and b's column is unresolved.
        pytest.param(
            "a * x + g(b)",
            {0: numpy.array([1.0, 2.0, 3.0])},
            {1},
            id="python-function",
        ),
        # C3: A user's free variable a scales x and is also passed to their
        # registered Python function g.
        # Expected: a's column is unresolved, since the g term is missing,
        # and the tangent is empty.
        pytest.param(
            "a * x + g(a)",
            {},
            {0},
            id="partly-resolved-column",
        ),
    ],
)
def test_differentiate_operator_without_rule(
    equation_string, expected_tangent, expected_unresolved_columns
):
    # Build the equation with a registered Python function g
    factory = EquationFactory()
    _register_arguments(
        factory, {"a": 0.5, "b": 3.0, "x": numpy.array([1.0, 2.0, 3.0])}
    )
    factory.register_function("g", _cube, ["b"])
    equation = factory.make_equation(equation_string)
    seed_tangents = _get_seed_tangents(factory, {"a": {0: 1.0}, "b": {1: 1.0}})
    # Differentiate and compare column by column
    actual_tangent, actual_unresolved_columns = visitors.differentiate(
        equation, seed_tangents
    )
    assert actual_tangent.keys() == expected_tangent.keys()
    for column, expected_column in expected_tangent.items():
        assert numpy.allclose(actual_tangent[column], expected_column)
    assert actual_unresolved_columns == expected_unresolved_columns
