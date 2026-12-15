#!/usr/bin/env python
##############################################################################
#
# (c) 2026-present The DiffPy Team. All rights reserved.
#
# File coded by: Caden Myers and community contributors.
#
# See GitHub contributions for a more detailed list of contributors.
# https://github.com/diffpy/diffpy.srfit/graphs/contributors
#
# See LICENSE.rst for license information.
#
##############################################################################
"""Visitor for differentiating a Literal tree.

Differentiator computes the derivative of a Literal tree's value with
respect to the free variables of a fit, by the chain rule from the
derivatives of the Literals it is seeded with.
"""

__all__ = ["Differentiator"]

from collections import ChainMap

import numpy

from diffpy.srfit.equation.visitors.visitor import Visitor

# The partial derivative of each operation with respect to each of its
# inputs, as functions of the operation's value and its input values,
# keyed by operation. None stands for a partial derivative of 1, so the
# input's tangent is passed on without being multiplied.
_PARTIAL_DERIVATIVES = {
    numpy.add: (None, None),
    numpy.subtract: (None, lambda value, a, b: -1.0),
    numpy.multiply: (lambda value, a, b: b, lambda value, a, b: a),
    numpy.divide: (lambda value, a, b: 1 / b, lambda value, a, b: -value / b),
    numpy.power: (
        lambda value, a, b: b * numpy.power(a, b - 1.0),
        lambda value, a, b: value * numpy.log(a),
    ),
    numpy.negative: (lambda value, a: -1.0,),
    numpy.exp: (lambda value, a: value,),
    numpy.log: (lambda value, a: 1 / a,),
    numpy.log10: (lambda value, a: 1 / (a * numpy.log(10)),),
    numpy.sqrt: (lambda value, a: 0.5 / value,),
    numpy.sin: (lambda value, a: numpy.cos(a),),
    numpy.cos: (lambda value, a: -numpy.sin(a),),
    numpy.tan: (lambda value, a: 1 + value**2,),
    numpy.arcsin: (lambda value, a: 1 / numpy.sqrt(1 - a**2),),
    numpy.arccos: (lambda value, a: -1 / numpy.sqrt(1 - a**2),),
    numpy.arctan: (lambda value, a: 1 / (1 + a**2),),
    numpy.sinh: (lambda value, a: numpy.cosh(a),),
    numpy.cosh: (lambda value, a: numpy.sinh(a),),
    numpy.tanh: (lambda value, a: 1 - value**2,),
    numpy.absolute: (lambda value, a: numpy.sign(a),),
    numpy.square: (lambda value, a: 2 * a,),
    numpy.reciprocal: (lambda value, a: -(value**2),),
}


class Differentiator(Visitor):
    """Differentiator computes the derivative of a Literal tree.

    A tangent is a dict that maps the column index of a free variable
    to the derivative of a Literal's value with respect to that
    variable. A Literal that is seeded has its seed as its tangent, and
    the Literals below it are not visited. An Argument that is not
    seeded is a constant, with an empty tangent. An Operator whose
    operation has no derivative rule has no tangent for the columns of
    its inputs, which are collected in ``unresolved_columns``. A
    tangent can still hold a column that is unresolved elsewhere in the
    tree; ``differentiate`` leaves those out. Each Operator is
    differentiated once, however often it appears in the tree.

    Parameters
    ----------
    seed_tangents : dict
        The tangents of the seeded Literals, keyed by Literal.

    Attributes
    ----------
    seed_tangents : dict
        The tangents of the seeded Literals, keyed by Literal.
    unresolved_columns : set of int
        The columns that reach an Operator with no derivative rule.
    """

    def __init__(self, seed_tangents):
        self.seed_tangents = seed_tangents
        self.unresolved_columns = set()
        # The seeds, and the tangent of each Operator already visited.
        self._tangents = ChainMap({}, seed_tangents)

    def on_argument(self, arg):
        """Return the tangent of an Argument node.

        Parameters
        ----------
        arg : Argument
            The Argument to differentiate.

        Returns
        -------
        dict
            The Argument's seed, or an empty dict if it is not seeded.
        """
        tangent = self._tangents.get(arg, {})
        return tangent

    def on_operator(self, op):
        """Return the tangent of an Operator node by the chain rule.

        Parameters
        ----------
        op : Operator
            The Operator to differentiate.

        Returns
        -------
        dict
            The Operator's seed if it is seeded, otherwise the tangent
            from its inputs' tangents and its operation's derivative
            rule. It is empty if the operation has no rule.
        """
        if op not in self._tangents:
            self._tangents[op] = self._differentiate_operator(op)
        return self._tangents[op]

    def on_equation(self, eq):
        """Return the tangent of an Equation node from its root.

        Parameters
        ----------
        eq : Equation
            The Equation to differentiate.

        Returns
        -------
        dict
            The Equation's seed if it is seeded, otherwise the tangent
            of its root.
        """
        if eq not in self._tangents:
            self._tangents[eq] = eq.root.identify(self)
        return self._tangents[eq]

    def _differentiate_operator(self, op):
        input_tangents = [literal.identify(self) for literal in op.args]
        if op.operation is numpy.sum:
            tangent = _get_sum_tangent(op.args[0].value, input_tangents[0])
            return tangent
        partial_derivatives = _PARTIAL_DERIVATIVES.get(op.operation)
        if partial_derivatives is None:
            for input_tangent in input_tangents:
                self.unresolved_columns.update(input_tangent)
            return {}
        input_values = [literal.value for literal in op.args]
        tangent = {}
        for get_partial, input_tangent in zip(
            partial_derivatives, input_tangents
        ):
            if not input_tangent:
                continue
            partial = None
            if get_partial is not None:
                partial = get_partial(op.value, *input_values)
            for column, column_tangent in input_tangent.items():
                contribution = column_tangent
                if partial is not None:
                    contribution = partial * column_tangent
                # Adding to 0.0 would copy an array, so a column's first
                # contribution is stored as it is.
                if column in tangent:
                    tangent[column] = tangent[column] + contribution
                else:
                    tangent[column] = contribution
        return tangent


def _get_sum_tangent(input_value, input_tangent):
    # A column that is a scalar stands for the same derivative at every
    # point, so it is summed over the input's shape.
    tangent = {}
    for column, column_tangent in input_tangent.items():
        tangent[column] = numpy.sum(
            numpy.broadcast_to(column_tangent, numpy.shape(input_value))
        )
    return tangent


# End of file
