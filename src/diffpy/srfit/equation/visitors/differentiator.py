#!/usr/bin/env python
##############################################################################
#
# diffpy.srfit      by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2026 The Trustees of Columbia University
#                   in the City of New York.  All rights reserved.
#
# File coded by:    Caden Myers
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE_DANSE.txt for license information.
#
##############################################################################
"""Visitor for differentiating a Literal tree.

Differentiator computes the derivative of a Literal tree's value with
respect to the free variables of a fit, by the chain rule from the
derivatives of the Literals it is seeded with.
"""

__all__ = ["Differentiator"]

import numpy

from diffpy.srfit.equation.visitors.visitor import Visitor

# The partial derivative of each operation with respect to each of its
# inputs, as functions of the input values, keyed by operation.
_PARTIAL_DERIVATIVES = {
    numpy.add: (lambda a, b: 1.0, lambda a, b: 1.0),
    numpy.subtract: (lambda a, b: 1.0, lambda a, b: -1.0),
    numpy.multiply: (lambda a, b: b, lambda a, b: a),
    numpy.divide: (lambda a, b: 1 / b, lambda a, b: -a / b**2),
    numpy.power: (
        lambda a, b: b * numpy.power(a, b - 1.0),
        lambda a, b: numpy.power(a, b) * numpy.log(a),
    ),
    numpy.negative: (lambda a: -1.0,),
    numpy.exp: (numpy.exp,),
    numpy.log: (lambda a: 1 / a,),
    numpy.log10: (lambda a: 1 / (a * numpy.log(10)),),
    numpy.sqrt: (lambda a: 0.5 / numpy.sqrt(a),),
    numpy.sin: (numpy.cos,),
    numpy.cos: (lambda a: -numpy.sin(a),),
    numpy.tan: (lambda a: 1 / numpy.cos(a) ** 2,),
    numpy.arcsin: (lambda a: 1 / numpy.sqrt(1 - a**2),),
    numpy.arccos: (lambda a: -1 / numpy.sqrt(1 - a**2),),
    numpy.arctan: (lambda a: 1 / (1 + a**2),),
    numpy.sinh: (numpy.cosh,),
    numpy.cosh: (numpy.sinh,),
    numpy.tanh: (lambda a: 1 / numpy.cosh(a) ** 2,),
    numpy.absolute: (numpy.sign,),
    numpy.square: (lambda a: 2 * a,),
    numpy.reciprocal: (lambda a: -1 / a**2,),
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
    tree; ``differentiate`` leaves those out.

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
        tangent = self.seed_tangents.get(arg, {})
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
        if op in self.seed_tangents:
            return self.seed_tangents[op]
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
            partial = get_partial(*input_values)
            for column, column_tangent in input_tangent.items():
                contribution = partial * column_tangent
                if column in tangent:
                    tangent[column] = tangent[column] + contribution
                else:
                    tangent[column] = contribution
        return tangent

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
        if eq in self.seed_tangents:
            return self.seed_tangents[eq]
        tangent = eq.root.identify(self)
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
