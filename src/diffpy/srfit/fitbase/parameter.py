#!/usr/bin/env python
##############################################################################
#
# diffpy.srfit      by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2008 The Trustees of Columbia University
#                   in the City of New York.  All rights reserved.
#
# File coded by:    Chris Farrow
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE_DANSE.txt for license information.
#
##############################################################################
"""Parameter classes.

Parameters encapsulate an adjustable parameter within SrFit.
"""

# IDEA - Add onConstrain, onRestrain, onVary so that adaptors to Parameters
# can have more fine control over the construction of FitRecipes.
# IDEA - Add tags to parameters so they can be easily retrieved.
# IDEA - Consider scaling parameters to avoid precision issues in optimizers.

__all__ = ["Parameter", "ParameterProxy", "ParameterAdapter"]

from functools import wraps

import numpy

from diffpy.srfit.equation.literals import Argument
from diffpy.srfit.exceptions import SrFitError
from diffpy.srfit.fitbase.validatable import Validatable
from diffpy.srfit.interface import _parameter_interface
from diffpy.srfit.util.argbinders import bind2nd
from diffpy.srfit.util.nameutils import validate_name
from diffpy.utils._deprecator import build_deprecation_message, deprecated

parameter_base = "diffpy.srfit.fitbase.Parameter"
removal_version = "4.0.0"
setValue_dep_msg = build_deprecation_message(
    parameter_base, "setValue", "set_value", removal_version
)

getValue_dep_msg = build_deprecation_message(
    parameter_base, "getValue", "get_value", removal_version
)

setConst_dep_msg = build_deprecation_message(
    parameter_base, "setConst", "set_constant", removal_version
)

boundRange_dep_msg = build_deprecation_message(
    parameter_base, "boundRange", "bound_range", removal_version
)

boundWindow_dep_msg = build_deprecation_message(
    parameter_base, "boundWindow", "bound_window", removal_version
)


class Parameter(_parameter_interface, Argument, Validatable):
    """Encapsulate an adjustable parameter within SrFit.

    Attributes
    ----------
    name
        A name for this Parameter.
    const
        A flag indicating whether this is considered a constant.
    _value
        The value of the Parameter. Modified with ``set_value``.
    value
        Property for ``get_value`` and ``set_value``.
    constrained
        A flag indicating if the Parameter is constrained
        (default False).
    bounds
        A 2-list defining the bounds on the Parameter. This can be
        used by some optimizers when the Parameter is varied. See
        FitRecipe.get_bounds_pairs and FitRecipe.convert_bounds_to_restraints.
    """

    def __init__(self, name, value=None, const=False):
        """Initialize the Parameter.

        Parameters
        ----------
        name : str
            The name of this Parameter (must be a valid attribute
            identifier).
        value : float, optional
            The initial value of this Parameter (default 0).
        const : bool, optional
            A flag indicating whether the Parameter is a constant (like
            pi).

        Raises
        ------
        ValueError
            If the name is not a valid attribute identifier.
        """
        self.constrained = False
        self.bounds = [-numpy.inf, +numpy.inf]
        validate_name(name)
        Argument.__init__(self, name, value, const)
        return

    def set_value(self, val):
        """Set the value of the Parameter.

        Parameters
        ----------
        val : float
            The value to assign.

        Returns
        -------
        Parameter
            Return self so that mutators can be chained.
        """
        Argument.set_value(self, val)
        return self

    @deprecated(getValue_dep_msg)
    def getValue(self):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.srfit.fitbase.Parameter.get_value instead.
        """
        return self.get_value()

    @deprecated(setValue_dep_msg)
    def setValue(self, val):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.srfit.fitbase.Parameter.set_value instead.
        """
        return self.set_value(val)

    def set_constant(self, is_constant=True, value=None):
        """Toggle the Parameter as constant.

        Parameters
        ----------
        is_constant : bool, optional
            The flag indicating if the parameter is constant (default
            True).
        value : float, optional
            The value to set the parameter to (default None). If this is
            not None, then the parameter will get a new value, constant
            or otherwise.

        Returns
        -------
        Parameter
            Return self so that mutators can be chained.
        """
        self.const = bool(is_constant)
        if value is not None:
            self.set_value(value)
        return self

    @deprecated(setConst_dep_msg)
    def setConst(self, const=True, value=None):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.srfit.fitbase.Parameter.set_constant instead.
        """
        self.set_constant(const, value)
        return self

    def bound_range(self, lower_bound=None, upper_bound=None):
        """Set lower and upper bound of the Parameter.

        Parameters
        ----------
        lower_bound : float
            The lower bound for the bounds list.
        upper_bound : float
            The upper bound for the bounds list.

        Returns
        -------
        Parameter
            Return self so that mutators can be chained.
        """
        if lower_bound is not None:
            self.bounds[0] = lower_bound
        if upper_bound is not None:
            self.bounds[1] = upper_bound
        return self

    @deprecated(boundRange_dep_msg)
    def boundRange(self, lb=None, ub=None):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.srfit.fitbase.Parameter.bound_range instead.
        """
        self.bound_range(lb, ub)
        return self

    def bound_window(self, lower_radius=0, upper_radius=None):
        """Create bounds centered on the current value of the Parameter.

        Parameters
        ----------
        lower_radius : float, optional
            The radius of the lower bound (default 0). The lower bound is
            computed as value - lower_radius.
        upper_radius : float, optional
            The radius of the upper bound. The upper bound is computed as
            value + upper_radius. If this is None (default), then the value
            of the lower radius is used.

        Returns
        -------
        Parameter
            Return self so that mutators can be chained.
        """
        val = self.get_value()
        lower_bound = val - lower_radius
        if upper_radius is None:
            upper_radius = lower_radius
        upper_bound = val + upper_radius
        self.bounds = [lower_bound, upper_bound]
        return self

    @deprecated(boundWindow_dep_msg)
    def boundWindow(self, lr=0, ur=None):
        """This function has been deprecated and will be removed in
        version 4.0.0.

        Please use diffpy.srfit.fitbase.Parameter.bound_window instead.
        """
        self.bound_window(lr, ur)
        return self

    def _validate(self):
        """Validate my state.

        This validates that value is not None.

        Raises
        ------
        SrFitError
            If validation fails.
        """
        if self.value is None:
            raise SrFitError("value of '%s' is None" % self.name)
        return


# End class Parameter


class ParameterProxy(Parameter):
    """A Parameter proxy for another parameter.

    This allows for the same parameter to have multiple names, and, with
    a factor, the same quantity in other units, such as Biso, which is
    8 pi^2 times Uiso. The value, constant flag, constrained flag, bounds
    and observers all belong to the proxied Parameter. The proxy reads
    them as the Parameter's times the factor, and the ``set_value``,
    ``set_constant``, ``bound_range`` and ``bound_window`` methods divide
    by the factor before they forward to the proxied Parameter.

    Attributes
    ----------
    name : str
        The name of this ParameterProxy. Names should be unique within a
        RecipeOrganizer and should be valid attribute names.
    par : Parameter
        The Parameter this is a proxy for.
    factor : float
        The factor that converts the proxied Parameter's value to the
        proxy's.
    constrained : bool
        The flag indicating if the proxied Parameter is constrained.
    bounds : list
        The lower and upper bounds of the proxied Parameter, times the
        factor.
    """

    def __init__(self, name, par, factor=1.0):
        """Initialize the ParameterProxy.

        Parameters
        ----------
        name : str
            The name of this ParameterProxy.
        par : Parameter
            The Parameter this is a proxy for.
        factor : float, optional
            The factor that converts the proxied Parameter's value to the
            proxy's, so the proxy's value is ``factor * par.value``
            (default 1, the same value). It must be positive.

        Raises
        ------
        ValueError
            If the name is not a valid attribute identifier, or the
            factor is not positive.
        """
        validate_name(name)
        if not factor > 0:
            raise ValueError(
                f"The factor of ParameterProxy '{name}' is {factor}, but it "
                "must be positive. Give a factor greater than 0."
            )
        self.name = name
        self.par = par
        self.factor = factor
        return

    # define properties to use attributes of the proxied Parameter -----------

    @property
    def constrained(self):
        """The flag indicating if the proxied Parameter is
        constrained."""
        return self.par.constrained

    @constrained.setter
    def constrained(self, value):
        self.par.constrained = bool(value)
        return

    @property
    def bounds(self):
        """The list of lower and upper bounds, times the factor.

        These are the bounds of the proxied Parameter in the proxy's
        units. This can be used by some optimizers when the Parameter is
        varied. See FitRecipe.get_bounds_pairs and
        FitRecipe.convert_bounds_to_restraints.
        """
        if self.factor == 1:
            return self.par.bounds
        bounds = []
        for bound in self.par.bounds:
            bounds.append(self._to_proxy_value(bound))
        return bounds

    @bounds.setter
    def bounds(self, value):
        parameter_bounds = []
        for bound in value:
            parameter_bounds.append(self._to_parameter_value(bound))
        self.par.bounds = parameter_bounds
        return

    @property
    def _observers(self):
        return self.par._observers

    # wrap Parameter methods to use the target object ------------------------

    @wraps(Parameter.set_value)
    def set_value(self, val):
        return self.par.set_value(self._to_parameter_value(val))

    @wraps(Parameter.get_value)
    def get_value(self):
        return self._to_proxy_value(self.par.get_value())

    @wraps(Parameter.set_constant)
    def set_constant(self, const=True, value=None):
        return self.par.set_constant(const, self._to_parameter_value(value))

    @wraps(Parameter.bound_range)
    def bound_range(self, lower_bound=None, upper_bound=None):
        return self.par.bound_range(
            self._to_parameter_value(lower_bound),
            self._to_parameter_value(upper_bound),
        )

    @wraps(Parameter.bound_window)
    def bound_window(self, lr=0, ur=None):
        return self.par.bound_window(
            self._to_parameter_value(lr), self._to_parameter_value(ur)
        )

    def _to_parameter_value(self, proxy_value):
        # Leave None (no value or bound given) and factor 1 untouched, so
        # an unscaled proxy passes on the very object it is given.
        if proxy_value is None or self.factor == 1:
            return proxy_value
        parameter_value = proxy_value / self.factor
        return parameter_value

    def _to_proxy_value(self, parameter_value):
        if parameter_value is None or self.factor == 1:
            return parameter_value
        proxy_value = parameter_value * self.factor
        return proxy_value

    def _validate(self):
        """Validate my state.

        This validates that value and par are not None.

        Raises
        ------
        SrFitError
            If validation fails.
        """
        if self.par is None:
            raise SrFitError("par is None")
        self.par._validate()
        return


# End class ParameterProxy


class ParameterAdapter(Parameter):
    """An adapter for parameter-like objects.

    This class wraps an object as a Parameter. The ``get_value`` and
    ``set_value`` methods defer to the data of the wrapped object.

    Attributes
    ----------
    obj : object
        The wrapped object.
    getter : callable
        The function that takes ``obj`` and returns the parameter value.
        When ``attr`` is given, this is the ``getter`` passed to the
        constructor (or ``getattr``) with ``attr`` bound as its second
        argument.
    setter : callable
        The function that takes ``obj`` and a value and sets the parameter
        value. When ``attr`` is given, this is the ``setter`` passed to the
        constructor (or ``setattr``) with ``attr`` bound as its second
        argument.
    attr : str or None
        The name of the attribute that contains the parameter value, or
        None if ``getter`` and ``setter`` access the value directly.
    """

    def __init__(self, name, obj, getter=None, setter=None, attr=None):
        """Wrap an object as a Parameter.

        Parameters
        ----------
        name : str
            The name of this Parameter.
        obj : object
            The object to be wrapped.
        getter : callable, optional
            The unbound function that can be used to access the
            attribute containing the parameter value. ``getter(obj)``
            should return the Parameter value. If getter is None
            (default), it is assumed that an attribute is accessed
            via attr. If attr is also specified, then the Parameter
            value will be accessed via ``getter(obj, attr)``.
        setter : callable, optional
            The unbound function that can be used to modify the
            attribute containing the parameter value.
            ``setter(obj, value)`` should set the attribute to the
            passed value. If setter is None (default), it is assumed
            that an attribute is accessed via attr. If attr is also
            specified, then the Parameter value will be set via
            ``setter(obj, attr, value)``.
        attr : str, optional
            The name of the attribute that contains the value of the
            parameter. If attr is None (default), then both getter and
            setter must be specified.

        Raises
        ------
        ValueError
            If exactly one of getter or setter is not None, or if
            getter, setter and attr are all None.
        """
        if getter is None and setter is None and attr is None:
            raise ValueError("Specify attribute access")
        if [getter, setter].count(None) == 1:
            raise ValueError("Specify both getter and setter")

        self.obj = obj
        self.getter = getter
        self.setter = setter
        self.attr = attr

        if attr is not None:
            if getter is None:
                self.getter = bind2nd(getattr, self.attr)
            else:
                self.getter = bind2nd(getter, self.attr)

            if setter is None:
                self.setter = bind2nd(setattr, self.attr)
            else:
                self.setter = bind2nd(setter, self.attr)

        value = self.get_value()
        Parameter.__init__(self, name, value)
        return

    def get_value(self):
        """Get the value of the Parameter from the wrapped object.

        Returns
        -------
        object
            The current value returned by ``getter``.
        """
        return self.getter(self.obj)

    def set_value(self, value):
        """Set the value of the Parameter on the wrapped object.

        The value is passed to ``setter`` and observers are notified only
        if it differs from the current value.

        Parameters
        ----------
        value : object
            The value to assign.

        Returns
        -------
        ParameterAdapter
            The ParameterAdapter itself, so that mutators can be chained.
        """
        if value != self.get_value():
            self.setter(self.obj, value)
            self.notify()
        return self


# End class ParameterAdapter

# End of file
