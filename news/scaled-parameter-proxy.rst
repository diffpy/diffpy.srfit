**Added:**

* Add a ``factor`` argument to ``ParameterProxy``, so a proxy can hold the same quantity in other units, such as Biso, which is 8 pi^2 times Uiso. The proxy's value and bounds are those of the Parameter it proxies times the factor.

**Changed:**

* <news item>

**Deprecated:**

* <news item>

**Removed:**

* <news item>

**Fixed:**

* ``FitRecipe.compute_jacobian`` now gives the right column when a free variable reaches an equation through a ``ParameterProxy`` with a factor, such as a free Uiso and a restraint on Biso.

**Security:**

* <news item>
