**Added:**

* Add ``FitRecipe.compute_jacobian``, which ``scipy.optimize.least_squares`` takes as ``jac`` to get the Jacobian from analytic derivatives instead of finite differences.
* Add ``ProfileGenerator.compute_derivatives``, which a generator overrides to give its derivatives to ``FitRecipe.compute_jacobian``. Variables that reach a generator without it, or an operation with no derivative rule, use finite differences.

**Changed:**

* <news item>

**Deprecated:**

* <news item>

**Removed:**

* <news item>

**Fixed:**

* <news item>

**Security:**

* <news item>
