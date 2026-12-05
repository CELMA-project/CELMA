# cauchyBC

[Root](../../../README.md) | [derivations](../../README.md) | [boundaries](../README.md)

`cauchyYDown` in `common/BOUTExtensions/src/ownBCs.cxx` uses the stencil from
`cauchyBC4thOrderDerivative.ipynb`. Its MES case converges at fourth order, see
[../../../MES/boundaries/3-cauchyBC/conclusion.txt](../../../MES/boundaries/3-cauchyBC/conclusion.txt).

* [cauchyBC2ndOrderDerivative.ipynb](cauchyBC2ndOrderDerivative.ipynb) -
  Derivation of the Cauchy boundary condition using a second order
  approximation of the derivative. Not used by the code, and wrong: it
  adds a value equation to a derivative equation, so the stencil has a pole
  at h = 1.
* [cauchyBC4thOrderDerivative.ipynb](cauchyBC4thOrderDerivative.ipynb) -
  Derivation of the Cauchy boundary condition from the fourth degree
  polynomial through the value, the derivative and three inner points. The
  stencil the code uses.

The notebooks link to a `boundaryPolynomials/ghost4thOrder.ipynb` that no
longer exists; the extrapolation is derived in
[ghostPointExtrapolation](../ghostPointExtrapolation/README.md).
