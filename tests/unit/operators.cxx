#include <bout/physicsmodel.hxx>
#include <cmath>
#include <derivs.hxx>
#include <difops.hxx>
#include <field_factory.hxx>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vecops.hxx>

#include "../../common/BOUTExtensions/include/ownOperators.hxx"
#include "../../common/BOUTExtensions/include/signedJacobian.hxx"

namespace {
void expectNear(const char *name, int x, int y, int z, BoutReal value,
                BoutReal expected) {
  if (!std::isfinite(value) || !std::isfinite(expected) ||
      std::abs(value - expected) > 1e-10) {
    std::ostringstream error;
    error << std::setprecision(17) << name << " at (" << x << ", " << y << ", "
          << z << "): got " << value << ", expected " << expected;
    throw BoutException(error.str());
  }
}

template <typename Function> Field3D sampleField(Function value) {
  Field3D result;
  result.allocate();
  for (int x = 0; x < mesh->LocalNx; ++x) {
    for (int y = 0; y < mesh->LocalNy; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        result(x, y, z) = value(x, y, z);
      }
    }
  }
  return result;
}

void checkBoundaries() {
  OwnBCs bc;
  const int inner = mesh->xstart;
  const int outer = mesh->xend + 1;
  const int lower = mesh->ystart - 1;
  const int upper = mesh->yend + 1;
  const BoutReal h = TWOPI / mesh->LocalNz;
  auto cylinder = sampleField([=](int x, int y, int z) {
    return x < inner ? 0.0 : y + (x - inner + 0.5) * std::cos(z * h);
  });
  bc.innerRhoCylinder(cylinder);
  for (int x = 0; x < inner; ++x) {
    for (int y = 0; y < mesh->LocalNy; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        expectNear("innerRhoCylinder", x, y, z, cylinder(x, y, z),
                   y + (x - inner + 0.5) * std::cos(z * h));
      }
    }
  }

  auto cubic = [](int x, int y, int z) { return x * x * x + y * y * y + z; };
  auto extrapolated = sampleField([=](int x, int y, int z) {
    return x == outer || y == lower || y == upper ? 0 : cubic(x, y, z);
  });
  bc.extrapolateXOutGhost(extrapolated);
  bc.extrapolateYGhost(extrapolated);
  for (int y = lower + 1; y < upper; ++y) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      expectNear("extrapolateXOutGhost", outer, y, z, extrapolated(outer, y, z),
                 cubic(outer, y, z));
    }
  }
  const auto density = sampleField([](int x, int y, int) { return x + y + 1; });
  const auto velocity =
      sampleField([](int, int y, int z) { return z - 2 * y; });
  Field3D momentum;
  momentum = 1.0;
  bc.parDensMomSheath(momentum, velocity, density);
  for (int x = inner; x < outer; ++x) {
    for (int z = 0; z < mesh->LocalNz; ++z) {
      for (int y : {lower, upper}) {
        expectNear("extrapolateYGhost", x, y, z, extrapolated(x, y, z),
                   cubic(x, y, z));
      }
      for (int y = lower; y <= upper; ++y) {
        expectNear("parDensMomSheath", x, y, z, momentum(x, y, z),
                   y == upper ? (x + y + 1) * (z - 2 * y) : 1);
      }
    }
  }
}

void checkOperators() {
  OwnOpBasicBrackets op;
  const auto *coord = mesh->getCoordinates();
  const BoutReal h = TWOPI / mesh->LocalNz;
  const auto radius =
      sampleField([=](int x, int y, int) { return coord->J(x, y); });
  const auto angleMode =
      sampleField([=](int, int, int z) { return std::sin(z * h); });
  const auto height =
      sampleField([=](int x, int y, int) { return y * coord->dy(x, y); });
  Vector3D v;
  v.covariant = false;
  v.x = height;
  v.y = -2.0 * height;
  v.z = 3.0 * height;
  const auto derivative = op.DDY(v);
  const auto potential = radius * radius;
  const auto gradient = op.Grad_perp(potential + height + angleMode);
  if (derivative.covariant || !gradient.covariant) {
    throw BoutException("DDY or Grad_perp changed the vector basis");
  }
  const auto divergence =
      op.div_f_GradPerp_g(2.0 + radius + angleMode, potential + angleMode);
  const auto vort = op.vortDAdv(potential, angleMode);
  const auto radial = op.kinEnAdvN(potential, angleMode);
  const auto wave = sampleField([=](int x, int y, int z) {
    return coord->J(x, y) * std::sin(2 * z * h);
  });
  const auto angular = op.kinEnAdvN(wave, radius);
  for (int x = mesh->xstart; x <= mesh->xend; ++x) {
    for (int y = mesh->ystart; y <= mesh->yend; ++y) {
      for (int z = 0; z < mesh->LocalNz; ++z) {
        expectNear("DDY.x", x, y, z, derivative.x(x, y, z), 1);
        expectNear("DDY.y", x, y, z, derivative.y(x, y, z), -2);
        expectNear("DDY.z", x, y, z, derivative.z(x, y, z), 3);
        const BoutReal r = radius(x, y, z);
        const BoutReal theta = z * h;
        const BoutReal c = std::cos(theta);
        const BoutReal s = std::sin(theta);
        const BoutReal f = 2 + r + s;
        expectNear("Grad_perp.x", x, y, z, gradient.x(x, y, z), 2 * r);
        expectNear("Grad_perp.y", x, y, z, gradient.y(x, y, z), 0);
        expectNear("Grad_perp.z", x, y, z, gradient.z(x, y, z), c);
        expectNear("div_f_GradPerp_g", x, y, z, divergence(x, y, z),
                   4 * f + 2 * r + (c * c - f * s) / (r * r));
        // For separated fields the Arakawa bracket uses centered differences,
        // so mode k has wavenumber sin(k h)/h, unlike the FFT in Grad_perp.
        const BoutReal slope = c * std::sin(h) / h;
        expectNear("vortDAdv", x, y, z, vort(x, y, z), -2 * slope);
        expectNear("kinEnAdvN radial", x, y, z, radial(x, y, z), -4 * slope);
        // For phi = r sin(2 theta), |grad_perp phi|^2 = (5 + 3 cos(4 theta))/2.
        expectNear("kinEnAdvN angular", x, y, z, angular(x, y, z),
                   -0.75 * std::sin(4 * theta) * std::sin(4 * h) / (h * r));
      }
    }
  }
}
} // namespace

class OperatorTests : public PhysicsModel {
protected:
  int init(bool) override {
    restoreSignedJacobian();
    if (mesh->xstart != 1 || mesh->ystart != 1 || mesh->LocalNz != 16) {
      throw BoutException("Expected one x and y guard and 16 angular points");
    }
    checkBoundaries();
    checkOperators();
    std::cout << "CELMA analytic checks passed" << std::endl;
    return 0;
  }
  int rhs(BoutReal) override { return 0; }
};

BOUTMAIN(OperatorTests);
