// *************** Simulation of cauchyBC *********************
/* Geometry
 *  x - The radial coordinate (rho)
 *  y - The height of the cylinder (z)
 *  z - The azimuthal coordinate (theta)
 */

#include "cauchyBC.hxx"
#include "../../../common/BOUTExtensions/include/signedJacobian.hxx"
#include <algorithm>

// Initialization of the physics
// ############################################################################
int CauchyBC::init(bool restarting) {
  TRACE("Halt in CauchyBC::init");

  restoreSignedJacobian();

  // Get the option (before any sections) in the BOUT.inp file
  Options *options = Options::getRoot();

  // Load from the geometry
  // ************************************************************************
  Options *geom = options->getSection("geom");
  geom->get("Lx", Lx, 0.0);
  geom->get("Ly", Ly, 0.0);
  // ************************************************************************

  // Obtain the fields
  // ************************************************************************
  // fOrigin
  fOrigin = FieldFactory::get()->create3D("f:function", Options::getRoot(),
                                          mesh, CELL_CENTRE, 0);
  // ************************************************************************

  // Add a FieldGroup to communicate
  // ************************************************************************
  // Only these fields will be taken derivatives of
  com_group.add(fOrigin);
  // ************************************************************************

  // Communicate before taking derivatives
  mesh->communicate(com_group);

  // Copy ensures that the two doesn't share memory
  fCauchy = copy(fOrigin);

  // Save the variables
  SAVE_ONCE2(Lx, Ly);
  SAVE_ONCE2(fCauchy, fOrigin);
  SAVE_ONCE(e);

  return 0;
}
// ############################################################################

// Solving the equations
// ############################################################################
int CauchyBC::rhs(BoutReal t) {
  TRACE("CauchyBC::rhs");

  // Prepare cauchy
  ownBC.prepareCauchy("f");
  // Without the upper extrapolation, so that the error is the Cauchy ghost's
  // own: the upper ghost is taken from the analytic function
  ownBC.cauchyYDown(fCauchy, t, false);
  if (mesh->lastY()) {
    for (int xInd = mesh->xstart; xInd <= mesh->xend; xInd++) {
      for (int zInd = 0; zInd < mesh->LocalNz; zInd++) {
        fCauchy(xInd, mesh->yend + 1, zInd) =
            fOrigin(xInd, mesh->yend + 1, zInd);
      }
    }
  }

  // Error in S
  e = fCauchy - fOrigin;

  return 0;
}
// ############################################################################

// Create a simple main() function
BOUTMAIN(CauchyBC);

// Destructor
CauchyBC::~CauchyBC() { TRACE("CauchyBC::~CauchyBC"); }
