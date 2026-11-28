#include "ModalAnalysis.h"

// Constructor
// Initializer sets number of elements and derive from it the number of
// D.O.F.s
ModalAnalysis::ModalAnalysis(double omega, const ElementsMatrix& elements)
    : numEl(elements.cols()), numDof((numEl+1)*4), elements(elements) {
  // Angular velocity
  this->omega = omega;

  // Set size of system matrices and state matrices
  M.resize(numDof, numDof);
  G.resize(numDof, numDof);
  K.resize(numDof, numDof);
  A.resize(numDof*2, numDof*2);
  B.resize(numDof*2, numDof*2);

  eigenSolution = new std::vector<EigTuple>;

  // Build shaft matrices
  buildShaftMatrices(elements);
}


// Destructor
ModalAnalysis::~ModalAnalysis()
{
  // Free memory
  M.resize(0, 0);
  G.resize(0, 0);
  K.resize(0, 0);
  A.resize(0, 0);
  B.resize(0, 0);

  delete eigenSolution;
}


void ModalAnalysis::buildShaftMatrices(const ElementsMatrix& elements)
{
  // Start- and end indices
  size_t a = 0, b = 7;

  double l, lsq, rho, eMod, transArea, momInert, ro, ri;
  double momInertFact = M_PI/4.0;

  // Temp matrices
  Eigen::Matrix<double, 8, 8> localMLin, localMRot, localG, localK;

  for (size_t e = 0; e < numEl; e++) {
    l    = elements(0, e);
    ro   = elements(1, e);
    ri   = elements(2, e);
    rho  = elements(3, e);
    eMod = elements(4, e);

    lsq       = l*l;
    transArea = M_PI*(pow(ro,2) - pow(ri,2));
    momInert  = momInertFact*(pow(ro,4) - pow(ri,4));

    // Mass matrices
    // Linear inertia matrix
    localMLin <<
    156,   0,     0,      22*l,   54,    0,     0,     -13*l,
    0,     156,  -22*l,   0,      0,     54,    13*l,   0,
    0,    -22*l,  4*lsq,  0,      0,    -13*l, -3*lsq,  0,
    22*l,  0,     0,      4*lsq,  13*l,  0,     0,     -3*l*l,
    54,    0,     0,      13*l,   156,   0,     0,     -22*l,
    0,     54,   -13*l,   0,      0,     156,   22*l,   0,
    0,     13*l, -3*lsq,  0,      0,     22*l,  4*lsq,  0,
   -13*l,  0,     0,     -3*lsq, -22*l,  0,     0,      4*lsq;

    localMLin *= (rho*transArea*l) / 420.0;

    // Angular inertia matrix
    localMRot <<
    36,   0,    0,      3*l,   -36,   0,    0,      3*l,
    0,    36,  -3*l,    0,      0,   -36,  -3*l,    0,
    0,   -3*l,  4*lsq,  0,      0,    3*l, -lsq,    0,
    3*l,  0,    0,      4*lsq, -3*l,  0,    0,     -lsq,
   -36,   0,    0,     -3*l,    36,   0,    0,     -3*l,
    0,   -36,   3*l,    0,      0,    36,   3*l,    0,
    0,   -3*l, -lsq,    0,      0,    3*l,  4*lsq,  0,
    3*l,  0,    0,     -lsq,   -3*l,  0,    0,      4*lsq;

    localMRot *= (rho*transArea*(ro*ro - ri*ri)) / (120.0*l);

    // Add the inertia matrices
    localMLin += localMRot;


    // Gyro matrix
    localG <<
    0,   -36,   3*l,    0,     0,    36,   3*l,    0,
    36,   0,    0,      3*l,  -36,   0,    0,      3*l,
   -3*l,  0,    0,     -4*lsq, 3*l,  0,    0,      lsq,
    0,   -3*l,  4*lsq,  0,     0,    3*l, -lsq,    0,
    0,    36,  -3*l,    0,     0,   -36,  -3*l,    0,
   -36,   0,    0,     -3*l,   36,   0,    0,     -3*l,
   -3*l,  0,    0,      lsq,   3*l,  0,    0,     -4*lsq,
    0,   -3*l, -lsq,    0,     0,    3*l,  4*lsq,  0;

    localG *= 2.0*( rho*transArea*(ro*ro + ri*ri) / (120.0*l) );


    // Stiffness matrix
    localK <<
    12,   0,    0,      6*l,   -12,   0,    0,      6*l,
    0,    12,  -6*l,    0,      0,   -12,  -6*l,    0,
    0,   -6*l,  4*lsq,  0,      0,    6*l,  2*lsq,  0,
    6*l,  0,    0,      4*lsq, -6*l,  0,    0,      2*lsq,
   -12,   0,    0,     -6*l,    12,   0,    0,     -6*l,
    0,   -12,   6*l,    0,      0,    12,   6*l,    0,
    0,   -6*l,  2*lsq,  0,      0,    6*l,  4*lsq,  0,
    6*l,  0,    0,      2*lsq, -6*l,  0,    0,      4*lsq;

    localK *= (eMod * momInert) / pow(l,3);


    // Construct the global mass- and gyro matrix (of size numDof x numDof)
    for (size_t i = a; i <= b; ++i) {
      for (size_t j = a; j <= b; ++j) {
        M(i, j) += localMLin(i - e*4, j - e*4);
        G(i, j) +=    localG(i - e*4, j - e*4);
        K(i, j) +=    localK(i - e*4, j - e*4);
      }
    }

    a += 4; b += 4;
  }
}


void ModalAnalysis::buildStateSpace()
{
  // Temporary triplet vectors for constructing the sparse state matrices
  std::vector<Triplet> aTripList, bTripList;

  // Build triplet lists from non-zero entries in the dense global matrices
  for (size_t i = 0; i < numDof; ++i) {
    for (size_t j = 0; j < numDof; ++j) {
      if (M(i,j) != 0.0) {
        aTripList.push_back(Triplet(i       , j       , M(i,j)));
        bTripList.push_back(Triplet(i       , j+numDof, M(i,j)));
        bTripList.push_back(Triplet(i+numDof, j       , M(i,j)));
      }
      if (G(i,j) != 0.0)
        bTripList.push_back(Triplet(i+numDof, j+numDof, -omega*G(i,j)));
      if (K(i,j) != 0.0)
        aTripList.push_back(Triplet(i+numDof, j+numDof, -K(i,j)));
    }
  }

  // Populate sparse matrices
  A.setFromTriplets(aTripList.begin(), aTripList.end());
  B.setFromTriplets(bTripList.begin(), bTripList.end());

  std::cout << "Cond(A): " << util::cond(A) << std::endl;
  std::cout << "Cond(B): " << util::cond(B) << std::endl;
}


void ModalAnalysis::solve()
{
  Eigen::VectorXcd eigVals;
  Eigen::MatrixXcd eigVects;
  Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> ges;

  // Create the A and B matrices in the EVP
  buildStateSpace();

  // Compute solution
  ges.compute(A, B);

  // Copy solution to tmp. variables
  eigVals  = ges.eigenvalues();
  eigVects = ges.eigenvectors();

  // Collect eigen- values and vectors in global "eigenSolution" container
  for (size_t i = 0; i < (size_t) eigVals.size(); ++i) {
    // Create tuple
    std::tuple<std::complex<double>,Eigen::VectorXcd> eigPair(eigVals[i],
                                                              eigVects.col(i));
    // and append it to container
    eigenSolution->push_back(eigPair);
  }

  // Sort the eigen solution
  std::sort(eigenSolution->begin(), eigenSolution->end(), util::eigSort);

  eigVals.resize(0);
  eigVects.resize(0,0);
}


void ModalAnalysis::addNodeComponent(size_t node, Disc& disc)
{
  size_t diagStart = (node-1)*4;

  M(diagStart  , diagStart  ) += disc.m;
  M(diagStart+1, diagStart+1) += disc.m;
  M(diagStart+2, diagStart+2) += disc.iD;
  M(diagStart+3, diagStart+3) += disc.iD;

  G(diagStart+2, diagStart+3) -= disc.iP;
  G(diagStart+3, diagStart+2) += disc.iP;

  discs.push_back(std::make_pair(node, disc));
}

void ModalAnalysis::addNodeComponent(size_t node, Bearing& bearing)
{
  K.block<4, 4>((node-1)*4, (node-1)*4) += bearing.localK;

  std::array<double, 4> kDiag;
  for (size_t i = 0; i < 4; ++i) kDiag[i] = bearing.localK(i, i);
  bearings.push_back(std::make_pair(node, kDiag));
}


// Helper writing a complex number as a JSON array [re, im]
static void writeComplex(std::ofstream& out, const std::complex<double>& c)
{
  out << "[" << real(c) << "," << imag(c) << "]";
}


void ModalAnalysis::exportModes(const std::string& filename,
                                size_t numModes) const
{
  std::ofstream out(filename.c_str());
  if (!out) {
    std::cerr << "Could not open " << filename << " for writing" << std::endl;
    return;
  }
  out.precision(10);

  out << "{\n\"omega\": " << omega << ",\n";

  // Shaft elements
  out << "\"elements\": [";
  for (size_t e = 0; e < numEl; ++e) {
    out << (e ? "," : "") << "\n  {\"length\": " << elements(0, e)
        << ", \"ro\": " << elements(1, e) << ", \"ri\": " << elements(2, e)
        << ", \"rho\": " << elements(3, e) << ", \"E\": " << elements(4, e)
        << "}";
  }
  out << "\n],\n";

  // Discs
  out << "\"discs\": [";
  for (size_t i = 0; i < discs.size(); ++i) {
    const Disc& d = discs[i].second;
    out << (i ? "," : "") << "\n  {\"node\": " << discs[i].first
        << ", \"m\": " << d.m << ", \"iD\": " << d.iD
        << ", \"iP\": " << d.iP << "}";
  }
  out << "\n],\n";

  // Bearings
  out << "\"bearings\": [";
  for (size_t i = 0; i < bearings.size(); ++i) {
    const std::array<double, 4>& k = bearings[i].second;
    out << (i ? "," : "") << "\n  {\"node\": " << bearings[i].first
        << ", \"kxx\": " << k[0] << ", \"kyy\": " << k[1]
        << ", \"ktx\": " << k[2] << ", \"kty\": " << k[3] << "}";
  }
  out << "\n],\n";

  // Mode shapes. Each eigenvalue appears together with its complex conjugate;
  // only the one with positive imaginary part is exported. The displacement
  // part of the state vector is its second half. Per node the DOFs are (x, y,
  // theta_x, theta_y), where dx/dz = theta_y and dy/dz = -theta_x.
  out << "\"modes\": [";
  size_t count = 0;
  for (size_t m = 0; m < eigenSolution->size() && count < numModes; ++m) {
    const std::complex<double>& lambda = std::get<0>((*eigenSolution)[m]);
    const Eigen::VectorXcd& vec        = std::get<1>((*eigenSolution)[m]);

    if (!std::isfinite(real(lambda)) || !std::isfinite(imag(lambda)) ||
        imag(lambda) <= 0.0)
      continue;

    Eigen::VectorXcd q = vec.tail(numDof);

    // Normalize so the largest translational component is 1 (real)
    std::complex<double> ref(0.0, 0.0);
    for (size_t n = 0; n <= numEl; ++n) {
      for (size_t d = 0; d < 2; ++d) {
        if (std::abs(q(4*n + d)) > std::abs(ref)) ref = q(4*n + d);
      }
    }
    if (std::abs(ref) == 0.0) continue;
    q /= ref;

    out << (count ? "," : "") << "\n  {\"lambda\": ";

    writeComplex(out, lambda);

    out << ", \"freqHz\": " << imag(lambda)/(2.0*M_PI) << ",\n   \"nodes\": [";
    for (size_t n = 0; n <= numEl; ++n) {
      out << (n ? "," : "") << "\n    {\"x\": ";
      writeComplex(out, q(4*n));
      out << ", \"y\": ";
      writeComplex(out, q(4*n + 1));
      out << ", \"dx\": ";
      writeComplex(out, q(4*n + 3));
      out << ", \"dy\": ";
      writeComplex(out, -q(4*n + 2));
      out << "}";
    }
    out << "]}";
    ++count;
  }
  out << "\n]\n}\n";

  std::cout << "Exported " << count << " modes to " << filename << std::endl;
}


void ModalAnalysis::printInfo() const
{
  std::cout << "Number of elements: " << numEl << std::endl;
  std::cout << "Number of DOFs: " << numDof << std::endl;
}
