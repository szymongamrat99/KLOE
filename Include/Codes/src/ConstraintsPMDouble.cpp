#include <ConstraintsPMDouble.h>

using namespace KLOE;

void ConstraintsPMDouble::ResetParameters()
{
  // Setting parameters from the array p to the member variables
  // of the base classes to be used in the constraint calculations.
  if (bhabha_mom.size() != 4)
  {
    bhabha_mom.clear();
    bhabha_mom.resize(4);
  }

  if (pionCh.size() != 2)
  {
    pionCh.clear();
    pionCh.resize(2);
  }

  if (ip.size() != 3)
  {
    ip.clear();
    ip.resize(3);
  }
}

void ConstraintsPMDouble::SetParameters(Double_t *p)
{
  // Setting parameters from the array p to the member variables
  // of the base classes to be used in the constraint calculations.
  ResetParameters();

  int offset = 0;
  
  for (Int_t i = 0; i < 3; ++i)
    fKchrecKL.fourPos[i] = p[offset + i];

  offset += 3;

  for (Int_t i = 0; i < 2; i++)
  {
    fpionChKS[i].trackParams[0] = p[offset + i * 3];
    fpionChKS[i].trackParams[1] = p[offset + i * 3 + 1];
    fpionChKS[i].trackParams[2] = p[offset + i * 3 + 2];
  }

  offset += 6;

  for (Int_t i = 0; i < 2; i++)
  {
    fpionChKL[i].trackParams[0] = p[offset + i * 3];
    fpionChKL[i].trackParams[1] = p[offset + i * 3 + 1];
    fpionChKL[i].trackParams[2] = p[offset + i * 3 + 2];
  }
  
  offset += 6;

  for (Int_t i = 0; i < 4; i++)
  {
    fphi.fourMom[i] = p[offset + i];

    if (i < 3)
    {
      fphi.vtxPos[i] = p[offset + 4 + i];
    };
  }
  offset += 7;
}

void ConstraintsPMDouble::ReconstructMomenta(Double_t *p)
{
  int offset = 0;

  for (Int_t i = 0; i < 3; ++i)
    fKchrecKL.fourPos[i] = p[offset + i];

  offset += 3;

  for (Int_t i = 0; i < 2; i++)
  {
    fpionChKS.at(i).fourMom[0] = p[offset + i * 3];
    fpionChKS.at(i).fourMom[1] = p[offset + i * 3 + 1];
    fpionChKS.at(i).fourMom[2] = p[offset + i * 3 + 2];
    fpionChKS.at(i).fourMom[3] = std::sqrt(std::pow(fpionChKS.at(i).fourMom[0], 2) +
                                         std::pow(fpionChKS.at(i).fourMom[1], 2) +
                                         std::pow(fpionChKS.at(i).fourMom[2], 2) +
                                         std::pow(PhysicsConstants::mPiCh, 2));
  }

  offset += 6;

  for (Int_t i = 0; i < 2; i++)
  {
    fpionChKL.at(i).fourMom[0] = p[offset + i * 3];
    fpionChKL.at(i).fourMom[1] = p[offset + i * 3 + 1];
    fpionChKL.at(i).fourMom[2] = p[offset + i * 3 + 2];
    fpionChKL.at(i).fourMom[3] = std::sqrt(std::pow(fpionChKL.at(i).fourMom[0], 2) +
                                         std::pow(fpionChKL.at(i).fourMom[1], 2) +
                                         std::pow(fpionChKL.at(i).fourMom[2], 2) +
                                         std::pow(PhysicsConstants::mPiCh, 2));
  }

  offset += 6;

  for (Int_t i = 0; i < 4; i++)
    fphi.fourMom[i] = p[offset + i];

  offset += 4;

  for (Int_t i = 0; i < 3; i++)
    fphi.vtxPos[i] = p[offset + i];

  offset += 3;
  fphi.SetTotalVector();

  // === Setting ended === 

  // Setting four momentum for kaon charged
  for (Int_t i = 0; i < 4; i++)
    fKchrecKS.fourMom[i] = fpionChKS.at(0).fourMom[i] + fpionChKS.at(1).fourMom[i];

  // Setting total vector for kaon charged reconstructed from pions
  fKchrecKS.SetLorentzVectors();
  fKchrecKS.SetTotalVector();

  for (Int_t i = 0; i < 4; i++)
    fKchrecKL.fourMom[i] = fpionChKL.at(0).fourMom[i] + fpionChKL.at(1).fourMom[i];
  fKchrecKL.SetLorentzVectors();
  fKchrecKL.SetTotalVector();
}

void ConstraintsPMDouble::IntermediateReconstruction(Double_t *p)
{
  if (fip.size() != 3)
    fip.resize(3);
  ReconstructMomenta(p);
  const Int_t ksBoostError = KaonMomFromBoost(fKchrecKS.total.data(), fphi.fourMom.data(), fKchboostKS.total.data());
  if (ksBoostError != 0)
    throw static_cast<ErrorHandling::ErrorCodes>(ksBoostError);
  fKchboostKS.SetPositionAndMomentumFromTotal();
  fKchboostKS.SetLorentzVectors();

  const Int_t klBoostError = KaonMomFromBoost(fKchrecKL.total.data(), fphi.fourMom.data(), fKchboostKL.total.data());
  if (klBoostError != 0)
    throw static_cast<ErrorHandling::ErrorCodes>(klBoostError);
  fKchboostKL.SetPositionAndMomentumFromTotal();
  fKchboostKL.SetLorentzVectors();

  Double_t X_line[3] = {fKchboostKL.fourPos[0],
                        fKchboostKL.fourPos[1],
                        fKchboostKL.fourPos[2]}, // Vertex laying on the line
      mom[3] = {fKchboostKL.fourMom[0],
                fKchboostKL.fourMom[1],
                fKchboostKL.fourMom[2]}, // Direction of the line
      xB[3] = {fphi.vtxPos[0],
               fphi.vtxPos[1],
               fphi.vtxPos[2]}, // Bhabha vertex - laying on the plane
      plane_perp[3] = {fphi.fourMom[0],
                       fphi.fourMom[1],
                       0.}; // Vector perpendicular to the plane from Bhabha momentum

  // Corrected IP event by event
  const Int_t ipError = IPBoostCorr(X_line, mom, xB, plane_perp, fip.data());
  if (ipError != 0)
    throw static_cast<ErrorHandling::ErrorCodes>(ipError);

  fip[0] = fphi.vtxPos[0];
  fip[1] = fphi.vtxPos[1];
  // fip[2] is fitted
  if (std::abs(fip[2] - fphi.vtxPos[2]) > 2.8)
    fip[2] = fphi.vtxPos[2];

  fKchrecKS.calculatePath(fip.data());
  fKchrecKS.SetTotalVector();

  fKchboostKS.calculatePath(fip.data());
  fKchboostKS.SetTotalVector();

  fKchrecKL.calculatePath(fip.data());
  fKchrecKL.SetTotalVector();

  fKchboostKL.calculatePath(fip.data());
  fKchboostKL.SetTotalVector();
}

Double_t ConstraintsPMDouble::FourMomConsvLAB(Double_t *x, Double_t *p)
{
  ReconstructMomenta(p);

  return (fphi.fourMom[_chosen4MomComponent] -
          fKchrecKS.fourMom[_chosen4MomComponent] -
          fKchrecKL.fourMom[_chosen4MomComponent]);
}

Double_t ConstraintsPMDouble::MinvConsv(Double_t *x, Double_t *p)
{
  ReconstructMomenta(p);

  Double_t minvKch = _kaonType == "KS" ? fKchrecKS.total[5] : fKchrecKL.total[5];

  return minvKch - PhysicsConstants::mK0; // MeV/c^2
}