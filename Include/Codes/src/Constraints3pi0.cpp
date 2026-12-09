#include <Constraints3pi0.h>

using namespace KLOE;

void Constraints3PI0::ResetParameters()
{
  // Setting parameters from the array p to the member variables
  // of the base classes to be used in the constraint calculations.
  if (bhabha_mom.size() != 4)
  {
    bhabha_mom.clear();
    bhabha_mom.resize(4);
  }

  if (cluster.size() != 6)
  {
    for (Int_t i = 0; i < cluster.size(); i++)
      cluster[i].clear();
    cluster.clear();
    cluster.resize(6);
  }

  for (Int_t i = 0; i < cluster.size(); i++)
  {
    if (cluster[i].size() != 5)
    {
      cluster[i].clear();
      cluster[i].resize(5);
    }
  }

  if (pionCh.size() != 2)
  {
    pionCh.clear();
    pionCh.resize(2);
  }

  if (photon.size() != 4)
  {
    photon.clear();
    photon.resize(4);
  }

  if (ip.size() != 3)
  {
    ip.clear();
    ip.resize(3);
  }
}

void Constraints3PI0::SetParameters(Double_t *p)
{
  // Setting parameters from the array p to the member variables
  // of the base classes to be used in the constraint calculations.
  ResetParameters();

  for (Int_t i = 0; i < 6; i++)
  {
    for (Int_t j = 0; j < 5; j++)
    {
      fphoton[i].clusterParams[j] = p[i * 5 + j];
    }
  }

  for (Int_t i = 0; i < 3; i++)
    fKchrec.fourPos[i] = p[30 + i];

  for (Int_t i = 0; i < 2; i++)
  {
    fpionCh[i].trackParams[0] = p[33 + i * 3];
    fpionCh[i].trackParams[1] = p[33 + i * 3 + 1];
    fpionCh[i].trackParams[2] = p[33 + i * 3 + 2];
  }

  for (Int_t i = 0; i < 4; i++)
  {
    fphi.fourMom[i] = p[39 + i];

    if (i < 3)
    {
      fKnereclor.fourPos[i] = p[43 + i];
      fphi.vtxPos[i] = p[46 + i];
    };
  }
}

void Constraints3PI0::IntermediateReconstruction()
{
  // Intermediate reconstruction to be done after setting the parameters
  // and before calculating the constraints.
  for (Int_t i = 0; i < 2; i++)
  {
    charged_mom(pionCh[i].trackParams[0], pionCh[i].trackParams[1], pionCh[i].trackParams[2], pionCh[i].fourMom.data(), 1, _logger);
  }

  // Setting four momentum for kaon charged
  for (Int_t i = 0; i < 4; i++)
    Kchrec.fourMom[i] = pionCh[0].fourMom[i] + pionCh[1].fourMom[i];

  // Setting total vector for kaon charged reconstructed from pions
  Kchrec.SetLorentzVectors();
  Kchrec.SetTotalVector();

  KaonMomFromBoost(Kchrec.total.data(), phi.fourMom.data(), Kchboost.total.data());
  Kchboost.SetPositionAndMomentumFromTotal();
  Kchboost.SetLorentzVectors();

  Double_t X_line[3] = {Kchboost.fourPos[0],
                       Kchboost.fourPos[1],
                       Kchboost.fourPos[2]}, // Vertex laying on the line
      mom[3] = {Kchboost.fourMom[0],
                Kchboost.fourMom[1],
                Kchboost.fourMom[2]}, // Direction of the line
      xB[3] = {phi.vtxPos[0],
               phi.vtxPos[1],
               phi.vtxPos[2]}, // Bhabha vertex - laying on the plane
      plane_perp[3] = {0.,
                       phi.fourMom[1],
                       0.}; // Vector perpendicular to the plane from Bhabha momentum

  // Corrected IP event by event
  IPBoostCorr(X_line, mom, xB, plane_perp, ip.data());

  ip[0] = phi.vtxPos[0];
  ip[1] = phi.vtxPos[1];
  // // ip[2] is fitted
  if (std::abs(ip[2] - phi.vtxPos[2]) > 2.)
    ip[2] = phi.vtxPos[2];

  Kchrec.calculatePath(ip.data());
  Kchrec.SetTotalVector();

  Kchboost.calculatePath(ip.data());
  Kchboost.SetTotalVector();

  // triangleReconstruction(photon, phi, Kchboost, ip.data(), Knereclor);

  Knereclor.fourMom[0] = phi.fourMom[0] - Kchboost.fourMom[0];
  Knereclor.fourMom[1] = phi.fourMom[1] - Kchboost.fourMom[1];
  Knereclor.fourMom[2] = phi.fourMom[2] - Kchboost.fourMom[2];
  Knereclor.fourMom[3] = phi.fourMom[3] - Kchboost.fourMom[3];

  Knereclor.calculatePath(ip.data());
  Knereclor.SetTotalVector();

  for (Int_t i = 0; i < 6; i++)
  {
    neutral_mom(photon[i].clusterParams[0],
                photon[i].clusterParams[1],
                photon[i].clusterParams[2],
                photon[i].clusterParams[4],
                Knereclor.fourPos.data(),
                photon[i].fourMom.data());

    photon[i].fourPos[0] = photon[i].clusterParams[0];
    photon[i].fourPos[1] = photon[i].clusterParams[1];
    photon[i].fourPos[2] = photon[i].clusterParams[2];
    photon[i].fourPos[3] = photon[i].clusterParams[3];

    photon[i].calculatePath(Knereclor.fourPos.data());
    photon[i].calculateTimeOfFlightPhoton();
    photon[i].SetTotalVectorPhoton();
  }

  Knerec.fourMom[0] = photon[0].fourMom[0] + photon[1].fourMom[0] + photon[2].fourMom[0] + photon[3].fourMom[0] + photon[4].fourMom[0] + photon[5].fourMom[0];
  Knerec.fourMom[1] = photon[0].fourMom[1] + photon[1].fourMom[1] + photon[2].fourMom[1] + photon[3].fourMom[1] + photon[4].fourMom[1] + photon[5].fourMom[1];
  Knerec.fourMom[2] = photon[0].fourMom[2] + photon[1].fourMom[2] + photon[2].fourMom[2] + photon[3].fourMom[2] + photon[4].fourMom[2] + photon[5].fourMom[2];
  Knerec.fourMom[3] = photon[0].fourMom[3] + photon[1].fourMom[3] + photon[2].fourMom[3] + photon[3].fourMom[3] + photon[4].fourMom[3] + photon[5].fourMom[3];

  Knerec.fourPos[0] = Knereclor.fourPos[0];
  Knerec.fourPos[1] = Knereclor.fourPos[1];
  Knerec.fourPos[2] = Knereclor.fourPos[2];
  Knerec.fourPos[3] = Knereclor.fourPos[3];

  Knerec.calculatePath(ip.data());
  Knerec.SetTotalVector();
}

void Constraints3PI0::IntermediateReconstruction(Double_t *p)
{
  for (Int_t i = 0; i < 49; ++i)
    if (!std::isfinite(p[i]))
      throw ErrorHandling::ErrorCodes::NAN_VAL;
  if (fip.size() != 3)
  {
    fip.clear();
    fip.resize(3);
  }

  for (Int_t i = 0; i < 6; i++)
  {
    for (Int_t j = 0; j < 5; j++)
    {
      fphoton.at(i).clusterParams[j] = p[i * 5 + j];
    }
  }

  for (Int_t i = 0; i < 3; i++)
    fKchrec.fourPos[i] = p[30 + i];

  for (Int_t i = 0; i < 2; i++)
  {
    fpionCh.at(i).fourMom[0] = p[33 + i * 3];
    fpionCh.at(i).fourMom[1] = p[33 + i * 3 + 1];
    fpionCh.at(i).fourMom[2] = p[33 + i * 3 + 2];
    fpionCh.at(i).fourMom[3] = std::sqrt(std::pow(fpionCh.at(i).fourMom[0], 2) +
                                 std::pow(fpionCh.at(i).fourMom[1], 2) +
                                 std::pow(fpionCh.at(i).fourMom[2], 2) +
                                 std::pow(PhysicsConstants::mPiCh, 2));
  }

  for (Int_t i = 0; i < 4; i++)
  {
    fphi.fourMom[i] = p[39 + i];

    if (i < 3)
    {
      fKnereclor.fourPos[i] = p[43 + i];
      fphi.vtxPos[i] = p[46 + i];
    };
  }

  // Setting four momentum for kaon charged
  for (Int_t i = 0; i < 4; i++)
    fKchrec.fourMom[i] = fpionCh.at(0).fourMom[i] + fpionCh.at(1).fourMom[i];

  // Setting total vector for kaon charged reconstructed from pions
  fKchrec.SetLorentzVectors();
  fKchrec.SetTotalVector();

  const Int_t boostError = KaonMomFromBoost(fKchrec.total.data(), fphi.fourMom.data(), fKchboost.total.data());
  if (boostError != 0)
    throw static_cast<ErrorHandling::ErrorCodes>(boostError);
  fKchboost.SetPositionAndMomentumFromTotal();
  fKchboost.SetLorentzVectors();

  Double_t X_line[3] = {fKchboost.fourPos[0],
                       fKchboost.fourPos[1],
                       fKchboost.fourPos[2]}, // Vertex laying on the line
      mom[3] = {fKchboost.fourMom[0],
                fKchboost.fourMom[1],
                fKchboost.fourMom[2]}, // Direction of the line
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
  if (!std::isfinite(fip[2]))
    throw ErrorHandling::ErrorCodes::NAN_VAL;

  fip[0] = fphi.vtxPos[0];
  fip[1] = fphi.vtxPos[1];
  // fip[2] is fitted
  if (std::abs(fip[2] - fphi.vtxPos[2]) > 2.8)
    fip[2] = fphi.vtxPos[2];

  fKchrec.calculatePath(fip.data());
  fKchrec.SetTotalVector();

  fKchboost.calculatePath(fip.data());
  fKchboost.SetTotalVector();

  fKnereclor.fourMom[0] = fphi.fourMom[0] - fKchboost.fourMom[0];
  fKnereclor.fourMom[1] = fphi.fourMom[1] - fKchboost.fourMom[1];
  fKnereclor.fourMom[2] = fphi.fourMom[2] - fKchboost.fourMom[2];
  fKnereclor.fourMom[3] = fphi.fourMom[3] - fKchboost.fourMom[3];

  fKnereclor.calculatePath(fip.data());
  fKnereclor.SetTotalVector();

  for (Int_t i = 0; i < 6; i++)
  {
    const Double_t dx = fphoton[i].clusterParams[0] - fKnereclor.fourPos[0];
    const Double_t dy = fphoton[i].clusterParams[1] - fKnereclor.fourPos[1];
    const Double_t dz = fphoton[i].clusterParams[2] - fKnereclor.fourPos[2];
    const Double_t distance = std::hypot(std::hypot(dx, dy), dz);
    if (!std::isfinite(distance))
      throw ErrorHandling::ErrorCodes::NAN_VAL;
    if (distance == 0.)
      throw ErrorHandling::ErrorCodes::DENOM_EQ_ZERO;
    neutral_mom(fphoton.at(i).clusterParams[0],
                fphoton.at(i).clusterParams[1],
                fphoton.at(i).clusterParams[2],
                fphoton.at(i).clusterParams[4],
                fKnereclor.fourPos.data(),
                fphoton.at(i).fourMom.data());

    fphoton.at(i).fourPos[0] = fphoton.at(i).clusterParams[0];
    fphoton.at(i).fourPos[1] = fphoton.at(i).clusterParams[1];
    fphoton.at(i).fourPos[2] = fphoton.at(i).clusterParams[2];
    fphoton.at(i).fourPos[3] = fphoton.at(i).clusterParams[3];

    fphoton.at(i).calculatePath(fKnereclor.fourPos.data());
    fphoton.at(i).calculateTimeOfFlightPhoton();
    fphoton.at(i).SetTotalVectorPhoton();
  }

  fKnerec.fourMom[0] = fphoton.at(0).fourMom[0] + fphoton.at(1).fourMom[0] + fphoton.at(2).fourMom[0] + fphoton.at(3).fourMom[0] + fphoton.at(4).fourMom[0] + fphoton.at(5).fourMom[0];
  fKnerec.fourMom[1] = fphoton.at(0).fourMom[1] + fphoton.at(1).fourMom[1] + fphoton.at(2).fourMom[1] + fphoton.at(3).fourMom[1] + fphoton.at(4).fourMom[1] + fphoton.at(5).fourMom[1];
  fKnerec.fourMom[2] = fphoton.at(0).fourMom[2] + fphoton.at(1).fourMom[2] + fphoton.at(2).fourMom[2] + fphoton.at(3).fourMom[2] + fphoton.at(4).fourMom[2] + fphoton.at(5).fourMom[2];
  fKnerec.fourMom[3] = fphoton.at(0).fourMom[3] + fphoton.at(1).fourMom[3] + fphoton.at(2).fourMom[3] + fphoton.at(3).fourMom[3] + fphoton.at(4).fourMom[3] + fphoton.at(5).fourMom[3];

  fKnerec.fourPos[0] = fKnereclor.fourPos[0];
  fKnerec.fourPos[1] = fKnereclor.fourPos[1];
  fKnerec.fourPos[2] = fKnereclor.fourPos[2];
  fKnerec.fourPos[3] = fKnereclor.fourPos[3];

  fKnerec.calculatePath(fip.data());
  fKnerec.SetTotalVector();
}

Double_t Constraints3PI0::FourMomConsvLAB(Double_t *x, Double_t *p)
{
  // SetParameters(p);
  IntermediateReconstruction(p);

  return (fphi.fourMom[_chosen4MomComponent] -
          fpionCh.at(0).fourMom[_chosen4MomComponent] -
          fpionCh.at(1).fourMom[_chosen4MomComponent] -
          fphoton.at(0).fourMom[_chosen4MomComponent] -
          fphoton.at(1).fourMom[_chosen4MomComponent] -
          fphoton.at(2).fourMom[_chosen4MomComponent] -
          fphoton.at(3).fourMom[_chosen4MomComponent] -
          fphoton.at(4).fourMom[_chosen4MomComponent] -
          fphoton.at(5).fourMom[_chosen4MomComponent] );
}

Double_t Constraints3PI0::PhotonPathConsvLAB(Double_t *x, Double_t *p)
{
  // SetParameters(p);
  IntermediateReconstruction(p);

  return fphoton.at(_chosenPhoton).fourPos[3] - fKnerec.lifetimeLAB - fphoton.at(_chosenPhoton).timeOfFlight;
}

Double_t Constraints3PI0::MinvConsv(Double_t *x, Double_t *p)
{
  // SetParameters(p);
  IntermediateReconstruction(p);

  std::map<std::string, Double_t> minvModes = {
      {"neutral", fKnerec.total[5]},
      {"charged", fKchrec.total[5]}};

  return minvModes[_minvMode] - PhysicsConstants::mK0; // MeV/c^2
}