// Author: Szymon Gamrat
// Last update: 02.06.2024

#include <neu_triangle.h>

using namespace std;

int neu_triangle(Double_t *TrcSumFinal, Double_t *vtxSigmaFinal, Double_t Clu5Vec[4][5], Double_t *ip, Double_t *Phi4Mom, Double_t *Kne4Mom, Double_t *Kne4Vec, Double_t *trc, ErrorHandling::ErrorLogs &logger)
{
  return neu_triangle(TrcSumFinal, vtxSigmaFinal, Clu5Vec, ip, Phi4Mom, Kne4Mom, Kne4Vec, trc, logger, 4);
}

int neu_triangle(Double_t *TrcSumFinal, Double_t *vtxSigmaFinal, Double_t Clu5Vec[][5], Double_t *ip, Double_t *Phi4Mom, Double_t *Kne4Mom, Double_t *Kne4Vec, Double_t *trc, ErrorHandling::ErrorLogs &logger, Int_t photonCount)
{
  if (photonCount != 4 && photonCount != 6)
    return int(ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER);
  Double_t KneTotMom = 0., BetaK, CosPkD[6], DTot[6];
  Double_t A, B[6], C[6], Delta[6], lK[6][2], lGamma[6][2], lGammaFinal[6], trctmp[6][2];

  Double_t NeuVtxTmp[6][2][4], NeuVtxTrueClu[6][4], NeuVtxAvg[4] = {0.}, EneTot = 0., TrcSum = 0., vtxSigma = 0.;

  TVector3 D[6], pK(Kne4Mom[0], Kne4Mom[1], Kne4Mom[2]);

  TrcSum = 0.;
  vtxSigma = 0.;

  KneTotMom = pK.Mag();
  BetaK = KneTotMom / Kne4Mom[3];

  A = (1 - std::pow(BetaK, 2)) / std::pow(BetaK, 2);

  for (Int_t i = 0; i < photonCount; i++)
  {
    for (Int_t j = 0; j < 3; j++)
    {
      D[i](j) = Clu5Vec[i][j] - ip[j];
    }

    DTot[i] = D[i].Mag();

    CosPkD[i] = (D[i].Dot(pK)) / (DTot[i] * KneTotMom);

    B[i] = 2 * (DTot[i] * CosPkD[i] - (PhysicsConstants::cVel * Clu5Vec[i][3] / BetaK));
    C[i] = std::pow(PhysicsConstants::cVel * Clu5Vec[i][3], 2) - std::pow(DTot[i], 2);

    Delta[i] = std::pow(B[i], 2) - 4 * A * C[i];

    try
    {
      if (Delta[i] < 0.)
      {
        throw ErrorHandling::ErrorCodes::DELTA_LT_ZERO;
      }
      else if (A == 0.)
      {
        throw ErrorHandling::ErrorCodes::DENOM_EQ_ZERO;
      }
      else
      {
        lK[i][0] = (-B[i] - std::sqrt(Delta[i])) / (2. * A);
        lK[i][1] = (-B[i] + std::sqrt(Delta[i])) / (2. * A);

        for (Int_t j = 0; j < 2; j++)
        {
          for (Int_t k = 0; k < 3; k++)
            NeuVtxTmp[i][j][k] = ip[k] + (lK[i][j] * (pK(k) / KneTotMom));

          NeuVtxTmp[i][j][3] = (lK[i][j] / (PhysicsConstants::cVel * BetaK));

          lGamma[i][j] = std::sqrt(std::pow(Clu5Vec[i][0] - NeuVtxTmp[i][j][0], 2) +
                              std::pow(Clu5Vec[i][1] - NeuVtxTmp[i][j][1], 2) +
                              std::pow(Clu5Vec[i][2] - NeuVtxTmp[i][j][2], 2));

          trctmp[i][j] = Clu5Vec[i][3] - NeuVtxTmp[i][j][3] - (lGamma[i][j] / PhysicsConstants::cVel);
        }

        if (std::abs(trctmp[i][0]) < std::abs(trctmp[i][1]))
        {
          for (Int_t j = 0; j < 4; j++)
            NeuVtxTrueClu[i][j] = NeuVtxTmp[i][0][j];
        }
        else
        {
          for (Int_t j = 0; j < 4; j++)
            NeuVtxTrueClu[i][j] = NeuVtxTmp[i][1][j];
        }

        for (Int_t j = 0; j < 3; j++)
          NeuVtxAvg[j] += Clu5Vec[i][4] * NeuVtxTrueClu[i][j];

        EneTot += Clu5Vec[i][4];
      }
    }
    catch(ErrorHandling::ErrorCodes err)
    {
      logger.getErrLog(err);
      return int(err);
    }
  }

  for (Int_t j = 0; j < 3; j++)
    NeuVtxAvg[j] = NeuVtxAvg[j] / EneTot;

  NeuVtxAvg[3] = std::sqrt(std::pow(NeuVtxAvg[0] - ip[0], 2) +
                      std::pow(NeuVtxAvg[1] - ip[1], 2) +
                      std::pow(NeuVtxAvg[2] - ip[2], 2)) /
                 (BetaK * PhysicsConstants::cVel);

  for (Int_t i = 0; i < photonCount; i++)
  {
    lGammaFinal[i] = std::sqrt(std::pow(Clu5Vec[i][0] - NeuVtxAvg[0], 2) +
                          std::pow(Clu5Vec[i][1] - NeuVtxAvg[1], 2) +
                          std::pow(Clu5Vec[i][2] - NeuVtxAvg[2], 2));
    trc[i] = Clu5Vec[i][3] - NeuVtxAvg[3] - (lGammaFinal[i] / PhysicsConstants::cVel);

    vtxSigma += Clu5Vec[i][4] * std::sqrt(std::pow(NeuVtxTrueClu[i][0] - NeuVtxAvg[0], 2) + std::pow(NeuVtxTrueClu[i][1] - NeuVtxAvg[1], 2) + std::pow(NeuVtxTrueClu[i][2] - NeuVtxAvg[2], 2)) / EneTot;
  }

  Kne4Vec[0] = NeuVtxAvg[0];
  Kne4Vec[1] = NeuVtxAvg[1];
  Kne4Vec[2] = NeuVtxAvg[2];
  Kne4Vec[3] = NeuVtxAvg[3];

  for (Int_t i = 0; i < photonCount; i++)
    TrcSum += trc[i];

  *TrcSumFinal = TrcSum;
  *vtxSigmaFinal = vtxSigma;

  return 0;
};
