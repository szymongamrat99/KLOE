#pragma once

#include <DataAccessWrapper.h>
#include <ErrorLogs.h>
#include <GeneratedVariables.h>
#include <NeutralReconstruction.h>
#include <charged_mom.h>
#include <signalKinFit.h>
#include <threePi0KinFit.h>
#include <trilaterationKinFit.h>
#include <pmKinFit.h>
#include <pmDoubleKinFit.h>

#include <const.h>
#include <cstddef>

enum class StageStatus
{
  NOT_RUN = 0, // Disabled or blocked by a prerequisite.
  PASSED = 1,
  FAILED = 2,  // A preselection requirement was not met.
  ERROR = 3    // The attempted reconstruction or input was invalid.
};

struct StageResult
{
  StageStatus status = StageStatus::NOT_RUN;
  ErrorHandling::ErrorCodes error = ErrorHandling::ErrorCodes::NO_ERROR;
};

struct NeutralStageResults
{
  StageResult preselection;
  StageResult sixGamma;
  StageResult fourGammaFit;
  StageResult sixGammaWithFourTaken;
  StageResult truthSixGamma, truthFourGamma, truthSixGammaWithFourTaken;
};

struct ChargedInputs
{
  Int_t nv = 0;
  Int_t ntv = 0;
  // iv is one-based; 0 means no associated vertex.
  std::vector<Int_t> iv;
  std::vector<Double_t> curvature, px, py, pz, xv, yv, zv, ip;
};

struct ChargedCandidate
{
  StageResult stage;
  std::vector<Double_t> kaon = std::vector<Double_t>(10, 0.);
  std::vector<Double_t> tracks[2] = {std::vector<Double_t>(4, 0.), std::vector<Double_t>(4, 0.)};
  // Zero-based vertex and track indices.
  std::vector<Int_t> indices = std::vector<Int_t>(3, -1);
};

struct ChargedFitResult
{
  StageResult stage;
  StageResult pullsStage;
  std::vector<Double_t> parameters, errors, fittedParameters, fittedErrors;
  std::vector<Double_t> tracks[2], kaon, boost, ip, phi, pulls;
  Double_t chi2 = 0.;
};

struct ChargedDoubleFitResult
{
  StageResult stage, pullsStage;
  std::vector<Double_t> parameters, errors, fittedParameters, fittedErrors;
  std::vector<Double_t> tracksKS[2], tracksKL[2], kaonKS, boostKS, kaonKL, boostKL, ip, phi, pulls;
  Double_t chi2 = 0.;
};

enum class ChargedHypothesis
{
  PION_PION = 1,
  PION_ELECTRON = 2,
  PION_MUON = 3
};

struct TriangleResult
{
  StageResult stage;
  // Indices into neutralCluList, not one-based cluster numbers.
  std::vector<Int_t> indices;
  std::vector<Double_t> kaon = std::vector<Double_t>(10, 0.);
  // Only entries 0..3 are filled; the all-clusters method does not fill kaon[9].
  std::vector<Double_t> photons[4] = {
      std::vector<Double_t>(8, 0.), std::vector<Double_t>(8, 0.),
      std::vector<Double_t>(8, 0.), std::vector<Double_t>(8, 0.)};
  std::vector<Double_t> residuals;
  Double_t mass = 0.;
  Double_t residualSum = 0.;
};

struct TriangleSixResult
{
  StageResult stage;
  std::vector<Int_t> indices;
  std::vector<Double_t> kaon = std::vector<Double_t>(10, 0.);
  std::vector<Double_t> photons[6];
  std::vector<Double_t> residuals;
  Double_t residualSum = 0.;
  Double_t vertexSpread = 0.;
};

struct TriangleTwoResult
{
  StageResult stage;
  std::vector<Int_t> indices;
  std::vector<Double_t> pion, photons[2], residuals;
  Double_t residualSum = 0., vertexSpread = 0.;
};

struct CombinedFitUncertainties
{
  std::vector<Double_t> tracks[2], chargedVertex, neutralVertex, bhabhaVertex;
};

template <std::size_t PhotonCount>
struct CombinedFitResult
{
  StageResult stage;
  StageResult pullsStage;
  std::vector<Double_t> parameters, errors, fittedParameters, fittedErrors;
  std::vector<Double_t> tracks[2], chargedKaon, chargedKaonBoost, ip;
  std::vector<Double_t> photons[PhotonCount], neutralKaon, neutralKaonLorentz, pulls;
  Double_t chi2 = 0.;
};

using SignalFitResult = CombinedFitResult<4>;
using ThreePi0FitResult = CombinedFitResult<6>;

struct PhotonPairingResult
{
  StageResult stage;
  // Consecutive pairs are indices into the supplied photon vector.
  std::vector<Int_t> indices;
  // Pairing reconstructs four-momenta, not pion or omega vertices.
  std::vector<KLOE::neutralParticle> pions;
  KLOE::neutralParticle omega;
  Int_t omegaPionIndex = -1;
  Double_t score = 0.;
};

class AnalysisSegments
{
public:
  AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess,
                   KLOE::BaseKinematics &baseKin,
                   KLOE::pm00 &obj,
                   ErrorHandling::ErrorLogs &logger,
                   Bool_t mcTruthMatchingEnabled = true);

  void MCTruthClassification();
  ErrorHandling::ErrorCodes GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC, Int_t nPhotons,
                                                   RegenerationTruth &regeneration,
                                                   std::vector<std::vector<Double_t>> *generatedPhotons = nullptr);

  StageResult NeutralPartPreselectionChecks(Int_t nPhotons, Double_t minEnergy);
  StageResult CollectNeutralClusters(Double_t minEnergy);
  StageResult ReconstructFourGamma(KLOE::TrilaterationReconstructionKinFit &fit);
  StageResult ReconstructSixGamma(KLOE::NeutralReconstruction &reconstruction,
                                  KLOE::kaonNeutral &kaon,
                                  std::vector<KLOE::neutralParticle> &photons);
  StageResult ReconstructSixGammaWithFourTaken(KLOE::NeutralReconstruction &reconstruction,
                                               const StageResult &fourGamma,
                                               KLOE::kaonNeutral &kaon,
                                               std::vector<KLOE::neutralParticle> &photons);
  StageResult LastNeutralTruthMatch() const { return _lastNeutralTruthMatch; }

  // Inputs and prerequisite results must belong to the same event.
  StageResult PrepareChargedInputs(ChargedInputs &inputs);
  ChargedCandidate ReconstructKsPm(ChargedInputs &inputs);
  ChargedCandidate ReconstructKClosest(ChargedInputs &inputs);
  // Excludes the KS vertex; does not impose a KL distance cut.
  ChargedCandidate ReconstructKlPm(ChargedInputs &inputs, const ChargedCandidate &ks);
  ChargedCandidate ReconstructCharged(ChargedInputs &inputs, ChargedHypothesis hypothesis,
                                       Bool_t isMC, Bool_t smear, const TMatrixD &covariance);
  StageResult ChargedBoost(const ChargedCandidate &candidate, std::vector<Double_t> &boosted);
  StageResult ChargedIP(const StageResult &boost, const std::vector<Double_t> &boosted,
                        std::vector<Double_t> &ip);
  // Qmiss is sqrt(Emiss^2 + |Pmiss|^2), as in initanalysis_full.
  StageResult ChargedQmiss(const ChargedCandidate &candidate, const StageResult &boost,
                           const std::vector<Double_t> &boosted, Double_t &qmiss);
  StageResult ChargedMomentumFromVertex(const ChargedCandidate &candidate, std::vector<Double_t> &kaon);
  ChargedFitResult FitChargedPM(KLOE::PMKinFit &fit, const ChargedCandidate &candidate);
  ChargedDoubleFitResult FitChargedPMDouble(KLOE::PMDoubleKinFit &fit,
                                             const ChargedCandidate &ks, const ChargedCandidate &kl);

  TriangleResult ReconstructTriangle(const StageResult &fourGamma,
                                    const StageResult &boost, const std::vector<Double_t> &boosted,
                                    const StageResult &ipStage, const std::vector<Double_t> &ip);
  TriangleResult ReconstructTriangleAllClusters(const StageResult &preselection,
                                               const StageResult &boost, const std::vector<Double_t> &boosted,
                                               const StageResult &ipStage, const std::vector<Double_t> &ip);
  TriangleSixResult ReconstructTriangleSix(const StageResult &sixGamma,
                                          const StageResult &boost, const std::vector<Double_t> &boosted,
                                          const StageResult &ipStage, const std::vector<Double_t> &ip);
  TriangleSixResult ReconstructTriangleSix(const StageResult &sixGamma,
                                          const std::vector<Int_t> &clusterNumbers,
                                          const StageResult &boost, const std::vector<Double_t> &boosted,
                                          const StageResult &ipStage, const std::vector<Double_t> &ip);
  TriangleTwoResult ReconstructTriangleTwo(const StageResult &clusters,
                                           const StageResult &boost, const std::vector<Double_t> &boosted,
                                           const StageResult &ipStage, const std::vector<Double_t> &ip);
  SignalFitResult FitSignal(KLOE::SignalKinFit &fit, const ChargedCandidate &charged,
                            const TriangleResult &neutral, const CombinedFitUncertainties &uncertainties);
  ThreePi0FitResult FitThreePi0(KLOE::ThreePi0KinFit &fit, const ChargedCandidate &charged,
                                const TriangleSixResult &neutral,
                                const CombinedFitUncertainties &uncertainties);
  PhotonPairingResult PairPhotonsToPi0(const StageResult &photonsStage,
                                       const std::vector<std::vector<Double_t>> &photons);
  PhotonPairingResult PairPhotonsToOmega(const StageResult &photonsStage,
                                         const std::vector<std::vector<Double_t>> &photons,
                                         const StageResult &chargedStage,
                                         const std::vector<std::vector<Double_t>> &chargedTracks);

private:
  StageResult MatchNeutralClusters(const std::vector<Int_t> &positions, std::vector<Int_t> &matched);
  StageResult ValidateChargedInputs(const ChargedInputs &inputs);
  ChargedCandidate ReconstructKSL(ChargedInputs &inputs, Int_t kaonFlag, Int_t excludedVertex);
  StageResult ValidateTriangleInputs(const StageResult &neutral, const StageResult &boost,
                                     const std::vector<Double_t> &boosted, const StageResult &ipStage,
                                     const std::vector<Double_t> &ip);
  StageResult ValidateSelectedClusters(const std::vector<Int_t> &indices);
  PhotonPairingResult PairPhotons(const StageResult &photonsStage,
                                  const std::vector<std::vector<Double_t>> &photons,
                                  const StageResult &chargedStage,
                                  const std::vector<std::vector<Double_t>> &chargedTracks,
                                  bool withOmega);
  template <std::size_t PhotonCount, typename Fit>
  CombinedFitResult<PhotonCount> FitCombined(Fit &fit, const ChargedCandidate &charged,
                                             const StageResult &neutralStage,
                                             const std::vector<Double_t> &neutralKaon,
                                             const std::vector<Int_t> &clusterNumbers,
                                             const CombinedFitUncertainties &uncertainties,
                                             ErrorHandling::ErrorCodes fitError);
  const KLOE::DataAccessWrapper &_dataAccess;
  KLOE::BaseKinematics &_baseKin;
  KLOE::pm00 &_obj;
  ErrorHandling::ErrorLogs &_logger;
  Bool_t _mcTruthMatchingEnabled;
  GeneratedVariables _genVarClassifier;
  StageResult _lastNeutralTruthMatch;
};
