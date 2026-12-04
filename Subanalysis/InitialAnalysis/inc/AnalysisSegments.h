#pragma once

#include <DataAccessWrapper.h>
#include <ErrorLogs.h>
#include <GeneratedVariables.h>
#include <NeutralReconstruction.h>
#include <charged_mom.h>
#include <trilaterationKinFit.h>

#include <const.h>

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

enum class ChargedHypothesis
{
  PION_PION = 1,
  PION_ELECTRON = 2,
  PION_MUON = 3
};

class AnalysisSegments
{
public:
  AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess,
                   KLOE::BaseKinematics &baseKin,
                   KLOE::pm00 &obj,
                   ErrorHandling::ErrorLogs &logger);

  void MCTruthClassification();
  ErrorHandling::ErrorCodes GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC, Int_t nPhotons);

  StageResult NeutralPartPreselectionChecks(Int_t nPhotons, Double_t minEnergy);
  StageResult ReconstructFourGamma(KLOE::TrilaterationReconstructionKinFit &fit);
  StageResult ReconstructSixGamma(KLOE::NeutralReconstruction &reconstruction,
                                  KLOE::kaonNeutral &kaon,
                                  std::vector<KLOE::neutralParticle> &photons);
  StageResult ReconstructSixGammaWithFourTaken(KLOE::NeutralReconstruction &reconstruction,
                                               const StageResult &fourGamma,
                                               KLOE::kaonNeutral &kaon,
                                               std::vector<KLOE::neutralParticle> &photons);

  // Inputs and prerequisite results must belong to the same event.
  StageResult PrepareChargedInputs(ChargedInputs &inputs);
  ChargedCandidate ReconstructKsPm(ChargedInputs &inputs);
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

private:
  StageResult ValidateChargedInputs(const ChargedInputs &inputs);
  ChargedCandidate ReconstructKSL(ChargedInputs &inputs, Int_t kaonFlag, Int_t excludedVertex);
  const KLOE::DataAccessWrapper &_dataAccess;
  KLOE::BaseKinematics &_baseKin;
  KLOE::pm00 &_obj;
  ErrorHandling::ErrorLogs &_logger;
  GeneratedVariables _genVarClassifier;
};
