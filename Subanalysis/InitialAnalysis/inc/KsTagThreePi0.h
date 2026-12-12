#pragma once

#include "KsTagSignalPipeline.h"
#include <AnalysisManager.h>
#include <neutralKinFit.h>
#include <omegaKinFit.h>
#include <functional>
#include <map>
#include <memory>

class KsTagThreePi0 final : public KsTagSignalPipeline
{
public:
  struct AlternativeFit
  {
    StageResult stage, pullsStage;
    std::vector<Double_t> parameters, errors, fittedParameters, fittedErrors;
    std::vector<Double_t> tracks[2], ip, photons[4], particle, particleLorentz, phi, pions[2], pulls;
    Double_t chi2 = 0.;
  };
  KsTagThreePi0(AnalysisSegments &segments, KLOE::BaseKinematics &base,
                const KLOE::DataAccessWrapper &data, KLOE::pm00 &obj, ErrorHandling::ErrorLogs &logger,
                const KLOE::AnalysisConfig::HypothesisModules &modules,
                Int_t minimumNeutralClusters = 6, bool triangleSixUsesFourTaken = false);

  const char *name() const override { return "KL3Pi0"; }
  void reset() override;
  void reconstruct(const StageResult &clusters);
  StageResult reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                          const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                          const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                          const ChargedFitResult &ksFit, const StageResult &neutralClusters) override;
  StageResult reconstruct(ChargedInputs &inputs, const ChargedCandidate &charged,
                          const StageResult &boostStage, const std::vector<Double_t> &boost,
                          const StageResult &ipStage, const std::vector<Double_t> &ip,
                          const ChargedFitResult &fit, const StageResult &neutralClusters,
                          const ChargedCandidate &omegaCandidate);
  StageResult preselection() const override { return stages.preselection; }
  StageResult candidate() const override { return stages.sixGamma; }
  Double_t bestError() const { return _base.bestError; }
  void reconstructCombined(const ChargedCandidate &ks, const StageResult &boostStage,
                           const std::vector<Double_t> &boost, const StageResult &ipStage,
                           const std::vector<Double_t> &ip, const ChargedFitResult &pmFit,
                           const ChargedCandidate *omegaCandidate = nullptr);
  void addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                 std::map<std::string, std::vector<Int_t>> &intArrays,
                 std::map<std::string, std::vector<Double_t>> &floatArrays, bool savePulls) const override;

  // Optional hook called after each reconstruction phase (2 six-gamma, 3 four-gamma, 4 triangles,
  // 5 omega/neutral fits, 6 signal fit, 7 three-pi0 fit); returning true stops the remaining phases.
  std::function<bool(int)> stopAfterPhase;

  NeutralStageResults stages;
  StageResult fourGammaPulls;
  KLOE::kaonNeutral six, sixFour;
  std::vector<KLOE::neutralParticle> photons, photonsFour;
  TriangleResult triangle, triangleAll, pmTriangle;
  TriangleSixResult triangleSix;
  SignalFitResult signalFit;
  ThreePi0FitResult threePi0Fit;
  AlternativeFit omegaFit, neutralFit;
  std::map<std::string, PhotonPairingResult> pairings;
  StageResult recTimeStage, lorTimeStage, triangleTimeStage, ksCombinedTimeStage, klCombinedTimeStage;
  Double_t recTimeLAB = -999., recTimeCM = -999., lorTimeLAB = -999., lorTimeCM = -999.;
  Double_t triangleTimeLAB = -999., triangleTimeCM = -999.;
  Double_t ksCombinedTimeLAB = -999., ksCombinedTimeCM = -999.;
  Double_t klCombinedTimeLAB = -999., klCombinedTimeCM = -999.;

private:
  bool stop(int phase) const { return stopAfterPhase && stopAfterPhase(phase); }
  AnalysisSegments &_segments;
  KLOE::BaseKinematics &_base;
  const KLOE::DataAccessWrapper &_data;
  KLOE::pm00 &_obj;
  ErrorHandling::ErrorLogs &_logger;
  KLOE::AnalysisConfig::HypothesisModules _modules;
  Int_t _minimumNeutralClusters;
  bool _triangleSixUsesFourTaken;
  KLOE::NeutralReconstruction _neutral;
  std::unique_ptr<KLOE::TrilaterationReconstructionKinFit> _trilateration;
  std::unique_ptr<KLOE::SignalKinFit> _signalFit;
  std::unique_ptr<KLOE::ThreePi0KinFit> _threePi0Fit;
  std::unique_ptr<KLOE::OmegaKinFit> _omegaFit;
  std::unique_ptr<KLOE::NeutralKinFit> _neutralFit;
  std::vector<Double_t> _neutralErrors;
};
