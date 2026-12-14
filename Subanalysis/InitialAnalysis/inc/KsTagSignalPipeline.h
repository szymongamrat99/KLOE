#pragma once

#include "AnalysisSegments.h"
#include <AnalysisManager.h>
#include <pmKinFit.h>
#include <memory>

class KsTagSignalPipeline
{
public:
  virtual ~KsTagSignalPipeline() = default;
  virtual const char *name() const = 0;
  virtual void reset() = 0;
  virtual StageResult reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                                  const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                                  const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                                  const ChargedFitResult &ksFit, const StageResult &neutralClusters) = 0;
  virtual StageResult preselection() const = 0;
  virtual StageResult candidate() const = 0;
  virtual void addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                         std::map<std::string, std::vector<Int_t>> &intArrays,
                         std::map<std::string, std::vector<Double_t>> &floatArrays,
                         bool savePulls) const = 0;
};

class KsTagChargedPM final : public KsTagSignalPipeline
{
public:
  struct Side
  {
    ChargedCandidate candidate;
    StageResult boostStage, ipStage, qmissStage;
    ChargedFitResult fit;
    std::vector<Double_t> boost, ip;
    Double_t qmiss = 0.;
  };

  KsTagChargedPM(AnalysisSegments &segments, KLOE::BaseKinematics &base, KLOE::pm00 &obj,
                 ErrorHandling::ErrorLogs &logger, const KLOE::AnalysisConfig::HypothesisModules &modules);
  const char *name() const override { return "KLPM"; }
  void reset() override;
  StageResult reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                          const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                          const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                          const ChargedFitResult &ksFit, const StageResult &neutralClusters) override;
  StageResult preselection() const override { return _preselection; }
  StageResult candidate() const override { return _side.candidate.stage; }
  void addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                 std::map<std::string, std::vector<Int_t>> &intArrays,
                 std::map<std::string, std::vector<Double_t>> &floatArrays,
                 bool savePulls) const override;

private:
  AnalysisSegments &_segments;
  KLOE::BaseKinematics &_base;
  KLOE::pm00 &_obj;
  bool _timesEnabled;
  std::unique_ptr<KLOE::PMKinFit> _fit;
  std::unique_ptr<KLOE::PMDoubleKinFit> _doubleFit;
  Side _side;
  ChargedDoubleFitResult _doubleResult;
  StageResult _preselection, _recTime, _boostTime, _fitTime;
  StageResult _doubleKSTime, _doubleKLTime;
  Double_t _recLab = -999., _recCM = -999., _boostLab = -999., _boostCM = -999.;
  Double_t _fitLab = -999., _fitCM = -999.;
  Double_t _doubleKSLab = -999., _doubleKSCM = -999., _doubleKLLab = -999., _doubleKLCM = -999.;
};

class KsTagChargedPMPi0 final : public KsTagSignalPipeline
{
public:
  KsTagChargedPMPi0(AnalysisSegments &segments, KLOE::BaseKinematics &base,
                    ErrorHandling::ErrorLogs &logger, bool triangleEnabled);
  const char *name() const override { return "KLPMPi0"; }
  void reset() override;
  StageResult reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                          const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                          const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                          const ChargedFitResult &ksFit, const StageResult &neutralClusters) override;
  StageResult preselection() const override { return _preselection; }
  StageResult candidate() const override { return _charged.stage; }
  void addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                 std::map<std::string, std::vector<Int_t>> &intArrays,
                 std::map<std::string, std::vector<Double_t>> &floatArrays,
                 bool savePulls) const override;

private:
  AnalysisSegments &_segments;
  KLOE::BaseKinematics &_base;
  ErrorHandling::ErrorLogs &_logger;
  bool _triangleEnabled;
  StageResult _preselection, _momentumStage, _missingStage;
  ChargedCandidate _charged;
  TriangleTwoResult _triangle;
  std::vector<Double_t> _kaon, _missing;
  Double_t _missingMass2 = 0., _missingMass = 0.;
};
