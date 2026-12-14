#include "../inc/KsTagSignalPipeline.h"

#include <cmath>

namespace
{
void addStage(std::map<std::string, Int_t> &ints, const std::string &name, const StageResult &stage)
{
  ints[name + "Status"] = static_cast<Int_t>(stage.status);
  ints[name + "Error"] = static_cast<Int_t>(stage.error);
}
}

KsTagChargedPMPi0::KsTagChargedPMPi0(AnalysisSegments &segments, KLOE::BaseKinematics &base,
                                     ErrorHandling::ErrorLogs &logger, bool triangleEnabled)
    : _segments(segments), _base(base), _logger(logger), _triangleEnabled(triangleEnabled) {}

void KsTagChargedPMPi0::reset()
{
  _preselection = {}; _momentumStage = {}; _missingStage = {};
  _charged = {}; _triangle = {};
  _kaon.clear(); _missing.clear();
  _missingMass2 = _missingMass = 0.;
}

StageResult KsTagChargedPMPi0::reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                                           const StageResult &ksBoostStage,
                                           const std::vector<Double_t> &ksBoost,
                                           const StageResult &ksIpStage,
                                           const std::vector<Double_t> &ksIp,
                                           const ChargedFitResult &,
                                           const StageResult &neutralClusters)
{
  if (neutralClusters.status == StageStatus::ERROR)
    _preselection = neutralClusters;
  else if (neutralClusters.status == StageStatus::PASSED)
    _preselection = {_base.chargedVtxList.size() >= 2 && _base.neutralCluList.size() >= 2
                         ? StageStatus::PASSED : StageStatus::FAILED,
                     ErrorHandling::ErrorCodes::NO_ERROR};

  if (_base.chargedVtxList.size() >= 2)
  {
    _charged = _segments.ReconstructKlPm(inputs, ks);
    _momentumStage = _segments.ChargedMomentumFromVertex(_charged, _kaon);
    if (_momentumStage.status == StageStatus::PASSED)
    {
      _missing.resize(4);
      for (size_t i = 0; i < 4; ++i)
        _missing[i] = _kaon[i] - _charged.tracks[0][i] - _charged.tracks[1][i];
      _missingMass2 = _missing[3] * _missing[3] - _missing[0] * _missing[0] -
                      _missing[1] * _missing[1] - _missing[2] * _missing[2];
      if (std::isfinite(_missingMass2))
      {
        _missingMass = std::copysign(std::sqrt(std::abs(_missingMass2)), _missingMass2);
        _missingStage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
      }
      else
      {
        _missing.clear();
        _missingStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::NAN_VAL};
        LOG_EVENT(_logger, _missingStage.error, "Non-finite missing mass",
                  ErrorHandling::LogFiles::LogType::ERROR);
      }
    }
  }
  if (_triangleEnabled)
    _triangle = _segments.ReconstructTriangleTwo(neutralClusters, ksBoostStage, ksBoost, ksIpStage, ksIp);
  return _preselection;
}

void KsTagChargedPMPi0::addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                                  std::map<std::string, std::vector<Int_t>> &intArrays,
                                  std::map<std::string, std::vector<Double_t>> &floatArrays, bool) const
{
  addStage(ints, "KLPMpi0Preselection", _preselection);
  addStage(ints, "KLPMpi0Candidate", _charged.stage);
  addStage(ints, "KLPMpi0KaonFlight", _momentumStage);
  addStage(ints, "KLPMpi0Missing", _missingStage);
  addStage(ints, "KLPMpi0Triangle", _triangle.stage);
  intArrays["KLPMpi0ChargedIndices"] = _charged.stage.status == StageStatus::PASSED
                                          ? _charged.indices : std::vector<Int_t>{};
  intArrays["KLPMpi0PhotonIndices"] = _triangle.indices;
  auto &clusterNumbers = intArrays["KLPMpi0PhotonClusterNumbers"];
  clusterNumbers.clear();
  for (const Int_t index : _triangle.indices)
    clusterNumbers.push_back(_base.neutralCluList[index]);
  floatArrays["KLPMpi0Track1"] = _charged.stage.status == StageStatus::PASSED
                                      ? _charged.tracks[0] : std::vector<Double_t>{};
  floatArrays["KLPMpi0Track2"] = _charged.stage.status == StageStatus::PASSED
                                      ? _charged.tracks[1] : std::vector<Double_t>{};
  floatArrays["KLPMpi0ChargedPair"] = _charged.stage.status == StageStatus::PASSED
                                           ? _charged.kaon : std::vector<Double_t>{};
  floatArrays["KLPMpi0KaonFlight"] = _kaon;
  floatArrays["KLPMpi0Missing"] = _missing;
  floatArrays["KLPMpi0TrianglePion"] = _triangle.pion;
  floatArrays["KLPMpi0TrianglePhoton1"] = _triangle.photons[0];
  floatArrays["KLPMpi0TrianglePhoton2"] = _triangle.photons[1];
  floatArrays["KLPMpi0TriangleResiduals"] = _triangle.residuals;
  floats["KLPMpi0MissingMass2"] = _missingStage.status == StageStatus::PASSED ? _missingMass2 : -999.;
  floats["KLPMpi0MissingMass"] = _missingStage.status == StageStatus::PASSED ? _missingMass : -999.;
  floats["KLPMpi0TriangleResidualSum"] = _triangle.stage.status == StageStatus::PASSED
                                               ? _triangle.residualSum : -999.;
  floats["KLPMpi0TriangleVertexSpread"] = _triangle.stage.status == StageStatus::PASSED
                                                ? _triangle.vertexSpread : -999.;
}
