#include "../inc/KsTagSignalPipeline.h"

#include <ConfigManager.h>
#include <cmath>
#include <nlohmann/json.hpp>
#include <stdexcept>

namespace
{
void addStage(std::map<std::string, Int_t> &ints, const std::string &name, const StageResult &stage)
{
  ints[name + "Status"] = static_cast<Int_t>(stage.status);
  ints[name + "Error"] = static_cast<Int_t>(stage.error);
}

struct TimeResult
{
  StageResult stage;
  Double_t lab = -999., cm = -999.;
};

TimeResult calculateTime(KLOE::pm00 &obj, const StageResult &momentumStage,
                         const std::vector<Double_t> &kaon, const StageResult &ipStage,
                         const std::vector<Double_t> &ip)
{
  TimeResult result;
  if (momentumStage.status != StageStatus::PASSED || ipStage.status != StageStatus::PASSED)
    return result;
  if (kaon.size() < 9 || ip.size() < 3)
  {
    result.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
    return result;
  }
  obj.CalculateSingleKaonTime({kaon[0], kaon[1], kaon[2], kaon[3]},
                              {kaon[6], kaon[7], kaon[8]}, ip, result.lab, result.cm);
  result.stage = result.lab == -999. || result.cm == -999.
                     ? StageResult{StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE}
                     : StageResult{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}

void addSide(const KsTagChargedPM::Side &side,
             std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
             std::map<std::string, std::vector<Int_t>> &intArrays,
             std::map<std::string, std::vector<Double_t>> &floatArrays, bool savePulls)
{
  addStage(ints, "KLPMCandidate", side.candidate.stage);
  addStage(ints, "KLPMBoost", side.boostStage);
  addStage(ints, "KLPMIP", side.ipStage);
  addStage(ints, "KLPMQmiss", side.qmissStage);
  addStage(ints, "KLPMFit", side.fit.stage);
  addStage(ints, "KLPMFitPulls", side.fit.pullsStage);
  intArrays["vtakenKLPM"] = side.candidate.indices;
  floats["QmissKLPM"] = side.qmissStage.status == StageStatus::PASSED ? side.qmiss : -999.;
  floats["Chi2PMKLPMKinFit"] = side.fit.stage.status == StageStatus::PASSED ? side.fit.chi2 : -999.;
  floatArrays["KchrecKLPM"] = side.candidate.stage.status == StageStatus::PASSED
      ? side.candidate.kaon : std::vector<Double_t>{};
  floatArrays["trk1KLPM"] = side.candidate.stage.status == StageStatus::PASSED
      ? side.candidate.tracks[0] : std::vector<Double_t>{};
  floatArrays["trk2KLPM"] = side.candidate.stage.status == StageStatus::PASSED
      ? side.candidate.tracks[1] : std::vector<Double_t>{};
  floatArrays["KchboostKLPM"] = side.boost;
  floatArrays["ipKLPM"] = side.ip;
  const bool validFit = side.fit.stage.status == StageStatus::PASSED;
  floatArrays["ParamPMKLPM"] = validFit ? side.fit.parameters : std::vector<Double_t>{};
  floatArrays["ErrorsPMKLPM"] = validFit ? side.fit.errors : std::vector<Double_t>{};
  floatArrays["ParamPMFitKLPM"] = validFit ? side.fit.fittedParameters : std::vector<Double_t>{};
  floatArrays["ErrorsPMFitKLPM"] = validFit ? side.fit.fittedErrors : std::vector<Double_t>{};
  floatArrays["trk1PMFitKLPM"] = validFit ? side.fit.tracks[0] : std::vector<Double_t>{};
  floatArrays["trk2PMFitKLPM"] = validFit ? side.fit.tracks[1] : std::vector<Double_t>{};
  floatArrays["KchrecPMFitKLPM"] = validFit ? side.fit.kaon : std::vector<Double_t>{};
  floatArrays["KchboostPMFitKLPM"] = validFit ? side.fit.boost : std::vector<Double_t>{};
  floatArrays["ipPMFitKLPM"] = validFit ? side.fit.ip : std::vector<Double_t>{};
  floatArrays["phiPMMomFitKLPM"] = validFit ? side.fit.phi : std::vector<Double_t>{};
  floatArrays["pullsPMFitKLPM"] = savePulls && side.fit.pullsStage.status == StageStatus::PASSED
      ? side.fit.pulls : std::vector<Double_t>{};
}
}

KsTagChargedPM::KsTagChargedPM(AnalysisSegments &segments, KLOE::BaseKinematics &base, KLOE::pm00 &obj,
                               ErrorHandling::ErrorLogs &logger,
                               const KLOE::AnalysisConfig::HypothesisModules &modules)
    : _segments(segments), _base(base), _obj(obj), _timesEnabled(modules.kaonProperTimes)
{
  if (!modules.pmKinFit) return;
  const char *fitName = "PM";
  try
  {
    const auto &settings = Utils::properties.at("variables").at("KinFit").at("PM");
    const int freeVars = settings.at("freeVars").get<int>();
    const int fixedVars = settings.at("fixedVars").get<int>();
    const int constraints = settings.at("numOfConstraints").get<int>();
    const int loops = settings.at("loopCount").get<int>();
    const double step = settings.at("chiSqrStep").get<double>();
    if (freeVars + fixedVars != 16 || freeVars <= 0 || fixedVars < 0 ||
        constraints != 2 || loops <= 0 || !std::isfinite(step) || step <= 0.)
      throw std::invalid_argument("Invalid PM fit layout or settings");
    _fit = std::make_unique<KLOE::PMKinFit>(freeVars, fixedVars, constraints, loops, step, logger);
    fitName = "PMDouble";
    const auto &doubleSettings = Utils::properties.at("variables").at("KinFit").at("PMDouble");
    const int doubleFree = doubleSettings.at("freeVars").get<int>();
    const int doubleFixed = doubleSettings.at("fixedVars").get<int>();
    const int doubleConstraints = doubleSettings.at("numOfConstraints").get<int>();
    const int doubleLoops = doubleSettings.at("loopCount").get<int>();
    const double doubleStep = doubleSettings.at("chiSqrStep").get<double>();
    if (doubleFree != 22 || doubleFixed != 0 ||
        doubleConstraints != 6 || doubleLoops <= 0 || !std::isfinite(doubleStep) || doubleStep <= 0.)
      throw std::invalid_argument("Invalid PMDouble fit layout or settings");
    _doubleFit = std::make_unique<KLOE::PMDoubleKinFit>(doubleFree, doubleFixed, doubleConstraints,
                                                        doubleLoops, doubleStep, logger);
  }
  catch (const nlohmann::json::exception &error)
  {
    throw std::invalid_argument(std::string("Invalid ") + fitName + " fit configuration: " + error.what());
  }
}

void KsTagChargedPM::reset()
{
  _side = {};
  _doubleResult = {};
  _preselection = {};
  _recTime = {}; _boostTime = {}; _fitTime = {};
  _doubleKSTime = {}; _doubleKLTime = {};
  _recLab = _recCM = _boostLab = _boostCM = _fitLab = _fitCM = -999.;
  _doubleKSLab = _doubleKSCM = _doubleKLLab = _doubleKLCM = -999.;
}

StageResult KsTagChargedPM::reconstruct(ChargedInputs &inputs, const ChargedCandidate &ks,
                                        const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                                        const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                                        const ChargedFitResult &ksFit, const StageResult &)
{
  _preselection = {_base.chargedVtxList.size() >= 2 ? StageStatus::PASSED : StageStatus::FAILED,
                   _base.chargedVtxList.size() >= 2 ? ErrorHandling::ErrorCodes::NO_ERROR
                                                    : ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS};
  if (_preselection.status != StageStatus::PASSED) return _preselection;

  _side.candidate = _segments.ReconstructKlPm(inputs, ks);
  if (_side.candidate.stage.status != StageStatus::PASSED) return _preselection;
  _side.boostStage = _segments.ChargedBoost(_side.candidate, _side.boost);
  _side.ipStage = _segments.ChargedIP(_side.boostStage, _side.boost, _side.ip);
  _side.qmissStage = _segments.ChargedQmiss(_side.candidate, _side.boostStage, _side.boost, _side.qmiss);
  if (_fit) _side.fit = _segments.FitChargedPM(*_fit, _side.candidate);
  if (_doubleFit) _doubleResult = _segments.FitChargedPMDouble(*_doubleFit, ks, _side.candidate);
  if (_timesEnabled)
  {
    const auto rec = calculateTime(_obj, _side.candidate.stage, _side.candidate.kaon, ksIpStage, ksIp);
    const auto boost = calculateTime(_obj, _side.boostStage, _side.boost, ksIpStage, ksIp);
    const auto fit = calculateTime(_obj, _side.fit.stage, _side.fit.boost, ksFit.stage, ksFit.ip);
    _recTime = rec.stage; _recLab = rec.lab; _recCM = rec.cm;
    _boostTime = boost.stage; _boostLab = boost.lab; _boostCM = boost.cm;
    _fitTime = fit.stage; _fitLab = fit.lab; _fitCM = fit.cm;
    const auto doubleKS = calculateTime(_obj, _doubleResult.stage, _doubleResult.boostKS,
                                        _doubleResult.stage, _doubleResult.ip);
    const auto doubleKL = calculateTime(_obj, _doubleResult.stage, _doubleResult.boostKL,
                                        _doubleResult.stage, _doubleResult.ip);
    _doubleKSTime = doubleKS.stage; _doubleKSLab = doubleKS.lab; _doubleKSCM = doubleKS.cm;
    _doubleKLTime = doubleKL.stage; _doubleKLLab = doubleKL.lab; _doubleKLCM = doubleKL.cm;
  }
  (void)ksBoostStage;
  (void)ksBoost;
  return _preselection;
}

void KsTagChargedPM::addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                               std::map<std::string, std::vector<Int_t>> &intArrays,
                               std::map<std::string, std::vector<Double_t>> &floatArrays,
                               bool savePulls) const
{
  addStage(ints, "KLPMPreselection", _preselection);
  addSide(_side, ints, floats, intArrays, floatArrays, savePulls);
  addStage(ints, "PMDoubleFit", _doubleResult.stage);
  addStage(ints, "PMDoubleFitPulls", _doubleResult.pullsStage);
  floats["Chi2PMDoubleKinFit"] = _doubleResult.stage.status == StageStatus::PASSED ? _doubleResult.chi2 : -999.;
  floatArrays["ParamPMDouble"] = _doubleResult.parameters;
  floatArrays["ErrorsPMDouble"] = _doubleResult.errors;
  floatArrays["ParamPMDoubleFit"] = _doubleResult.fittedParameters;
  floatArrays["ErrorsPMDoubleFit"] = _doubleResult.fittedErrors;
  floatArrays["trk1PMDoubleFitKS"] = _doubleResult.tracksKS[0];
  floatArrays["trk2PMDoubleFitKS"] = _doubleResult.tracksKS[1];
  floatArrays["trk1PMDoubleFitKL"] = _doubleResult.tracksKL[0];
  floatArrays["trk2PMDoubleFitKL"] = _doubleResult.tracksKL[1];
  floatArrays["KchrecPMDoubleFitKS"] = _doubleResult.kaonKS;
  floatArrays["KchboostPMDoubleFitKS"] = _doubleResult.boostKS;
  floatArrays["KchrecPMDoubleFitKL"] = _doubleResult.kaonKL;
  floatArrays["KchboostPMDoubleFitKL"] = _doubleResult.boostKL;
  floatArrays["ipPMDoubleFit"] = _doubleResult.ip;
  floatArrays["phiMomPMDoubleFit"] = _doubleResult.phi;
  floatArrays["pullsPMDoubleFit"] = savePulls ? _doubleResult.pulls : std::vector<Double_t>{};
  addStage(ints, "KSPMDoubleFitTime", _doubleKSTime);
  addStage(ints, "KLPMDoubleFitTime", _doubleKLTime);
  floats["KSPMDoubleFitTimeLAB"] = _doubleKSLab; floats["KSPMDoubleFitTimeCM"] = _doubleKSCM;
  floats["KLPMDoubleFitTimeLAB"] = _doubleKLLab; floats["KLPMDoubleFitTimeCM"] = _doubleKLCM;
  addStage(ints, "KLCandidate", _side.candidate.stage);
  addStage(ints, "KLBoost", _side.boostStage);
  addStage(ints, "KLIP", _side.ipStage);
  addStage(ints, "KLQmiss", _side.qmissStage);
  addStage(ints, "KLPMFit", _side.fit.stage);
  addStage(ints, "KLPMFitPulls", _side.fit.pullsStage);
  intArrays["vtakenKL"] = _side.candidate.indices;
  floats["QmissKL"] = _side.qmissStage.status == StageStatus::PASSED ? _side.qmiss : -999.;
  floats["Chi2PMKLKinFit"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.chi2 : -999.;
  floatArrays["KchrecKL"] = _side.candidate.stage.status == StageStatus::PASSED
      ? _side.candidate.kaon : std::vector<Double_t>{};
  floatArrays["trk1KL"] = _side.candidate.stage.status == StageStatus::PASSED
      ? _side.candidate.tracks[0] : std::vector<Double_t>{};
  floatArrays["trk2KL"] = _side.candidate.stage.status == StageStatus::PASSED
      ? _side.candidate.tracks[1] : std::vector<Double_t>{};
  floatArrays["KchboostKL"] = _side.boost; floatArrays["ipKL"] = _side.ip;
  floatArrays["ParamPMKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.parameters : std::vector<Double_t>{};
  floatArrays["ErrorsPMKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.errors : std::vector<Double_t>{};
  floatArrays["ParamPMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.fittedParameters : std::vector<Double_t>{};
  floatArrays["ErrorsPMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.fittedErrors : std::vector<Double_t>{};
  floatArrays["trk1PMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.tracks[0] : std::vector<Double_t>{};
  floatArrays["trk2PMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.tracks[1] : std::vector<Double_t>{};
  floatArrays["KchrecPMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.kaon : std::vector<Double_t>{};
  floatArrays["KchboostPMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.boost : std::vector<Double_t>{};
  floatArrays["ipPMFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.ip : std::vector<Double_t>{};
  floatArrays["phiPMMomFitKL"] = _side.fit.stage.status == StageStatus::PASSED ? _side.fit.phi : std::vector<Double_t>{};
  floatArrays["pullsPMFitKL"] = savePulls && _side.fit.pullsStage.status == StageStatus::PASSED
      ? _side.fit.pulls : std::vector<Double_t>{};
  addStage(ints, "KLPMRecTime", _recTime);
  addStage(ints, "KLPMBoostTime", _boostTime);
  addStage(ints, "KLPMFitTime", _fitTime);
  floats["KLPMRecTimeLAB"] = _recLab; floats["KLPMRecTimeCM"] = _recCM;
  floats["KLPMBoostTimeLAB"] = _boostLab; floats["KLPMBoostTimeCM"] = _boostCM;
  floats["KLPMFitTimeLAB"] = _fitLab; floats["KLPMFitTimeCM"] = _fitCM;
  addStage(ints, "KLRecTime", _recTime);
  addStage(ints, "KLBoostTime", _boostTime);
  addStage(ints, "KLFitTime", _fitTime);
  floats["KLRecTimeLAB"] = _recLab; floats["KLRecTimeCM"] = _recCM;
  floats["KLBoostTimeLAB"] = _boostLab; floats["KLBoostTimeCM"] = _boostCM;
  floats["KLFitTimeLAB"] = _fitLab; floats["KLFitTimeCM"] = _fitCM;
}
