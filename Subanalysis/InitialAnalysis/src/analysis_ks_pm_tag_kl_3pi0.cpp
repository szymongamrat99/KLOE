#include "../inc/KsTagThreePi0.h"
#include "../inc/initialanalysis.hpp"
#include "../inc/KsTagFlow.h"

#include <ConfigManager.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace
{
struct FitSettings
{
  int free, fixed, constraints, loops;
  double step;
};

FitSettings settings(const char *name)
{
  const auto &json = Utils::properties.at("variables").at("KinFit").at(name);
  FitSettings result{json.at("freeVars").get<int>(), json.at("fixedVars").get<int>(),
                     json.at("numOfConstraints").get<int>(), json.at("loopCount").get<int>(),
                     json.at("chiSqrStep").get<double>()};
  if (result.free <= 0 || result.fixed < 0 || result.constraints <= 0 || result.loops <= 0 ||
      !std::isfinite(result.step) || result.step <= 0.)
    throw std::invalid_argument(std::string("Invalid fit settings: ") + name);
  return result;
}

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
}

KsTagThreePi0::KsTagThreePi0(AnalysisSegments &segments, KLOE::BaseKinematics &base,
                             const KLOE::DataAccessWrapper &data, KLOE::pm00 &obj, ErrorHandling::ErrorLogs &logger,
                             const KLOE::AnalysisConfig::HypothesisModules &modules,
                             Int_t minimumNeutralClusters, bool triangleSixUsesFourTaken)
    : _segments(segments), _base(base), _data(data), _obj(obj), _logger(logger), _modules(modules),
      _minimumNeutralClusters(minimumNeutralClusters), _triangleSixUsesFourTaken(triangleSixUsesFourTaken),
      _neutral(logger)
{
  if (_minimumNeutralClusters != 4 && _minimumNeutralClusters != 6)
    throw std::invalid_argument("Neutral preselection must require four or six clusters");
  _neutral.SetNumberOfPhotons(6);
  if (modules.trilaterationKinFit || modules.signalKinFit || modules.omegaKinFit || modules.neuKinFit)
  {
    ConfigManager::getInstance().loadConfig();
    if (ConfigManager::getInstance().getProperty<std::string>("flags.trilaterationReconstructionMode") != "TWO_PI0")
      throw std::invalid_argument("Four-photon trilateration requires TWO_PI0 reconstruction mode");
    const auto fit = settings("Trilateration");
    if (fit.free + fit.fixed != 27 || fit.constraints != 5)
      throw std::invalid_argument("Invalid trilateration fit layout");
    const auto &json = Utils::properties.at("variables").at("KinFit").at("Trilateration");
    _trilateration = std::make_unique<KLOE::TrilaterationReconstructionKinFit>(
        fit.free, fit.fixed, fit.constraints, fit.loops, fit.step,
        json.at("bunchMin").get<int>(), json.at("bunchMax").get<int>(), logger);
  }
  if (modules.omegaKinFit)
  {
    const auto fit = settings("Omega");
    if (fit.free + fit.fixed != 36 || fit.constraints != 8)
      throw std::invalid_argument("Invalid Omega fit layout");
    _omegaFit = std::make_unique<KLOE::OmegaKinFit>(fit.free, fit.fixed, fit.constraints, fit.loops, fit.step, logger);
  }
  if (modules.neuKinFit)
  {
    const auto fit = settings("NEU");
    if (fit.free + fit.fixed != 30 || fit.constraints != 6)
      throw std::invalid_argument("Invalid neutral fit layout");
    _neutralFit = std::make_unique<KLOE::NeutralKinFit>(fit.free, fit.fixed, fit.constraints, fit.loops, fit.step, logger);
  }
  if (modules.signalKinFit)
  {
    const auto fit = settings("Signal");
    _signalFit = std::make_unique<KLOE::SignalKinFit>(fit.free, fit.fixed, fit.constraints, fit.loops, fit.step, logger);
    if (!_signalFit->HasValidLayout()) throw std::invalid_argument("Invalid Signal fit layout");
  }
  if (modules.threePi0KinFit)
  {
    const auto fit = settings("ThreePi0");
    _threePi0Fit = std::make_unique<KLOE::ThreePi0KinFit>(fit.free, fit.fixed, fit.constraints, fit.loops, fit.step, logger);
    if (!_threePi0Fit->HasValidLayout()) throw std::invalid_argument("Invalid ThreePi0 fit layout");
    _neutralErrors = Utils::properties.at("variables").at("KinFit").at("ThreePi0")
                         .at("neutralVertexErrors").get<std::vector<Double_t>>();
    if (_neutralErrors.size() != 3 ||
        std::any_of(_neutralErrors.begin(), _neutralErrors.end(), [](double x) { return !std::isfinite(x) || x <= 0.; }))
      throw std::invalid_argument("ThreePi0 neutral vertex errors must contain three positive finite values");
  }
  reset();
}

void KsTagThreePi0::reset()
{
  stages = {};
  fourGammaPulls = {};
  six = {}; sixFour = {};
  photons.assign(6, KLOE::neutralParticle{});
  photonsFour.assign(6, KLOE::neutralParticle{});
  triangle = {}; triangleAll = {}; triangleSix = {}; pmTriangle = {};
  signalFit = {}; threePi0Fit = {};
  omegaFit = {}; neutralFit = {};
  pairings.clear();
  recTimeStage = {}; lorTimeStage = {}; triangleTimeStage = {};
  ksCombinedTimeStage = {}; klCombinedTimeStage = {};
  recTimeLAB = recTimeCM = lorTimeLAB = lorTimeCM = -999.;
  triangleTimeLAB = triangleTimeCM = ksCombinedTimeLAB = ksCombinedTimeCM = -999.;
  klCombinedTimeLAB = klCombinedTimeCM = -999.;
}

void KsTagThreePi0::reconstruct(const StageResult &clusters)
{
  if (clusters.status != StageStatus::PASSED)
  {
    stages.preselection = clusters;
    return;
  }
  if (_base.neutralCluList.size() < static_cast<size_t>(_minimumNeutralClusters))
  {
    stages.preselection = {StageStatus::FAILED,
                           _minimumNeutralClusters == 4 ? ErrorHandling::ErrorCodes::LESS_THAN_FOUR_NEUTRAL_CLUSTERS
                                                       : ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS};
    return;
  }
  stages.preselection = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  stages.sixGamma = _segments.ReconstructSixGamma(_neutral, six, photons);
  stages.truthSixGamma = _segments.LastNeutralTruthMatch();
}

StageResult KsTagThreePi0::reconstruct(ChargedInputs &, const ChargedCandidate &ks,
                                      const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                                      const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                                      const ChargedFitResult &ksFit, const StageResult &neutralClusters)
{
  ChargedInputs unused;
  return reconstruct(unused, ks, ksBoostStage, ksBoost, ksIpStage, ksIp, ksFit, neutralClusters, ks);
}

StageResult KsTagThreePi0::reconstruct(ChargedInputs &, const ChargedCandidate &ks,
                                      const StageResult &ksBoostStage, const std::vector<Double_t> &ksBoost,
                                      const StageResult &ksIpStage, const std::vector<Double_t> &ksIp,
                                      const ChargedFitResult &ksFit, const StageResult &neutralClusters,
                                      const ChargedCandidate &omegaCandidate)
{
  reconstruct(neutralClusters);
  if (stop(2))
    return stages.preselection;
  if (_modules.kaonProperTimes && stages.sixGamma.status == StageStatus::PASSED)
  {
    const auto rec = calculateTime(_obj, stages.sixGamma, six.total, ksIpStage, ksIp);
    recTimeStage = rec.stage; recTimeLAB = rec.lab; recTimeCM = rec.cm;
    if (ksBoostStage.status == StageStatus::PASSED && six.total.size() >= 9)
    {
      auto lorentzKaon = six.total;
      for (size_t i = 0; i < 4; ++i)
        lorentzKaon[i] = _base.bhabha_mom[i] - ksBoost[i];
      const auto lor = calculateTime(_obj, ksBoostStage, lorentzKaon, ksIpStage, ksIp);
      lorTimeStage = lor.stage; lorTimeLAB = lor.lab; lorTimeCM = lor.cm;
    }
  }
  reconstructCombined(ks, ksBoostStage, ksBoost, ksIpStage, ksIp, ksFit, &omegaCandidate);
  if (_modules.kaonProperTimes)
  {
    const auto triangle = calculateTime(_obj, triangleSix.stage, triangleSix.kaon, ksIpStage, ksIp);
    triangleTimeStage = triangle.stage; triangleTimeLAB = triangle.lab; triangleTimeCM = triangle.cm;
    const auto ksCombined = calculateTime(_obj, threePi0Fit.stage, threePi0Fit.chargedKaonBoost,
                                          threePi0Fit.stage, threePi0Fit.ip);
    ksCombinedTimeStage = ksCombined.stage; ksCombinedTimeLAB = ksCombined.lab; ksCombinedTimeCM = ksCombined.cm;
    const auto klCombined = calculateTime(_obj, threePi0Fit.stage, threePi0Fit.neutralKaon,
                                          threePi0Fit.stage, threePi0Fit.ip);
    klCombinedTimeStage = klCombined.stage; klCombinedTimeLAB = klCombined.lab; klCombinedTimeCM = klCombined.cm;
  }
  return stages.preselection;
}

void KsTagThreePi0::reconstructCombined(const ChargedCandidate &ks, const StageResult &boostStage,
                                        const std::vector<Double_t> &boost, const StageResult &ipStage,
                                        const std::vector<Double_t> &ip, const ChargedFitResult &pmFit,
                                        const ChargedCandidate *omegaCandidate)
{
  if (stages.preselection.status != StageStatus::PASSED) return;
  const auto &omegaCharged = omegaCandidate ? *omegaCandidate : ks;
  if (_trilateration)
  {
    stages.fourGammaFit = _segments.ReconstructFourGamma(*_trilateration);
    stages.truthFourGamma = _segments.LastNeutralTruthMatch();
    if (stages.fourGammaFit.status == StageStatus::PASSED)
    {
      const bool valid = !_base.pullsTriKinFit.empty() &&
          std::all_of(_base.pullsTriKinFit.begin(), _base.pullsTriKinFit.end(),
                      [](double x) { return std::isfinite(x); });
      fourGammaPulls = {valid ? StageStatus::PASSED : StageStatus::ERROR,
                        valid ? ErrorHandling::ErrorCodes::NO_ERROR : ErrorHandling::ErrorCodes::NAN_VAL};
      if (!valid)
        LOG_PHYSICS_ERROR(_logger, fourGammaPulls.error, _base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    stages.sixGammaWithFourTaken = _segments.ReconstructSixGammaWithFourTaken(
        _neutral, stages.fourGammaFit, sixFour, photonsFour);
    stages.truthSixGammaWithFourTaken = _segments.LastNeutralTruthMatch();
  }
  if (stop(3))
    return;
  if (_modules.triangleReconstruction || _modules.signalKinFit || _modules.omegaKinFit || _modules.neuKinFit)
    triangle = _segments.ReconstructTriangle(stages.fourGammaFit, boostStage, boost, ipStage, ip);
  if (pmFit.stage.status == StageStatus::PASSED && (_modules.neuKinFit || _modules.photonPairing))
    pmTriangle = _segments.ReconstructTriangle(stages.fourGammaFit, pmFit.stage, pmFit.boost, pmFit.stage, pmFit.ip);
  if (_modules.triangleReconstruction)
    triangleAll = _segments.ReconstructTriangleAllClusters(stages.preselection, boostStage, boost, ipStage, ip);
  if (_modules.triangleReconstruction || _modules.threePi0KinFit)
  {
    if (_triangleSixUsesFourTaken && stages.sixGammaWithFourTaken.status == StageStatus::PASSED)
    {
      std::vector<Int_t> clusterNumbers;
      for (const auto position : _base.g6takenSixFourTaken)
      {
        if (position < 0 || static_cast<size_t>(position) >= _base.neutralCluList.size())
        {
          triangleSix.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
          LOG_PHYSICS_ERROR(_logger, triangleSix.stage.error, _base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
          break;
        }
        clusterNumbers.push_back(_base.neutralCluList[position]);
      }
      if (triangleSix.stage.status != StageStatus::ERROR)
        triangleSix = _segments.ReconstructTriangleSix(stages.sixGammaWithFourTaken, clusterNumbers,
                                                       boostStage, boost, ipStage, ip);
    }
    else if (!_triangleSixUsesFourTaken)
      triangleSix = _segments.ReconstructTriangleSix(stages.sixGamma, boostStage, boost, ipStage, ip);
  }
  if (stop(4))
    return;

  CombinedFitUncertainties errors;
  errors.tracks[0] = errors.tracks[1] = {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.};
  errors.bhabhaVertex = {std::hypot(_data.GetBxErr(), _data.GetBlumx()), _data.GetByErr(),
                         std::hypot(_data.GetBzErr(), _data.GetBlumz())};
  const auto &c1 = _data.GetVtxCov1();
  const auto &c4 = _data.GetVtxCov4();
  const auto &c6 = _data.GetVtxCov6();
  const auto vertexErrors = [&](const ChargedCandidate &candidate) -> std::vector<Double_t> {
    if (candidate.stage.status != StageStatus::PASSED || candidate.indices.empty() || candidate.indices[0] < 0)
      return {};
    const auto vertex = static_cast<size_t>(candidate.indices[0]);
    if (vertex < c1.size() && vertex < c4.size() && vertex < c6.size() &&
        std::isfinite(c1[vertex]) && std::isfinite(c4[vertex]) && std::isfinite(c6[vertex]) &&
        c1[vertex] > 0. && c4[vertex] > 0. && c6[vertex] > 0.)
      return {std::sqrt(c1[vertex]), std::sqrt(c4[vertex]), std::sqrt(c6[vertex])};
    return {};
  };
  errors.chargedVertex = vertexErrors(ks);
  const auto omegaVertexErrors = vertexErrors(omegaCharged);
  const auto positive = [](const std::vector<Double_t> &values, size_t count) {
    return values.size() >= count && std::all_of(values.begin(), values.begin() + count,
        [](double x) { return std::isfinite(x) && x > 0.; });
  };
  const auto getClusters = [&](const TriangleResult &seed, std::vector<Double_t> (&clusters)[4])
  {
    if (seed.stage.status != StageStatus::PASSED || seed.indices.size() != 4) return false;
    for (size_t i = 0; i < 4; ++i)
    {
      const auto position = seed.indices[i];
      if (position < 0 || static_cast<size_t>(position) >= _base.neutralCluList.size()) return false;
      const auto cluster = _base.neutralCluList[position];
      for (const auto &component : _base.cluster)
      {
        if (cluster <= 0 || static_cast<size_t>(cluster) > component.size() ||
            !std::isfinite(component[cluster - 1])) return false;
        clusters[i].push_back(component[cluster - 1]);
      }
      if (clusters[i][4] <= 0.) return false;
    }
    return true;
  };
  const auto inputsValid = positive(errors.chargedVertex, 3) && positive(errors.bhabhaVertex, 3) &&
                           positive(_base.bhabha_mom_err, 4) && ks.kaon.size() >= 9 &&
                           ks.tracks[0].size() >= 3 && ks.tracks[1].size() >= 3;
  if (_omegaFit && triangle.stage.status == StageStatus::PASSED)
  {
    std::vector<Double_t> clusters[4];
    if (omegaCharged.stage.status != StageStatus::PASSED || !positive(omegaVertexErrors, 3) ||
        !positive(errors.bhabhaVertex, 3) || !positive(_base.bhabha_mom_err, 4) ||
        omegaCharged.kaon.size() < 9 || omegaCharged.tracks[0].size() < 3 ||
        omegaCharged.tracks[1].size() < 3 || !getClusters(triangle, clusters))
      omegaFit.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
    else
    {
      const std::vector<Double_t> tracks[2] = {omegaCharged.tracks[0], omegaCharged.tracks[1]};
      const std::vector<Double_t> vertexPosition(omegaCharged.kaon.begin() + 6, omegaCharged.kaon.begin() + 9);
      _omegaFit->SetParameters(tracks, errors.tracks, clusters, _base.bhabha_mom, _base.bhabha_mom_err,
                               vertexPosition, omegaVertexErrors, _base.bhabha_vtx, errors.bhabhaVertex);
      const auto error = _omegaFit->Reconstruct();
      omegaFit.stage = {error == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR, error};
      if (omegaFit.stage.status == StageStatus::PASSED)
        _omegaFit->GetResults(omegaFit.parameters, omegaFit.errors, omegaFit.fittedParameters, omegaFit.fittedErrors,
                              omegaFit.tracks, omegaFit.ip, omegaFit.photons, omegaFit.particle, omegaFit.pions,
                              omegaFit.phi, omegaFit.chi2, omegaFit.pulls);
    }
  }
  const auto &neutralSeed = pmTriangle.stage.status == StageStatus::PASSED ? pmTriangle : triangle;
  if (_neutralFit && neutralSeed.stage.status == StageStatus::PASSED)
  {
    std::vector<Double_t> clusters[4];
    if (!inputsValid || !getClusters(neutralSeed, clusters))
      neutralFit.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
    else
    {
      const std::vector<Double_t> vertexPosition(neutralSeed.kaon.begin() + 6, neutralSeed.kaon.begin() + 9);
      _neutralFit->SetParameters(clusters, _base.bhabha_mom, _base.bhabha_mom_err, vertexPosition,
                                 {0.523, 0.520, 1.334}, _base.bhabha_vtx, errors.bhabhaVertex);
      const auto error = _neutralFit->Reconstruct();
      neutralFit.stage = {error == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR, error};
      if (neutralFit.stage.status == StageStatus::PASSED)
        _neutralFit->GetResults(neutralFit.parameters, neutralFit.errors, neutralFit.fittedParameters, neutralFit.fittedErrors,
                                neutralFit.ip, neutralFit.photons, neutralFit.particle, neutralFit.particleLorentz,
                                neutralFit.phi, neutralFit.chi2, neutralFit.pulls);
    }
  }
  const auto checkAlternative = [](AlternativeFit &fit, bool omega)
  {
    if (fit.stage.status != StageStatus::PASSED) return;
    const auto finite = [](const auto &v) {
      return !v.empty() && std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
    };
    if (!std::isfinite(fit.chi2) || !finite(fit.parameters) || !finite(fit.errors) || !finite(fit.fittedParameters) ||
        !finite(fit.fittedErrors) || !finite(fit.ip) || !finite(fit.particle) || !finite(fit.phi) ||
        (omega && (std::any_of(std::begin(fit.tracks), std::end(fit.tracks), [&](const auto &v) { return !finite(v); }) ||
                   std::any_of(std::begin(fit.pions), std::end(fit.pions), [&](const auto &v) { return !finite(v); }))) ||
        (!omega && !finite(fit.particleLorentz)) ||
        std::any_of(std::begin(fit.photons), std::end(fit.photons), [&](const auto &p) { return !finite(p); }))
    {
      fit = {};
      fit.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::NAN_VAL};
      return;
    }
    if (!finite(fit.pulls))
    {
      fit.pulls.clear();
      fit.pullsStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::NAN_VAL};
    }
    else fit.pullsStage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  };
  checkAlternative(omegaFit, true);
  checkAlternative(neutralFit, false);
  for (auto *fit : {&omegaFit, &neutralFit})
  {
    if (fit->stage.status == StageStatus::ERROR)
      LOG_PHYSICS_ERROR(_logger, fit->stage.error, _base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    if (fit->pullsStage.status == StageStatus::ERROR)
      LOG_PHYSICS_ERROR(_logger, fit->pullsStage.error, _base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
  }
  if (stop(5))
    return;
  if (_signalFit)
  {
    errors.neutralVertex = {0.523, 0.520, 1.334};
    signalFit = _segments.FitSignal(*_signalFit, ks, triangle, errors);
  }
  if (stop(6))
    return;
  if (_threePi0Fit)
  {
    errors.neutralVertex = _neutralErrors;
    threePi0Fit = _segments.FitThreePi0(*_threePi0Fit, ks, triangleSix, errors);
  }
  if (stop(7))
    return;
  if (!_modules.photonPairing) return;
  const auto pair = [&](const std::string &name, const StageResult &stage,
                        const std::vector<std::vector<Double_t>> &momenta, bool omega)
  {
    pairings[name + "Pi0"] = _segments.PairPhotonsToPi0(stage, momenta);
    if (omega)
      pairings[name + "Omega"] = _segments.PairPhotonsToOmega(stage, momenta, omegaCharged.stage,
                                                              {omegaCharged.tracks[0], omegaCharged.tracks[1]});
  };
  std::vector<std::vector<Double_t>> momenta, momentaFour;
  for (const auto &photon : photons) momenta.push_back(photon.fourMom);
  for (const auto &photon : photonsFour) momentaFour.push_back(photon.fourMom);
  pair("pairSix", stages.sixGamma, momenta, false);
  pair("pairSixFourTaken", stages.sixGammaWithFourTaken, momentaFour, false);
  pair("pairTriFit", stages.fourGammaFit, {_base.gammaMomTriKinFit1, _base.gammaMomTriKinFit2,
       _base.gammaMomTriKinFit3, _base.gammaMomTriKinFit4}, true);
  pair("pairTriangle", triangle.stage, {triangle.photons[0], triangle.photons[1], triangle.photons[2], triangle.photons[3]}, true);
  pair("pairTriangleAll", triangleAll.stage, {triangleAll.photons[0], triangleAll.photons[1], triangleAll.photons[2], triangleAll.photons[3]}, true);
  pair("pairTriangleSix", triangleSix.stage, {triangleSix.photons[0], triangleSix.photons[1], triangleSix.photons[2],
       triangleSix.photons[3], triangleSix.photons[4], triangleSix.photons[5]}, false);
  pair("pairPMFit", pmTriangle.stage, {pmTriangle.photons[0], pmTriangle.photons[1], pmTriangle.photons[2], pmTriangle.photons[3]}, true);
  pair("pairNeutralFit", neutralFit.stage, {neutralFit.photons[0], neutralFit.photons[1], neutralFit.photons[2], neutralFit.photons[3]}, true);
  pair("pairOmegaFit", omegaFit.stage, {omegaFit.photons[0], omegaFit.photons[1], omegaFit.photons[2], omegaFit.photons[3]}, false);
  pairings["pairOmegaFitOmega"] = _segments.PairPhotonsToOmega(
      omegaFit.stage, {omegaFit.photons[0], omegaFit.photons[1], omegaFit.photons[2], omegaFit.photons[3]},
      omegaFit.stage, {omegaFit.tracks[0], omegaFit.tracks[1]});
  pair("pairSignalFit", signalFit.stage, {signalFit.photons[0], signalFit.photons[1], signalFit.photons[2], signalFit.photons[3]}, true);
  pairings["pairSignalFitOmega"] = _segments.PairPhotonsToOmega(
      signalFit.stage, {signalFit.photons[0], signalFit.photons[1], signalFit.photons[2], signalFit.photons[3]},
      signalFit.stage, {signalFit.tracks[0], signalFit.tracks[1]});
  pair("pairThreePi0Fit", threePi0Fit.stage, {threePi0Fit.photons[0], threePi0Fit.photons[1], threePi0Fit.photons[2],
       threePi0Fit.photons[3], threePi0Fit.photons[4], threePi0Fit.photons[5]}, false);
}

void KsTagThreePi0::addOutput(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
                              std::map<std::string, std::vector<Int_t>> &intArrays,
                              std::map<std::string, std::vector<Double_t>> &floatArrays, bool savePulls) const
{
  addStage(ints, "KL3Pi0Preselection", stages.preselection);
  addStage(ints, "KL3Pi0RecTime", recTimeStage);
  addStage(ints, "KL3Pi0LorTime", lorTimeStage);
  addStage(ints, "KL3Pi0TriangleTime", triangleTimeStage);
  addStage(ints, "KSCombinedFitTime", ksCombinedTimeStage);
  addStage(ints, "KLCombinedFitTime", klCombinedTimeStage);
  floats["KL3Pi0RecTimeLAB"] = recTimeLAB; floats["KL3Pi0RecTimeCM"] = recTimeCM;
  floats["KL3Pi0LorTimeLAB"] = lorTimeLAB; floats["KL3Pi0LorTimeCM"] = lorTimeCM;
  floats["KL3Pi0TriangleTimeLAB"] = triangleTimeLAB; floats["KL3Pi0TriangleTimeCM"] = triangleTimeCM;
  floats["KSCombinedFitTimeLAB"] = ksCombinedTimeLAB; floats["KSCombinedFitTimeCM"] = ksCombinedTimeCM;
  floats["KLCombinedFitTimeLAB"] = klCombinedTimeLAB; floats["KLCombinedFitTimeCM"] = klCombinedTimeCM;
  addStage(ints, "neutralPreselection", stages.preselection);
  addStage(ints, "neutralSixGamma", stages.sixGamma);
  addStage(ints, "neutralFourGammaFit", stages.fourGammaFit);
  addStage(ints, "neutralFourGammaFitPulls", fourGammaPulls);
  addStage(ints, "neutralSixGammaWithFourTaken", stages.sixGammaWithFourTaken);
  addStage(ints, "neutralSixGammaTruthMatch", stages.truthSixGamma);
  addStage(ints, "neutralFourGammaTruthMatch", stages.truthFourGamma);
  addStage(ints, "neutralSixFourTakenTruthMatch", stages.truthSixGammaWithFourTaken);
  intArrays["goodClustersSix"] = stages.truthSixGamma.status == StageStatus::PASSED ? _base.goodClustersSix : std::vector<Int_t>{};
  intArrays["goodClustersTriKinFit"] = stages.truthFourGamma.status == StageStatus::PASSED ? _base.goodClustersTriKinFit : std::vector<Int_t>{};
  intArrays["goodClustersSixFourTaken"] = stages.truthSixGammaWithFourTaken.status == StageStatus::PASSED ? _base.goodClustersSixFourTaken : std::vector<Int_t>{};
  floats["bestErrorSixGamma"] = stages.sixGamma.status == StageStatus::PASSED ? _base.bestError : -999.;
  floats["bestErrorSixFourTaken"] = stages.sixGammaWithFourTaken.status == StageStatus::PASSED ? _base.bestErrorFourTaken : -999.;
  floatArrays["KnerecSix"] = stages.sixGamma.status == StageStatus::PASSED ? six.total : std::vector<Double_t>{};
  floatArrays["KnerecSixFourTaken"] = stages.sixGammaWithFourTaken.status == StageStatus::PASSED ? sixFour.total : std::vector<Double_t>{};
  intArrays["g6takenSix"] = stages.sixGamma.status == StageStatus::PASSED ? _base.g6takenSix : std::vector<Int_t>{};
  intArrays["g6takenSixFourTaken"] = stages.sixGammaWithFourTaken.status == StageStatus::PASSED ? _base.g6takenSixFourTaken : std::vector<Int_t>{};
  intArrays["g4takenTriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.g4takenTriKinFit : std::vector<Int_t>{};
  floatArrays["KnerecTriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.KnetriKinFit : std::vector<Double_t>{};
  floats["Chi2TriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.Chi2TriKinFit : -999.;
  ints["bunchnumTriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.bunchnum : -1;
  floatArrays["ipTriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.ipTriKinFit : std::vector<Double_t>{};
  floatArrays["neutralVertexTriKinFit"] = stages.fourGammaFit.status == StageStatus::PASSED ? _base.neuVtxTriKinFit : std::vector<Double_t>{};
  floatArrays["pullsTriKinFit"] = savePulls && fourGammaPulls.status == StageStatus::PASSED ? _base.pullsTriKinFit : std::vector<Double_t>{};
  const std::vector<Double_t> *fourPhotons[] = {&_base.gammaMomTriKinFit1, &_base.gammaMomTriKinFit2,
                                                &_base.gammaMomTriKinFit3, &_base.gammaMomTriKinFit4};
  for (size_t i = 0; i < 4; ++i)
    floatArrays["photonTriKinFit" + std::to_string(i + 1)] =
        stages.fourGammaFit.status == StageStatus::PASSED ? *fourPhotons[i] : std::vector<Double_t>{};
  for (size_t i = 0; i < 6; ++i)
  {
    floatArrays["photonSix" + std::to_string(i + 1)] =
        stages.sixGamma.status == StageStatus::PASSED ? photons[i].total : std::vector<Double_t>{};
    floatArrays["photonSixFourTaken" + std::to_string(i + 1)] =
        stages.sixGammaWithFourTaken.status == StageStatus::PASSED ? photonsFour[i].total : std::vector<Double_t>{};
  }

  const auto addTriangle = [&](const std::string &name, const auto &result)
  {
    addStage(ints, name, result.stage);
    intArrays[name + "Indices"] = result.indices;
    floatArrays[name + "Kaon"] = result.stage.status == StageStatus::PASSED ? result.kaon : std::vector<Double_t>{};
    floatArrays[name + "Residuals"] = result.residuals;
    floats[name + "ResidualSum"] = result.stage.status == StageStatus::PASSED ? result.residualSum : -999.;
    size_t i = 0;
    for (const auto &photon : result.photons)
      floatArrays[name + "Photon" + std::to_string(++i)] = result.stage.status == StageStatus::PASSED ? photon : std::vector<Double_t>{};
  };
  addTriangle("triangleSelected", triangle);
  addTriangle("triangleAll", triangleAll);
  addTriangle("triangleSix", triangleSix);
  addTriangle("trianglePMFit", pmTriangle);
  floats["triangleSixVertexSpread"] = triangleSix.stage.status == StageStatus::PASSED ? triangleSix.vertexSpread : -999.;
  const auto addFit = [&](const std::string &name, const auto &result)
  {
    const bool valid = result.stage.status == StageStatus::PASSED;
    addStage(ints, name, result.stage);
    addStage(ints, name + "Pulls", result.pullsStage);
    floats[name + "Chi2"] = valid ? result.chi2 : -999.;
    floatArrays[name + "Parameters"] = valid ? result.parameters : std::vector<Double_t>{};
    floatArrays[name + "Errors"] = valid ? result.errors : std::vector<Double_t>{};
    floatArrays[name + "FittedParameters"] = valid ? result.fittedParameters : std::vector<Double_t>{};
    floatArrays[name + "FittedErrors"] = valid ? result.fittedErrors : std::vector<Double_t>{};
    floatArrays[name + "Pulls"] = savePulls && result.pullsStage.status == StageStatus::PASSED ? result.pulls : std::vector<Double_t>{};
    floatArrays[name + "ChargedKaon"] = valid ? result.chargedKaon : std::vector<Double_t>{};
    floatArrays[name + "ChargedKaonBoost"] = valid ? result.chargedKaonBoost : std::vector<Double_t>{};
    floatArrays[name + "NeutralKaon"] = valid ? result.neutralKaon : std::vector<Double_t>{};
    floatArrays[name + "NeutralKaonLorentz"] = valid ? result.neutralKaonLorentz : std::vector<Double_t>{};
    floatArrays[name + "IP"] = valid ? result.ip : std::vector<Double_t>{};
    for (size_t i = 0; i < 2; ++i)
      floatArrays[name + "Track" + std::to_string(i + 1)] = valid ? result.tracks[i] : std::vector<Double_t>{};
    size_t i = 0;
    for (const auto &photon : result.photons)
      floatArrays[name + "Photon" + std::to_string(++i)] = valid ? photon : std::vector<Double_t>{};
  };
  addFit("signalFit", signalFit);
  addFit("threePi0Fit", threePi0Fit);
  const auto addAlternative = [&](const std::string &name, const AlternativeFit &result)
  {
    const bool valid = result.stage.status == StageStatus::PASSED;
    addStage(ints, name, result.stage);
    addStage(ints, name + "Pulls", result.pullsStage);
    floats[name + "Chi2"] = valid ? result.chi2 : -999.;
    floatArrays[name + "Parameters"] = valid ? result.parameters : std::vector<Double_t>{};
    floatArrays[name + "Errors"] = valid ? result.errors : std::vector<Double_t>{};
    floatArrays[name + "FittedParameters"] = valid ? result.fittedParameters : std::vector<Double_t>{};
    floatArrays[name + "FittedErrors"] = valid ? result.fittedErrors : std::vector<Double_t>{};
    floatArrays[name + "Pulls"] = savePulls && result.pullsStage.status == StageStatus::PASSED ? result.pulls : std::vector<Double_t>{};
    floatArrays[name + "Particle"] = valid ? result.particle : std::vector<Double_t>{};
    floatArrays[name + "ParticleLorentz"] = valid ? result.particleLorentz : std::vector<Double_t>{};
    floatArrays[name + "Phi"] = valid ? result.phi : std::vector<Double_t>{};
    floatArrays[name + "IP"] = valid ? result.ip : std::vector<Double_t>{};
    for (size_t i = 0; i < 2; ++i)
    {
      floatArrays[name + "Track" + std::to_string(i + 1)] = valid ? result.tracks[i] : std::vector<Double_t>{};
      floatArrays[name + "Pion" + std::to_string(i + 1)] = valid ? result.pions[i] : std::vector<Double_t>{};
    }
    for (size_t i = 0; i < 4; ++i)
      floatArrays[name + "Photon" + std::to_string(i + 1)] = valid ? result.photons[i] : std::vector<Double_t>{};
  };
  addAlternative("omegaFit", omegaFit);
  addAlternative("neutralFit", neutralFit);
  for (const auto &name : {"pairSixPi0", "pairSixFourTakenPi0", "pairTriFitPi0", "pairTriFitOmega",
                           "pairTrianglePi0", "pairTriangleOmega", "pairTriangleAllPi0", "pairTriangleAllOmega",
                           "pairTriangleSixPi0", "pairPMFitPi0", "pairPMFitOmega", "pairNeutralFitPi0",
                           "pairNeutralFitOmega", "pairOmegaFitPi0", "pairOmegaFitOmega",
                           "pairSignalFitPi0", "pairSignalFitOmega", "pairThreePi0FitPi0"})
  {
    const auto it = pairings.find(name);
    const PhotonPairingResult empty;
    const auto &pairing = it == pairings.end() ? empty : it->second;
    addStage(ints, name, pairing.stage);
    ints[std::string(name) + "OmegaPionIndex"] = pairing.omegaPionIndex;
    floats[std::string(name) + "Score"] = pairing.stage.status == StageStatus::PASSED ? pairing.score : -999.;
    intArrays[std::string(name) + "Indices"] = pairing.indices;
    floatArrays[std::string(name) + "Omega"] = pairing.omegaPionIndex >= 0 ? pairing.omega.total : std::vector<Double_t>{};
    for (size_t i = 0; i < 3; ++i)
      floatArrays[std::string(name) + "Pion" + std::to_string(i + 1)] =
          i < pairing.pions.size() ? pairing.pions[i].total : std::vector<Double_t>{};
  }
}

int InitialAnalysis_ks_pm_tag_kl_3pi0(TChain &chain, Controls::FileType &fileTypeOpt,
                                      ErrorHandling::ErrorLogs &logger, KLOE::pm00 &obj,
                                      bool singleFile, Int_t jobNumber)
{
  return InitialAnalysis_ks_pm_tag(chain, fileTypeOpt, logger, obj, singleFile, jobNumber);
}
