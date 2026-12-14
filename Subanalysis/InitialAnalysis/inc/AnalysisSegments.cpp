#include "AnalysisSegments.h"
#include "../../Neutrec/inc/trilateration.hpp"
#include <neu_triangle.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <TDecompChol.h>

namespace
{
StageResult chargedError(ErrorHandling::ErrorLogs &logger, ErrorHandling::ErrorCodes error, const char *message)
{
  LOG_EVENT(logger, error, message, ErrorHandling::LogFiles::LogType::ERROR);
  return {StageStatus::ERROR, error};
}

bool finitePrefix(const std::vector<Double_t> &values, size_t count)
{
  return values.size() >= count &&
         std::all_of(values.begin(), values.begin() + count, [](Double_t x) { return std::isfinite(x); });
}

StageResult candidateResult(ErrorHandling::ErrorLogs &logger, ErrorHandling::ErrorCodes error,
                            const ChargedCandidate &candidate)
{
  if (error == ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS)
    return {StageStatus::FAILED, error};
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return chargedError(logger, error, "Charged candidate reconstruction failed");
  if (!finitePrefix(candidate.kaon, 9) || !finitePrefix(candidate.tracks[0], 4) ||
      !finitePrefix(candidate.tracks[1], 4))
    return chargedError(logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite charged candidate");
  return {StageStatus::PASSED, error};
}
}

AnalysisSegments::AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess,
                                   KLOE::BaseKinematics &baseKin,
                                   KLOE::pm00 &obj,
                                   ErrorHandling::ErrorLogs &logger,
                                   Bool_t mcTruthMatchingEnabled)
    : _dataAccess(dataAccess), _baseKin(baseKin), _obj(obj), _logger(logger),
      _mcTruthMatchingEnabled(mcTruthMatchingEnabled) {}

// MC Truth classification of events
void AnalysisSegments::MCTruthClassification()
{
  _genVarClassifier.classifyChannel(_logger,
                                    _dataAccess.GetNTMC(),
                                    _dataAccess.GetNVtxMC(),
                                    _dataAccess.GetPidMC().data(),
                                    _dataAccess.GetVtxMC().data(),
                                    _dataAccess.GetMother().data(),
                                    _dataAccess.GetKine().data(),
                                    _dataAccess.GetKinMom().data(),
                                    _baseKin.mcflag,
                                    _baseKin.mctruth,
                                    _baseKin.semileptonic_flag,
                                    _baseKin.other_flag,
                                    _baseKin.isr_flag,
                                    _baseKin.has_pm,
                                    _baseKin.has_ks_00,
                                    _baseKin.has_kl_00,
                                    _baseKin.has_000,
                                    _baseKin.has_semileptonic,
                                    _baseKin.has_ks_pm,
                                    _baseKin.has_kl_pm,
                                    _baseKin.has_pm0);
}

ErrorHandling::ErrorCodes AnalysisSegments::GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC, Int_t nPhotons,
                                                                    RegenerationTruth &regeneration,
                                                                    std::vector<std::vector<Double_t>> *generatedPhotons)
{
  // Temporary objects
  std::vector<std::vector<Double_t>>
      trkMC,
      pgammaMC,
      clusterMC;

  regeneration = RegenerationTruth{};
  if (_baseKin.mctruth == 2)
  {
    _baseKin.trk1MC.assign(4, 0.);
    _baseKin.trk2MC.assign(4, 0.);
    _baseKin.Kchmc.assign(9, 0.);
    _baseKin.Knemc.assign(9, 0.);
    _baseKin.ipmc.assign(3, 0.);
  }
  if (_baseKin.mctruth == 2 &&
      (_baseKin.ntmc < 0 || _baseKin.nvtxmc < 0 ||
       _dataAccess.GetKine().size() < static_cast<size_t>(_baseKin.ntmc) ||
       _dataAccess.GetKinMom().size() < static_cast<size_t>(_baseKin.nvtxmc) ||
       _baseKin.pidmc.size() < static_cast<size_t>(_baseKin.ntmc) ||
       _baseKin.vtxmc.size() < static_cast<size_t>(_baseKin.ntmc) ||
       _baseKin.pxmc.size() < static_cast<size_t>(_baseKin.ntmc) ||
       _baseKin.pymc.size() < static_cast<size_t>(_baseKin.ntmc) ||
       _baseKin.pzmc.size() < static_cast<size_t>(_baseKin.ntmc) ||
       _baseKin.mother.size() < static_cast<size_t>(_baseKin.nvtxmc) ||
       _baseKin.xvmc.size() < static_cast<size_t>(_baseKin.nvtxmc) ||
       _baseKin.yvmc.size() < static_cast<size_t>(_baseKin.nvtxmc) ||
       _baseKin.zvmc.size() < static_cast<size_t>(_baseKin.nvtxmc)))
  {
    regeneration.status = 3;
    return ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH;
  }

  const auto error = _genVarClassifier.genVars(_baseKin.ntmc,
                            _baseKin.nvtxmc,
                            _baseKin.nclu,
                            _baseKin.pidmc.data(),
                            _baseKin.vtxmc.data(),
                            _baseKin.mother.data(),
                            _baseKin.xvmc.data(),
                            _baseKin.yvmc.data(),
                            _baseKin.zvmc.data(),
                            _baseKin.pxmc.data(),
                            _baseKin.pymc.data(),
                            _baseKin.pzmc.data(),
                            _baseKin.mcflag,
                            _baseKin.mctruth,
                            _baseKin.ipmc,
                            _baseKin.Knemc,
                            _baseKin.Kchmc,
                            trkMC,
                            nPhotons,
                            pgammaMC,
                            _baseKin.CurvMC,
                            _baseKin.PhivMC,
                            _baseKin.CotvMC,
                            _baseKin.goodClusIndex,
                            clusterMC,
                            _baseKin.muonAlertPlus,
                            _baseKin.muonAlertMinus,
                            _dataAccess.GetKine().data(),
                            _dataAccess.GetKinMom().data(),
                            regeneration);

  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return error;

  if (generatedPhotons)
    *generatedPhotons = pgammaMC;
  std::vector<Double_t> kaonChMom = {_baseKin.Kchmc[0], _baseKin.Kchmc[1], _baseKin.Kchmc[2], _baseKin.Kchmc[3]},
                        kaonChPos = {_baseKin.Kchmc[6], _baseKin.Kchmc[7], _baseKin.Kchmc[8]},
                        kaonNeMom = {_baseKin.Knemc[0], _baseKin.Knemc[1], _baseKin.Knemc[2], _baseKin.Knemc[3]},
                        kaonNePos = {_baseKin.Knemc[6], _baseKin.Knemc[7], _baseKin.Knemc[8]},
                        ipPos = {_baseKin.ipmc[0], _baseKin.ipmc[1], _baseKin.ipmc[2]};

  kaonTimesMC = _obj.CalculateKaonProperTimes(kaonChMom, kaonChPos, kaonNeMom, kaonNePos, ipPos);

  if (_baseKin.mctruth == 1 || _baseKin.mctruth == 2 || _baseKin.mctruth == 4)
  {
    if (trkMC.size() < 2 || trkMC[0].size() < 4 || trkMC[1].size() < 4)
      return ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH;

    _baseKin.trk1MC[0] = trkMC[0][0];
    _baseKin.trk1MC[1] = trkMC[0][1];
    _baseKin.trk1MC[2] = trkMC[0][2];
    _baseKin.trk1MC[3] = trkMC[0][3];

    _baseKin.trk2MC[0] = trkMC[1][0];
    _baseKin.trk2MC[1] = trkMC[1][1];
    _baseKin.trk2MC[2] = trkMC[1][2];
    _baseKin.trk2MC[3] = trkMC[1][3];
  }

  if (_baseKin.mctruth == 7)
  {
    Int_t ksTrackIndex = 0;
    Int_t klTrackIndex = 0;
    for (const auto &mcTrack : trkMC)
    {
      if (mcTrack[4] == 10 && klTrackIndex < 2)
      {
        _baseKin.trkKLmc[klTrackIndex].assign(mcTrack.begin(), mcTrack.begin() + 4);
        ++klTrackIndex;
      }
      else if (mcTrack[4] == 16 && ksTrackIndex < 2)
      {
        _baseKin.trkKSmc[ksTrackIndex].assign(mcTrack.begin(), mcTrack.begin() + 4);
        ++ksTrackIndex;
      }
    }
  }
  return ErrorHandling::ErrorCodes::NO_ERROR;
}

// Neutral part preselection checks
StageResult AnalysisSegments::CollectNeutralClusters(Double_t minEnergy)
{
  if (!std::isfinite(minEnergy) || minEnergy < 0)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};

  const Int_t nclu = _dataAccess.GetNClu();
  const Int_t ntcl = _dataAccess.GetNTCl();
  if (nclu < 0 || ntcl < 0)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Negative neutral event counts");
  const auto &associations = _dataAccess.GetAssCl();
  const auto &energies = _dataAccess.GetEneCl();
  if (associations.size() < static_cast<size_t>(ntcl) || energies.size() < static_cast<size_t>(nclu))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete neutral event arrays");
  if (!std::all_of(energies.begin(), energies.begin() + nclu,
                   [](Float_t value) { return std::isfinite(value); }))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite cluster energy");

  const auto error = _genVarClassifier.FindNeutralCluster(nclu,
                                                    ntcl,
                                                    associations.data(),
                                                    energies.data(),
                                                    0,
                                                    minEnergy,
                                                    _logger,
                                                    _baseKin.neutralCluList);

  return {error == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR, error};
}

StageResult AnalysisSegments::NeutralPartPreselectionChecks(Int_t nPhotons, Double_t minEnergy)
{
  if (nPhotons <= 0)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER};
  const auto collection = CollectNeutralClusters(minEnergy);
  if (collection.status != StageStatus::PASSED)
    return collection;
  if (_baseKin.neutralCluList.size() >= static_cast<size_t>(nPhotons))
    return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const auto error = nPhotons == 4 ? ErrorHandling::ErrorCodes::LESS_THAN_FOUR_NEUTRAL_CLUSTERS :
                     nPhotons == 6 ? ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS :
                                     ErrorHandling::ErrorCodes::NOT_RECOGNIZED;
  return {nPhotons == 4 || nPhotons == 6 ? StageStatus::FAILED : StageStatus::ERROR, error};
}

StageResult AnalysisSegments::ReconstructFourGamma(KLOE::TrilaterationReconstructionKinFit &fit)
{
  _lastNeutralTruthMatch = {};
  if (_baseKin.neutralCluList.size() < 4)
    return {StageStatus::FAILED, ErrorHandling::ErrorCodes::LESS_THAN_FOUR_NEUTRAL_CLUSTERS};

  std::vector<Double_t> gammaMom[4];
  for (auto &gamma : gammaMom)
    gamma.resize(8);

  fit.SetParameters(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.bhabha_mom, _baseKin.bhabha_mom_err, _baseKin.bhabha_vtx);
  const auto error = fit.Reconstruct();
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return {StageStatus::ERROR, error};

  fit.GetResults(_baseKin.bunchnum, _baseKin.ipTriKinFit, _baseKin.g4takenTriKinFit, gammaMom, _baseKin.KnetriKinFit, _baseKin.neuVtxTriKinFit, _baseKin.Chi2TriKinFit, _baseKin.pullsTriKinFit);
  _baseKin.gammaMomTriKinFit1 = gammaMom[0];
  _baseKin.gammaMomTriKinFit2 = gammaMom[1];
  _baseKin.gammaMomTriKinFit3 = gammaMom[2];
  _baseKin.gammaMomTriKinFit4 = gammaMom[3];

  if (_mcTruthMatchingEnabled && _baseKin.mcflag == 1)
    _lastNeutralTruthMatch = MatchNeutralClusters(_baseKin.g4takenTriKinFit, _baseKin.goodClustersTriKinFit);
  return {StageStatus::PASSED, error};
}

StageResult AnalysisSegments::ReconstructSixGamma(KLOE::NeutralReconstruction &reconstruction,
                                                    KLOE::kaonNeutral &kaon,
                                                    std::vector<KLOE::neutralParticle> &photons)
{
  _lastNeutralTruthMatch = {};
  if (photons.size() < 6)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER};
  if (_baseKin.neutralCluList.size() < 6)
    return {StageStatus::FAILED, ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS};

  for (const auto index : _baseKin.neutralCluList)
  {
    if (index <= 0 ||
        std::count(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), index) != 1)
      return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid neutral cluster index");
    for (const auto &component : _baseKin.cluster)
    {
      if (static_cast<size_t>(index) > component.size())
        return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete neutral cluster data");
      if (!std::isfinite(component[index - 1]))
        return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite neutral cluster data");
    }
  }

  const auto error = reconstruction.ReconstructSixGammaVertex(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.g6takenSix, _baseKin.bestError, kaon, photons);
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return {StageStatus::ERROR, error};

  if (!std::isfinite(_baseKin.bestError) || !finitePrefix(kaon.total, 10))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite six-gamma reconstruction");

  if (_mcTruthMatchingEnabled && _baseKin.mcflag == 1)
  {
    std::vector<Int_t> positions;
    for (const auto cluster : _baseKin.g6takenSix)
    {
      const auto it = std::find(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), cluster);
      if (it == _baseKin.neutralCluList.end())
      {
        auto indexError = ErrorHandling::ErrorCodes::NOT_RECOGNIZED;
        LOG_EVENT(_logger, indexError, "Six-gamma cluster not in neutral list", ErrorHandling::LogFiles::LogType::ERROR);
        return {StageStatus::ERROR, indexError};
      }
      positions.push_back(static_cast<Int_t>(std::distance(_baseKin.neutralCluList.begin(), it)));
    }
    _lastNeutralTruthMatch = MatchNeutralClusters(positions, _baseKin.goodClustersSix);
  }
  return {StageStatus::PASSED, error};
}

StageResult AnalysisSegments::ReconstructSixGammaWithFourTaken(KLOE::NeutralReconstruction &reconstruction,
                                                                 const StageResult &fourGamma,
                                                                 KLOE::kaonNeutral &kaon,
                                                                 std::vector<KLOE::neutralParticle> &photons)
{
  _lastNeutralTruthMatch = {};
  if (fourGamma.status != StageStatus::PASSED)
    return {};

  if (photons.size() < 6)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER};

  if (_baseKin.g4takenTriKinFit.size() != 4)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
  for (const auto index : _baseKin.g4takenTriKinFit)
  {
    if (index < 0 || static_cast<size_t>(index) >= _baseKin.neutralCluList.size() ||
        std::count(_baseKin.g4takenTriKinFit.begin(), _baseKin.g4takenTriKinFit.end(), index) != 1)
      return {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
  }

  const auto error = reconstruction.ReconstructSixGammaVertexWithFourTaken(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.g4takenTriKinFit, _baseKin.g6takenSixFourTaken, _baseKin.bestErrorFourTaken, kaon, photons);
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return {StageStatus::ERROR, error};
  if (_mcTruthMatchingEnabled && _baseKin.mcflag == 1)
    _lastNeutralTruthMatch = MatchNeutralClusters(_baseKin.g6takenSixFourTaken, _baseKin.goodClustersSixFourTaken);
  return {StageStatus::PASSED, error};
}

StageResult AnalysisSegments::MatchNeutralClusters(const std::vector<Int_t> &positions, std::vector<Int_t> &matched)
{
  matched.clear();
  const auto &pnum = _dataAccess.GetPNum1();
  const auto &vtx = _dataAccess.GetVtxMC();
  const auto &mother = _dataAccess.GetMother();
  const auto &pid = _dataAccess.GetPidMC();
  const auto &kine = _dataAccess.GetKine();
  const auto &kinmom = _dataAccess.GetKinMom();
  if (_baseKin.ntmc < 0 || kine.size() < static_cast<size_t>(_baseKin.ntmc) ||
      vtx.size() < static_cast<size_t>(_baseKin.ntmc) || pid.size() < static_cast<size_t>(_baseKin.ntmc))
    return chargedError(_logger, ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH, "Incomplete MC cluster matching inputs");
  for (Int_t i = 0; i < _baseKin.ntmc; ++i)
    if (vtx[i] <= 0 || static_cast<size_t>(vtx[i]) > mother.size() || static_cast<size_t>(vtx[i]) > kinmom.size())
      return chargedError(_logger, ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH, "Invalid MC vertex for cluster matching");
  for (const auto position : positions)
    if (position < 0 || static_cast<size_t>(position) >= _baseKin.neutralCluList.size() ||
        _baseKin.neutralCluList[position] <= 0 || static_cast<size_t>(_baseKin.neutralCluList[position]) > pnum.size())
      return chargedError(_logger, ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH, "Missing MC cluster association");
  _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, positions, pnum,
      _baseKin.ntmc, mother, vtx, pid, kine, kinmom, matched);
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::ValidateChargedInputs(const ChargedInputs &inputs)
{
  if (inputs.nv < 0 || inputs.ntv < 0 ||
      inputs.iv.size() < static_cast<size_t>(inputs.ntv) ||
      inputs.curvature.size() < static_cast<size_t>(inputs.ntv) ||
      inputs.px.size() < static_cast<size_t>(inputs.ntv) ||
      inputs.py.size() < static_cast<size_t>(inputs.ntv) ||
      inputs.pz.size() < static_cast<size_t>(inputs.ntv) ||
      inputs.xv.size() < static_cast<size_t>(inputs.nv) ||
      inputs.yv.size() < static_cast<size_t>(inputs.nv) ||
      inputs.zv.size() < static_cast<size_t>(inputs.nv) || inputs.ip.size() < 3)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete charged inputs");

  const size_t ntv = static_cast<size_t>(inputs.ntv);
  const size_t nv = static_cast<size_t>(inputs.nv);
  if (!finitePrefix(inputs.curvature, ntv) || !finitePrefix(inputs.px, ntv) ||
      !finitePrefix(inputs.py, ntv) || !finitePrefix(inputs.pz, ntv) ||
      !finitePrefix(inputs.xv, nv) || !finitePrefix(inputs.yv, nv) ||
      !finitePrefix(inputs.zv, nv) || !finitePrefix(inputs.ip, 3))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite charged inputs");
  if (inputs.nv == 0 || inputs.ntv < 2)
    return {StageStatus::FAILED, ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS};
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::PrepareChargedInputs(ChargedInputs &inputs)
{
  inputs = {};
  inputs.nv = _dataAccess.GetNV();
  inputs.ntv = _dataAccess.GetNTV();
  if (inputs.nv < 0 || inputs.ntv < 0)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Negative charged event counts");
  const auto &iv = _dataAccess.GetIv();
  const auto &curvature = _dataAccess.GetCurv();
  const auto &px = _dataAccess.GetPxtv();
  const auto &py = _dataAccess.GetPytv();
  const auto &pz = _dataAccess.GetPztv();
  const auto &xv = _dataAccess.GetXv();
  const auto &yv = _dataAccess.GetYv();
  const auto &zv = _dataAccess.GetZv();
  if (iv.size() < static_cast<size_t>(inputs.ntv) ||
      curvature.size() < static_cast<size_t>(inputs.ntv) ||
      px.size() < static_cast<size_t>(inputs.ntv) ||
      py.size() < static_cast<size_t>(inputs.ntv) ||
      pz.size() < static_cast<size_t>(inputs.ntv) ||
      xv.size() < static_cast<size_t>(inputs.nv) ||
      yv.size() < static_cast<size_t>(inputs.nv) ||
      zv.size() < static_cast<size_t>(inputs.nv))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete charged event arrays");
  inputs.iv.assign(iv.begin(), iv.begin() + inputs.ntv);
  inputs.curvature.assign(curvature.begin(), curvature.begin() + inputs.ntv);
  inputs.px.assign(px.begin(), px.begin() + inputs.ntv);
  inputs.py.assign(py.begin(), py.begin() + inputs.ntv);
  inputs.pz.assign(pz.begin(), pz.begin() + inputs.ntv);
  inputs.xv.assign(xv.begin(), xv.begin() + inputs.nv);
  inputs.yv.assign(yv.begin(), yv.begin() + inputs.nv);
  inputs.zv.assign(zv.begin(), zv.begin() + inputs.nv);
  inputs.ip = _baseKin.bhabha_vtx;
  return ValidateChargedInputs(inputs);
}

ChargedCandidate AnalysisSegments::ReconstructKSL(ChargedInputs &inputs, Int_t kaonFlag, Int_t excludedVertex)
{
  ChargedCandidate result;
  result.stage = ValidateChargedInputs(inputs);
  if (result.stage.status != StageStatus::PASSED)
    return result;

  Int_t mode = 1;
  KLOE::ChargedVtxRec<> rec(inputs.nv, inputs.ntv, inputs.iv.data(), inputs.ip.data(),
                            inputs.curvature.data(), inputs.px.data(), inputs.py.data(), inputs.pz.data(),
                            inputs.xv.data(), inputs.yv.data(), inputs.zv.data(), mode, _logger);
  const auto error = rec.findKSLRec(kaonFlag, excludedVertex, result.kaon, result.tracks[0],
                                    result.tracks[1], result.indices, _logger);
  result.stage = candidateResult(_logger, error, result);
  return result;
}

ChargedCandidate AnalysisSegments::ReconstructKsPm(ChargedInputs &inputs)
{
  return ReconstructKSL(inputs, 16, -1);
}

ChargedCandidate AnalysisSegments::ReconstructKClosest(ChargedInputs &inputs)
{
  ChargedCandidate result;
  result.stage = ValidateChargedInputs(inputs);
  if (result.stage.status != StageStatus::PASSED)
    return result;

  Int_t mode = 1;
  KLOE::ChargedVtxRec<> rec(inputs.nv, inputs.ntv, inputs.iv.data(), inputs.ip.data(),
                            inputs.curvature.data(), inputs.px.data(), inputs.py.data(), inputs.pz.data(),
                            inputs.xv.data(), inputs.yv.data(), inputs.zv.data(), mode, _logger);
  const auto error = rec.findKClosestRec(result.kaon, result.tracks[0], result.tracks[1],
                                        result.indices, _logger);
  result.stage = candidateResult(_logger, error, result);
  return result;
}

ChargedCandidate AnalysisSegments::ReconstructKlPm(ChargedInputs &inputs, const ChargedCandidate &ks)
{
  ChargedCandidate result;
  if (ks.stage.status != StageStatus::PASSED)
    return result;

  result.stage = ValidateChargedInputs(inputs);
  if (result.stage.status != StageStatus::PASSED)
    return result;

  if (ks.indices.size() != 3 || ks.indices[0] < 0 || ks.indices[0] >= inputs.nv ||
      ks.indices[1] < 0 || ks.indices[1] >= inputs.ntv ||
      ks.indices[2] < 0 || ks.indices[2] >= inputs.ntv ||
      ks.indices[1] == ks.indices[2] ||
      inputs.iv[ks.indices[1]] != ks.indices[0] + 1 ||
      inputs.iv[ks.indices[2]] != ks.indices[0] + 1)
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid KS candidate indices");
    return result;
  }
  return ReconstructKSL(inputs, 10, ks.indices[0]);
}

ChargedCandidate AnalysisSegments::ReconstructCharged(ChargedInputs &inputs, ChargedHypothesis hypothesis,
                                                       Bool_t isMC, Bool_t smear, const TMatrixD &covariance)
{
  ChargedCandidate result;
  result.stage = ValidateChargedInputs(inputs);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  const Int_t hypothesisCode = static_cast<Int_t>(hypothesis);
  if (hypothesisCode < 1 || hypothesisCode > 3)
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::MENU_RANGE, "Invalid charged hypothesis");
    return result;
  }

  TMatrixD matrix(6, 6);
  matrix.UnitMatrix();
  if (isMC && smear)
  {
    if (covariance.GetNrows() != 6 || covariance.GetNcols() != 6 ||
        covariance.GetRowLwb() != 0 || covariance.GetColLwb() != 0)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid momentum covariance size");
      return result;
    }
    for (Int_t i = 0; i < 6; ++i)
      for (Int_t j = 0; j < 6; ++j)
        if (!std::isfinite(covariance(i, j)) || covariance(i, j) != covariance(j, i))
        {
          result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid momentum covariance");
          return result;
        }
    TDecompChol decomposition(covariance);
    if (!decomposition.Decompose())
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::DET_ZERO, "Momentum covariance is not positive definite");
      return result;
    }
    matrix = covariance;
  }

  Int_t mode = 1;
  KLOE::ChargedVtxRec<> rec(inputs.nv, inputs.ntv, inputs.iv.data(), inputs.ip.data(),
                            inputs.curvature.data(), inputs.px.data(), inputs.py.data(), inputs.pz.data(),
                            inputs.xv.data(), inputs.yv.data(), inputs.zv.data(), mode, _logger);
  const auto error = rec.findKchRec(isMC ? 1 : 0, smear, matrix, result.kaon, result.tracks[0],
                                    result.tracks[1], result.indices, _logger, hypothesisCode);
  result.stage = candidateResult(_logger, error, result);
  return result;
}

StageResult AnalysisSegments::ChargedBoost(const ChargedCandidate &candidate, std::vector<Double_t> &boosted)
{
  if (&candidate.kaon == &boosted)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Charged boost output aliases its input");
  boosted.clear();
  if (candidate.stage.status != StageStatus::PASSED)
    return {};
  if (!finitePrefix(candidate.kaon, 9) || !finitePrefix(_baseKin.bhabha_mom, 4))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid charged or Bhabha momentum");

  const auto &p = candidate.kaon;
  const auto &beam = _baseKin.bhabha_mom;
  const Double_t beamP2 = beam[0]*beam[0] + beam[1]*beam[1] + beam[2]*beam[2];
  const Double_t kaonP2 = p[0]*p[0] + p[1]*p[1] + p[2]*p[2];
  if (beamP2 == 0. || kaonP2 == 0. || beam[3]*beam[3] <= beamP2)
    return chargedError(_logger, ErrorHandling::ErrorCodes::DENOM_EQ_ZERO, "Invalid boost kinematics");

  KLOE::ChargedVtxRec<> rec(_logger);
  auto kaon = candidate.kaon;
  auto momentum = _baseKin.bhabha_mom;
  std::vector<Double_t> output(10);
  const Int_t error = rec.KaonMomFromBoost(kaon, momentum.data(), output);
  if (error != 0)
    return chargedError(_logger, static_cast<ErrorHandling::ErrorCodes>(error), "Charged boost failed");
  if (!finitePrefix(output, 9))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite charged boost");
  if (output[4] <= 0.)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Charged boost has no positive solution");
  boosted = std::move(output);
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::ChargedIP(const StageResult &boost, const std::vector<Double_t> &boosted,
                                         std::vector<Double_t> &ip)
{
  if (&boosted == &ip)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Charged IP output aliases its input");
  ip.clear();
  if (boost.status != StageStatus::PASSED)
    return {};
  if (!finitePrefix(boosted, 9) || !finitePrefix(_baseKin.bhabha_vtx, 3) ||
      !finitePrefix(_baseKin.bhabha_mom, 4))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid inputs for charged IP");

  const auto &plane = _baseKin.bhabha_vtx;
  const auto &beam = _baseKin.bhabha_mom;
  const Double_t denominator = boosted[0] * beam[0] + boosted[1] * beam[1];
  if (denominator == 0.)
    return chargedError(_logger, ErrorHandling::ErrorCodes::DENOM_EQ_ZERO, "Charged IP line is parallel to plane");

  // IPBoostCorr in the legacy flow uses the opposite sign for this intersection.
  const Double_t parameter = ((plane[0] - boosted[6]) * beam[0] +
                              (plane[1] - boosted[7]) * beam[1]) / denominator;
  std::vector<Double_t> output = {plane[0], plane[1], boosted[8] + parameter * boosted[2]};
  if (!finitePrefix(output, 3))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite charged IP");
  if (std::abs(output[2] - plane[2]) > 2.8)
    output[2] = plane[2];
  ip = std::move(output);
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::ChargedQmiss(const ChargedCandidate &candidate, const StageResult &boost,
                                            const std::vector<Double_t> &boosted, Double_t &qmiss)
{
  qmiss = 0.;
  if (candidate.stage.status != StageStatus::PASSED || boost.status != StageStatus::PASSED)
    return {};
  if (!finitePrefix(candidate.kaon, 4) || !finitePrefix(boosted, 4))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid Qmiss inputs");
  Double_t sum = 0.;
  for (size_t i = 0; i < 4; ++i)
    sum += std::pow(boosted[i] - candidate.kaon[i], 2);
  const Double_t value = std::sqrt(sum);
  if (!std::isfinite(value))
    return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite Qmiss");
  qmiss = value;
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::ChargedMomentumFromVertex(const ChargedCandidate &candidate,
                                                       std::vector<Double_t> &kaon)
{
  kaon.clear();
  if (candidate.stage.status != StageStatus::PASSED)
    return {};
  if (!finitePrefix(candidate.kaon, 9) || !finitePrefix(_baseKin.bhabha_vtx, 3))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid charged flight direction");
  ChargedCandidate direction = candidate;
  for (size_t i = 0; i < 3; ++i)
    direction.kaon[i] = candidate.kaon[6 + i] - _baseKin.bhabha_vtx[i];
  const auto stage = ChargedBoost(direction, kaon);
  if (stage.status != StageStatus::PASSED)
    return stage;
  const auto &beam = _baseKin.bhabha_mom;
  const Double_t oppositeEnergy = beam[3] - kaon[3];
  Double_t oppositeMass2 = oppositeEnergy * oppositeEnergy;
  for (size_t i = 0; i < 3; ++i)
    oppositeMass2 -= std::pow(beam[i] - kaon[i], 2);
  const Double_t kaonMass2 = std::pow(PhysicsConstants::mK0, 2);
  if (!std::isfinite(oppositeMass2) || oppositeEnergy <= 0. ||
      std::abs(oppositeMass2 - kaonMass2) > 1e-8 * beam[3] * beam[3])
  {
    kaon.clear();
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "No physical two-kaon flight solution");
  }
  return stage;
}

ChargedFitResult AnalysisSegments::FitChargedPM(KLOE::PMKinFit &fit, const ChargedCandidate &candidate)
{
  ChargedFitResult result;
  if (candidate.stage.status != StageStatus::PASSED)
    return result;
  if (candidate.indices.size() != 3 || candidate.indices[0] < 0 ||
      !finitePrefix(candidate.kaon, 9) || !finitePrefix(candidate.tracks[0], 3) ||
      !finitePrefix(candidate.tracks[1], 3) || !finitePrefix(_baseKin.bhabha_mom, 4) ||
      !finitePrefix(_baseKin.bhabha_mom_err, 4) || !finitePrefix(_baseKin.bhabha_vtx, 3))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid PM fit inputs");
    return result;
  }
  const auto vertex = static_cast<size_t>(candidate.indices[0]);
  const auto &cov1 = _dataAccess.GetVtxCov1();
  const auto &cov4 = _dataAccess.GetVtxCov4();
  const auto &cov6 = _dataAccess.GetVtxCov6();
  if (vertex >= cov1.size() || vertex >= cov4.size() || vertex >= cov6.size() ||
      !std::isfinite(cov1[vertex]) || !std::isfinite(cov4[vertex]) || !std::isfinite(cov6[vertex]) ||
      cov1[vertex] <= 0. || cov4[vertex] <= 0. || cov6[vertex] <= 0.)
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid PM vertex covariance");
    return result;
  }
  const std::vector<Double_t> vertexErrors = {std::sqrt(cov1[vertex]), std::sqrt(cov4[vertex]),
                                               std::sqrt(cov6[vertex])};
  const std::vector<Double_t> beamErrors = {
      std::hypot(_dataAccess.GetBxErr(), _dataAccess.GetBlumx()),
      _dataAccess.GetByErr(),
      std::hypot(_dataAccess.GetBzErr(), _dataAccess.GetBlumz())};
  if (!finitePrefix(beamErrors, 3) ||
      std::any_of(beamErrors.begin(), beamErrors.end(), [](Double_t x) { return x <= 0.; }))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid PM interaction point errors");
    return result;
  }
  const std::vector<Double_t> tracks[2] = {
      {candidate.tracks[0][0], candidate.tracks[0][1], candidate.tracks[0][2]},
      {candidate.tracks[1][0], candidate.tracks[1][1], candidate.tracks[1][2]}};
  const std::vector<Double_t> trackErrors[2] = {
      {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.},
      {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.}};
  const std::vector<Double_t> position = {candidate.kaon[6], candidate.kaon[7], candidate.kaon[8]};
  fit.SetParameters(tracks, trackErrors, position, vertexErrors, _baseKin.bhabha_mom,
                    _baseKin.bhabha_mom_err, _baseKin.bhabha_vtx, beamErrors);
  const auto error = fit.Reconstruct();
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    result.stage = chargedError(_logger, error, "Charged PM fit failed");
    return result;
  }
  fit.GetResults(result.parameters, result.errors, result.fittedParameters, result.fittedErrors,
                 result.tracks, result.kaon, result.boost, result.ip, result.phi, result.chi2, result.pulls);
  if (!std::isfinite(result.chi2) || !finitePrefix(result.kaon, 9) || !finitePrefix(result.boost, 9) ||
      !finitePrefix(result.ip, 3) || !finitePrefix(result.tracks[0], 4) || !finitePrefix(result.tracks[1], 4) ||
      !finitePrefix(result.parameters, result.parameters.size()) ||
      !finitePrefix(result.fittedParameters, result.fittedParameters.size()) ||
      !finitePrefix(result.fittedErrors, result.fittedErrors.size()))
  {
    result = ChargedFitResult{};
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite PM fit result");
    return result;
  }
  result.stage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  if (!finitePrefix(result.pulls, result.pulls.size()))
  {
    result.pulls.clear();
    result.pullsStage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite PM fit pulls");
  }
  else
    result.pullsStage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}

ChargedDoubleFitResult AnalysisSegments::FitChargedPMDouble(KLOE::PMDoubleKinFit &fit,
                                                             const ChargedCandidate &ks,
                                                             const ChargedCandidate &kl)
{
  ChargedDoubleFitResult result;
  if (ks.stage.status != StageStatus::PASSED || kl.stage.status != StageStatus::PASSED)
    return result;
  const auto validCandidate = [](const ChargedCandidate &candidate) {
    return candidate.indices.size() == 3 && candidate.indices[0] >= 0 &&
           finitePrefix(candidate.kaon, 9) && finitePrefix(candidate.tracks[0], 3) &&
           finitePrefix(candidate.tracks[1], 3);
  };
  if (!validCandidate(ks) || !validCandidate(kl) || ks.indices[0] == kl.indices[0] ||
      !finitePrefix(_baseKin.bhabha_mom, 4) || !finitePrefix(_baseKin.bhabha_mom_err, 4) ||
      !finitePrefix(_baseKin.bhabha_vtx, 3))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid PMDouble fit inputs");
    return result;
  }
  const auto &cov1 = _dataAccess.GetVtxCov1();
  const auto &cov4 = _dataAccess.GetVtxCov4();
  const auto &cov6 = _dataAccess.GetVtxCov6();
  const auto vertexErrors = [&](const ChargedCandidate &candidate, std::vector<Double_t> &errors) {
    const auto vertex = static_cast<size_t>(candidate.indices[0]);
    if (vertex >= cov1.size() || vertex >= cov4.size() || vertex >= cov6.size() ||
        !std::isfinite(cov1[vertex]) || !std::isfinite(cov4[vertex]) || !std::isfinite(cov6[vertex]) ||
        cov1[vertex] <= 0. || cov4[vertex] <= 0. || cov6[vertex] <= 0.)
      return false;
    errors = {std::sqrt(cov1[vertex]), std::sqrt(cov4[vertex]), std::sqrt(cov6[vertex])};
    return true;
  };
  std::vector<Double_t> klVertexErrors;
  const std::vector<Double_t> beamErrors = {
      std::hypot(_dataAccess.GetBxErr(), _dataAccess.GetBlumx()),
      _dataAccess.GetByErr(), std::hypot(_dataAccess.GetBzErr(), _dataAccess.GetBlumz())};
  if (!vertexErrors(kl, klVertexErrors) ||
      !finitePrefix(beamErrors, 3) ||
      std::any_of(beamErrors.begin(), beamErrors.end(), [](Double_t x) { return x <= 0.; }))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid PMDouble vertex errors");
    return result;
  }
  const std::vector<Double_t> trackErrors[2] = {
      {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.},
      {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.}};
  const std::vector<Double_t> ksPosition = {ks.kaon[6], ks.kaon[7], ks.kaon[8]};
  const std::vector<Double_t> klPosition = {kl.kaon[6], kl.kaon[7], kl.kaon[8]};
  fit.SetParameters(ks.tracks, trackErrors, kl.tracks, trackErrors, ksPosition,
                    klPosition, klVertexErrors, _baseKin.bhabha_mom, _baseKin.bhabha_mom_err,
                    _baseKin.bhabha_vtx, beamErrors);
  const auto error = fit.Reconstruct();
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    result.stage = chargedError(_logger, error, "Charged PMDouble fit failed");
    return result;
  }
  fit.GetResults(result.parameters, result.errors, result.fittedParameters, result.fittedErrors,
                 result.tracksKS, result.tracksKL, result.kaonKS, result.boostKS,
                 result.kaonKL, result.boostKL, result.ip, result.phi, result.chi2, result.pulls);
  if (!std::isfinite(result.chi2) || !finitePrefix(result.kaonKS, 9) || !finitePrefix(result.boostKS, 9) ||
      !finitePrefix(result.kaonKL, 9) || !finitePrefix(result.boostKL, 9) || !finitePrefix(result.ip, 3) ||
      !finitePrefix(result.phi, 7) || !finitePrefix(result.tracksKS[0], 4) ||
      !finitePrefix(result.tracksKS[1], 4) || !finitePrefix(result.tracksKL[0], 4) ||
      !finitePrefix(result.tracksKL[1], 4) || !finitePrefix(result.parameters, 22) ||
      !finitePrefix(result.errors, 22) || !finitePrefix(result.fittedParameters, 22) ||
      !finitePrefix(result.fittedErrors, 22))
  {
    result = ChargedDoubleFitResult{};
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite PMDouble fit result");
    return result;
  }
  result.stage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  bool invalidPulls = result.pulls.size() != 22;
  for (size_t i = 0; i < result.pulls.size() && i < 22; ++i)
  {
    if (i < 3 || i >= 19)
    {
      result.pulls[i] = -999.;
      continue;
    }
    const double inputVariance = result.errors[i] * result.errors[i];
    const double fittedVariance = result.fittedErrors[i] * result.fittedErrors[i];
    if (!std::isfinite(result.pulls[i]) ||
        inputVariance - fittedVariance <= 64. * std::numeric_limits<double>::epsilon() * inputVariance)
    {
      result.pulls[i] = -999.;
      invalidPulls = true;
    }
  }
  result.pullsStage = invalidPulls
      ? chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Undefined PMDouble fit pulls")
      : StageResult{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}

StageResult AnalysisSegments::ValidateSelectedClusters(const std::vector<Int_t> &indices)
{
  if (indices.size() != 4)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Expected four selected clusters");
  for (const auto index : indices)
  {
    if (index < 0 || static_cast<size_t>(index) >= _baseKin.neutralCluList.size() ||
        std::count(indices.begin(), indices.end(), index) != 1)
      return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid selected cluster index");
    const Int_t cluster = _baseKin.neutralCluList[index];
    if (cluster <= 0 ||
        std::count(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), cluster) != 1)
      return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid neutral cluster number");
    for (const auto &component : _baseKin.cluster)
    {
      if (static_cast<size_t>(cluster) > component.size())
        return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete neutral cluster data");
      if (!std::isfinite(component[cluster - 1]))
        return chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite neutral cluster data");
    }
  }
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

StageResult AnalysisSegments::ValidateTriangleInputs(const StageResult &neutral, const StageResult &boost,
                                                     const std::vector<Double_t> &boosted,
                                                     const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  if (neutral.status != StageStatus::PASSED || boost.status != StageStatus::PASSED ||
      ipStage.status != StageStatus::PASSED)
    return {};
  if (!finitePrefix(boosted, 4) || !finitePrefix(ip, 3) || !finitePrefix(_baseKin.bhabha_mom, 4))
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid triangle kinematics");
  const auto &beam = _baseKin.bhabha_mom;
  const Double_t energy = beam[3] - boosted[3];
  Double_t momentum2 = 0.;
  for (size_t i = 0; i < 3; ++i)
    momentum2 += std::pow(beam[i] - boosted[i], 2);
  if (energy <= 0. || momentum2 <= 0. || momentum2 >= energy * energy)
    return chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid neutral kaon boost for triangle");
  return {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
}

TriangleResult AnalysisSegments::ReconstructTriangle(const StageResult &fourGamma,
                                                    const StageResult &boost, const std::vector<Double_t> &boosted,
                                                    const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  TriangleResult result;
  result.stage = ValidateTriangleInputs(fourGamma, boost, boosted, ipStage, ip);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  result.indices = _baseKin.g4takenTriKinFit;
  result.stage = ValidateSelectedClusters(result.indices);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  result.residuals.resize(4);
  const auto error = TriangleRec(result.indices, _baseKin.cluster, _baseKin.neutralCluList,
                                 _baseKin.bhabha_mom, boosted, ip, result.kaon, result.photons,
                                 result.mass, result.residuals, _logger);
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    result.stage = chargedError(_logger, error, "Triangle reconstruction failed");
    return result;
  }
  result.residualSum = 0.;
  for (const auto residual : result.residuals)
    result.residualSum += residual;
  if (!finitePrefix(result.kaon, 10) || !finitePrefix(result.residuals, 4) ||
      !std::isfinite(result.mass) || !std::isfinite(result.residualSum))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite triangle result");
    return result;
  }
  for (const auto &photon : result.photons)
    if (!finitePrefix(photon, 4))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite triangle photon");
      return result;
    }
  return result;
}

TriangleResult AnalysisSegments::ReconstructTriangleAllClusters(const StageResult &preselection,
                                                               const StageResult &boost, const std::vector<Double_t> &boosted,
                                                               const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  TriangleResult result;
  result.stage = ValidateTriangleInputs(preselection, boost, boosted, ipStage, ip);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  if (_baseKin.neutralCluList.size() < 4)
  {
    result.stage = {StageStatus::FAILED, ErrorHandling::ErrorCodes::LESS_THAN_FOUR_NEUTRAL_CLUSTERS};
    return result;
  }
  for (size_t i = 0; i < _baseKin.neutralCluList.size(); ++i)
  {
    const Int_t cluster = _baseKin.neutralCluList[i];
    if (cluster <= 0 ||
        std::count(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), cluster) != 1)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid neutral cluster number");
      return result;
    }
    Double_t distance2 = 0.;
    for (size_t component = 0; component < 5; ++component)
    {
      if (static_cast<size_t>(cluster) > _baseKin.cluster[component].size())
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete neutral cluster data");
        return result;
      }
      const Double_t value = _baseKin.cluster[component][cluster - 1];
      if (!std::isfinite(value))
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite neutral cluster data");
        return result;
      }
      if (component < 3)
        distance2 += std::pow(value - ip[component], 2);
    }
    if (distance2 == 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::DENOM_EQ_ZERO, "Cluster coincides with IP");
      return result;
    }
  }
  auto beam = _baseKin.bhabha_mom;
  auto charged = boosted;
  auto interactionPoint = ip;
  const auto error = TriangleVtxRec(_baseKin.cluster, _baseKin.neutralCluList, beam, interactionPoint,
                                    charged, result.indices, result.photons, result.kaon,
                                    result.mass, result.residualSum, _logger);
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    result.stage = chargedError(_logger, error, "Triangle cluster search failed");
    return result;
  }
  result.stage = ValidateSelectedClusters(result.indices);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  if (!finitePrefix(result.kaon, 9) || !std::isfinite(result.mass) || !std::isfinite(result.residualSum))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite triangle result");
    return result;
  }
  for (const auto &photon : result.photons)
    if (!finitePrefix(photon, 4))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite triangle photon");
      return result;
    }
  return result;
}

TriangleSixResult AnalysisSegments::ReconstructTriangleSix(const StageResult &sixGamma,
                                                            const StageResult &boost, const std::vector<Double_t> &boosted,
                                                            const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  return ReconstructTriangleSix(sixGamma, _baseKin.g6takenSix, boost, boosted, ipStage, ip);
}

TriangleSixResult AnalysisSegments::ReconstructTriangleSix(const StageResult &sixGamma,
                                                            const std::vector<Int_t> &clusterNumbers,
                                                            const StageResult &boost, const std::vector<Double_t> &boosted,
                                                            const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  TriangleSixResult result;
  result.stage = ValidateTriangleInputs(sixGamma, boost, boosted, ipStage, ip);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  if (clusterNumbers.size() != 6)
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Expected six selected clusters");
    return result;
  }
  for (const auto clusterNumber : clusterNumbers)
  {
    const auto selected = std::find(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), clusterNumber);
    if (selected == _baseKin.neutralCluList.end() ||
        std::count(clusterNumbers.begin(), clusterNumbers.end(), clusterNumber) != 1)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid full six-gamma cluster selection");
      return result;
    }
    result.indices.push_back(static_cast<Int_t>(std::distance(_baseKin.neutralCluList.begin(), selected)));
  }
  Double_t clusters[6][5] = {};
  for (size_t index = 0; index < result.indices.size(); ++index)
  {
    const Int_t position = result.indices[index];
    if (position < 0 || static_cast<size_t>(position) >= _baseKin.neutralCluList.size() ||
        std::count(result.indices.begin(), result.indices.end(), position) != 1)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid six-gamma cluster index");
      return result;
    }
    const Int_t cluster = _baseKin.neutralCluList[position];
    for (size_t component = 0; component < 5; ++component)
    {
      if (cluster <= 0 || static_cast<size_t>(cluster) > _baseKin.cluster[component].size() ||
          !std::isfinite(_baseKin.cluster[component][cluster - 1]))
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid six-gamma cluster");
        return result;
      }
      clusters[index][component] = _baseKin.cluster[component][cluster - 1];
    }
    if (clusters[index][4] <= 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid six-gamma energy");
      return result;
    }
  }
  Double_t neutralMomentum[4], vertex[4] = {}, residuals[6] = {};
  for (size_t component = 0; component < 4; ++component)
    neutralMomentum[component] = _baseKin.bhabha_mom[component] - boosted[component];
  auto interactionPoint = ip;
  auto beam = _baseKin.bhabha_mom;
  const Int_t error = neu_triangle(&result.residualSum, &result.vertexSpread, clusters,
                                   interactionPoint.data(), beam.data(), neutralMomentum,
                                   vertex, residuals, _logger, 6);
  if (error != 0)
  {
    result.stage = chargedError(_logger, static_cast<ErrorHandling::ErrorCodes>(error), "Six-gamma triangle failed");
    return result;
  }
  result.residuals.assign(residuals, residuals + 6);
  for (size_t component = 0; component < 4; ++component)
    result.kaon[6 + component] = vertex[component];
  for (size_t index = 0; index < 6; ++index)
  {
    result.photons[index].resize(8);
    neutral_mom(clusters[index][0], clusters[index][1], clusters[index][2], clusters[index][4],
                vertex, result.photons[index].data());
    for (size_t component = 0; component < 4; ++component)
      result.kaon[component] += result.photons[index][component];
  }
  const Double_t momentum2 = result.kaon[0] * result.kaon[0] + result.kaon[1] * result.kaon[1] + result.kaon[2] * result.kaon[2];
  const Double_t mass2 = result.kaon[3] * result.kaon[3] - momentum2;
  if (mass2 < 0. || !std::isfinite(mass2) || !std::isfinite(result.residualSum) ||
      !std::isfinite(result.vertexSpread) || !finitePrefix(result.residuals, 6))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Invalid six-gamma triangle result");
    return result;
  }
  result.kaon[4] = std::sqrt(momentum2);
  result.kaon[5] = std::sqrt(mass2);
  if (!finitePrefix(result.kaon, 10))
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite six-gamma vertex");
  return result;
}

TriangleTwoResult AnalysisSegments::ReconstructTriangleTwo(const StageResult &clusters,
                                                            const StageResult &boost,
                                                            const std::vector<Double_t> &boosted,
                                                            const StageResult &ipStage,
                                                            const std::vector<Double_t> &ip)
{
  TriangleTwoResult result;
  result.stage = ValidateTriangleInputs(clusters, boost, boosted, ipStage, ip);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  if (_baseKin.neutralCluList.size() < 2)
  {
    result.stage = {StageStatus::FAILED, ErrorHandling::ErrorCodes::NO_ERROR};
    return result;
  }
  for (const Int_t cluster : _baseKin.neutralCluList)
  {
    if (cluster <= 0 ||
        std::count(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), cluster) != 1)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid two-photon cluster number");
      return result;
    }
    for (size_t component = 0; component < 5; ++component)
      if (static_cast<size_t>(cluster) > _baseKin.cluster[component].size() ||
          !std::isfinite(_baseKin.cluster[component][cluster - 1]))
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid two-photon cluster");
        return result;
      }
    if (_baseKin.cluster[4][cluster - 1] <= 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid two-photon energy");
      return result;
    }
  }

  Double_t neutralMomentum[4];
  for (size_t i = 0; i < 4; ++i)
    neutralMomentum[i] = _baseKin.bhabha_mom[i] - boosted[i];
  auto beam = _baseKin.bhabha_mom;
  auto interactionPoint = ip;
  bool found = false;
  for (size_t first = 0; first + 1 < _baseKin.neutralCluList.size(); ++first)
    for (size_t second = first + 1; second < _baseKin.neutralCluList.size(); ++second)
    {
      const Int_t numbers[2] = {_baseKin.neutralCluList[first], _baseKin.neutralCluList[second]};
      Double_t pair[2][5] = {}, vertex[4] = {}, residuals[2] = {};
      Double_t residualSum = 0., spread = 0.;
      for (size_t i = 0; i < 2; ++i)
        for (size_t j = 0; j < 5; ++j)
          pair[i][j] = _baseKin.cluster[j][numbers[i] - 1];
      const Int_t error = neu_triangle(&residualSum, &spread, pair, interactionPoint.data(), beam.data(),
                                       neutralMomentum, vertex, residuals, _logger, 2);
      if (error != 0 || (found && spread >= result.vertexSpread))
        continue;
      TriangleTwoResult candidate;
      candidate.indices = {static_cast<Int_t>(first), static_cast<Int_t>(second)};
      candidate.residuals.assign(residuals, residuals + 2);
      candidate.residualSum = residualSum;
      candidate.vertexSpread = spread;
      candidate.pion.assign(10, 0.);
      for (size_t i = 0; i < 2; ++i)
      {
        candidate.photons[i].resize(4);
        neutral_mom(pair[i][0], pair[i][1], pair[i][2], pair[i][4], vertex, candidate.photons[i].data());
        for (size_t j = 0; j < 4; ++j)
          candidate.pion[j] += candidate.photons[i][j];
      }
      const double momentum2 = candidate.pion[0] * candidate.pion[0] +
                               candidate.pion[1] * candidate.pion[1] +
                               candidate.pion[2] * candidate.pion[2];
      const double mass2 = candidate.pion[3] * candidate.pion[3] - momentum2;
      if (!finitePrefix(candidate.photons[0], 4) || !finitePrefix(candidate.photons[1], 4) ||
          !std::isfinite(mass2) || mass2 < 0.)
      {
        chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Invalid two-photon momentum or mass");
        continue;
      }
      candidate.pion[4] = std::sqrt(momentum2);
      candidate.pion[5] = std::sqrt(mass2);
      for (size_t i = 0; i < 4; ++i)
        candidate.pion[6 + i] = vertex[i];
      candidate.stage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
      result = std::move(candidate);
      found = true;
    }
  if (!found)
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::TRIANGLE_REC, "Two-photon triangle failed");
  return result;
}

SignalFitResult AnalysisSegments::FitSignal(KLOE::SignalKinFit &fit, const ChargedCandidate &charged,
                                            const TriangleResult &neutral, const CombinedFitUncertainties &uncertainties)
{
  SignalFitResult result;
  if (charged.stage.status != StageStatus::PASSED || neutral.stage.status != StageStatus::PASSED)
    return result;
  result.stage = ValidateSelectedClusters(neutral.indices);
  if (result.stage.status != StageStatus::PASSED)
    return result;
  std::vector<Int_t> clusterNumbers;
  for (const auto index : neutral.indices)
    clusterNumbers.push_back(_baseKin.neutralCluList[index]);
  return FitCombined<4>(fit, charged, neutral.stage, neutral.kaon, clusterNumbers,
                        uncertainties, ErrorHandling::ErrorCodes::SIGNAL_KIN_FIT);
}

ThreePi0FitResult AnalysisSegments::FitThreePi0(KLOE::ThreePi0KinFit &fit, const ChargedCandidate &charged,
                                               const TriangleSixResult &neutral,
                                               const CombinedFitUncertainties &uncertainties)
{
  std::vector<Int_t> clusterNumbers;
  for (const auto index : neutral.indices)
  {
    if (index < 0 || static_cast<size_t>(index) >= _baseKin.neutralCluList.size())
      return {};
    clusterNumbers.push_back(_baseKin.neutralCluList[index]);
  }
  return FitCombined<6>(fit, charged, neutral.stage, neutral.kaon, clusterNumbers,
                        uncertainties, ErrorHandling::ErrorCodes::THREE_PI0_KIN_FIT);
}

template <std::size_t PhotonCount, typename Fit>
CombinedFitResult<PhotonCount> AnalysisSegments::FitCombined(Fit &fit, const ChargedCandidate &charged,
                                                            const StageResult &neutralStage,
                                                            const std::vector<Double_t> &neutralKaon,
                                                            const std::vector<Int_t> &clusterNumbers,
                                                            const CombinedFitUncertainties &uncertainties,
                                                            ErrorHandling::ErrorCodes fitError)
{
  CombinedFitResult<PhotonCount> result;
  if (charged.stage.status != StageStatus::PASSED || neutralStage.status != StageStatus::PASSED)
    return result;
  if (!fit.HasValidLayout())
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit configuration");
    return result;
  }
  if (!finitePrefix(charged.kaon, 9) || !finitePrefix(neutralKaon, 9) ||
      !finitePrefix(charged.tracks[0], 3) || !finitePrefix(charged.tracks[1], 3) ||
      !finitePrefix(_baseKin.bhabha_mom, 4) || !finitePrefix(_baseKin.bhabha_mom_err, 4) ||
      !finitePrefix(_baseKin.bhabha_vtx, 3))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit kinematics");
    return result;
  }
  const auto positiveErrors = [](const std::vector<Double_t> &values, size_t count)
  {
    return finitePrefix(values, count) &&
           std::all_of(values.begin(), values.begin() + count, [](Double_t x) { return x > 0.; });
  };
  if (!positiveErrors(uncertainties.tracks[0], 3) || !positiveErrors(uncertainties.tracks[1], 3) ||
      !positiveErrors(uncertainties.chargedVertex, 3) || !positiveErrors(uncertainties.neutralVertex, 3) ||
      !positiveErrors(uncertainties.bhabhaVertex, 3) || !positiveErrors(_baseKin.bhabha_mom_err, 4))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit uncertainties");
    return result;
  }
  if (clusterNumbers.size() != PhotonCount)
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit cluster count");
    return result;
  }
  std::vector<Double_t> clusters[PhotonCount];
  for (size_t i = 0; i < PhotonCount; ++i)
  {
    const Int_t cluster = clusterNumbers[i];
    if (cluster <= 0 ||
        std::count(clusterNumbers.begin(), clusterNumbers.end(), cluster) != 1 ||
        std::count(_baseKin.neutralCluList.begin(), _baseKin.neutralCluList.end(), cluster) != 1)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit cluster number");
      return result;
    }
    for (const auto &component : _baseKin.cluster)
    {
      if (static_cast<size_t>(cluster) > component.size())
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Incomplete combined fit cluster");
        return result;
      }
      if (!std::isfinite(component[cluster - 1]))
      {
        result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite combined fit cluster");
        return result;
      }
      clusters[i].push_back(component[cluster - 1]);
    }
    if (clusters[i][4] <= 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid combined fit cluster energy");
      return result;
    }
  }
  const std::vector<Double_t> chargedVertex(charged.kaon.begin() + 6, charged.kaon.begin() + 9);
  const std::vector<Double_t> neutralVertex(neutralKaon.begin() + 6, neutralKaon.begin() + 9);
  fit.SetParameters(charged.tracks, uncertainties.tracks, clusters, chargedVertex, uncertainties.chargedVertex,
                    _baseKin.bhabha_mom, _baseKin.bhabha_mom_err, neutralVertex, uncertainties.neutralVertex,
                    _baseKin.bhabha_vtx, uncertainties.bhabhaVertex);
  const auto error = fit.Reconstruct();
  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    result.stage = chargedError(_logger, error, "Combined fit failed");
    return result;
  }
  if (!fit.LastFitConverged() || fit.LastFitError() != ErrorHandling::ErrorCodes::NO_ERROR)
  {
    const auto errorCode = fit.LastFitError() == ErrorHandling::ErrorCodes::NO_ERROR
                               ? fitError : fit.LastFitError();
    result.stage = chargedError(_logger, errorCode, "Combined fit did not converge");
    return result;
  }
  fit.GetResults(result.parameters, result.errors, result.fittedParameters, result.fittedErrors,
                 result.tracks, result.chargedKaon, result.chargedKaonBoost, result.ip, result.photons,
                 result.neutralKaon, result.neutralKaonLorentz, result.chi2, result.pulls);
  constexpr size_t parameterCount = 5 * PhotonCount + 19;
  if (!std::isfinite(result.chi2) || !finitePrefix(result.parameters, parameterCount) ||
      !finitePrefix(result.errors, parameterCount) || !finitePrefix(result.fittedParameters, parameterCount) ||
      !finitePrefix(result.fittedErrors, parameterCount) || !finitePrefix(result.chargedKaon, 9) ||
      !finitePrefix(result.chargedKaonBoost, 9) || !finitePrefix(result.ip, 3) ||
      !finitePrefix(result.neutralKaon, 9) || !finitePrefix(result.neutralKaonLorentz, 9))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite combined fit result");
    return result;
  }
  for (const auto &track : result.tracks)
    if (!finitePrefix(track, 4))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite combined fit track");
      return result;
    }
  for (const auto &photon : result.photons)
    if (!finitePrefix(photon, 8))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite combined fit photon");
      return result;
    }
  result.pullsStage = finitePrefix(result.pulls, parameterCount)
                          ? StageResult{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR}
                          : chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite combined fit pulls");
  result.stage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}

PhotonPairingResult AnalysisSegments::PairPhotonsToPi0(const StageResult &photonsStage,
                                                       const std::vector<std::vector<Double_t>> &photons)
{
  return PairPhotons(photonsStage, photons, {}, {}, false);
}

PhotonPairingResult AnalysisSegments::PairPhotonsToOmega(const StageResult &photonsStage,
                                                         const std::vector<std::vector<Double_t>> &photons,
                                                         const StageResult &chargedStage,
                                                         const std::vector<std::vector<Double_t>> &chargedTracks)
{
  return PairPhotons(photonsStage, photons, chargedStage, chargedTracks, true);
}

PhotonPairingResult AnalysisSegments::PairPhotons(const StageResult &photonsStage,
                                                  const std::vector<std::vector<Double_t>> &photons,
                                                  const StageResult &chargedStage,
                                                  const std::vector<std::vector<Double_t>> &chargedTracks,
                                                  bool withOmega)
{
  PhotonPairingResult result;
  if (photonsStage.status != StageStatus::PASSED ||
      (withOmega && chargedStage.status != StageStatus::PASSED))
    return result;
  if ((photons.size() != 4 && photons.size() != 6) || (withOmega && photons.size() != 4))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER,
                                "Photon pairing requires four or six photons; omega requires four");
    return result;
  }
  for (const auto &photon : photons)
    if (!finitePrefix(photon, 4) || photon[3] <= 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid photon momentum for pairing");
      return result;
    }
  if (withOmega)
  {
    if (chargedTracks.size() != 2 || !finitePrefix(chargedTracks[0], 4) ||
        !finitePrefix(chargedTracks[1], 4) || chargedTracks[0][3] <= 0. || chargedTracks[1][3] <= 0.)
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid charged momenta for omega pairing");
      return result;
    }
  }
  if (!std::isfinite(PhysicsConstants::mPi0) || PhysicsConstants::mPi0 <= 0. ||
      (withOmega && (!std::isfinite(PhysicsConstants::mOmega) || PhysicsConstants::mOmega <= 0.)))
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::RANGE, "Invalid mass constants for pairing");
    return result;
  }

  const auto mass = [](const std::vector<Double_t> &momentum, Double_t &value)
  {
    const Double_t massSquared = momentum[3] * momentum[3] - momentum[0] * momentum[0] -
                                 momentum[1] * momentum[1] - momentum[2] * momentum[2];
    if (!std::isfinite(massSquared) || massSquared < 0.)
      return false;
    value = std::sqrt(massSquared);
    return true;
  };
  std::vector<Int_t> remaining(photons.size());
  std::iota(remaining.begin(), remaining.end(), 0);
  std::vector<Int_t> pairs;
  Double_t bestScore = std::numeric_limits<Double_t>::infinity();
  std::function<void(const std::vector<Int_t> &)> enumerate = [&](const std::vector<Int_t> &unused)
  {
    if (!unused.empty())
    {
      for (size_t i = 1; i < unused.size(); ++i)
      {
        pairs.push_back(unused[0]);
        pairs.push_back(unused[i]);
        std::vector<Int_t> next;
        for (size_t j = 1; j < unused.size(); ++j)
          if (j != i)
            next.push_back(unused[j]);
        enumerate(next);
        pairs.pop_back();
        pairs.pop_back();
      }
      return;
    }

    std::vector<std::vector<Double_t>> pionMomenta(pairs.size() / 2, std::vector<Double_t>(4));
    Double_t pionScore = 0.;
    for (size_t i = 0; i < pionMomenta.size(); ++i)
    {
      for (size_t component = 0; component < 4; ++component)
        pionMomenta[i][component] = photons[pairs[2*i]][component] + photons[pairs[2*i + 1]][component];
      Double_t pionMass = 0.;
      if (!mass(pionMomenta[i], pionMass))
        return;
      const Double_t difference = pionMass - PhysicsConstants::mPi0;
      pionScore += std::pow(withOmega ? difference / 8.5 : difference, 2);
    }
    const size_t omegaChoices = withOmega ? pionMomenta.size() : 1;
    for (size_t i = 0; i < omegaChoices; ++i)
    {
      Double_t score = withOmega ? pionScore : std::sqrt(pionScore);
      if (withOmega)
      {
        auto omegaMomentum = pionMomenta[i];
        for (size_t component = 0; component < 4; ++component)
          omegaMomentum[component] += chargedTracks[0][component] + chargedTracks[1][component];
        Double_t omegaMass = 0.;
        if (!mass(omegaMomentum, omegaMass))
          continue;
        score += std::pow((omegaMass - PhysicsConstants::mOmega) / 30., 2);
      }
      if (std::isfinite(score) && score < bestScore)
      {
        bestScore = score;
        result.indices = pairs;
        result.omegaPionIndex = withOmega ? static_cast<Int_t>(i) : -1;
      }
    }
  };
  enumerate(remaining);
  if (result.indices.empty())
  {
    result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "No valid photon pairing");
    return result;
  }
  result.score = bestScore;
  result.pions.resize(photons.size() / 2);
  for (size_t i = 0; i < result.pions.size(); ++i)
  {
    auto &pion = result.pions[i];
    for (size_t component = 0; component < 4; ++component)
      pion.fourMom[component] = photons[result.indices[2*i]][component] +
                                photons[result.indices[2*i + 1]][component];
    pion.fourMomFilled = true;
    pion.CalculateMassFromFourMom();
    pion.CalculateTotalMomentumFromFourMom();
    pion.SetLorentzVectors();
    pion.SetTotalVector();
    if (!finitePrefix(pion.total, 9))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite paired pion");
      return result;
    }
  }
  if (withOmega)
  {
    for (size_t component = 0; component < 4; ++component)
      result.omega.fourMom[component] = result.pions[result.omegaPionIndex].fourMom[component] +
                                        chargedTracks[0][component] + chargedTracks[1][component];
    result.omega.fourMomFilled = true;
    result.omega.CalculateMassFromFourMom();
    result.omega.CalculateTotalMomentumFromFourMom();
    result.omega.SetLorentzVectors();
    result.omega.SetTotalVector();
    if (!finitePrefix(result.omega.total, 9))
    {
      result.stage = chargedError(_logger, ErrorHandling::ErrorCodes::NAN_VAL, "Non-finite paired omega");
      return result;
    }
  }
  result.stage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}