#include "AnalysisSegments.h"

#include <algorithm>
#include <cmath>
#include <iterator>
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
                                   ErrorHandling::ErrorLogs &logger)
    : _dataAccess(dataAccess), _baseKin(baseKin), _obj(obj), _logger(logger) {}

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
                                    _baseKin.has_00,
                                    _baseKin.has_000,
                                    _baseKin.has_semileptonic,
                                    _baseKin.has_ks_pm,
                                    _baseKin.has_kl_pm);
}

ErrorHandling::ErrorCodes AnalysisSegments::GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC, Int_t nPhotons)
{
  // Temporary objects
  std::vector<std::vector<Double_t>>
      trkMC,
      pgammaMC,
      clusterMC;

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
                            _baseKin.muonAlertMinus);

  if (error != ErrorHandling::ErrorCodes::NO_ERROR)
    return error;

  std::vector<Double_t> kaonChMom = {_baseKin.Kchmc[0], _baseKin.Kchmc[1], _baseKin.Kchmc[2], _baseKin.Kchmc[3]},
                        kaonChPos = {_baseKin.Kchmc[6], _baseKin.Kchmc[7], _baseKin.Kchmc[8]},
                        kaonNeMom = {_baseKin.Knemc[0], _baseKin.Knemc[1], _baseKin.Knemc[2], _baseKin.Knemc[3]},
                        kaonNePos = {_baseKin.Knemc[6], _baseKin.Knemc[7], _baseKin.Knemc[8]},
                        ipPos = {_baseKin.ipmc[0], _baseKin.ipmc[1], _baseKin.ipmc[2]};

  kaonTimesMC = _obj.CalculateKaonProperTimes(kaonChMom, kaonChPos, kaonNeMom, kaonNePos, ipPos);

  if (_baseKin.mctruth == 1)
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
StageResult AnalysisSegments::NeutralPartPreselectionChecks(Int_t nPhotons, Double_t minEnergy)
{
  if (nPhotons <= 0)
    return {StageStatus::ERROR, ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER};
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
                                                    nPhotons,
                                                    minEnergy,
                                                    _logger,
                                                    _baseKin.neutralCluList);

  if (error == ErrorHandling::ErrorCodes::NO_ERROR)
    return {StageStatus::PASSED, error};
  if (error == ErrorHandling::ErrorCodes::LESS_THAN_FOUR_NEUTRAL_CLUSTERS ||
      error == ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS)
    return {StageStatus::FAILED, error};
  return {StageStatus::ERROR, error};
}

StageResult AnalysisSegments::ReconstructFourGamma(KLOE::TrilaterationReconstructionKinFit &fit)
{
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

  if (_baseKin.mcflag == 1)
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, _baseKin.g4takenTriKinFit, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersTriKinFit);
  return {StageStatus::PASSED, error};
}

StageResult AnalysisSegments::ReconstructSixGamma(KLOE::NeutralReconstruction &reconstruction,
                                                    KLOE::kaonNeutral &kaon,
                                                    std::vector<KLOE::neutralParticle> &photons)
{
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

  if (_baseKin.mcflag == 1)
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
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, positions, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersSix);
  }
  return {StageStatus::PASSED, error};
}

StageResult AnalysisSegments::ReconstructSixGammaWithFourTaken(KLOE::NeutralReconstruction &reconstruction,
                                                                 const StageResult &fourGamma,
                                                                 KLOE::kaonNeutral &kaon,
                                                                 std::vector<KLOE::neutralParticle> &photons)
{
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
  if (_baseKin.mcflag == 1)
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, _baseKin.g6takenSixFourTaken, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersSixFourTaken);
  return {StageStatus::PASSED, error};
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