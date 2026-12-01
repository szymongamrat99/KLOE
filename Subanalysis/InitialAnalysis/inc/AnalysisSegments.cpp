#include "AnalysisSegments.h"

AnalysisSegments::AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess, const Int_t nPhotons, const Double_t minEnergy, const Int_t mctruthSignal, KLOE::BaseKinematics &baseKin, KLOE::pm00 &obj, ErrorHandling::ErrorLogs &logger) : _dataAccess(dataAccess), _nPhotons(nPhotons), _minEnergy(minEnergy), _mctruthSignal(mctruthSignal), _baseKin(baseKin), _obj(obj), _logger(logger), _genVarClassifier() {}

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

void AnalysisSegments::GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC)
{
  // Temporary objects
  std::vector<std::vector<Double_t>>
      trkMC,
      pgammaMC,
      clusterMC;

  _genVarClassifier.genVars(_baseKin.ntmc,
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
                            _nPhotons,
                            pgammaMC,
                            _baseKin.CurvMC,
                            _baseKin.PhivMC,
                            _baseKin.CotvMC,
                            _baseKin.goodClusIndex,
                            clusterMC,
                            _baseKin.muonAlertPlus,
                            _baseKin.muonAlertMinus);

  std::vector<Double_t> kaonChMom = {_baseKin.Kchmc[0], _baseKin.Kchmc[1], _baseKin.Kchmc[2], _baseKin.Kchmc[3]},
                        kaonChPos = {_baseKin.Kchmc[6], _baseKin.Kchmc[7], _baseKin.Kchmc[8]},
                        kaonNeMom = {_baseKin.Knemc[0], _baseKin.Knemc[1], _baseKin.Knemc[2], _baseKin.Knemc[3]},
                        kaonNePos = {_baseKin.Knemc[6], _baseKin.Knemc[7], _baseKin.Knemc[8]},
                        ipPos = {_baseKin.ipmc[0], _baseKin.ipmc[1], _baseKin.ipmc[2]};

  kaonTimesMC = _obj.CalculateKaonProperTimes(kaonChMom, kaonChPos, kaonNeMom, kaonNePos, ipPos);

  if (_baseKin.mctruth == 1)
  {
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
}

// Neutral part preselection checks
ErrorHandling::ErrorCodes AnalysisSegments::NeutralPartPreselectionChecks(std::vector<Int_t> &neuclulist)
{
  // Finding neutral clusters using the generated variables classifier
  _errorCode = _genVarClassifier.FindNeutralCluster(_dataAccess.GetNClu(),
                                                    _dataAccess.GetNTCl(),
                                                    _dataAccess.GetAssCl().data(),
                                                    _dataAccess.GetEneCl().data(),
                                                    _nPhotons,
                                                    _minEnergy,
                                                    _logger,
                                                    neuclulist);

  // Preselection: at least nPhotons neutral clusters with energy above the minimum threshold

  if (_errorCode == ErrorHandling::ErrorCodes::NO_ERROR)
  {
    _preselectionStepCode[PreselectionStep::NEUTRAL_PART] = 1;
  }
  else
  {
    _preselectionStepCode[PreselectionStep::NEUTRAL_PART] = 0;
  }

  return _errorCode;
}

EventAction AnalysisSegments::HandleResult(Int_t &mctruth,
                                           Bool_t &noError,
                                           Bool_t &passed,
                                           boost::progress_display &show_progress)
{
  if (_errorCode == ErrorHandling::ErrorCodes::NO_ERROR)
  {
    return EventAction::PROCEED;
  }

  LOG_PHYSICS_ERROR(_logger, _errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
  noError = false;

  if (mctruth == _mctruthSignal)
  {
    passed = true;
    mctruth = -1;
    return EventAction::SKIP_TO_CLEANUP;
  }

  ++show_progress;
  return EventAction::NEXT_EVENT;
}