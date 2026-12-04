#include "AnalysisSegments.h"

AnalysisSegments::AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess, const Int_t nPhotons, const Double_t minEnergy, const Int_t mctruthSignal, KLOE::BaseKinematics &baseKin, KLOE::pm00 &obj, ErrorHandling::ErrorLogs &logger, KLOE::TrilaterationReconstructionKinFit &trilatKinFitObj, KLOE::SignalKinFit &signalKinFitObj, KLOE::OmegaKinFit &omegaKinFitObj, KLOE::PMKinFit &pmKinFitObj, KLOE::NeutralKinFit &neutralKinFitObj, KLOE::ThreePi0KinFit &threePi0KinFitObj, KLOE::NeutralReconstruction &neutRec) : _dataAccess(dataAccess), _nPhotons(nPhotons), _minEnergy(minEnergy), _mctruthSignal(mctruthSignal), _baseKin(baseKin), _obj(obj), _logger(logger), _trilatKinFitObj(trilatKinFitObj), _signalKinFitObj(signalKinFitObj), _omegaKinFitObj(omegaKinFitObj), _pmKinFitObj(pmKinFitObj), _neutralKinFitObj(neutralKinFitObj), _threePi0KinFitObj(threePi0KinFitObj), _neutRec(neutRec), _genVarClassifier() {}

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
ErrorHandling::ErrorCodes AnalysisSegments::NeutralPartPreselectionChecks()
{
  // Finding neutral clusters using the generated variables classifier
  _errorCode = _genVarClassifier.FindNeutralCluster(_dataAccess.GetNClu(),
                                                    _dataAccess.GetNTCl(),
                                                    _dataAccess.GetAssCl().data(),
                                                    _dataAccess.GetEneCl().data(),
                                                    _nPhotons,
                                                    _minEnergy,
                                                    _logger,
                                                    _baseKin.neutralCluList);

  // Preselection: at least nPhotons neutral clusters with energy above the minimum threshold

  if (_errorCode == ErrorHandling::ErrorCodes::NO_ERROR)
  {
    _preselectionStepCode[PreselectionStep::NEUTRAL_PART_CLU_NUM] = 1;
  }
  else
  {
    _preselectionStepCode[PreselectionStep::NEUTRAL_PART_CLU_NUM] = 0;
  }

  return _errorCode;
}

ErrorHandling::ErrorCodes AnalysisSegments::MakeNeutralReconstruction(KLOE::kaonNeutral &KnerecSix, std::vector<KLOE::neutralParticle> &photonFourMomSix, KLOE::kaonNeutral &KnerecSixFourTaken, std::vector<KLOE::neutralParticle> &photonFourMomSixFourTaken, KLOE::HypothesisCode hypothesis)
{
  const Int_t nGammas = _baseKin.neutralCluList.size();
  const Bool_t 
            isHypo3pi0Tag = (hypothesis == KLOE::HypothesisCode::TAG_3PI0),
            isHypoSignal =  (hypothesis == KLOE::HypothesisCode::SIGNAL),
            isHypo3pi0 = (hypothesis == KLOE::HypothesisCode::THREE_PI0),
            isHypoSemileptonicTag = (hypothesis == KLOE::HypothesisCode::TAG_SEMILEPTONIC),
            isHypoKsPMTag = (hypothesis == KLOE::HypothesisCode::TAG_KS_PM);

  _baseKin.cluster[0].assign(_dataAccess.GetXCl().begin(), _dataAccess.GetXCl().end());
  _baseKin.cluster[1].assign(_dataAccess.GetYCl().begin(), _dataAccess.GetYCl().end());
  _baseKin.cluster[2].assign(_dataAccess.GetZCl().begin(), _dataAccess.GetZCl().end());
  _baseKin.cluster[3].assign(_dataAccess.GetTCl().begin(), _dataAccess.GetTCl().end());
  _baseKin.cluster[4].assign(_dataAccess.GetEneCl().begin(), _dataAccess.GetEneCl().end());

  _baseKin.bhabha_mom_err = {_dataAccess.GetBpxErr(),
                             _dataAccess.GetBpyErr(),
                             _dataAccess.GetBpzErr(),
                             _dataAccess.GetBRootsErr()};
  _baseKin.bhabha_mom = {_dataAccess.GetBpx(),
                         _dataAccess.GetBpy(),
                         _dataAccess.GetBpz(),
                         _dataAccess.GetBRoots()};
  _baseKin.bhabha_vtx = {_dataAccess.GetBx(),
                         _dataAccess.GetBy(),
                         _dataAccess.GetBz()};

  // 4 photon Trilateration Kin Fit + Results
  if (nGammas >= 4)
  {
    std::vector<Double_t> gamma_mom_final[4];

    gamma_mom_final[0].resize(8);
    gamma_mom_final[1].resize(8);
    gamma_mom_final[2].resize(8);
    gamma_mom_final[3].resize(8);

    // Make trilateration for 4 photons
    _trilatKinFitObj.SetParameters(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.bhabha_mom, _baseKin.bhabha_mom_err, _baseKin.bhabha_vtx);
    _errorCode = _trilatKinFitObj.Reconstruct();

    if (_errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
      return _errorCode;

    _trilatKinFitObj.GetResults(_baseKin.bunchnum, _baseKin.ipTriKinFit, _baseKin.g4takenTriKinFit, gamma_mom_final, _baseKin.KnetriKinFit, _baseKin.neuVtxTriKinFit, _baseKin.Chi2TriKinFit, _baseKin.pullsTriKinFit);

    _baseKin.gammaMomTriKinFit1.assign(gamma_mom_final[0].begin(), gamma_mom_final[0].end());
    _baseKin.gammaMomTriKinFit2.assign(gamma_mom_final[1].begin(), gamma_mom_final[1].end());
    _baseKin.gammaMomTriKinFit3.assign(gamma_mom_final[2].begin(), gamma_mom_final[2].end());
    _baseKin.gammaMomTriKinFit4.assign(gamma_mom_final[3].begin(), gamma_mom_final[3].end());
    
    // Compare reconstructed clusters with MC truth for Trilateration Kin Fit
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, _baseKin.g4takenTriKinFit, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersTriKinFit);
  }
  // ----------------------------------------------------------------------------------------------------------------------


  // Six Gamma Vertex Reconstruction - all alone are considered here
  if (nGammas >= 6)
  {
    // Reconstruct 6 gamma vertex using four taken clusters
    _errorCode = _neutRec.ReconstructSixGammaVertexWithFourTaken(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.g4takenTriKinFit, _baseKin.g6takenSixFourTaken, _baseKin.bestErrorFourTaken, KnerecSixFourTaken, photonFourMomSixFourTaken);

    if (_errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
    {
      if (!isHypo3pi0Tag && !isHypo3pi0)
      {
        _errorCode = ErrorHandling::ErrorCodes::NO_ERROR;
        return _errorCode;
      }
      else
        goto omit1;
    }
      
    // Compare reconstructed clusters with MC truth for Six Gamma Vertex Reconstruction
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, _baseKin.g6takenSixFourTaken, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersSixFourTaken);

    // -----------------------------------------------------------------------------------------------------------------------

    omit1:
    // Reconstruct 6 gamma vertex using all six clusters
    _errorCode = _neutRec.ReconstructSixGammaVertex(_baseKin.cluster, _baseKin.neutralCluList, _baseKin.g6takenSix, _baseKin.bestError, KnerecSix, photonFourMomSix);

    if (_errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
    {
      if (!isHypo3pi0Tag && !isHypo3pi0)
      {
        _errorCode = ErrorHandling::ErrorCodes::NO_ERROR;
        return _errorCode;
      }
      else
        goto omit2;
    }

    // Compare reconstructed clusters with MC truth for Six Gamma Vertex Reconstruction
    _genVarClassifier.MCvsReconstructedClustersComparator(_baseKin.neutralCluList, _baseKin.g6takenSix, _dataAccess.GetPNum1(), _baseKin.ntmc, _dataAccess.GetMother(), _dataAccess.GetVtxMC(), _dataAccess.GetPidMC(), _dataAccess.GetKine(), _dataAccess.GetKinMom(), _baseKin.goodClustersSix);

    omit2:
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