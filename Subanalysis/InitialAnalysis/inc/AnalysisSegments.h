#pragma once
#include <boost/progress.hpp>

#include <ErrorLogs.h>
#include <DataAccessWrapper.h>
#include <GeneratedVariables.h>
#include <const.h>

enum class EventAction
{
  PROCEED,
  SKIP_TO_CLEANUP,
  NEXT_EVENT
};

enum class PreselectionStep
{
  NEUTRAL_PART,
  CHARGED_PART_ONE_VTX,
  CHARGED_PART_TWO_VTX
};

class AnalysisSegments
{
public:
  // Constructor
  AnalysisSegments(const KLOE::DataAccessWrapper &dataAccess, const Int_t nPhotons, const Double_t minEnergy, const Int_t mctruthSignal, KLOE::BaseKinematics &baseKin, KLOE::pm00 &obj, ErrorHandling::ErrorLogs &logger);

  void MCTruthClassification();
  void GeneratedVariablesFetch(KLOE::KaonProperTimes &kaonTimesMC);


  ErrorHandling::ErrorCodes NeutralPartPreselectionChecks(std::vector<Int_t> &neuclulist);

  EventAction HandleResult(Int_t &mctruth, 
                           Bool_t &noError, 
                           Bool_t &passed, 
                           boost::progress_display &show_progress);

  // Error code getter
  ErrorHandling::ErrorCodes GetErrorCode() const { return _errorCode; }

private:
  const Int_t _nPhotons;
  const Double_t _minEnergy;
  const Int_t _mctruthSignal;
  KLOE::BaseKinematics &_baseKin;
  KLOE::pm00 &_obj;

  const KLOE::DataAccessWrapper &_dataAccess;
  ErrorHandling::ErrorLogs &_logger;

  // Generated variables classifier construction
  GeneratedVariables _genVarClassifier;

  std::map<PreselectionStep, Int_t> _preselectionStepCode = {
    {PreselectionStep::NEUTRAL_PART, -1},
    {PreselectionStep::CHARGED_PART_ONE_VTX, -1},
    {PreselectionStep::CHARGED_PART_TWO_VTX, -1}
  }; // -1 means, that the preselection step has not used yet
    // 0 means, that the preselection was not fulfilled
    // 1 means, that the preselection was fulfilled

  // Error code
  ErrorHandling::ErrorCodes _errorCode = ErrorHandling::ErrorCodes::NO_ERROR;
};