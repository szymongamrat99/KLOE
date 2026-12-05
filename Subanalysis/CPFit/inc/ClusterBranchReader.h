#pragma once

#include <ErrorLogs.h>
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

#include <vector>

class ClusterBranchReader
{
public:
  ClusterBranchReader(TChain &chain, const char *timeBranch)
      : reader_(&chain), x_(reader_, "Xcl"), y_(reader_, "Ycl"), z_(reader_, "Zcl"),
        time_(reader_, timeBranch), energy_(reader_, "Enecl") {}

  ErrorHandling::ErrorCodes Read(Long64_t entry, std::vector<Double_t> (&clusters)[5])
  {
    if (reader_.SetEntry(entry) != TTreeReader::kEntryValid)
      return ErrorHandling::ErrorCodes::TTREEREADER_FAIL;

    TTreeReaderArray<Double_t> *arrays[] = {&x_, &y_, &z_, &time_, &energy_};
    for (auto *array : arrays)
      if (array->GetSetupStatus() < 0)
        return ErrorHandling::ErrorCodes::BAD_BRANCH;

    for (std::size_t i = 0; i < 5; ++i)
      clusters[i].assign(arrays[i]->begin(), arrays[i]->end());
    return ErrorHandling::ErrorCodes::NO_ERROR;
  }

private:
  TTreeReader reader_;
  TTreeReaderArray<Double_t> x_, y_, z_, time_, energy_;
};
