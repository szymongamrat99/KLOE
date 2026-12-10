#pragma once

#include "initialanalysis.hpp"

int RunKsTagFlow(TChain &chain, Controls::FileType &fileTypeOpt, ErrorHandling::ErrorLogs &logger,
                 KLOE::pm00 &obj, bool singleFile, Int_t jobNumber, bool threePi0);
