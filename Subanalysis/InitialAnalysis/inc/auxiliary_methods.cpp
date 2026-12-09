#include "auxiliary_methods.h"

#include <kloe_class.h>
#include <GeneratedVariables.h>

namespace AuxiliaryMethods
{
  std::vector<int> CheckVtxWithTwoTracks(const std::vector<int> &iv)
  {
    std::vector<int> vtxList;
    KLOE::pm00 obj;

    std::vector<Int_t> ivTmp = std::vector<Int_t>(iv.begin(), iv.end());
    std::unordered_map<Int_t, Int_t> mapTmp = obj.CountRepeatingElements(ivTmp);

    for (const auto &pair : mapTmp)
    {
      if (pair.second == 2)
      {
        vtxList.push_back(pair.first);
      }
    }

    return vtxList;
  }
}