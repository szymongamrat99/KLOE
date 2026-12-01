#include "auxiliary_methods.h"

#include <kloe_class.h>
#include <GeneratedVariables.h>

namespace AuxiliaryMethods
{
  bool CheckVtxWithTwoTracks(const int howManyVertices, const std::vector<int> &iv, int &countVtx)
  {
    countVtx = 0;

    KLOE::pm00 obj;

    std::vector<Int_t> ivTmp = std::vector<Int_t>(iv.begin(), iv.end());
    std::unordered_map<Int_t, Int_t> mapTmp = obj.CountRepeatingElements(ivTmp);

    for (const auto &pair : mapTmp)
    {
      if (pair.second == 2)
      {
        countVtx++;
      }
    }

    return countVtx >= howManyVertices;
  }
}