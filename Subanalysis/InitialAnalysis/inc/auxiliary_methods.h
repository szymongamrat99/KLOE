#pragma once
#include <vector>

namespace AuxiliaryMethods
{
  std::vector<int> CheckVtxWithTwoTracks(const std::vector<int> &iv,
                                         const std::vector<double> &curvature,
                                         const std::vector<int> &qualv);
}