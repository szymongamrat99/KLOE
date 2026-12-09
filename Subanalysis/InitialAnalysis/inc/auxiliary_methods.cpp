#include "auxiliary_methods.h"

#include <cmath>
#include <stdexcept>

namespace AuxiliaryMethods
{
  std::vector<int> CheckVtxWithTwoTracks(const std::vector<int> &iv,
                                         const std::vector<double> &curvature,
                                         const std::vector<int> &qualv)
  {
    if (iv.size() != curvature.size())
      throw std::invalid_argument("Vertex assignments and track curvatures have different sizes");

    std::vector<int> vtxList;
    for (std::size_t vertex = 0; vertex < qualv.size(); ++vertex)
    {
      if (qualv[vertex] != 1 && qualv[vertex] != -1)
        continue;
      int tracks = 0, positive = 0, negative = 0;
      for (std::size_t track = 0; track < iv.size(); ++track)
        if (iv[track] == static_cast<int>(vertex + 1))
        {
          ++tracks;
          if (std::isfinite(curvature[track]))
          {
            positive += curvature[track] > 0.;
            negative += curvature[track] < 0.;
          }
        }
      if (tracks == 2 && positive == 1 && negative == 1)
        vtxList.push_back(static_cast<int>(vertex + 1));
    }

    return vtxList;
  }
}