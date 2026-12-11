#ifndef AROMA_POCKET_OCCLUSION_H
#define AROMA_POCKET_OCCLUSION_H

#include <vector>
#include "point.h"

struct PocketOcclusion
{
    double score = 0;
    double exposed_fraction = 1;
    double packing = 0;
    double free_translation = 0;  // Longest tested rigid translation, capped at 2 Å.
};

Box pocket_occlusion_bounds(const std::vector<Sphere>& ligand);
bool intersects_pocket_occlusion_bounds(const Sphere& atom, const Box& bounds);
PocketOcclusion measure_pocket_occlusion(const std::vector<Sphere>& ligand,
                                         const std::vector<Sphere>& receptor);

#endif
