#include "pocket_occlusion.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace
{
constexpr int direction_count = 192;
constexpr double probe_radius = 1.4;
constexpr double contact_gap = 0.6;
constexpr double max_gap = 2 * probe_radius;
constexpr double travel_limit = 2.0;
constexpr double overlap_tolerance = 0.30;

double dot(const Point& a, const Point& b)
{
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

const auto directions = [] {
    std::array<Point, direction_count> samples;
    for (int i = 0; i < direction_count; ++i)
        samples[i] = Point(Vector::Fibonacci_sphere_vertex(i, direction_count));
    return samples;
}();

struct Neighbor
{
    Point offset;
    double distance_squared;
    double radius;
};

struct SweepContact
{
    Point offset;
    double clearance_squared;
};

double available_translation(const std::vector<SweepContact>& contacts)
{
    double longest = 0;
    for (const Point& direction : directions)
    {
        double travel = travel_limit;
        for (const auto& contact : contacts)
        {
            const double projection = dot(direction, contact.offset);
            if (projection <= 0) continue;
            const double discriminant = projection*projection - contact.clearance_squared;
            if (discriminant <= 0) continue;

            // First intersection along the sweep, including collisions between endpoints.
            const double hit = contact.clearance_squared / (projection + std::sqrt(discriminant));
            travel = std::min(travel, hit);
            if (travel <= longest) break;
        }
        longest = std::max(longest, travel);
        if (longest == travel_limit) break;
    }
    return longest;
}
}

Box pocket_occlusion_bounds(const std::vector<Sphere>& ligand)
{
    const double infinity = std::numeric_limits<double>::infinity();
    Box bounds;
    bounds.x1 = bounds.y1 = bounds.z1 = infinity;
    bounds.x2 = bounds.y2 = bounds.z2 = -infinity;
    for (const auto& atom : ligand)
    {
        const double reach = atom.radius + max_gap;
        bounds.x1 = std::min(bounds.x1, atom.center.x - reach);
        bounds.y1 = std::min(bounds.y1, atom.center.y - reach);
        bounds.z1 = std::min(bounds.z1, atom.center.z - reach);
        bounds.x2 = std::max(bounds.x2, atom.center.x + reach);
        bounds.y2 = std::max(bounds.y2, atom.center.y + reach);
        bounds.z2 = std::max(bounds.z2, atom.center.z + reach);
    }
    return bounds;
}

bool intersects_pocket_occlusion_bounds(const Sphere& atom, const Box& bounds)
{
    const auto& p = atom.center;
    const double r = atom.radius;
    return p.x + r >= bounds.x1 && p.x - r <= bounds.x2
        && p.y + r >= bounds.y1 && p.y - r <= bounds.y2
        && p.z + r >= bounds.z1 && p.z - r <= bounds.z2;
}

PocketOcclusion measure_pocket_occlusion(const std::vector<Sphere>& ligand,
                                         const std::vector<Sphere>& receptor)
{
    PocketOcclusion result;
    if (ligand.empty()) return result;

    const Box bounds = pocket_occlusion_bounds(ligand);
    std::vector<const Sphere*> nearby;
    for (const auto& atom : receptor)
        if (intersects_pocket_occlusion_bounds(atom, bounds)) nearby.push_back(&atom);

    std::vector<Neighbor> self, pocket;
    std::vector<SweepContact> contacts;
    double area = 0, exposed_area = 0, packed_area = 0;
    for (size_t i = 0; i < ligand.size(); ++i)
    {
        const Sphere& atom = ligand[i];
        const double sr = atom.radius + probe_radius;
        const double patch_area = sr*sr;  // Common factor 4*pi/direction_count cancels.
        self.clear();
        pocket.clear();
        for (size_t j = 0; j < ligand.size(); ++j)
        {
            if (i == j) continue;
            const Sphere& other = ligand[j];
            const Point offset = other.center.subtract(atom.center);
            const double d2 = dot(offset, offset);
            const double reach = sr + other.radius + probe_radius;
            if (d2 < reach*reach) self.push_back({offset, d2, other.radius});
        }
        for (const Sphere* other : nearby)
        {
            const Point offset = other->center.subtract(atom.center);
            const double d2 = dot(offset, offset);
            const double radii = atom.radius + other->radius;
            if (d2 >= (radii + max_gap)*(radii + max_gap)) continue;
            pocket.push_back({offset, d2, other->radius});
            if (d2 < (radii + travel_limit)*(radii + travel_limit))
            {
                // An existing overlap is allowed to relax, with a small margin for roundoff and soft contacts.
                const double limit = std::max(0.0, std::min(radii, std::sqrt(d2)) - overlap_tolerance);
                if (limit > 0) contacts.push_back({offset, d2 - limit*limit});
            }
        }

        for (const Point& direction : directions)
        {
            const auto blocks_probe = [&](const Neighbor& other, double projection) {
                const double r = other.radius + probe_radius;
                return other.distance_squared + sr*sr - 2*sr*projection < r*r;
            };
            if (std::any_of(self.begin(), self.end(), [&](const Neighbor& other) {
                return blocks_probe(other, dot(direction, other.offset));
            })) continue;
            area += patch_area;
            bool buried = false;
            double gap = max_gap;
            for (const auto& other : pocket)
            {
                const double projection = dot(direction, other.offset);
                if (!blocks_probe(other, projection)) continue;
                buried = true;
                const double discriminant = other.radius*other.radius
                    - other.distance_squared + projection*projection;
                if (discriminant < 0) continue;
                const double chord = std::sqrt(discriminant);
                if (projection + chord < atom.radius) continue;
                gap = std::min(gap, projection - chord - atom.radius);
                if (gap <= contact_gap) break;
            }
            if (!buried) exposed_area += patch_area;
            const double closeness = std::min(1.0, (max_gap - gap)/(max_gap - contact_gap));
            packed_area += patch_area * closeness*closeness*(3 - 2*closeness);
        }
    }

    if (area > 0)
    {
        result.exposed_fraction = exposed_area/area;
        result.packing = packed_area/area;
    }
    result.free_translation = available_translation(contacts);
    const double confinement = 1 - 0.5 * result.free_translation/travel_limit;
    result.score = result.packing * confinement;
    return result;
}
