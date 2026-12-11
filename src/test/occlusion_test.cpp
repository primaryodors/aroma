#include "../classes/atom.h"
#include "../classes/pocket_occlusion.h"
#include <algorithm>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sys/stat.h>

namespace
{
struct ResidueAtom
{
    Sphere sphere;
    int residue;
    bool alpha_carbon;
};

struct SavedPose
{
    int number = 1;
    int node = 0;
    double reported_score = std::numeric_limits<double>::quiet_NaN();
    bool disqualified = false;
    bool invalid_atom = false;
    bool complete_pocket_geometry = false;
    std::vector<Sphere> ligand;
    std::vector<ResidueAtom> receptor;
};

struct DockFile
{
    std::vector<SavedPose> poses;
    std::vector<ResidueAtom> original;
    int accepted = -1;
    bool finished = false;
    bool changed = false;
    bool unreadable = false;
};

bool starts_with(const std::string& line, const char* text)
{
    return line.compare(0, std::char_traits<char>::length(text), text) == 0;
}

size_t pdb_column_shift(const std::string& line)
{
    // The writer can extend the serial field past four digits.
    size_t end = 11;
    while (end < line.size() && line[end] >= '0' && line[end] <= '9') ++end;
    return end - 11;
}

bool parse_atom(const std::string& line, size_t shift, ResidueAtom& atom)
{
    if (line.size() < 78 + shift) return false;
    const std::string symbol = line[76 + shift] == ' ' ? line.substr(77 + shift, 1)
        : line.substr(76 + shift, 2);
    static std::map<std::string, float> radii;
    auto radius = radii.find(symbol);
    if (radius == radii.end())
    {
        if (!Atom::Z_from_esym(symbol.c_str())) return false;
        radius = radii.emplace(symbol, Atom(symbol.c_str()).vdW_radius).first;
    }
    if (radius->second <= 0) return false;

    try
    {
        const double x = std::stod(line.substr(30 + shift, 8));
        const double y = std::stod(line.substr(38 + shift, 8));
        const double z = std::stod(line.substr(46 + shift, 8));
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) return false;
        atom.sphere.center = Point(x, y, z);
        atom.sphere.radius = radius->second;
        atom.residue = std::stoi(line.substr(22 + shift, 4));
        atom.alpha_carbon = line.compare(12 + shift, 4, " CA ") == 0;
    }
    catch (const std::exception&)
    {
        return false;
    }
    return true;
}

DockFile read_dock(const char* path)
{
    DockFile dock;
    struct stat before, after;
    if (stat(path, &before))
    {
        dock.unreadable = true;
        return dock;
    }
    std::ifstream input(path);
    if (!input)
    {
        dock.unreadable = true;
        return dock;
    }
    SavedPose pose;
    bool block = false, original = false, original_ended = false;
    for (std::string line; std::getline(input, line);)
    {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (original)
        {
            if (line == "TER" || line == "END") original_ended = true;
            if (!starts_with(line, "ATOM  ")) continue;
            ResidueAtom atom;
            if (parse_atom(line, pdb_column_shift(line), atom)) dock.original.push_back(atom);
            continue;
        }
        if (block)
        {
            if (line == "END")
            {
                dock.poses.push_back(std::move(pose));
                pose = SavedPose{};
                block = false;
                continue;
            }
            const bool protein_atom = starts_with(line, "ATOM  ");
            if (!protein_atom && !starts_with(line, "HETATM")) continue;
            const size_t shift = pdb_column_shift(line);
            const bool ligand_atom = !protein_atom && line.size() >= 20 + shift
                && line.compare(17 + shift, 3, "LIG") == 0;
            if (!ligand_atom && !protein_atom) continue;
            ResidueAtom atom;
            if (!parse_atom(line, shift, atom)) pose.invalid_atom = true;
            else if (ligand_atom) pose.ligand.push_back(atom.sphere);
            else pose.receptor.push_back(atom);
            continue;
        }
        if (starts_with(line, "Pose: ")) pose.number = std::atoi(line.c_str() + 6);
        else if (starts_with(line, "Node: ")) pose.node = std::atoi(line.c_str() + 6);
        else if (starts_with(line, "Ligand pocket occlusion: ")) pose.reported_score = std::atof(line.c_str() + 25);
        else if (starts_with(line, "Ligand surface exposed fraction: ")) pose.complete_pocket_geometry = true;
        else if (starts_with(line, "Disqualified ")) pose.disqualified = true;
        else if (line == "PDBDAT:") block = true;
        else if (line == "Original PDB:") original = true;
        else if (starts_with(line, "Calculation time: ")) dock.finished = true;
        else if (line.find(" pose(s) found.") != std::string::npos)
        {
            char* end;
            const long count = std::strtol(line.c_str(), &end, 10);
            if (end != line.c_str() && std::string(end) == " pose(s) found." && count >= 0)
                dock.accepted = count;
        }
    }
    if (block || (original && !original_ended)) dock.finished = false;
    dock.unreadable = input.bad();
    dock.changed = stat(path, &after) || before.st_ino != after.st_ino
        || before.st_dev != after.st_dev || before.st_size != after.st_size
        || before.st_mtim.tv_sec != after.st_mtim.tv_sec
        || before.st_mtim.tv_nsec != after.st_mtim.tv_nsec;
    return dock;
}

std::vector<Sphere> receptor_geometry(const SavedPose& pose, const std::vector<ResidueAtom>& original,
                                      bool& restored)
{
    std::vector<Sphere> receptor;
    std::set<int> posed_residues;
    std::map<int, Point> posed_backbone;
    for (const ResidueAtom& atom : pose.receptor)
    {
        receptor.push_back(atom.sphere);
        if (!pose.complete_pocket_geometry)
        {
            posed_residues.insert(atom.residue);
            if (atom.alpha_carbon) posed_backbone.emplace(atom.residue, atom.sphere.center);
        }
    }
    if (pose.complete_pocket_geometry) return receptor;

    // The archived receptor supplies omitted residues in the same coordinate frame.
    // Every atom of a residue present in the pose comes from that pose.
    int matched = 0, aligned = 0;
    for (const ResidueAtom& atom : original)
    {
        if (!atom.alpha_carbon) continue;
        const auto it = posed_backbone.find(atom.residue);
        if (it == posed_backbone.end()) continue;
        ++matched;
        if (atom.sphere.center.get_3d_distance_squared(it->second) < 1.0) ++aligned;
    }
    if (matched < 3 || aligned*2 <= matched) return receptor;

    const Box bounds = pocket_occlusion_bounds(pose.ligand);
    for (const ResidueAtom& atom : original)
    {
        if (posed_residues.count(atom.residue)) continue;
        if (!intersects_pocket_occlusion_bounds(atom.sphere, bounds)) continue;
        receptor.push_back(atom.sphere);
        restored = true;
    }
    return receptor;
}

void csv_path(const char* path)
{
    std::cout << '"';
    for (; *path; ++path)
    {
        if (*path == '"') std::cout << '"';
        std::cout << *path;
    }
    std::cout << '"';
}

void write_csv_rows(const char* path, const DockFile& dock)
{
    const char* status = nullptr;
    if (dock.unreadable) status = "unreadable";
    else if (dock.changed || !dock.finished || dock.accepted < 0) status = "in_progress";
    else if (dock.poses.empty()) status = dock.accepted == 0 ? "no_pose" : "missing_coordinates";
    if (status)
    {
        csv_path(path);
        std::cout << ',' << status << ",,,,,,,,,\n";
        return;
    }

    for (const SavedPose& pose : dock.poses)
    {
        csv_path(path);
        if (pose.invalid_atom || pose.ligand.empty() || pose.receptor.empty())
        {
            std::cout << ",missing_coordinates," << pose.number << ',' << pose.node << ",,,,,,,\n";
            continue;
        }
        bool restored = false;
        const auto receptor = receptor_geometry(pose, dock.original, restored);
        const auto score = measure_pocket_occlusion(pose.ligand, receptor);
        status = dock.accepted == 0 ? "fallback" : pose.disqualified ? "disqualified" : "accepted";
        std::cout << ',' << status << ',' << pose.number << ',' << pose.node << ',';
        if (std::isfinite(pose.reported_score)) std::cout << pose.reported_score;
        std::cout << ',' << score.score << ',' << score.exposed_fraction << ',' << score.packing
                  << ',' << score.free_translation << ',' << (score.score >= occlusion_threshold_for_disquo)
                  << ',' << (restored ? "pose_plus_original" : "pose") << '\n';
    }
}

Sphere sphere(const Point& center, float radius = 1.7f)
{
    Sphere atom;
    atom.center = center;
    atom.radius = radius;
    return atom;
}

void check_geometry()
{
    const std::vector<Sphere> ligand{sphere(Point(0, 0, 0))};
    std::vector<Sphere> wall, crease, shell, wide_shell;
    for (int i = -2; i <= 2; ++i)
        for (int j = -2; j <= 2; ++j)
        {
            wall.push_back(sphere(Point(i*2.4, j*2.4, 3.5)));
            crease.push_back(sphere(Point(3.5, i*2.4, j*2.4)));
        }
    crease.insert(crease.end(), wall.begin(), wall.end());
    for (int i = 0; i < 42; ++i)
    {
        Point point(Vector::Fibonacci_sphere_vertex(i, 42));
        shell.push_back(sphere(Point(point.x*3.5, point.y*3.5, point.z*3.5)));
        wide_shell.push_back(sphere(Point(point.x*5.0, point.y*5.0, point.z*5.0)));
    }
    const auto free = measure_pocket_occlusion(ligand, {});
    const auto flat = measure_pocket_occlusion(ligand, wall);
    const auto corner = measure_pocket_occlusion(ligand, crease);
    const auto tight = measure_pocket_occlusion(ligand, shell);
    const auto wide = measure_pocket_occlusion(ligand, wide_shell);
    assert(free.score == 0 && free.exposed_fraction == 1 && free.free_translation == 2);
    assert(flat.score < corner.score && corner.score < tight.score);
    assert(corner.free_translation == 2 && tight.free_translation < 0.7);
    assert(tight.exposed_fraction < 0.02 && wide.score < tight.score*0.6);
    assert(corner.score < occlusion_threshold_for_disquo && tight.score > occlusion_threshold_for_disquo);

    for (Sphere& atom : shell)
    {
        const Point p = atom.center;
        atom.center = Point(12 + 0.8*p.x - 0.6*p.z, -8 + p.y, 20 + 0.6*p.x + 0.8*p.z);
    }
    const auto rotated = measure_pocket_occlusion({sphere(Point(12, -8, 20))}, shell);
    assert(std::abs(tight.score - rotated.score) < 0.025);
    std::cout << "Occlusion geometry checks passed. Wall " << flat.score << ", crease " << corner.score
              << ", wide enclosure " << wide.score << ", tight enclosure " << tight.score << '\n';
}

void check_receptor_replay()
{
    SavedPose pose;
    pose.ligand.push_back(sphere(Point(0, 0, 0)));
    pose.receptor = {
        {sphere(Point(0, 0, 3.5)), 1, true},
        {sphere(Point(0, 2.4, 3.5)), 2, true},
        {sphere(Point(2.4, 0, 3.5)), 3, true},
    };
    auto original = pose.receptor;
    original.push_back({sphere(Point(0, 0, -3.5)), 4, true});
    bool restored = false;
    assert(receptor_geometry(pose, original, restored).size() == 4 && restored);
    pose.complete_pocket_geometry = true;
    restored = false;
    assert(receptor_geometry(pose, original, restored).size() == 3 && !restored);
}
}

int main(int argc, char** argv)
{
    if (argc == 2 && std::string(argv[1]) == "--self-test")
    {
        check_geometry();
        check_receptor_replay();
        return 0;
    }
    if (argc >= 3 && std::string(argv[1]) == "--csv")
    {
        std::cout << "file,status,pose,node,reported_score,occlusion,exposed_fraction,packing,"
                  << "free_translation_a,meets_occlusion_limit,receptor_geometry\n" << std::setprecision(8);
        for (int i = 2; i < argc; ++i) write_csv_rows(argv[i], read_dock(argv[i]));
        return !std::cout;
    }
    if (argc != 2)
    {
        std::cerr << "Usage: occlusion_test DOCK_FILE | --csv DOCK_FILE ... | --self-test\n";
        return 2;
    }
    const DockFile dock = read_dock(argv[1]);
    if (!dock.unreadable && !dock.changed && !dock.poses.empty())
    {
        const SavedPose& pose = dock.poses.front();
        if (!pose.invalid_atom && !pose.ligand.empty() && !pose.receptor.empty())
        {
            bool restored = false;
            const auto receptor = receptor_geometry(pose, dock.original, restored);
            std::cout << "Occlusion: " << measure_pocket_occlusion(pose.ligand, receptor).score << '\n';
            return 0;
        }
    }
    std::cerr << "No readable pose coordinates in " << argv[1] << '\n';
    return 1;
}
