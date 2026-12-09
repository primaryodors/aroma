#include <cassert>
#include <cstdio>
#include "../classes/search.h"

static void check_cavity_selection()
{
    Protein protein;
    assert(protein.add_sequence("AAA"));
    Cavity cavities[3];
    CPartial sphere;
    sphere.s.radius = 2;
    for (int i=1; i<=3; ++i)
    {
        AminoAcid* residue = protein.get_residue(i);
        sphere.s.center = Point(20*i,0,0);
        const Point offset = sphere.s.center.subtract(residue->get_CA_location());
        for (int atom=0; atom<residue->get_atom_count(); ++atom)
        {
            Atom* member = residue->get_atom(atom);
            member->move(member->loc.add(offset));
        }
        cavities[i == 3 ? 0 : 1].add_partial(sphere);
        if (i == 1) cavities[2].add_partial(sphere);
    }

    const std::vector<int> anchors = {1,2};
    assert(Search::pocket_cavity_candidates(&protein, cavities, 3, anchors, {}) == std::vector<int>{1});
    assert(Search::pocket_cavity_candidates(&protein, cavities, 3, anchors, {true,false,true}) == std::vector<int>{2});
    assert(Search::pocket_cavity_candidates(&protein, cavities, 3, anchors, {false,false,false}).empty());
    const std::vector<int> all = {0,1,2};
    assert(Search::pocket_cavity_candidates(&protein, cavities, 3, {}, {}) == all);
}

static void check_generic_geometry()
{
    Protein protein;
    assert(protein.add_sequence("SK"));
    AminoAcid* site = protein.get_residue(1);
    AminoAcid* wall = protein.get_residue(2);
    for (int i=0; i<wall->get_atom_count(); ++i)
        wall->get_atom(i)->move(Point(1000+i*10,1000,1000));
    Atom* oxygen = site->get_atom("OG");
    assert(oxygen);
    Point outward = oxygen->loc.subtract(site->get_atom("CB")->loc);
    outward.multiply(5/outward.magnitude());
    Point center = oxygen->loc.add(outward);
    const float open = Search::polar_site_availability(&protein, site, center);
    assert(open > 0.1f);

    // Absolute world coordinates cannot decide eligibility.
    const Point translation(31,-27,19);
    for (int i=0; i<site->get_atom_count(); ++i)
        site->get_atom(i)->move(site->get_atom(i)->loc.add(translation));
    center = center.add(translation);
    assert(fabs(Search::polar_site_availability(&protein, site, center)-open) < 0.001f);

    Point offsets[] = {Point(2.8,0,0), Point(-2.8,0,0), Point(0,2.8,0),
                       Point(0,-2.8,0), Point(0,0,2.8), Point(0,0,-2.8)};
    int heavy = 0;
    for (int i=0; i<wall->get_atom_count(); ++i)
    {
        Atom* atom = wall->get_atom(i);
        atom->move(Point(1000+i*10,1000,1000));
        if (atom->Z > 1 && heavy < 6) atom->move(oxygen->loc.add(offsets[heavy++]));
    }
    assert(heavy == 6);
    site->priority = true;
    assert(Search::polar_site_availability(&protein, site, center) == 0);
    for (int i=0; i<wall->get_atom_count(); ++i)
        wall->get_atom(i)->move(Point(1000+i*10,1000,1000));
    assert(fabs(Search::polar_site_availability(&protein, site, center)-open) < 0.001f);

    Cavity separate;
    SPartial sphere;
    outward.multiply(2);
    sphere.s.center = oxygen->loc.add(outward);
    sphere.s.radius = 3;
    separate.add_partial(sphere);
    site->priority = false;
    assert(separate.resnos_as_array(&protein, nullptr) == 0);
    site->priority = true;
    assert(separate.resnos_as_array(&protein, nullptr) == 0);
}

static void check_nonpolar_fallback()
{
    Protein protein;
    assert(protein.add_sequence("AAA"));
    Molecule ligand;
    assert(ligand.from_smiles("CC1=C(C(CCC1)(C)C)C=CC(=O)C", false));
    std::vector<LigandTarget> targets(ligand.get_heavy_atom_count()+8);
    assert(Search::identify_ligand_pairing_targets(&ligand, targets.data(), targets.size()) >= 2);
    AminoAcid* residues[] = {protein.get_residue(1), protein.get_residue(2), protein.get_residue(3), nullptr};
    BestBindingResult result;
    // An acceptor-only ligand can still use nonpolar contacts without a receptor donor.
    assert(Search::pair_targets(&protein, &ligand, targets.data(), residues,
        protein.get_region_center(1,3), &result));
    assert(result.pri_res && result.pri_tgt);
}

static void check_declared_center()
{
    Cavity cavity;
    CPartial partial;
    partial.s.radius = 2.5;
    partial.s.center = Point(6,11,6);
    cavity.add_partial(partial);
    // An adjacent connected cleft must not shift an explicitly declared site.
    for (int i=0; i<12; ++i)
    {
        partial.s.center = Point(2,14+i*0.1f,3);
        cavity.add_partial(partial);
    }
    Point declared(6,10.5,5.8);
    Point chosen = Search::pocket_starting_center(&cavity,declared);
    assert(chosen.get_3d_distance(declared) < 0.0001f);
    assert(chosen.get_3d_distance(cavity.get_center()) > 3);
    Point outside(9,9,7);
    chosen = Search::pocket_starting_center(&cavity,outside);
    assert(chosen.get_3d_distance(Point(6,11,6)) < 0.0001f);
    assert(cavity.point_inside_pocket(chosen));
    Cavity empty;
    assert(Search::pocket_starting_center(&empty,declared).get_3d_distance(declared) < 0.0001f);
    assert(Search::pocket_starting_center(nullptr,declared).get_3d_distance(declared) < 0.0001f);
}

int main()
{
    srand(1);
    check_declared_center();
    check_cavity_selection();
    check_generic_geometry();
    check_nonpolar_fallback();
    puts("Pocket selection and contact geometry checks passed.");
}
