
#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include "search.h"

#ifndef _SCORING
#define _SCORING

class DockResult
{
    public:
    DockResult();
    DockResult(Protein* prot, Molecule* lig,
        Point search_size, int* addl_resno = nullptr,
        int pose = 1, Molecule** waters = nullptr, bool is_movie = false);
    DockResult(Protein* prot, Molecule* lig,
        int sphres, AminoAcid** reaches_spheroid, int* addl_resno = nullptr,
        int pose = 1, Molecule** waters = nullptr, bool is_movie = false);

    bool clashes_with(DockResult* other);
    DockResult merge(DockResult* other);

    float total_pose_enthalpy();
    void capture_coordinates(Protein* prot, Molecule* lig, Molecule** waters = nullptr);
    void restore_coordinates() const;
    bool has_coordinates() const { return mprot && mlig && !saved_coordinates.empty(); }
    bool is_better_fallback_than(const DockResult* other) const
    {
        return has_coordinates() && (!other || !other->has_coordinates()
            || (std::isfinite(kJmol) && (!std::isfinite(other->kJmol) || kJmol < other->kJmol)));
    }
    const std::vector<Molecule*>& water_molecules() const { return saved_waters; }
    const std::vector<Atom*>& metal_atoms() const { return saved_metals; }

    static void entropy(DockResult* dr, int rows, int columns);

    protected:
    void initialize(Protein* prot, Molecule* lig,
        int sphres, AminoAcid** reaches_spheroid, int* addl_resno,
        int pose, Molecule** waters, bool is_movie);

    public:
    int pose = 0;
    int auth = 0;
    float kJmol = 0;
    float ikJmol = 0;
    float kJmol_raw = 0;
    float interpot = 0;
    char** metric = nullptr;
    float* mkJmol = nullptr;
    float* mstab = nullptr;
    float* imkJmol = nullptr;
    #if compute_vdw_repulsion
    float* mvdWrepl = nullptr;
    float* imvdWrepl = nullptr;
    #endif
    Protein* mprot = nullptr;
    Molecule* mlig = nullptr;
    BestBindingResult* mbbr = nullptr;
    float estimated_TDeltaS = 0;
    float ligand_self = 0;
    float worst_energy = 0;
    float worst_nrg_aa = 0;
    Atom* worst_clash_1 = nullptr;
    Atom* worst_clash_2 = nullptr;
    #if compute_clashdirs
    float* residue_clash = nullptr;
    Vector* res_clash_dir = nullptr;
    #endif
    #if compute_missed_connections
    float* missed_connections = 0;
    #endif
    bool* is_mcr = nullptr;
    const char** mb_atom1_name = nullptr;
    const char** mb_atom2_name = nullptr;
    const char** mc_atom1_name = nullptr;
    const char** mc_atom2_name = nullptr;
    std::string pdbdat;
    std::string isomer;
    std::string miscdata;
    std::string contact_population_report;
    std::string atomlvl;
    float bytype[_INTER_TYPES_LIMIT];
    float ibytype[_INTER_TYPES_LIMIT];
    float proximity = 0;                    // How far the ligand center is from the node's center.
    float polsat = 0;
    float protclash = 0;
    float A100 = 0;
    float ligand_pocket_occlusion = 0;
    float ligand_surface_exposed_fraction = 1;
    float ligand_surface_packing = 0;
    float ligand_free_translation = 0;
    float ligand_solvation_energy = 0;
    float ligand_pocket_wet_energy = 0;
    float pocket_apo_hydration_energy = 0;
    float pocket_bound_hydration_energy = 0;
    float ligand_h2o_displacement_energy = 0;
    float pocket_ic_DeltaG_solvation = 0;
    float ic_disruption_energy = 0;
    float ligand_waters_energy = 0;         // Actual energy between ligand and water inside protein.
    bool do_output_colors = false;
    bool include_pdb_data = true;
    bool display_binding_atoms = false;
    bool display_clash_atoms = false;
    float energy_mult = 1;
    Pose ligpos;
    float ligvol;
    float cavity_filling = nan("unset");
    Atom* stay_close_ligand = nullptr;
    Atom* stay_close_protein = nullptr;
    Atom* stay_close2_ligand = nullptr;
    Atom* stay_close2_protein = nullptr;
    float ligand_surface_receptor_binding = 0;
    #if compute_lsrb
    Point* lsrb_points = nullptr;
    int nlsrb_points = 0;
    #endif
    float mcoord_charge_repulsion = 0;

    bool out_per_res_e = true;
    bool out_per_btyp_e = true;
    float out_itemized_e_cutoff = 0.01;
    bool out_lig_int_e = true;
    bool out_lig_pol_sat = false;
    bool out_prox = false;
    bool out_pro_clash = false;
    bool out_mc = false;
    bool out_vdw_repuls = false;
    bool movie_mode = false;

    bool disqualified = false;
    std::string disqualify_reason = "";

    private:
    std::vector<std::pair<Atom*, Point>> saved_coordinates;
    std::vector<Molecule*> saved_waters;
    std::vector<Atom*> saved_metals;
};

extern float init_total_binding_by_type[_INTER_TYPES_LIMIT];
extern float fin_total_binding_by_type[_INTER_TYPES_LIMIT];

extern float* initial_binding;
#if compute_vdw_repulsion
extern float* initial_vdWrepl;
#endif

std::ostream& operator<<(std::ostream& output, const DockResult& dr);

#endif
