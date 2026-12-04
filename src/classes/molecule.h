
#include "intera.h"

#ifndef _MOLECULE
#define _MOLECULE

#include <vector>
#include <memory>
#include "progress.h"
#include "space.h"

// #define _solve_nonpol 2.1 / 84.5 / _kcal_per_kJ
// #define _solve_np2pol -6.9 / 19.9 / _kcal_per_kJ

// water solvation free energy
#define _solve_water -26.5

// methane solvation free energy
#define _solve_CH4 8.5
#define _surfarea_CH4 17.3

class Protein;

struct SMILES_Parenthetical
{
    Atom* startsfrom=0;
    char* smilesstr=0;
};

struct HistidineFlip
{
    Atom* H;
    Atom* C;
    Atom* N1;
    Atom* N2;
};

enum MovabilityType
{
    MOV_CAN_RECEN   =   0x8000,           // Molecule can move through space.
    MOV_CAN_AXIAL   =    0x800,           // Whole molecule can rotate in space.
    MOV_MC_AXIAL    =    0x400,           // Monte Carlo whole molecule rotations allowed.
    MOV_MUST_FLEX   =     0x80,           // Molecule's rotatable bonds are guaranteed free to rotate.
    MOV_MC_FLEX     =     0x40,           // Monte Carlo flexion is allowed.
    MOV_CAN_FLEX    =     0x20,           // Molecule's rotatable bonds may rotate if selected for flexion.
    MOV_ALL			=   0xfff0,
    MOV_NORECEN		=   0x0ff0,
    MOV_NOAXIAL     =   0xf0f0,
    MOV_FORCEFLEX   =     0xf0,
    MOV_FLEXONLY	=     0x70,
    MOV_PINNED      =     0x04,
    MOV_FLXDESEL    =     0x02,
    MOV_FORBIDDEN   =     0x0f,
    MOV_NONE		=     0x00,
    MOV_BKGRND      = 0x020000,
    MOV_CAN_CLASH   = 0x100000
};

enum MoleculeType
{
    MOLTYP_UNKNOWN,
    MOLTYP_LIGAND,
    MOLTYP_WATER,
    MOLTYP_AMINOACID
};

class Pose
{
public:
    Pose();
    Pose(Molecule* from_mol);
    Pose(const Pose& p);
    Pose& operator=(const Pose& p);
    Pose(Pose&& p) noexcept;
    Pose& operator=(Pose&& p) noexcept;
    ~Pose();
    void copy_state(Molecule* from_mol);
    bool matches_atom_layout(const Molecule* molecule) const;
    void restore_state(Molecule* to_mol, bool allow_pinned = false);
    void restore_state_relative(Molecule* to_mol, const char* rel_atom_name = "");
    float total_atom_motions();
    void reset();
    bool has_data();
    void deallocate();
    float position_error(Pose* relative_to);

protected:
    int sz = 0;
    Point* saved_atom_locs = nullptr;
    int* saved_atom_Z = nullptr;
    char** saved_atom_name = nullptr;
    int nsaved_atom = 0;
    Molecule* saved_from = nullptr;
};


class HydrogenRotationCache;

class Molecule
{
    friend class Pose;
    friend class HydrogenRotationCache;

public:
    Molecule();
    Molecule(const char* name);
    Molecule(const char* name, const char* smiles_string);
    Molecule(const char* name, Atom** collection);
    Molecule(const Molecule& copyfrom);
    Molecule(Molecule** monomers);
    virtual ~Molecule();
    void set_name(const char* new_name)
    {
        name = new char[strlen(new_name)+2];
        strcpy(name, new_name);
    }
    void add_monomer(Molecule* toadd);
    void make_multimer(int n);
    // TODO: linkages between monomers.
    Molecule* get_monomer(int i);

    // Load and save functions.
    int from_sdf(const char* sdf_dat);		// returns number of atoms loaded.
    bool save_sdf(FILE* outf);
    bool save_sdf(FILE* outf, Molecule** included_ligands);
    void save_pdb(FILE* outf, int atomno_offset=0, bool endpdb = true);
    int from_pdb(FILE* inf, bool het_only = false);  // returns number of atoms loaded.
    void identify_acidbase();				// called within every load.
    bool from_smiles(char const * smilesstr, bool use_parser = true);
    void clear_cache();

    // Getters.
    const char* get_name() const
    {
        return name;
    }
    int get_atom_count() const
    {
        return atcount;
    }
    int get_heavy_atom_count() const;
    int get_bond_count(bool unidirectional) const;
    float get_molecular_wt();
    Atom* get_nearest_atom(Point loc) const;
    Atom* get_nearest_atom(Point loc, const char* esym, bool ignore_backbone = true) const;
    Atom* get_nearest_atom(Point loc, intera_type capable_of, int sgn_polarity = any_element) const;
    Atom* get_nearest_heavy_atom(Point loc) const;
    Atom* get_nearest_atom_to_line(Point A, Point B) const;
    Atom* get_nearest_heavy_atom_to_line(Point A, Point B) const;
    bool intersects(Point A, Point B) const;
    Atom* get_farthest_atom(Point loc) const;
    Box get_bounding_box() const;				// Return the +x+y+z vertex of a bounding box, including vdW radii, if center={0,0,0}.
    float get_volume();
    float get_surface_area(bool polaronly = false, bool overwrite_atom_areas = true);
    float get_exposed_surface_area(Molecule** neighbors, bool polaronly = false, bool overwrite_atom_areas = true);
    float get_charge() const;
    int is_residue();
    Atom* is_thiol();                           // Return the thiol sulfur, if exists.
    bool is_water();
    float pi_stackability(bool include_backbone = false);

    // Spatial functions.
    Point get_barycenter(bool bond_weighted = false) const;
    virtual void move(Vector move_amt, bool override_residue = false);
    virtual void move(Point move_amt, bool override_residue = false);
    virtual void recenter(Point new_location);
    const Point* obtain_vdW_surface(float density);
    Atom** get_vdW_vertex_atoms()
    {
        return vdw_vertex_atom;
    }
    int get_vdW_vertex_count()
    {
        return vdw_vertex_count;
    }
    int get_atom_vdW_vertex_count(Atom* a);
    void wipe_vdw_surface();
    void rotate(Vector* Vector, float theta, bool bond_weighted = false);
    void rotate(LocatedVector vec, float theta);
    void rotate(Rotation rot);
    void rotate(Rotation rot, Point origin);
    bool shielded(Atom* a, Atom* b) const;
    static bool shielded_by_atoms(Atom* a, Atom* b, const std::vector<Atom*>& blockers);
    float correct_structure(int iters = 500);
    float close_loop(Atom** path, float closing_bond_cardinality);
    float sum_interatomic_distances();
    bool is_chiral();
    void mirror();
    float total_eclipses();
    void crumple(float theta);					// Randomly rotate all rotatable bonds by +/- the specified angle.
    void mangle();                              // Randomize the locations of atoms.
    float distance_to(Molecule* other_mol);
    std::vector<Atom*> longest_dimension();
    float get_atom_bond_length_anomaly(Atom* atom, Atom* ignore = nullptr, bool energprob = false);
    float get_atom_bond_angle_anomaly(Atom* atom, Atom* ignore = nullptr, bool energprob = false);
    // TODO: add a function for torsional strain and test cyclopropane ~= 24.5 kJ/mol.
    float refine_structure(int generations = _evolution_default_generations,
                           float mutation_rate = _default_mutation_rate,
                           int pop_size = _default_population_size,
                           Molecule** ligands = nullptr,
                           Progressbar* pgb = nullptr
                          );
    float total_bond_strain();
    float bond_strain_for_structure_refinement();
    int atoms_inside_sphere(Sphere container, bool* byindex, float radius_multiplier = 1);     // If byindex is not null, sets byindex[n] to true for atoms inside the sphere, but does not set to false.
    float occlusion(Molecule** ligands);
    float occlusion(Molecule* ligand);
    Point polar_barycenter();
    float contained_by_space(Space* container);
    float space_filling(Space* container);
    void optimize();
    Space* to_space();
    static Space** mols_to_spaces(Molecule** ligands);

    // Atom functions.
    Atom* add_atom(const char* elemsym, const char* aname, Atom* bond_to, const float bcard);
    Atom* add_atom(const char* elemsym, const char* aname, const Point* location, Atom* bond_to, const float bcard, const int charge = 0);
    void add_existing_atom(Atom* to_add);
    void append_existing_atom(Atom* to_add);            // similar to add_existing_atom() but does not change molecule pointer or residue number
    char** get_atom_names() const;
    Atom* get_atom(const char* aname) const;
    Atom* get_atom(const int a_idx) const
    {
        return atoms[a_idx];
    }
    Atom* get_atom_by_pdbidx(const int pdbidx) const;
    int count_atoms_by_element(const char* esym);
    Point get_atom_location(const char* aname);
    Point get_atom_location(int idx);
    int atom_idx_from_ptr(Atom* a);
    void delete_atom(Atom* a);
    void delete_all_atoms();
    int get_hydrogen_count();
    virtual void hydrogenate(bool steric_only = false);
    virtual void dehydrogenate();
    void clear_atom_binding_energies();
    int has_hbond_donors() const;
    int has_hbond_acceptors() const;                    // N+ is not an h-bond acceptor.
    int has_pi_atoms(bool include_backbone = false);
    bool protonate();
    bool deprotonate(Atom* which = nullptr);
    void propagate_stays();
    bool identify_Schiff_amine(Atom** N, Atom** H1, Atom** H2);
    bool identify_Schiff_carbonyl(Atom** C, Atom** O);

    // Bond functions.
    Bond** get_rotatable_bonds(bool include_can_flip = true);
    Bond** get_all_bonds(bool unidirectional);
    void clear_all_bond_caches();					// Call this any time you add or remove an atom.
    bool rotate_bond(const Bond* rot8b, const float angle);
    void do_histidine_flip(HistidineFlip* hf);
    void identify_conjugations();
    bool check_Greek_continuity();
    Molecule* create_Schiff_base(Molecule* other);      // Return a water molecule.

    // Ring functions.
    int identify_rings();
    int get_num_rings() const;
    int add_ring(Atom** atoms);
    bool ring_is_coplanar(int ringid);
    bool ring_is_aromatic(int ringid) const;
    Point get_ring_center(int ringid);
    Vector get_ring_normal(int ringid);
    Atom** get_ring_atoms(int ringid);
    int get_ring_num_atoms(int ringid);
    void identify_cages();

    // Interaction functions.
    float get_internal_clashes(bool subtract_baseline = false, bool include_backbone = true);
    bool flexion_clashes_allowed(float previous_clashes);
    void minimize_internal_clashes();
    float get_base_clashes()
    {
        return base_internal_clashes;
    }
    float get_base_mclashes()
    {
        return base_intermol_clashes;
    }
    float get_intermol_clashes(Molecule* ligand);
    float get_intermol_clashes(Molecule** ligands);
    static float total_intermol_clashes(Molecule** ligands);
    float get_worst_clash();
    Interaction get_intermol_binding(Molecule* ligand, bool subtract_clashes = true, bool priority_boost = false, Bond* selfish = nullptr, Protein* shielding_protein = nullptr);
    Interaction get_intermol_binding(Molecule** ligands, bool subtract_clashes = true, bool priority_boost = false, Bond* selfish = nullptr, Protein* shielding_protein = nullptr);
    Interaction get_atom_binding(Atom* a);
    float get_intermol_potential(Molecule* ligand, bool disregard_distance = false);
    float get_intermol_potential(Molecule** ligands, bool disregard_distance = false);
    float hydrophilicity();
    float solvent_free_energy(float epsilon = 80.0, float kappa = 0.316, bool compute_surface_area = true);
    float solvent_bound_energy(Molecule** neighbors);
    float get_intermol_polar_sat(Molecule* ligand);
    float get_intermol_contact_area(Molecule* ligand, bool hydrophobic_only = false);
    Interaction conformer_binding(Molecule** nearby, Space* cavity = nullptr);
    void mutual_closest_atoms(Molecule* mol2, Atom** atom1, Atom** atom2);
    void mutual_closest_hbond_pair(Molecule* mol2, Atom** atom1, Atom** atom2);
    float get_total_mclashes();
    Interaction optimize_intermol_contact(Molecule* ligand);

#if compute_vdw_repulsion
    float get_vdW_repulsion(Molecule* ligand);
#endif

    float bindability_by_type(intera_type type, bool include_backbone = false);

    static Interaction total_intermol_binding(Molecule** ligands);

    static void conform_molecules(Molecule** molecules, int iterations = 50,
                                  void (*callback)(int, Molecule**) = nullptr,
                                  void (*progress)(float) = nullptr,
                                  int min_iter = 0,
                                  Space* cavity = nullptr
                                 );

    static void conform_molecules(Molecule** molecules, Molecule** background, int iterations = 50,
                                  void (*callback)(int, Molecule**) = nullptr,
                                  void (*progress)(float) = nullptr,
                                  Space* cavity = nullptr
                                 );

    void quick_conform(Molecule** background, int iterations = 25);

    void conform_atom_to_location(int atom_idx, Point target, int iterations = 50, float optimal_distance = 0);
    void conform_atom_to_location(const char* atom_name, Point target, int iterations = 20, float optimal_distance = 0);
    void conform_atom_to_location(Atom* a, Atom* target, int iterations = 50, float optimal_distance = 0);
    Vector motion_to_optimal_contact(Molecule* ligand);

    // Returns the sum of all possible atom-molecule interactions if all distances and anisotropies were somehow optimal.
    float get_atom_mol_bind_potential(Atom* a);
    float find_mutual_max_bind_potential(Molecule* other, Atom** result_mine = nullptr, Atom** result_other = nullptr);
    bool check_stays();
    bool check_stays_dry();
    void enforce_stays(float amount=1, void (*stepscb)(std::string mesg) = nullptr);

    float get_springy_bond_satisfaction();

    void reset_conformer_momenta();
    Atom** get_most_bindable(int max_num = 3);						// Return the atoms with the greatest potential intermol binding.
    Atom** get_most_bindable(int max_num, Atom* for_atom);
    Atom* get_most_polar(int sgn_polarity = -1);                    // <0 means hb acceptor, >0 means hb donor, 0 means any.
    Atom* get_most_metal_coord(Atom *metal);

    float similar_atom_proximity(Molecule* other);

    void allocate_mandatory_connections(int mcmax);
    void add_mandatory_connection(Molecule* addmol);
    void remove_mandatory_connection(Molecule* rmvmol);
    void zero_mandatory_connection_cache();
    void delete_mandatory_connections();

    // Debug stuff.
#if debug_break_on_move
    void set_atoms_break_on_move(bool break_on_move)
    {
        if (atoms)
        {
            int i;
            for (i=0; atoms[i]; i++) atoms[i]->break_on_move = break_on_move;
        }
    }
#endif

    bool echo_iters = false;
    MovabilityType movability = MOV_ALL;
    float lastbind = 0;
    float lastbind_history[10];
    float lastshielded = 0;
    float lastmc = 0;
    HistidineFlip** hisflips = nullptr;
    Bond* springy_bonds = nullptr;
    int springy_bondct = 0;
    bool been_flexed = false;
    bool priority = false;
    Atom *coordmtl = nullptr;
    Atom *mcoord_atom = nullptr;
    Molecule** mclashables = nullptr;
    Atom *clash1 = nullptr, *clash2 = nullptr;
    Atom *best_intera = nullptr, *best_other_intera = nullptr;
    Molecule* best_interactor = nullptr;
    int eclipse_hash = 0;
    Atom *stay_close_mine = nullptr, *stay_close_other = nullptr;
    Atom *stay_close2_mine = nullptr, *stay_close2_other = nullptr;
    Molecule *stay_close_water = nullptr, *stay_close_mol = nullptr, *stay_close2_mol = nullptr;
    float stay_close_tolerance = 0, stay_close_optimal = 2, stay_close2_optimal = 2;
    bool is_ic_res = false;
#define CONECTS_MAX 256
    int nconects = 0;
    Atom *conecta1[CONECTS_MAX], *conecta2[CONECTS_MAX];
    float conectcard[CONECTS_MAX];

protected:

    HydrogenRotationCache* hydrogen_rotation_cache = nullptr;
    struct ShieldingQuery;
    struct ShieldingNode
    {
        float low[3], high[3];
        int begin, end, next;
    };
    mutable std::vector<ShieldingNode> shielding_nodes;
    mutable std::uint64_t shielding_revision = 0;
    mutable Atom** shielding_atoms = nullptr;
    mutable int shielding_count = -1;
    int build_shielding_node(int begin, int end) const;
    void refresh_shielding_index() const;
    bool shielded(Atom* a, Atom* b, const ShieldingQuery& query) const;

    Atom** atoms = 0;
    int atcount = 0;
    int atcallocd = 0;
    char* name = 0;
    char* smiles = 0;
    Molecule** monomers = nullptr;
    int nmonomers = 0;
    float clash_worst = 0;
    Point* vdw_surface = nullptr;
    Atom** vdw_vertex_atom = nullptr;
    int vdw_vertex_count = 0;
    Atom*** paths = nullptr;
    void clear_paths();
    Ring** rings = nullptr;
    Bond** rotatable_bonds = nullptr;
    bool immobile = false;
    bool doing_bkbend = false;
    float base_internal_clashes = 0;					// Baseline computed internal clashes due to unavoidably close atoms.
    float base_intermol_clashes = 0;
    float base_eclipses = 0;
    std::string sdfgen_aboutline = "";
    Molecule** mandatory_connection = nullptr;
    float* last_mc_binding = nullptr;
    Atom** most_bindable = nullptr;
    Pose* iterbegan = nullptr;
    int iters_without_change = 0;
    Molecule* glued_to = nullptr;                       // For Schiff bases and the like.
    Interaction glued_energy = 0;
    Atom *glued_atom_mine = nullptr, *glued_atom_other = nullptr;
    float glued_atoms_r = 0;

    // For intermol conformer optimization:
    float lmx=0,lmy=0,lmz=0;			// Linear momentum xyz.
    float amx=0,amy=0,amz=0;			// Angular momentum xyz.

    bool from_smiles(char const * smilesstr, Atom* ipreva);
    int smlen = 0;
    SMILES_Parenthetical* paren;
    int spnum = 0;
    MoleculeType mol_typ = MOLTYP_UNKNOWN;

    void find_paths();
    int path_contains_atom(int path_idx, Atom* a);
    int path_get_length(int path_idx);
    Atom* path_get_terminal_atom(int path_idx);
    void copy_path(int old_idx, int new_idx);
    bool path_is_subset_of(int short_path, int long_path);
    void echo_path(int idx);
    int aidx(Atom* a);
    void reallocate();
    void atoms_from_multimers();
    float fsb_lsb_anomaly(Atom* first, Atom* last, float lcard, float bond_length);
    void make_coplanar_ring(Atom** ring_members, int ringid);
    void recenter_ring(int ringid, Point new_ring_cen);
    void rotate_ring(int ringid, Rotation rot);
    bool in_same_ring(Atom* a, Atom* b);
    float get_atom_error(int atom_idx, LocatedVector* best_lv, bool hemispherical = true);
    Interaction intermol_bind_for_multimol_dock(Molecule* othermol, bool allow_clash);
    Interaction intermol_bind_for_multimol_dock(Molecule* othermol, Bond* selfish, bool allow_clash,
                                               bool include_internal = true);
    static Interaction cfmol_multibind(Molecule* mol, Molecule** nearby_mols, Bond* selfish = nullptr,
                                       Space* cavity = nullptr);
    bool faces_any_ligand(Molecule** ligands);
    float octant_occlusion(Molecule** ligands);
    double solvation_from_surface_areas(double totalsurf, double polsurf);

public:
    const int& num_monomers = nmonomers;
    const Molecule* glued_to_mol()
    {
        return glued_to;
    }
    void check_glued_bond();

    float memoized_internal_clashes = 0.0f;
    float memoized_total_eclipses = 0.0f;
    bool has_memoized_clashes = false;
    void memoize_clashes()
    {
        memoized_internal_clashes = get_internal_clashes();
        // Pose restoration can leave bond eclipse caches from the trial geometry.
        if (rotatable_bonds) for (int i=0; rotatable_bonds[i]; i++)
            rotatable_bonds[i]->eclipse_hash = 0;
        memoized_total_eclipses = total_eclipses();
        has_memoized_clashes = true;
    }
    void invalidate_memoized_clashes()
    {
        has_memoized_clashes = false;
    }
    float get_memoized_internal_clashes()
    {
        if (!has_memoized_clashes) memoize_clashes();
        return memoized_internal_clashes;
    }
    float get_memoized_total_eclipses()
    {
        if (!has_memoized_clashes) memoize_clashes();
        return memoized_total_eclipses;
    }
};

// A cache confined to one terminal hydrogen rotation sweep; only invariant terms are reused.
class HydrogenRotationCache
{
    friend class Molecule;
    struct Pair
    {
        struct Shield
        {
            bool valid = false, blocked = false;
            float first_angle = 0, second_angle = 0;
        };
        float distance = -1;
        bool bounds_valid = false;
        float low[3] = {}, high[3] = {};
        bool fixed_force = false;
        bool valid = false;
        float first_angle = 0, second_angle = 0;
        Interaction energy;
        Vector missed;
        Vector incoming;
        float incoming_potential = 0;
        float potential = 0;
        float by_type[_INTER_TYPES_LIMIT] = {};
        bool owner_checked = false, owner_static = false;
        Shield own_shield, neighbor_shield;
    };
    Molecule& owner;
    HydrogenRotationCache* previous = nullptr;
    std::vector<Molecule*> neighbors;
    std::vector<int> offsets;
    std::vector<int> rows;
    std::vector<Pair> pairs;
    double moving_low[3] = {}, moving_high[3] = {};
    int stride = 0;
    std::uint64_t internal_revision = 0;
    bool internal_valid = false;
    float internal_clashes = 0;
    int offset_for(Molecule** ligands) const;
    Pair* pair_for(int atom, int offset, int neighbor_atom);
    float current_internal_clashes();
    Interaction binding(Pair* pair, Atom* a, Atom* b);
    bool shielded(Pair* pair, Molecule& host, Atom* a, Atom* b, const Molecule::ShieldingQuery& query);
public:
    HydrogenRotationCache(Molecule& molecule, Bond* axis, AminoAcid** nearby, bool enabled = true);
    ~HydrogenRotationCache();
    HydrogenRotationCache(const HydrogenRotationCache&) = delete;
    HydrogenRotationCache& operator=(const HydrogenRotationCache&) = delete;
};

float g_total_mclash(void* mol);
bool mclash_delta(void* mol, float previous_mclashes);

extern float conformer_momenta_multiplier;
extern float conformer_tumble_multiplier;
extern bool allow_ligand_360_tumble;
extern bool allow_ligand_360_flex;
extern float cavity_stuffing;
extern float clash_fleeing;
extern float _momentum_rad_ceiling;
extern Molecule *worst_clash_1, *worst_clash_2;
extern float worst_mol_clash;
extern Molecule global_water;
extern FILE* audit;
extern bool cfmols_have_metals;
extern float intermol_covalent_enthalpy;
extern Atom* tmp_binding_atoms[1024];
extern bool selfish_side_chains;

#if _dbg_improvements_only_rule
extern Molecule** check_mols;
extern Molecule* check_ligand;
extern bool excuse_deterioration;
#endif

#endif

