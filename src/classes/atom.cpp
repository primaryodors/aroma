
#include <cmath>
#include <iostream>
#include <cstring>
#include <algorithm>
#include <cstdio>
#include <unistd.h>
#include <climits>
#include <unordered_set>
#include "atom.h"

#define _DBGMOVES 0
#define _DBGGEO 0

using namespace std;

std::atomic<std::uint64_t> Atom::spatial_revision{0};

/*const char* elements[] = {"n","H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe","Cs","Ba","La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac","Th","Pa","U","Np","Pu","Am","Cm","Bk","Cf","Es","Fm","Md","No","Lr",
						  "Rf","Db","Sg","Bh","Hs","Mt","Ds","Rg","Cn","Nh","Fl","Mc","Lv","Ts","Og",NULL
						 };*/
char* Atom::elem_syms[_ATOM_Z_LIMIT];	// Allow for future exapnsion of the periodic table.
float Atom::vdW_radii[_ATOM_Z_LIMIT];
float Atom::electronegativities[_ATOM_Z_LIMIT];
float Atom::ioniz_energies[_ATOM_Z_LIMIT];
float Atom::elec_affinities[_ATOM_Z_LIMIT];
float Atom::atomic_weights[_ATOM_Z_LIMIT];
int Atom::valences[_ATOM_Z_LIMIT];
int Atom::geometries[_ATOM_Z_LIMIT];

float (*conj_get_charge)(void* lconjugation) = nullptr;
float (*preflex_cb)(void*) = nullptr;
bool (*postflex_cb)(void*,float) = nullptr;

#if _dbg_atom_mov_to_clash
void (*movclash_cb)(Atom* caller, void* prot) = nullptr;
void *movclash_prot = nullptr;
bool movclash_justtesting = false;
#endif

void Atom::read_elements()
{
    if (read_elem_syms) return;
    FILE* pf = fopen("data/elements.dat", "rb");
    if (pf)
    {
        char buffer[1024];
        while (!feof(pf))
        {
            char* got = fgets(buffer, 1003, pf);
            if (!got) break;
            if (buffer[0] != '#')
            {
                char** words = chop_spaced_words(buffer);
                if (!words) continue;

                if (words[0])
                {
                    int lZ = atoi(words[0]);
                    if (lZ && words[1])
                    {
                        elem_syms[lZ] = new char[3];
                        strcpy(elem_syms[lZ], words[1]);
                        // cout << words[6] << endl;

                        if (words[2]) vdW_radii[lZ] = atof(words[2]);
                        if (words[3]) electronegativities[lZ] = atof(words[3]);
                        if (words[4]) atomic_weights[lZ] = atof(words[4]);
                        if (words[5]) valences[lZ] = atoi(words[5]);
                        if (words[6])
                        {
                            geometries[lZ] = atoi(words[6]);
                            if (words[6][1] == 'p') geometries[lZ] = -geometries[lZ];

                            if (words[7])
                            {
                                ioniz_energies[lZ] = atof(words[7]);
                                if (words[8])
                                {
                                    elec_affinities[lZ] = atof(words[8]);
                                }
                            }
                        }
                    }
                }

                delete[] words;
            }
            buffer[0] = 0;
        }
        fclose(pf);
        read_elem_syms = true;
    }
    else
    {
        char buffer[PATH_MAX];
        char* got = getcwd(buffer, PATH_MAX);
        cout << "ERROR elements.dat not found in " << buffer << ".\n";
    }
}

void Atom::figure_out_valence()
{
    // Subtract successive 2, 6, 6, 10, 10, 14, 14 from Z until you can't.
    int sub, lsub, subt, sh, z;
    lsub = sub = sh = 2;
    z = m_Z;
    while (z >= sub)
    {
        z -= sub;
        subt = sub;
        if (sub == lsub)
        {
            sh += 4;
            sub += sh;
        }
        lsub = subt;
    }

    if (sub > 8 && z > 4) z -= (sub-8);

    if (z > 0) family = z;
    if (z == 0) family = 8;

    if (elem_syms[m_Z] && geometries[m_Z])
    {
        valence = valences[m_Z];
        geometry = geometries[m_Z];
        if (valence > abs(geometry)) cout << "ERROR Valence for " << elem_syms[m_Z] << " exceeds geometry! Check values in elements.dat are correct.\n";
    }
    else
    {

        valence = 0;

        // If the remainder < 8, that's your geometry. Valence = geometry up until 4.
        if (z < 8)
        {
            geometry = valence = z;
            // If the next subtractor minus the remainder < 4, that's your valence.
            valence = (geometry <= 4) ? geometry : (8 - geometry);
            if (geometry == 3) geometry = 4;
        }

        if (!geometry) geometry = (m_Z <= 2) ? m_Z : 8;

        // Except: elements 7 and 8 are tetrahedral, and 9 has a geometry of 1.
        if (m_Z == 7 || m_Z == 8) geometry = 4;
        if (m_Z == 9 || m_Z == 17 || m_Z == 35 || m_Z == 53) geometry = 1;

        // Elements 29, 30, 48, 80, 82 have a valence of 2 and geometry of 4; 47, 79, 81 have a valence of 1 and geometry of 4.
        if (m_Z == 29 || m_Z == 30 || m_Z == 48 || m_Z == 80 || m_Z == 82)
        {
            valence = 2;
            geometry = 4;
        }
        if (m_Z == 47 || m_Z == 79 || m_Z == 81 || m_Z == 111)
        {
            valence = 1;
            geometry = 4;
        }
        if (m_Z == 72 || m_Z == 104)
        {
            valence = geometry = 4;
        }

        // Otherwise, assume a valence of 3 and a geometry of 4.
        if ((m_Z >= 23 && m_Z <= 28)
                ||
                (m_Z >= 41 && m_Z <= 46)
                ||
                (m_Z >= 57 && m_Z <= 71)
                ||
                (m_Z >= 73 && m_Z <= 78)
                ||
                (m_Z >= 91 && m_Z <= 103)
                ||
                (m_Z >= 105 && m_Z <= 110)
           )
        {
            valence = 3;
            geometry = 4;
        }

        if (valence < 0) valence = 3;
        if (valence > 8) valence = 8;
    }
    origgeo = geometry;

    if (valence > abs(geometry)) throw VALENCE_EXCEEDS_GEOMETRY;

    if (m_Z >=  21 && m_Z <=  30) family = HEAVYMETAL;
    if (m_Z >=  39 && m_Z <=  48) family = HEAVYMETAL;
    if (m_Z >=  57 && m_Z <=  71) family = LANTHANIDE;
    if (m_Z >=  72 && m_Z <=  80) family = HEAVYMETAL;
    if (m_Z >=  89 && m_Z <= 103) family = ACTINIDE;
    if (m_Z >= 104 && m_Z <= 112) family = HEAVYMETAL;

    elecn = electronegativities[m_Z];
    Eaffin = elec_affinities[m_Z];
    at_wt = atomic_weights[m_Z];
    Eion = ioniz_energies[m_Z];
    location.weight = at_wt;
    vdW_rad = vdW_radii[m_Z];
    Sphere s;
    s.radius = vdW_rad;
    molsurf_area = s.area();
}

int Atom::Z_from_esym(const char* elem_sym)
{
    read_elements();

    if (!strcmp(elem_sym, "*")) return any_element;

    int i;
    for (i=1; elem_syms[i]; i++)
    {
        if (!strcmp(elem_sym, elem_syms[i]))
        {
            return i;
            break;
        }
    }

    return 0;
}

Atom::Atom(const char* elem_sym)
{
    int l = strlen(elem_sym);
    char buffer[l+2];
    bool mkpi = false;
    strcpy(buffer, elem_sym);
    while (l>0 && buffer[l-1] == '+')
    {
        charge++;
        buffer[l-1] = 0;
        l--;
    }
    while (l>0 && buffer[l-1] == '-')
    {
        charge--;
        buffer[l-1] = 0;
        l--;
    }

    if (buffer[0] >= 'a' && buffer[0] <= 'z')
    {
        mkpi = true;
        buffer[0] &= 0x5f;
    }

    m_Z = Z_from_esym(buffer);

    reciprocity = false;
    used = 0;

    figure_out_valence();
    if (mkpi) aromatize();

    bonded_to = new Bond[abs(geometry)+4];
    int i;
    for (i=0; i<geometry; i++) bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;
    strcpy(aa3let, "LIG");
    residue = 999;
}

Atom::Atom(const char* elem_sym, const Point* l_location)
{
    location.x = l_location->x;
    location.y = l_location->y;
    location.z = l_location->z;
    location.weight = at_wt;

    m_Z = Z_from_esym(elem_sym);

    reciprocity = false;
    used = 0;

    figure_out_valence();

    bonded_to = new Bond[abs(geometry)+4];
    int i;
    for (i=0; i<geometry; i++) bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;
    strcpy(aa3let, "LIG");
    residue = 999;
}

Atom::Atom(const char* elem_sym, const Point* l_location, const float lcharge)
{
    location.x = l_location->x;
    location.y = l_location->y;
    location.z = l_location->z;
    location.weight = at_wt;
    charge = origchg = lcharge;

    m_Z = Z_from_esym(elem_sym);

    reciprocity = false;
    used = 0;

    figure_out_valence();

    bonded_to = new Bond[abs(geometry)];
    int i;
    for (i=0; i<geometry; i++) bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;
    strcpy(aa3let, "LIG");
    residue = 999;
}

Atom::Atom(FILE* is)
{
    char buffer[1024], res3let[5];
    int resno=0;
    init_nulls(buffer, 1024);

    while (1)
    {
        char* got = fgets(buffer, 1022, is);
        if (!got) break;
        char** words = chop_spaced_words(buffer);

        if (words)
        {
            if (!strcmp(words[0], "ATOM")
                    ||
                    !strcmp(words[0], "HETATM")
               )
            {
                try
                {
                    resno = atoi(words[4]);
                    strcpy(res3let, words[3]);

                    char esym[7] = {0,0,0,0,0,0,0};
                    if (words[2][0] >= '0' && words[2][0] <= '9')
                        strcpy(esym, &words[2][1]);
                    else
                        strcpy(esym, words[2]);

                    int i;
                    if (words[10])
                    {
                        esym[0] = words[10][0];
                        esym[1] = words[10][1] | 0x20;
                        if (esym[1] < 'a') esym[1] = 0;
                        else esym[2] = 0;
                    }
                    else if (words[9] && words[9][0] >= 'A')
                    {
                        esym[0] = words[9][0];
                        esym[1] = words[9][1] | 0x20;
                        if (esym[1] < 'a') esym[1] = 0;
                        else esym[2] = 0;
                    }
                    else
                    {
                        for (i=1; i<6; i++)
                        {
                            if (!esym[i+1]) esym[i] = 0;
                            if (esym[i+1] >= '0' && esym[i+1] <= '9') esym[i]=0;
                            if (i>1) esym[i] = 0;
                            if (!esym[i]) break;
                        }
                        esym[1] |= 0x20;
                    }

                    set_name(words[2]);

                    m_Z = Z_from_esym(esym);
                    if (!m_Z && !strcmp(name, "OXT")) m_Z = 8;

                    reciprocity = false;
                    used = 0;

                    figure_out_valence();
                    bonded_to = new Bond[abs(geometry)];
                    for (i=0; i<geometry; i++) bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;

                    Point aloc(atof(words[5]), atof(words[6]),atof(words[7]));
                    location = aloc;

                    residue = atoi(words[4]);
                    strcpy(aa3let, words[3]);

                    char* strcharge = 0;
                    int chgoff = strlen(esym);
                    if (words[10])
                    {
                        if (words[10][chgoff-1] && words[10][chgoff]) strcharge = &words[10][chgoff];
                    }
                    else if (words[9])
                    {
                        if (words[9][0] == esym[0]
                                &&
                                words[9][chgoff-1]
                                &&
                                words[9][chgoff]
                           ) strcharge = &words[9][chgoff];
                    }

                    if (strcharge)
                    {
                        if 		(!strcmp(strcharge, "+")) charge = 1;
                        else if	(!strcmp(strcharge, "++")) charge = 2;
                        else if	(!strcmp(strcharge, "-")) charge = -1;
                        else if	(!strcmp(strcharge, "--")) charge = -2;
                        else if (atoi(strcharge)) charge = atoi(strcharge);
                        origchg = charge;
                        // cout << aa3let << residue << ":" << name << " has charge " << charge << endl;
                    }

                    return;
                }
                catch (int ex)
                {
                    cout << "Failed to read PDB data. Please inspect the following line for errors:" << endl;
                    cout << buffer << endl;
                    throw 0xbadda7a;
                }
            }
        }
        buffer[0] = 0;
    }
}

Atom::Atom(const Atom &cf)
{
    pK = cf.pK;
    pdbidx = cf.pdbidx;
    residue = cf.residue;
    aaletter = cf.aaletter;
    strcpy(aa3let, cf.aa3let);
    region = new char[cf.region ? strlen(cf.region)+1 : 8]{};
    if (cf.region) strcpy(region, cf.region);
    is_backbone = cf.is_backbone;
    set_name(cf.name ? cf.name : "");
    mirror_geo = cf.mirror_geo;
    flip_mirror = cf.flip_mirror;
    dnh = cf.dnh;
    EZ_flip = cf.EZ_flip;
    pdbchain = cf.pdbchain;
    molsurf_area = cf.molsurf_area;
    m_Z = cf.m_Z;
    location = cf.location;
    valence = cf.valence;
    origgeo = cf.origgeo;
    geometry = origgeo;
    bonded_to = new Bond[abs(geometry)+4];
    at_wt = cf.at_wt;
    vdW_rad = cf.vdW_rad;
    elecn = cf.elecn;
    Eion = cf.Eion;
    Eaffin = cf.Eaffin;
    charge = cf.charge;
    origchg = cf.origchg;
    acidbase = cf.acidbase;
    polarity = cf.polarity;
    polar_calcd = cf.polar_calcd;
    thiol = cf.thiol;
    family = cf.family;
    swapped_chirality = cf.swapped_chirality;
    chirality_unspecified = cf.chirality_unspecified;
    recursion_counter = cf.recursion_counter;
    is_imidazole_like = cf.is_imidazole_like;
}

void Atom::set_name(const char* value)
{
    const auto size = strlen(value) + 1;
    auto* replacement = new char[std::max(size, std::size_t{5})]{};
    memcpy(replacement, value, size);
    delete[] name;
    name = replacement;
}

Atom::~Atom()
{
    /*if (region) delete[] region;
    if (name) delete[] name;
    if (bonded_to) delete[] bonded_to;*/

    if (geov) delete[] geov;

    if (bonded_to)
    {
        int i;
        for (i=0; i<geometry; i++)
            if (bonded_to[i].atom2)
                bonded_to[i].atom2->unbond(this);
    }
}

void Atom::unbond(Atom* atom2)
{
    // if (atom2) cout << "Unbonding " << atom2->name << " from " << name << endl;
    geometry_dirty = true;
    atom2->geometry_dirty = true;
    picache = -1;
    atom2->picache = -1;
    if (bonded_to)
    {
        int i;
        for (i=0; i<geometry; i++)
        {
            if (bonded_to[i].atom2 == atom2)
            {
                if (bonded_to[i].cardinality >= 2) geometry += (int)(bonded_to[i].cardinality - 1);
                if (!reciprocity)
                {
                    bonded_to[i].atom2->reciprocity = true;
                    #if _dbg_infinite_loops
                    cout << "Calling recursive Atom::unbond()..." << endl << flush;
                    #endif
                    bonded_to[i].atom2->unbond(this);		// RECURSION!
                    bonded_to[i].atom2->reciprocity = false;
                }
                bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;
                bonded_to[i].cardinality=0;
                bonded_to[i].can_rotate=0;
            }
        }
    }

    condense_bondedtos();
}

void Atom::unbond_all()
{
    int i;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2)
        {
            bonded_to[i].atom2->reciprocity = true;
            #if _dbg_infinite_loops
            cout << "Calling recursive Atom::unbond() from unbond_all()..." << endl << flush;
            #endif
            bonded_to[i].atom2->unbond(this);		// Potential for recursion!
            bonded_to[i].atom2->reciprocity = false;

            bonded_to[i].atom2 = nullptr;
            bonded_to[i].cardinality=0;
            bonded_to[i].can_rotate=0;
        }
    }
}

const char* Atom::get_elem_sym()
{
    return elem_syms[m_Z];
}

Sphere Atom::get_sphere()
{
    Sphere s;
    s.center = location;
    s.radius = vdW_rad;
    return s;
}

void Bond::fetch_moves_with_atom2(Atom** result)
{
    int i;
    if (!check_moves_with_cache())
    {
        result[0] = nullptr;
        return;
    }

    // Not calling init_nulls() for performance reasons.
    for (i=0; moves_with_atom2[i]; i++)
        result[i] = moves_with_atom2[i];
    result[i] = nullptr;
}

void Bond::fetch_moves_rigidly_with_atom2(Atom** result)
{
    int i;
    if (!check_moves_with_cache() || !moves_rigidly_with_atom2)
    {
        result[0] = nullptr;
        return;
    }

    // Not calling init_nulls() for performance reasons.
    for (i=0; moves_rigidly_with_atom2[i]; i++)
        result[i] = moves_rigidly_with_atom2[i];
    result[i] = nullptr;
}

bool Bond::ensure_moves_with_no_backbone()
{
    int i;
    if (!check_moves_with_cache()) return true;

    // Not calling init_nulls() for performance reasons.
    for (i=0; moves_with_atom2[i]; i++)
    {
        if (moves_with_atom2[i]->is_backbone) return false;
    }
    return true;
}

bool Atom::move(Point* pt, bool delgeo)
{
    #if debug_break_on_move
    if (break_on_move) throw 0xb16fa7012a96eca7;
    #endif

    if (isnan(pt->x) || isnan(pt->y) || isnan(pt->z))
    {
        return false;
    }

    // if (residue==198 || residue==277) throw 0xbadc0de;
    if (!strcmp(name, "S1") && pt->y > 15)
    {
        location.y += 0.00001;
    }

    #if _dbg_soft_metal
    if (is_metal() || !strcmp(name, "Cu"))
    {
        cout << name << " moved." << endl;
    }
    #endif

    spatial_revision.fetch_add(1, std::memory_order_relaxed);
    location = *pt;
    location.weight = at_wt;
    if (delgeo)
    {
        if (geov) delete[] geov;
        geov = NULL;
        geometry_dirty = true;
    }

    #if _dbg_atom_mov_to_clash
    // if (movclash_cb && movclash_prot) movclash_cb(this, movclash_prot);
    #endif

    if (location.magnitude() > 1e5) throw 0xbadc0de;
    return true;
}

void Atom::condense_bondedtos()
{
    int i, l;
    Bond tmp[geometry*2+2];
    for (i=0; i<geometry; i++)
    {
        tmp[i] = bonded_to[i];
    }
    for (i=0; i<geometry; i++) bonded_to[i].atom1 = bonded_to[i].atom2 = nullptr;
    for (i=l=0; i<geometry; i++)
    {
        if (tmp[i].atom2)
            bonded_to[l++] = tmp[i];
    }
}

bool Atom::move_rel(Vector* v)
{
    #if debug_break_on_move
    if (break_on_move) throw 0xb16fa7012a96eca7;
    #endif

    if (isnan(v->phi) || isnan(v->theta) || isnan(v->r))
    {
        return false;
    }

    move(location.add(v));
    return true;
}

int Atom::move_assembly(Point* pt, Atom* excluding)
{
    if (!excluding) return 0;
    int bi = get_idx_bond_between(excluding);
    Bond* palin = excluding->get_bond_between(this);
    Atom* atoms[palin->count_moves_with_atom2()+2];
    palin->fetch_moves_with_atom2(atoms);
    if (!atoms[0]) return 0;

    if (isnan(pt->x) || isnan(pt->y) || isnan(pt->z))
    {
        return false;
    }

    //cout << "Moving assembly starting with " << name << " excluding " << excluding->name << endl;

    int i, atomct=0;
    Vector mov, alignv;

    mov = v_from_pt_sub(*pt, location);
    alignv = v_from_pt_sub(excluding->location, *pt);

    get_geometry_aligned_to_bonds();
    Point center, alignp(&alignv), changeme(&geov[bi]);

    Rotation rot = align_points_3d(&changeme, &alignp, &center);

    Point a0loc = location;
    a0loc = a0loc.add(&mov);
    a0loc = rotate3D(&a0loc, pt, &rot);

    #if debug_break_on_move
    if (break_on_move) throw 0xb16fa7012a96eca7;
    #endif

    move(a0loc);
    atomct++;
    //cout << "Motion includes " << name << endl;

    for (i=0; atoms[i]; i++)
    {
        #if debug_break_on_move
        if (atoms[i]->break_on_move) throw 0xb16fa7012a96eca7;
        #endif

        // atoms[i]->move_rel(mov);
        Point aloc = atoms[i]->location;
        aloc = aloc.add(&mov);
        aloc = rotate3D(&aloc, pt, &rot);
        atoms[i]->move(aloc);
        if (atoms[i]->geov) delete[] atoms[i]->geov;
        atoms[i]->geov = NULL;
        atomct++;
        //cout << "Motion includes " << atoms[i]->name << endl;
    }

    return atomct;
}

float Atom::get_charge()
{
    return charge;
}

float Atom::hydrophilicity_rule()
{
    float total = 0;

    if (is_polar())
    {
        if (is_amide()) total += 1.5 * fabs(is_polar());
        else total += fabs(is_polar());
    }
    else if (m_Z == 7 || m_Z == 8) total += 1;
    else if (m_Z == 15) total += 0.666;
    else if (m_Z == 16 && is_bonded_to("H")) total += 0.5;
    else if (family == PNICTOGEN) total += 0.25;
    else if (family == CHALCOGEN) total += 0.25;
    else if (family == HALOGEN)
    {
        if (is_bonded_to("H") || is_bonded_to(CHALCOGEN)) total += 1;
    }

    total += 1.5*fabs(get_charge());

    return total;
}

Bond::Bond()
{
    atom1 = atom2 = nullptr;
    moves_with_atom2 = moves_rigidly_with_atom2 = nullptr;
    cardinality = 0;
    can_rotate = false;
}

Bond::Bond(Atom* a, Atom* b, int card)
{
    atom1 = a;
    atom2 = b;
    cardinality = card;
    can_rotate = (card == 1);
}

Bond::~Bond()
{
    if (moves_with_atom2) delete[] moves_with_atom2;
    if (moves_rigidly_with_atom2) delete[] moves_rigidly_with_atom2;
}

void Atom::fetch_bonds(Bond** result)
{
    if (location.magnitude() > 1e5) throw 0xbadc0de;
    if (!bonded_to)
    {
        result[0] = nullptr;
        return;
    }

    if (geometry > 10)
    {
        result[0] = nullptr;
        return;
    }

    int i;
    if (!geometry || geometry<0 || isnan(geometry)) geometry=4;
    try
    {
        for (i=0; i<geometry; i++)
        {
            result[i] = nullptr;
        }

        for (i=0; i<geometry; i++)
        {
            if (abs((__int64_t)(this) - (__int64_t)bonded_to[i].atom1) > memsanity) break;
            if (!bonded_to[i].atom1) continue;
            if (!bonded_to[i].atom1->m_Z) continue;
            result[i] = &bonded_to[i];
        }
        result[i] = nullptr;
        result[geometry] = nullptr;
    }
    catch (int e)
    {
        result[0] = nullptr;
    }
}

void Atom::clear_all_moves_cache()
{
    if (!bonded_to) return;
    int i;
    for (i=0; i<geometry; i++) bonded_to[i].clear_moves_with_cache();
    if (geov) delete[] geov;
    geov = NULL;
}

int Atom::get_bonded_atoms_count()
{
    if (!bonded_to) return 0;
    int i, retval=0;
    for (i=0; i<geometry; i++) if (bonded_to[i].atom2) retval++;
    return retval;
}

float Atom::get_bond_card_sum()
{
    if (!bonded_to) return 0;
    int i;
    float retval=0;
    for (i=0; i<geometry; i++) if (bonded_to[i].atom2) retval+=bonded_to[i].cardinality;
    return retval;
}

int Atom::get_num_lone_pairs()
{
    if (!bonded_to) return 0;
    int bc = get_bonded_atoms_count();
    if (is_metal()) return max(0, geometry-bc);
    else if (is_pi()) return max(0, 3-bc);
    else return max(0, 4-bc);
}

int Atom::get_bonded_heavy_atoms_count()
{
    if (!bonded_to) return 0;
    int i, retval=0;
    for (i=0; i<geometry; i++) if (bonded_to[i].atom2 && bonded_to[i].atom2->m_Z > 1) retval++;
    return retval;
}

float Atom::is_bonded_to(Atom* latom2)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2 == latom2) return bonded_to[i].cardinality;
    }
    return 0;
}

bool Atom::shares_bonded_with(Atom* atom2)
{
    if (!bonded_to) return false;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2 && abs(reinterpret_cast<long>(bonded_to[i].atom2) - reinterpret_cast<long>(this)) < memsanity)
            if (bonded_to[i].atom2->is_bonded_to(atom2)) return true;
    return false;
}

bool Atom::check_Greek_continuity()
{
    if (!residue) return true;
    if (is_backbone) return true;
    if (m_Z < 5) return true;
    if (!strcmp(name, "OXT")) return true;
    int a = greek_from_aname(name);
    if (a <= 0) return true;
    if (!origgeo) return true;

    int i;
    for (i=0; i<origgeo; i++)
    {
        if (!bonded_to[i].atom2) continue;
        int b = greek_from_aname(bonded_to[i].atom2->name);
        if (b>=0 && b == a-1)
        {
            if (!bonded_to[i].atom2->is_bonded_to(this)) throw 0xface;
            else return true;
        }
    }

    return false;
}

Atom* Atom::is_bonded_to(const char* element, const Atom* ti)
{
    if (location.magnitude() > 1e5) throw 0xbadc0de;
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2 && ti != bonded_to[i].atom2)
            if (!strcmp(element, "*")
                ||
                !strcmp(bonded_to[i].atom2->get_elem_sym(), element)
               )
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to_Z(const int target_Z, const Atom* ti)
{
    if (location.magnitude() > 1e5) throw 0xbadc0de;
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2 && ti != bonded_to[i].atom2)
            if (target_Z == 0 || bonded_to[i].atom2->Z == target_Z)
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to_Z(const int target_Z, const int lcardinality)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if ((target_Z == 0 || bonded_to[i].atom2->Z == target_Z)
                && fabs(bonded_to[i].cardinality - lcardinality) <= 0.25)
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to_charged_H()
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (bonded_to[i].atom2->Z == 1 && bonded_to[i].atom2->origchg)
                return bonded_to[i].atom2;
    return nullptr;
}

int Atom::num_bonded_to(const char* element)
{
    if (!bonded_to) return 0;
    int i, j=0;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (!strcmp(bonded_to[i].atom2->get_elem_sym(), element)
               )
                j++;
    return j;
}

int Atom::num_bonded_to_in_ring(const char* element, Ring* member_of)
{
    if (!bonded_to) return 0;
    int i, j=0;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (!strcmp(bonded_to[i].atom2->get_elem_sym(), element)
                &&
                bonded_to[i].atom2->is_in_ring(member_of)
               )
                j++;
    return j;
}

Bond* Atom::get_bond_between(Atom* atom2)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (bonded_to[i].atom2 == atom2)
                return &bonded_to[i];
    return 0;
}

Bond* Atom::get_bond_between(const char* bname)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (bonded_to[i].atom2 && !strcmp( bonded_to[i].atom2->name, bname ))
                return &bonded_to[i];
    return 0;
}

int Atom::get_idx_bond_between(Atom* atom2)
{
    if (!bonded_to) return -1;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (bonded_to[i].atom2 == atom2)
                return i;
    return -1;
}

Atom* Atom::is_bonded_to(const char* element, const int lcardinality)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (!strcmp(bonded_to[i].atom2->get_elem_sym(), element)
                    &&
                    fabs(bonded_to[i].cardinality - lcardinality) <= 0.25
               )
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to(const int family)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (   
                bonded_to[i].atom2->get_family() == family
               )
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to(const int family, const int lcardinality)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (    
                bonded_to[i].atom2->get_family() == family
                &&
                bonded_to[i].cardinality == lcardinality
               )
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::is_bonded_to_pi(const int family, const bool other_atoms_pi)
{
    if (!bonded_to) return 0;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2)
            if (    
                bonded_to[i].atom2->get_family() == family
                &&
                bonded_to[i].atom2->is_pi() == other_atoms_pi
               )
                return bonded_to[i].atom2;
    return 0;
}

Atom* Atom::get_heavy_atom()
{
    if (!bonded_to) return this;
    if (Z > 1) return this;
    int i;
    for (i=0; i<geometry; i++)
        if (bonded_to[i].atom2 && bonded_to[i].atom2->m_Z > 1)
            return bonded_to[i].atom2;
    return this;
}

bool Atom::is_nearest_hydrogen(Atom *to)
{
    if (Z > 1) return false;            // no, because it isn't a hydrogen.
    Atom* heavy = get_heavy_atom();
    if (!heavy || heavy == this) return false;
    int i;
    float r = distance_to(to);
    for (i=0; i<heavy->geometry; i++)
    {
        Atom* a = heavy->bonded_to[i].atom2;
        if (!a) continue;
        if (a == this) continue;
        if (a->Z > 1) continue;
        if (a->distance_to(to) < r) return false;
    }
    return true;
}

Bond* Atom::bond_to(Atom* latom2, float lcard)
{
    if (!latom2) return nullptr;
    int i;

    geometry_dirty = true;
    polar_calcd = false;
    picache = -1;
    if (!mol && latom2->mol)
    {
        mol = latom2->mol;
    }

    // if (this < latom2 && m_Z > 1 && latom2->m_Z > 1) cout << "Bond " << name << cardinality_printable(lcard) << latom2->name << endl;

    if (geov) delete[] geov;
    geov = NULL;

    // TODO: This will fail if creating a nitrate or a sulfite.
    if (lcard>=2 && !reciprocity)
    {
        geometry -= (lcard-1);
        latom2->geometry -= (lcard-1);
        if (geov) delete[] geov;
        geov=0;
        latom2->geov=0;
    }

    if (!reciprocity && !bonded_to[0].atom2)
    {
        mirror_geo = (geometry==3 && lcard >= 1.5 && lcard<=2) ? 0 : -1;
        //if (mirror_geo >= 0) cout << name << " mirrors the geometry of " << latom2->name << "(" << latom2->geometry << ")" << endl;
    }

    for (i=0; i<geometry; i++)
    {
        if (!bonded_to[i].atom2)
        {
            bonded_to[i].atom1 = this;
            bonded_to[i].atom2 = latom2;
            bonded_to[i].cardinality = lcard;
            bonded_to[i].can_rotate = (lcard == 1
                                       && m_Z != 1
                                       && latom2->m_Z != 1
                                      );		// Later when we look for rings we update this.

            if (!reciprocity)
            {
                latom2->reciprocity = true;
                latom2->bond_to(this, lcard);
                latom2->reciprocity = false;

                geo_rot_1.v.r = geo_rot_2.v.r = 0;
            }

            return &bonded_to[i];
        }
    }

    return nullptr;
}

Point average_of_atom_locs(Atom** atoms)
{
    int i;
    Point result(0,0,0);
    if (!atoms) return result;

    for (i=0; atoms[i]; i++)
    {
        result = result.add(atoms[i]->loc);
    }
    if (i) result.multiply(1.0/i);

    return result;
}

float Atom::is_polar()
{
    if (!polar_calcd)
    {
        #if conj_charge_as_polarity
        if (family != TETREL && conjugation && (Z > 1 || (bonded_to[0].atom2 && bonded_to[0].atom2->family != TETREL)))
        {
            polarity = sgn(is_conjugated_to_charge());
            polar_calcd = true;
            return polarity;
        }
        #endif

        int i, j, n=0;

        n = 0;
        polarity = 0;
        for (i=0; i<valence; i++)
        {
            if (bonded_to[i].atom2)
            {
                n++;

                float f = (bonded_to[i].atom2->elecn - elecn);
                if (m_Z==1 && bonded_to[i].atom2->family == TETREL) f = 0;

                // TODO: What on earth is this cosine thing doing here, also why is this j loop nestled inside the i loop?
                /* for (j=0; j<valence; j++)
                {
                    if (j==i) continue;
                    if (!bonded_to[j].atom2) continue;
                    float e = (bonded_to[j].atom2->elecn - elecn);
                    e *= cos(find_3d_angle(bonded_to[i].atom2->location, bonded_to[j].atom2->location, location));
                    f += e;
                } */

                polarity += f;
                #if _dbg_polar_calc
                if (!residue) cout << "# " << name << " is bonded to " << bonded_to[i].atom2->name << " " << f << ", ";
                #endif
            }
        }

        if (n) polarity /= n;
        #if _dbg_polar_calc
        if (!residue) cout << "# / " << n << " = polarity " << polarity << endl;
        #endif

        if (charge) polarity += charge;
        polar_calcd = true;
    }
    #if _dbg_polar_calc
    // if (!residue) cout << "# " << name << " has polarity " << polarity << endl;
    #endif

    return polarity;
}

float Atom::get_acidbase()
{
    if (fabs(acidbase) < 0.000001) acidbase = 0;
    return acidbase;
}

int Atom::is_thio()
{
    if (!thiol)
    {
        if (m_Z == 1)
        {
            if (is_bonded_to("S")) thiol = 1;
            else if (is_bonded_to("Se")) thiol = 0.5;
            else if (is_bonded_to("Te")) thiol = 0.2;
        }
        else if (family == CHALCOGEN && m_Z > 8 && is_bonded_to("H"))
        {
            if (m_Z == 16) thiol = -1;
            else if (m_Z == 34) thiol = -0.5;
            else if (m_Z == 52) thiol = -0.2;
        }
    }
    return thiol;
}

bool Atom::is_metal()
{
    switch (m_Z)
    {
    case 1:
    case 2:
    case 5:
    case 6:
    case 7:
    case 8:
    case 9:
    case 10:
    case 14:
    case 15:
    case 16:
    case 17:
    case 18:
    case 34:
    case 35:
    case 36:
    case 53:
    case 54:
    case 85:
    case 86:
        return false;

    default:
        return true;
    }
}

bool Atom::can_coord_metals()
{
    if ((family == CHALCOGEN || family == PNICTOGEN) && elecn >= 2.08) return true;
    return false;
}

bool Atom::is_pi()
{
    if (picache >= 0) return (picache>0);
    if (!bonded_to)
    {
        picache = 0;
        return false;
    }

    int i, n;
    if (family == TETREL)
    {
        n=0;
        for (i=0; i<geometry; i++)
        {
            if (bonded_to[i].atom2) n++;
        }

        if (n > 3)
        {
            picache = 0;
            return false;
        }
    }

    if (m_Z == 1)
    {
        if (bonded_to[0].atom2 && bonded_to[0].atom2->m_Z > 1) return bonded_to[0].atom2->is_pi();
    }

    if (family == PNICTOGEN && is_bonded_to_pi(TETREL, true) && !is_bonded_to(CHALCOGEN))
    {
        picache = 1;
        return true;
    }
    if (family == CHALCOGEN && is_bonded_to_pi(TETREL, true) && !is_bonded_to(PNICTOGEN))
    {
        picache = 1;
        return true;
    }

    for (i=0; i<valence; i++)
    {
        if (bonded_to[i].cardinality > 1 && bonded_to[i].cardinality <= 2)
        {
            picache = 1;
            return true;
        }
    }

    picache = 0;
    return false;
}

int Atom::get_geometry()
{
    if (valence==4 && !is_pi()) geometry = valence;
    if ((family == PNICTOGEN || family == CHALCOGEN) && m_Z < 10 && !is_pi()) geometry = 4;
    return geometry;
}

bool Atom::is_amide()
{
    if (family == PNICTOGEN)
    {
        if (bonded_to)
        {
            int i;
            for (i=0; i<geometry; i++)
            {
                Atom* C = bonded_to[i].atom2;
                if (C)
                {
                    int fam = C->get_family();
                    int m_Z = C->m_Z;
                    if (m_Z != 1 && fam != TETREL) return false;
                    else
                    {
                        Atom* O = C->is_bonded_to(CHALCOGEN, 2);
                        if (O) return true;
                        O = C->is_bonded_to(CHALCOGEN);
                        if (O && is_pi() && C->is_pi()) return true;
                    }
                }
            }
        }
    }

    return false;
}

bool Atom::is_aldehyde()
{
    if (family == CHALCOGEN)
    {
        Atom* C = is_bonded_to(TETREL, 2);
        if (C && C->is_bonded_to("H")) return true;
    }
    else if (family == TETREL)
    {
        if (is_bonded_to(CHALCOGEN, 2) && is_bonded_to("H")) return true;
    }
    else if (m_Z == 1)
    {
        Atom* C = is_bonded_to(TETREL);
        if (C && C->is_bonded_to(CHALCOGEN, 2)) return true;
    }
    return false;
}

void Atom::set_aa_properties()
{
    if (!aaletter) return;
    if (!name) return;

    // https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5441424/
    if (false!=strcmp(name, "O"))
    {
        polarity = -1;
        return;
    }

    if (false!=strcmp(name, "N"))
    {
        return;
    }

    if (false!=strcmp(name, "H")
            ||
            false!=strcmp(name, "NH")
       )
    {
        polarity =  1;
        return;
    }

    switch (aaletter)
    {
    case 'C':
        if (false!=strcmp(name, "SG"))
        {
            polarity = -0.25;
            thiol = -1;
            return;
        }
        if (false!=strcmp(name, "HG"))
        {
            polarity =  0.25;
            thiol =  1;
            return;
        }
        break;

    case 'D':
        break;

    default:
        ;
    }
}

void Atom::dump_array(Atom** aarr)
{
    int i;

    if (!aarr) return;
    for (i=0; aarr[i]; i++)
        cout << (aarr[i]->name ? aarr[i]->name : aarr[i]->get_elem_sym()) << " ";

    cout << endl;
}

Bond* Atom::get_bond_by_idx(int bidx)
{
    if (bidx<0 || bidx >= abs(geometry)) return nullptr;
    return &bonded_to[bidx];
}

void Atom::consolidate_bonds()
{
    //
}

int Atom::get_Greek()
{
    if (!this || !name || !residue) return 0;
    int i=0, j;
    if (name[i] >= '0' && name[i] <= '9') i++;
    i += strlen(get_elem_sym());
    const char* c = strchr(Greek, name[i]);
    if (c)
    {
        j = c - Greek + 1;
        return j;
    }
    else
    {
        return -1;
    }
}

bool Bond::check_moves_with_cache()
{
    if (moves_with_atom2 && moves_rigidly_with_atom2)
    {
        if (abs(reinterpret_cast<long>(moves_with_atom2) - reinterpret_cast<long>(moves_rigidly_with_atom2)) > memsanity)
            moves_with_atom2 = moves_rigidly_with_atom2 = nullptr;
        else if (abs(reinterpret_cast<long>(moves_with_atom2) - reinterpret_cast<long>(this)) > memsanity)
            moves_with_atom2 = moves_rigidly_with_atom2 = nullptr;
        else if (moves_with_atom2[0] && abs(reinterpret_cast<long>(moves_with_atom2[0]) - reinterpret_cast<long>(this)) > memsanity)
            moves_with_atom2 = moves_rigidly_with_atom2 = nullptr;
        else if (moves_rigidly_with_atom2[0] && abs(reinterpret_cast<long>(moves_rigidly_with_atom2[0]) - reinterpret_cast<long>(this)) > memsanity)
            moves_with_atom2 = moves_rigidly_with_atom2 = nullptr;
    }
    if (!moves_with_atom2)
    {
        fill_moves_with_cache();
        enforce_moves_with_uniqueness();
    }
    return moves_with_atom2 != nullptr;
}

void Bond::fill_moves_with_cache()
{
    Atom* attmp[65536];
    bool no_follow[65536];
    int tmplen = 0;
    int i, j, k;
    int lused = rand();
    float proximity = 1;
    Bond* b[16];

    if (!atom2) return;
    if (atom1->residue && atom2->residue && atom2->get_Greek() < atom1->get_Greek()) return;

    if (_DBGMOVES) cout << atom2->aa3let << atom2->residue << ": What moves with " << atom2->name << " when rotating about " << atom1->name << "?" << endl;

    atom2->used = lused;
    atom2->fetch_bonds(b);
    if (!b[0]) return;
    for (i=0; b[i]; i++)
    {
        if (b[i]->atom2 && b[i]->atom2 != atom1
            && equal_or_zero(atom2->residue, b[i]->atom2->residue)
           )
        {
            mw_cardsum += b[i]->cardinality*proximity;
            mw_atom_count++;
            mw_Zsum += proximity*b[i]->atom2->Z;

            attmp[tmplen++] = b[i]->atom2;
            b[i]->atom2->used = lused;
            if (_DBGMOVES) cout << b[i]->atom2->name << " ";
        }
    }
    proximity -= 0.001;

    do
    {
        k=0;
        for (j=0; j<tmplen; j++)
        {
            attmp[j]->fetch_bonds(b);
            if (b[0])
            {
                for (i=0; b[i]; i++)
                {
                    if (_DBGMOVES) if (b[i]->atom2) cout << "(" << attmp[j]->name << "-" << b[i]->atom2->name << ((b[i]->atom2->used == lused) ? "*" : "") << "?) ";
                    if (b[i]->atom2 && b[i]->atom2->used != lused && b[i]->atom2 != atom1
                        && equal_or_zero(atom2->residue, b[i]->atom2->residue))
                    {
                        if (b[i]->atom2->in_same_ring_as(atom1))
                        {
                            b[i]->atom2->used = lused;
                        if (_DBGMOVES) cout << atom2->name << " in same ring as " << atom1->name << " ";
                            continue;
                        }
                        mw_cardsum += b[i]->cardinality*proximity;
                        mw_atom_count++;
                        mw_Zsum += proximity*b[i]->atom2->Z;
                        attmp[tmplen++] = b[i]->atom2;
                        b[i]->atom2->used = lused;
                        if (_DBGMOVES) cout << b[i]->atom2->name << " " << flush;
                        k++;
                    }
                }
                proximity -= 0.001;
            }
        }
    }
    while (k);

    moves_with_atom2 = new Atom*[tmplen+4];
    init_nulls(moves_with_atom2, tmplen+4);

    for (i=0; i<tmplen; i++)
    {
        moves_with_atom2[i] = attmp[i];
        attmp[i]->used = 0;
    }
    moves_with_atom2[i] = 0;

    tmplen = 0;
    lused = rand();
    atom2->used = lused;
    atom2->fetch_bonds(b);
    if (!b[0]) return;
    for (i=0; b[i]; i++)
    {
        if (b[i]->atom2 && b[i]->atom2 != atom1
            && equal_or_zero(atom2->residue, b[i]->atom2->residue)
           )
        {
            mw_cardsum += b[i]->cardinality*proximity;
            mw_atom_count++;
            mw_Zsum += proximity*b[i]->atom2->Z;

            no_follow[tmplen] = false;
            attmp[tmplen++] = b[i]->atom2;
            b[i]->atom2->used = lused;
            if (_DBGMOVES) cout << b[i]->atom2->name << " ";
        }
    }
    proximity -= 0.001;

    do
    {
        k=0;
        bool l_no_follow = false;
        for (j=0; j<tmplen; j++)
        {
            attmp[j]->fetch_bonds(b);
            if (b[0])
            {
                if ((b[0]->can_rotate || b[0]->can_flip) && no_follow[j]) continue;
                for (i=1; b[i]; i++)
                {
                    if (_DBGMOVES) if (b[i]->atom2) cout << "(" << attmp[j]->name << "-" << b[i]->atom2->name << ((b[i]->atom2->used == lused) ? "*" : "") << "?) ";
                    if (b[i]->atom1 != atom2 && (b[i]->can_rotate || b[i]->can_flip))
                    {
                        if (_DBGMOVES) cout << " not recursing ";
                        // no_follow[tmplen] = true;
                        l_no_follow = true;
                        if (b[0]->can_rotate || b[0]->can_flip) continue;
                    }
                    if (b[i]->atom2 && b[i]->atom2->used != lused && b[i]->atom2 != atom1
                        && equal_or_zero(atom2->residue, b[i]->atom2->residue))
                    {
                        if (b[i]->atom2->in_same_ring_as(atom1))
                        {
                            b[i]->atom2->used = lused;
                        if (_DBGMOVES) cout << atom2->name << " in same ring as " << atom1->name << " ";
                            continue;
                        }
                        mw_cardsum += b[i]->cardinality*proximity;
                        mw_atom_count++;
                        mw_Zsum += proximity*b[i]->atom2->Z;
                        no_follow[tmplen] = l_no_follow;
                        attmp[tmplen++] = b[i]->atom2;
                        b[i]->atom2->used = lused;
                        if (_DBGMOVES) cout << b[i]->atom2->name << " " << flush;
                        k++;
                    }
                }
                proximity -= 0.001;
            }
        }
    }
    while (k);

    moves_rigidly_with_atom2 = new Atom*[tmplen+4];
    init_nulls(moves_rigidly_with_atom2, tmplen+4);

    for (i=0; i<tmplen; i++)
    {
        moves_rigidly_with_atom2[i] = attmp[i];
        attmp[i]->used = 0;
    }
    moves_rigidly_with_atom2[i] = 0;
    atom2->used = 0;

    if (_DBGMOVES) cout << endl << endl;

    enforce_moves_with_uniqueness();
}

void Bond::enforce_moves_with_uniqueness()
{

    // Ring bond rotation is not supported currently.
    if (!atom1->doing_ring_closure && !atom2->doing_ring_closure && atom1 && atom2 && atom1->in_same_ring_as(atom2))
    {
        can_rotate = false;
        // if (moves_with_atom2) delete[] moves_with_atom2;
        // moves_with_atom2 = nullptr;
        // cout << atom->name << " is in the same ring as " << atom2->name << "; no rotations allowed." << endl;
        return;
    }

    if (!atom2) return;
    if (!moves_with_atom2) return;

    int i, j, k;

    for (i=0; moves_with_atom2[i]; i++)
    {
        for (j=i+1; moves_with_atom2[j]; j++)
        {
            if (moves_with_atom2[j] == moves_with_atom2[i]
                // || moves_with_atom2[j]->is_backbone
                || !equal_or_zero(moves_with_atom2[j]->residue, atom2->residue)
               )
            {
                moves_with_atom2[j] = nullptr;
                break;

                for (k=j+1; moves_with_atom2[k]; k++)
                {
                    moves_with_atom2[k-1] = moves_with_atom2[k];
                }
                moves_with_atom2[k-1] = nullptr;
            }
        }
    }

    for (i=0; moves_rigidly_with_atom2[i]; i++)
    {
        for (j=i+1; moves_rigidly_with_atom2[j]; j++)
        {
            if (moves_rigidly_with_atom2[j] == moves_rigidly_with_atom2[i]
                // || moves_rigidly_with_atom2[j]->is_backbone
                || !equal_or_zero(moves_rigidly_with_atom2[j]->residue, atom2->residue)
               )
            {
                moves_rigidly_with_atom2[j] = nullptr;
                break;

                for (k=j+1; moves_rigidly_with_atom2[k]; k++)
                {
                    moves_rigidly_with_atom2[k-1] = moves_rigidly_with_atom2[k];
                }
                moves_rigidly_with_atom2[k-1] = nullptr;
            }
        }
    }
}

void Atom::print_bond_angles()
{
    if (!bonded_to) return;

    int i, j;

    for (i=0; i<valence; i++)
    {
        if (bonded_to[i].atom2)
        {
            for (j=i+1; j<valence; j++)
            {
                if (bonded_to[j].atom2)
                {
                    float theta = find_3d_angle(bonded_to[i].atom2->location, bonded_to[j].atom2->location, location);
                    printf(" %.2f", theta * fiftyseven);
                }
            }
        }
    }
}

Vector Bond::get_axis()
{
    return atom2->loc.subtract(atom1->loc);
}

bool Bond::rotate(float theta, bool allow_backbone, bool skip_inverse_check)
{
    last_fail = bf_unknown;
    if (!atom2)
    {
        last_fail = bf_empty_atom;
        return false;
    }

    if (!skip_inverse_check
        && ((!atom1->residue && atom2->residue) 
            || (atom1->residue && atom2->residue && atom1->get_Greek() > atom2->get_Greek())))
    {
        last_fail = bf_sidechain_hierarchy;
        bool result = get_reversed()->rotate(theta, allow_backbone, true);
        last_fail = get_reversed()->last_fail;
        return result;
    }

    if (!check_moves_with_cache())
    {
        last_fail = bf_terminal_atom;
        return false;
    }

    if (!can_rotate)
    {
        if (can_flip)
        {
            last_fail = bf_limited_rotation;
            if (!flip_angle) flip_angle = M_PI;
            theta = flip_angle;
        }
        else
        {
            last_fail = bf_disallowed_rotation;
            return false;
        }
    }

    int i;
    Point cen = atom2->loc;
    Point bas = atom1->loc;
    Point dir = cen.subtract(&bas);
    Vector v(&dir);

    Rotation rot;
    rot.v = v;
    rot.a = theta;

    Bond* inverse = atom2->get_bond_between(atom1);
    if (!inverse)
    {
        last_fail = bf_not_connected;
        return false;
    }
    #if allow_tethered_rotations
    // Whichever side has the less favorable sum of Atom::last_bind_energy values, rotate that side.
    float mwb_total_binding=0, mwbi_total_binding=0;

    if (!atom1->residue && !atom2->residue && inverse && inverse->can_rotate && !(inverse->moves_with_atom2)) inverse->fill_moves_with_cache();
    if (!skip_inverse_check && !atom1->residue && !atom2->residue && inverse && inverse->can_rotate && inverse->moves_with_atom2)
    {
        for (i=0; moves_with_atom2[i]; i++)
        {
            if (moves_with_atom2[i]->is_backbone) mwbi_total_binding += 1e9; // goto _cannot_reverse_bondrot;
            mwb_total_binding += moves_with_atom2[i]->last_bind_energy;
        }
        for (i=0; inverse->moves_with_atom2[i]; i++)
        {
            if (inverse->moves_with_atom2[i]->is_backbone) goto _cannot_reverse_bondrot;
            mwbi_total_binding += inverse->moves_with_atom2[i]->last_bind_energy;
        }

        if (mwb_total_binding > mwbi_total_binding)
        {
            #if _dbg_infinite_loops
            cout << "Calling recursive Bond::rotate()..." << endl << flush;
            #endif
            bool result = inverse->rotate(-theta, allow_backbone, true);				// DANGER! RECURSION.
            eclipse_hash = 0;
            last_fail = inverse->last_fail;
            return result;
        }
    }
_cannot_reverse_bondrot:
    ;
    #endif

    #if _debug_active_bond_rot
    if (echo_on_rotate) cout << "Rotating " << atom->residue << ":" << atom->name << "-" << atom2->name << " by " << theta*fiftyseven << " degrees." << endl;
    #endif

    #if limit_flexions_by_mclash
    float old = (atom2->residue && atom2->mol && preflex_cb) ? (preflex_cb)(atom2->mol) : 0;
    #endif

    atom2->rotate_geometry(rot);
    eclipse_hash = 0;
    inverse->eclipse_hash = 0;

    for (i=0; moves_with_atom2[i]; i++)
    {
        if (!allow_backbone)
        {
            if (moves_with_atom2[i]->is_backbone) continue;
        }
        if (!equal_or_zero(moves_with_atom2[i]->residue, atom2->residue)) continue;

        Point loc = moves_with_atom2[i]->loc;
        Point nl  = rotate3D(&loc, &cen, &v, theta);

        moves_with_atom2[i]->move(&nl);
        moves_with_atom2[i]->rotate_geometry(rot);
    }
    // cout << endl;

    #if limit_flexions_by_mclash
    bool accepted = (atom2->residue && atom2->mol && postflex_cb) ? (postflex_cb)(atom2->mol, old) : true;

    if (!accepted)
    {
        rot.a *= -1;
        atom2->rotate_geometry(rot);

        for (i=0; moves_with_atom2[i]; i++)
        {
            if (!allow_backbone)
            {
                if (moves_with_atom2[i]->is_backbone) continue;
            }
            if (!equal_or_zero(moves_with_atom2[i]->residue, atom2->residue)) continue;

            Point loc = moves_with_atom2[i]->loc;
            Point nl  = rotate3D(&loc, &cen, &v, -theta);

            moves_with_atom2[i]->move(&nl);
            moves_with_atom2[i]->rotate_geometry(rot);
        }

        last_fail = bf_mclash_delta;
        return false;
    }
    #endif

    if (can_flip) flip_angle = -flip_angle;
    total_rotations += theta;

    // cout << theta << endl;

    #if _dbg_atom_mov_to_clash
    if (movclash_cb && movclash_prot) movclash_cb(this->atom2, movclash_prot);
    #endif

    if (last_fail != bf_limited_rotation) last_fail = bf_none;
    return true;
}

Point Bond::ring_rotate(float theta, Atom* sa)
{
    Point result(0,0,0);

    last_fail = bf_unknown;
    if (!atom2)
    {
        last_fail = bf_empty_atom;
        return result;
    }

    if (!atom2->is_bonded_to(sa))
    {
        last_fail = bf_not_connected;
        return result;
    }

    check_moves_with_cache();

    int i, j, n;
    Atom* moves_with_sa[256];
    memset(moves_with_sa, 0, 256*sizeof(Atom*));
    if (sa)
    {
        Bond* bstop = nullptr;
        n = sa->get_bonded_atoms_count();
        j = 0;
        for (i=0; i<n; i++)
        {
            bstop = sa->get_bond_by_idx(i);
            if (!bstop->atom2) continue;
            if (bstop->atom2->in_same_ring_as(sa)) continue;
            if (bstop)
            {
                moves_with_sa[j++] = bstop->atom2;
                bstop->fetch_moves_with_atom2(&moves_with_sa[j]);
                for (j=0; moves_with_sa[j]; j++);
            }
        }
    }

    if (cardinality > 1.25)
    {
        last_fail = bf_disallowed_rotation;
        return result;
    }

    Point cen = atom2->loc;
    Point bas = atom1->loc;
    Point dir = cen.subtract(&bas);
    Vector v(&dir);

    Rotation rot;
    rot.v = v;
    rot.a = theta;

    atom2->rotate_geometry(rot);
    bool a2isbsa = false;

    // for (j=0; moves_with_sa[j]; j++) cout << moves_with_sa[j]->name << " "; cout << endl;

    for (i=0; moves_with_atom2[i]; i++)
    {
        if (moves_with_atom2[i]->residue != atom2->residue) continue;

        Point loc = moves_with_atom2[i]->loc;
        Point nl  = rotate3D(&loc, &cen, &v, theta);

        a2isbsa = false;
        if (moves_with_atom2[i] == sa) a2isbsa = true;
        else for (j=0; moves_with_sa[j]; j++) if (moves_with_atom2[i] == moves_with_sa[j]) a2isbsa = true;

        if (a2isbsa)
        {
            result = nl;
            continue;
        }

        moves_with_atom2[i]->move(&nl);
        moves_with_atom2[i]->rotate_geometry(rot);
        // cout << "Moved " << moves_with_atom2[i]->name << endl;
    }

    total_rotations += theta;
    last_fail = bf_none;

    return result;
}

Atom* Ring::traverse_ring(Atom* f, Atom* af)
{
    if (!f || !f->is_in_ring(this)) return nullptr;
    if (af)
    {
        if (!af->is_in_ring(this)) return nullptr;
        if (!f->is_bonded_to(af)) return nullptr;
    }

    int i;
    for (i=0; i<atcount; i++)
    {
        if (atoms[i] == af) continue;
        if (atoms[i]->is_bonded_to(f)) return atoms[i];
    }

    return nullptr;
}

void Ring::aromatize()
{
    int i;
    for (i=0; atoms[i]; i++) atoms[i]->aromatize();
}

float Ring::flip_atom(Atom* wa)
{
    if (type == UNKNOWN) determine_type();
    if (type == AROMATIC || type == ANTIAROMATIC || type == COPLANAR) return 0;
    if (atcount < 4 || !wa || wa->num_rings() != 1 || !wa->is_in_ring(this) || wa->is_pi()) return 0;

    Atom* xa = traverse_ring(wa);
    Atom* va = traverse_ring(wa, xa);
    Atom* ya = xa ? traverse_ring(xa, wa) : nullptr;
    Atom* ua = va ? traverse_ring(va, wa) : nullptr;
    if (!xa || !va || !ya || !ua) return 0;
    Bond* uv=ua->get_bond_between(va);
    Bond* yx=ya->get_bond_between(xa);
    if(!uv || !yx || uv->cardinality>1.25 || yx->cardinality>1.25)return 0;

    // Reflect the pucker across a plane containing both fixed neighbors.
    // Rotation about their connecting axis preserves both ring bond lengths.
    Point reference = ua->loc.add(ya->loc);reference.multiply(.5);
    Vector normal = compute_normal(va->loc, xa->loc, reference);
    Vector axis = xa->loc.subtract(va->loc);
    if (normal.r < 1e-8 || axis.r < 1e-8) return 0;
    normal.r = 1;
    Point unit(normal), relative = wa->loc.subtract(va->loc);
    double height = relative.x*unit.x + relative.y*unit.y + relative.z*unit.z;
    if (std::fabs(height) < .001) return 0;
    Point offset = unit;offset.multiply(2*height);
    Point destination = wa->loc.subtract(offset);
    float theta = find_angle_along_vector(wa->loc, destination, va->loc, axis);

    // Keep the neighboring ring angles close to their current conformation.
    float vangle = find_3d_angle(ua->loc, wa->loc, va->loc);
    float xangle = find_3d_angle(ya->loc, wa->loc, xa->loc);
    if (std::fabs(find_3d_angle(ua->loc, destination, va->loc)-vangle) > 5*fiftyseventh
        || std::fabs(find_3d_angle(ya->loc, destination, xa->loc)-xangle) > 5*fiftyseventh) return 0;

    struct Motion {Atom* atom;Point destination;};
    std::vector<Motion> motions;
    std::unordered_set<Atom*> assigned;
    auto branches = [&](Atom* center, Point origin, Vector direction, float angle)
    {
        std::vector<Atom*> pending;
        for(int slot=0;slot<std::abs(center->get_geometry());++slot)
        {
            Bond* bond=center->get_bond_by_idx(slot);
            if(bond && bond->atom2 && !bond->atom2->is_in_ring(this))pending.push_back(bond->atom2);
        }
        std::unordered_set<Atom*> visited;
        for(size_t i=0;i<pending.size();++i)
        {
            Atom* atom=pending[i];
            if(atom==center || visited.count(atom))continue;
            if(atom->is_in_ring(this) || atom->mol!=center->mol || assigned.count(atom))return false;
            visited.insert(atom);
            motions.push_back({atom,rotate3D(atom->loc,origin,direction,angle)});
            for(int slot=0;slot<std::abs(atom->get_geometry());++slot)
            {
                Bond* bond=atom->get_bond_by_idx(slot);
                if(bond && bond->atom2 && bond->atom2!=center)pending.push_back(bond->atom2);
            }
        }
        assigned.insert(visited.begin(),visited.end());
        return true;
    };

    // Rotate each substituent component once. Moving the immediate neighbor
    // and then visiting it again through a bond cache can distort its bonds.
    float vtheta=find_angle_along_vector(wa->loc,destination,va->loc,va->loc.subtract(ua->loc));
    float xtheta=find_angle_along_vector(wa->loc,destination,xa->loc,xa->loc.subtract(ya->loc));
    if(!branches(wa,va->loc,axis,theta)
        || !branches(va,va->loc,va->loc.subtract(ua->loc),vtheta)
        || !branches(xa,xa->loc,xa->loc.subtract(ya->loc),xtheta))return 0;
    motions.push_back({wa,destination});
    for(const auto& motion:motions)motion.atom->move(motion.destination);
    // Their positions stay fixed, but the bond directions at these atoms changed.
    va->move(va->loc);xa->move(xa->loc);
    return theta;
}

void Atom::rotate_geometry(Rotation rot)
{
    if (!geov) return;				// If no cached geometry, it will be calculated the next time it's required.

    Point center;

    int i;
    for (i=0; i<geometry; i++)
    {
        Point pt(&geov[i]);
        pt = rotate3D(&pt, &center, &rot);
        Vector v(&pt);
        geov[i] = v;
    }
}

bool Bond::is_equivalent(Bond* cmp_to)
{
    if (!moves_with_atom2) fill_moves_with_cache();
    if (!cmp_to->moves_with_atom2) cmp_to->fill_moves_with_cache();

    #if _dbg_chirality_detection
    cout << "Bond: " << atom1->name << "-" << atom2->name
        << " compared to " << cmp_to->atom1->name << "-" << cmp_to->atom2->name
        << ":" << endl;
    cout << "Atom counts: " << mw_atom_count << " / " << cmp_to->mw_atom_count << endl;
    cout << "Z sum: " << mw_Zsum << " / " << cmp_to->mw_Zsum << endl;
    cout << "Card sum: " << mw_cardsum << " / " << cmp_to->mw_cardsum << endl;
    cout << endl;
    #endif

    return mw_atom_count == cmp_to->mw_atom_count &&
        fabs(mw_Zsum - cmp_to->mw_Zsum) < 0.001 &&
        fabs(mw_cardsum - cmp_to->mw_cardsum) < 0.001;
}

bool Bond::is_ring_bond()
{
    if (!atom1 || !atom2) return false;
    return atom1->in_same_ring_as(atom2);
}

#if _dbg_moves_with
const char *Bond::str_moves_with()
{
    if (!moves_with_atom2) return nullptr;
    int i, j=0;
    char* retval = new char[65536];     // this is going to leak memory, but we're only using it for debugging.
    for (i=0; moves_with_atom2[i]; i++)
    {
        sprintf(&retval[j], "%s ", moves_with_atom2[i]->name);
        j = strlen(retval);
    }
    return retval;
}
#endif

void Bond::swing(Vector newdir)
{
    if (!check_moves_with_cache()) return;

    int i;
    Point cen = atom1->loc;
    Point tgt(&newdir);
    tgt = tgt.add(cen);
    Point loc = atom2->loc;

    Rotation rot = align_points_3d(&loc, &tgt, &cen);
    Point nl = rotate3D(&loc, &cen, &rot);
    atom2->move(&nl);

    for (i=0; moves_with_atom2[i]; i++)
    {
        Point ol = moves_with_atom2[i]->loc;
        nl = rotate3D(&ol, &cen, &rot);
        moves_with_atom2[i]->move(&nl);
    }
}

Vector* Atom::get_basic_geometry()
{
    Vector* retval = new Vector[abs(geometry)+8];

    int i, j;
    float x, y, z;

    if (geometry < 0)
    {
        for (i=0; i<-geometry; i++)
        {
            Vector v(1, 0, M_PI/abs(geometry/2)*i);
            retval[i] = v;
        }
    }
    else if (geometry == 1)
    {
        Vector v1(1, M_PI/2, 0);
        retval[0] = v1;
    }
    else if (geometry == 2)
    {
        Vector v1(1, M_PI*0.5, 0);
        Vector v2(1, M_PI*1.5, 0);
        retval[0] = v1;
        retval[1] = v2;
    }
    else if (geometry == 3)
    {
        for (i=0; i<geometry; i++)
        {
            Vector v(1, 0, M_PI/1.5*i);
            retval[i] = v;
        }
    }
    else if (geometry == 4)
    {
        Vector v1(1, M_PI/2, 0);
        retval[0] = v1;

        for (i=1; i<geometry; i++)
        {
            Vector v(1, M_PI/2-tetrahedral, M_PI/1.5*(i-1));
            retval[i] = v;
        }
    }
    else if (geometry == 5)
    {
        Vector v1(1, M_PI*0.5, 0);
        Vector v2(1, M_PI*1.5, 0);
        retval[0] = v1;

        for (i=1; i<geometry-1; i++)
        {
            Vector v(1, 0, M_PI/1.5*(i-1));
            retval[i] = v;
        }

        retval[geometry-1] = v2;
    }
    else if (geometry == 6)
    {
        Vector v1(1, M_PI*0.5, 0);
        Vector v2(1, M_PI*1.5, 0);
        retval[0] = v1;

        for (i=1; i<geometry-1; i++)
        {
            Vector v(1, 0, M_PI/2*(i-1));
            retval[i] = v;
        }

        retval[geometry-1] = v2;
    }
    else if (geometry == 7)
    {
        for (i=0; i<3; i++)
        {
            Vector v(1, M_PI/4, M_PI/1.5*i);
            retval[i] = v;
        }
        for (i=3; i<geometry; i++)
        {
            Vector v(1, M_PI/2+M_PI/4, M_PI/2*(i-3));
            retval[i] = v;
        }
    }
    else if (geometry == 8)
    {
        for (i=0; i<4; i++)
        {
            Vector v(1, M_PI/4, M_PI/2*i);
            retval[i] = v;
        }
        for (i=4; i<geometry; i++)
        {
            Vector v(1, M_PI/2+M_PI/4, M_PI/2*(i-4));
            retval[i] = v;
        }
    }
    else if (geometry == 10)
    {
        for (i=0; i<5; i++)
        {
            Vector v(1, M_PI/4, M_PI/2.5*i);
            retval[i] = v;
        }
        for (i=5; i<geometry; i++)
        {
            Vector v(1, M_PI/2+M_PI/4, M_PI/2.5*(i-5));
            retval[i] = v;
        }
    }

    return retval;
}

void Atom::swing_all(int startat)
{
    Vector* v = get_geometry_aligned_to_bonds();
    int i;

    for (i=startat; i<geometry; i++)
    {
        if (bonded_to[i].atom2) bonded_to[i].swing(v[i]);
    }
}

float Atom::get_bond_angle_anomaly(Vector v, Atom* ignore)
{
    if (!bonded_to) return 0;
    int i;
    float anomaly = 0;
    float lga = get_geometric_bond_angle();

    //cout << " -=- " << lga*fiftyseven << " | ";
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2)
        {
            if (bonded_to[i].atom2 == ignore) continue;

            //cout << bonded_to[i].atom2->location << " - " << location;
            Vector vb = bonded_to[i].atom2->location.subtract(location);
            //cout << " = " << (Point)vb << endl;
            float theta = find_3d_angle(v, vb, Point(0,0,0));
            anomaly += fabs(theta-lga);
            /*cout << "Geometric anomaly for " << name << ": "
            	 << lga*fiftyseven << "deg - " << theta*fiftyseven << "deg difference of " << fabs(theta-lga)*fiftyseven << "deg."
            	 << endl;*/
            //cout << " " << theta*fiftyseven;
        }
    }
    //cout  << " -=- ";

    //cout << "Geometric bond angle for " << name << " is " << lga*fiftyseven << "deg." << endl;
    return anomaly;
}

float Atom::distance_to(Atom *atom2)
{
    if (!atom2) return -1;
    else return location.get_3d_distance(&atom2->location);
}

float Atom::get_geometric_bond_angle()
{
    int lgeo = origgeo;

    //cout << name << " " << origgeo << " ";

    int i, bonded_atoms = 0;
    for (i=0; i<lgeo; i++) if (bonded_to[i].atom2) bonded_atoms++;

    for (i=0; i<lgeo; i++)
    {
        float bcard = bonded_to[i].cardinality;
        if (bonded_to[i].atom2 && bcard > 1)
        {
            lgeo -= ((i&1) ? floor(bcard-1) : ceil(bcard-1));		// lgeo is an integer so treat two 1.5 bonds the same as a 1 and a 2.
            //cout << bonded_to[i].atom2->name << "-" << bcard << " ";
        }
    }
    if (lgeo < bonded_atoms) lgeo = bonded_atoms;

    //cout << lgeo << " ";

    switch (lgeo)
    {
    case 1:
    case 2:
        return M_PI;

    case 3:
        return triangular;
    case 4:
        return tetrahedral;
    case 5:
        return (triangular*3 + square*2)/5;		// Irregular so just return an average.
    case 6:
        return square;

    case 7:
    case 8:
        return tetrahedral/2;

    default:
        return tetrahedral;
    }
}

Bond* Atom::get_bond_closest_to(Point pt)
{
    int i;
    float rmin = Avogadro;
    Bond* retval = nullptr;

    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2)
        {
            float r = bonded_to[i].atom2->location.get_3d_distance(pt);
            if (r < rmin)
            {
                retval = &bonded_to[i];
                rmin = r;
            }
        }
    }

    return retval;
}

Vector* Atom::get_geometry_aligned_to_bonds(bool prevent_infinite_loop)
{
    if (geov && !geometry_dirty) return geov;

    int bc = get_bonded_atoms_count();

    if (origgeo == 2 && bc == 1)
    {
        if (!geov) geov = new Vector[origgeo];
        geov[0] = bonded_to[0].get_axis();
        geov[1] = Point(0,0,0).subtract(geov[0]);
        geometry_dirty = false;
        return geov;
    }

    if (origgeo == 5 && bc && bc <= 4)
    {
        geometry=4;
        if (is_pi()) geometry--;
        else
        {
            int i;
            for (i=0; i<bc; i++) geometry -= fmax(0,bonded_to[i].cardinality-1);
            if (geov) delete[] geov;
            geov = NULL;
        }
    }

    if (geov)
    {
        // if (_DBGGEO) cout << name << " returns cached geometry." << endl;
        // return geov;
        delete[] geov;
    }
    geov = get_basic_geometry();

    Point center(0,0,0);
    int i, j, k, l;

    if (bonded_to && bonded_to[0].atom2)
    {
        Vector B0 = bonded_to[0].atom2->location.subtract(this->location);
        Rotation rot = align_points_3d(geov[0], B0, center);
        for (i=0; i<=geometry; i++)
        {
            geov[i] = rotate3D(geov[i], center, rot);
        }

        if (geometry>1)
        for (j=1; j<geometry; j++) if (bonded_to[j].atom2)
        {
            Vector B1 = bonded_to[j].atom2->location.subtract(this->location);
            float theta = find_angle_along_vector(geov[j], B1, center, B0);

            Point old = geov[j];
            for (i=1; i<=geometry; i++)
            {
                geov[i] = rotate3D(geov[i], center, B0, theta);
            }
            Point nouiion = geov[j];
            break;
        }
    }

    _exit_search:
    geometry_dirty = false;
    if (prevent_infinite_loop) return geov;

    if (is_pi())
    {
        j = k = 0;
        for (i = 0; i < geometry; i++)
        {
            if (bonded_to[i].atom2)
            {
                j++;
                k = i;
            }
        }

        if (j == 1)
        {
            // Vector align_to[3];
            // for (i=0; i<3; i++) align_to[i] = bonded_to[k].atom2->geov[i];

            if (bonded_to[k].atom2->is_pi()) mirror_geo = k;
        }
    }


    if (mirror_geo >= 0)
    {
        Bond* b = &bonded_to[mirror_geo];
        if (_DBGGEO) cout << name << " location: " << location.printable() << endl;
        if (_DBGGEO) cout << b->atom2->name << " location: " << b->atom2->location.printable() << endl;
        geov[0] = v_from_pt_sub(b->atom2->location, location);
        geov[0].r = 1;
        Point _4avg[2];
        _4avg[0] = b->atom2->location;
        _4avg[1] = location;
        Point avg = average_of_points(_4avg, 2);
        if (_DBGGEO) cout << "avg: " << avg.printable() << endl;

        j=1;
        #if _dbg_infinite_loops
        cout << "Calling recursive Atom::get_geometry_aligned_to_bonds()..." << endl << flush;
        #endif
        Vector* bgeov = b->atom2->get_geometry_aligned_to_bonds(true);		// RECURSION!

        for (i=0; i<b->atom2->geometry; i++)
        {
            if (!b->atom2->bonded_to[i].atom2 || b->atom2->bonded_to[i].atom2 != this)
            {
                Point bgp(&bgeov[i]);
                bgp = bgp.add(b->atom2->location);
                if (_DBGGEO) cout << "bgp: " << bgp.printable() << " from Vector φ=" << bgeov[i].phi << " θ=" << bgeov[i].theta << " r=" << bgeov[i].r << endl;
                Point mirr = avg.subtract(bgp.subtract(&avg));
                if (_DBGGEO) cout << "mirr: " << mirr.printable() << endl;
                if (flip_mirror) mirr = rotate3D(&mirr, &avg, &geov[mirror_geo], M_PI);
                geov[j++] = v_from_pt_sub(mirr, location);
            }
        }

        if (_DBGGEO) cout << name << " returns mirrored geometry." << endl;

        return geov;
    }


    return geov;
}

Vector Atom::get_pi_normal(const Point *closerto)
{
    if (geometry != 3) return Vector(0,0,0);         // not pi
    Vector* gab = get_geometry_aligned_to_bonds();
    Vector normal = compute_normal(gab[0], gab[1], gab[2]);
    if (closerto)
    {
        Point norm1 = loc.add(normal),
              norm2 = loc.subtract(normal);
        float r1 = norm1.get_3d_distance(*closerto),
              r2 = norm2.get_3d_distance(*closerto);
        if (r1 < r2) normal = norm1.subtract(loc);
        else normal = norm2.subtract(loc);
    }
    return normal;
}

Vector Atom::get_next_free_geometry(float lcard)
{
    int lgeo = geometry;
    if (lcard > 1)
    {
        geometry -= ceil(lcard-1);
        if (geov) delete[] geov;
        geov = 0;
    }
    Vector* v = get_geometry_aligned_to_bonds();
    Vector retval;
    if (!bonded_to) retval = v[0];
    else
    {
        int i;
        for (i=0; bonded_to[i].atom2; i++);	// Get count.

        if (i >= geometry) i=0;

        int j=i;
        if (geometry == 4 && swapped_chirality && i >= 2) i ^= 1;
        if (geometry == 3 && EZ_flip && i >= 1) i = 3-i;
        // if (bonded_to[i].atom2) i=j;			// For some reason, this line makes everything go very wrong.
        if (geometry == 4 && chirality_unspecified)
        {
            for (i=0; i<geometry; i++)
            {
                Point pt = v[i];
                pt.scale(1);

                float closest = 81;
                if (!strcmp(name, "Tumbolia")) cout << i << "*: " << (Point)v[i] << endl;
                for (j=0; j<geometry; j++)
                {
                    if (!bonded_to[j].atom2) continue;
                    Point pt1 = bonded_to[j].atom2->location.subtract(location);
                    pt1.scale(1);
                    float r = pt1.get_3d_distance(pt);
                    if (!strcmp(name, "Tumbolia")) cout << j << ":: " << pt1 << " " << r << endl;
                    if (r < closest) closest = r;
                }
                if (!strcmp(name, "Tumbolia")) cout << endl;
                if (closest > 0.7) goto _successful;				// Slightly less than 1/sqrt(2).
            }
            return retval;
        }

    _successful:
        retval = v[i];

    }
    geometry = lgeo;
    return retval;
}

Vector Atom::get_nearest_free_geometry(float lcard, Point pt)
{
    int lgeo = geometry;
    if (lcard > 1)
    {
        geometry -= ceil(lcard-1);
        if (geov) delete[] geov;
        geov = 0;
    }

    Point center(0,0,0);
    Vector* v = get_geometry_aligned_to_bonds();
    Vector ranked[lgeo];
    Vector retval;
    int i, j, l, n;
    if (!bonded_to) retval = v[0];
    else
    {
        float g = get_geometric_bond_angle();
        for (l=0; l<lgeo; l++) ranked[l] = center;
        for (i=0; i<lgeo; i++)
        {
            Vector vi = v[i];
            bool available = true;
            for (j=0; available && j<geometry && bonded_to[j].atom2; j++)
            {
                Vector vj = bonded_to[j].atom2->loc.subtract(loc);
                float theta = find_3d_angle(vi, vj, center);
                if (theta < 0.5*g) available = false;                    // too close to an existing atom; vertex is not available.
            }
            if (!available) continue;

            Point vertex = loc.add(v[i]);
            float r = vertex.get_3d_distance(pt);
            for (l=0; l<lgeo; l++)
            {
                bool insert = false;
                if (!ranked[l].r) insert = true;
                else
                {
                    Point vertexl = loc.add(ranked[l]);
                    float rl = vertexl.get_3d_distance(pt);

                    if (r < rl) insert = true;
                }
                if (insert)
                {
                    for (n=l+1; n<lgeo; n++) ranked[n] = ranked[n-1];
                    ranked[l] = vi;
                    break;
                }
            }
        }
    }

    #if _dbg_free_geometry
    for (i=0; i<geometry; i++) cout << ranked[i] << endl;
    #endif

    retval = center;
    for (i=0; i<lcard; i++)
    {
        retval = retval.add(ranked[i]);
    }
    #if _dbg_free_geometry
    // cout << retval << endl;
    #endif
    retval.r = 1;

    return retval;
}

int Atom::get_idx_next_free_geometry()
{
    if (!bonded_to) return 0;
    else
    {
        int i;
        for (i=0; i < geometry && bonded_to[i].atom2; i++);	// Get count.
        if (i >= geometry) i=0;
        if (geometry == 4 && swapped_chirality && i >= 2) i ^= 1;
        if (geometry == 3 && EZ_flip && i >= 1) i = 3-i;
        return i;
    }
}

int Atom::get_count_pi_bonds()
{
    if (!bonded_to) return 0;
    int i, retval=0;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2 && bonded_to[i].cardinality > 1 && bonded_to[i].cardinality <= 2.1) retval++;
    }
    return retval;
}

float Atom::get_sum_pi_bonds()
{
    if (!bonded_to) return 0;
    int i;
    float retval=0;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2 && bonded_to[i].atom2->m_Z > 1)
        {
            if (bonded_to[i].cardinality > 1 && bonded_to[i].cardinality <= 2.1) retval += bonded_to[i].cardinality;
            else if (bonded_to[i].cardinality == 1 && bonded_to[i].atom2->is_pi()) retval += bonded_to[i].cardinality;
        }
    }
    return retval;
}

void Atom::save_pdb_line(FILE* pf, unsigned int atomno, bool fh)
{
    if (vanished) return;
    char numbuf[16];

    if (location.x < -9999.999 || location.x > 9999.999
        || location.y < -9999.999 || location.y > 9999.999
        || location.z < -9999.999 || location.z > 9999.999
        )
    {
        cerr << "Atom " << name << " location out of range: " << location << endl;
        return;
    }

    /*
    ATOM   2039  CA  ALA   128      -6.065 -24.834  -5.744  1.00001.00           C
    HETATM 9010 Br11 LIG     0       2.325  11.869  10.075  1.00001.00          Br
    */
    fprintf(pf, (residue && !fh) ? "ATOM   " : "HETATM ");
    sprintf(numbuf, "%d", atomno);
    fprintf(pf, "%4s ", numbuf);

    pdbidx = atomno;

    if (strlen(name) < 4)
        fprintf(pf, " ");

    fprintf(pf, "%s ", name);

    if (strlen(name) < 3) fprintf(pf, " ");
    if (strlen(name) < 2) fprintf(pf, " ");

    if (!pdbchain) pdbchain = ' ';
    fprintf(pf, "%c%c%c %c", aa3let[0] & 0x5f, aa3let[1] & 0x5f, aa3let[2] & 0x5f, pdbchain);

    sprintf(numbuf, "%d", residue);
    fprintf(pf, "%4s    ", numbuf);

    if (!location.x) location.x = 0;
    sprintf(numbuf, "%4.3f", location.x);
    fprintf(pf, "%7s ", numbuf);

    if (!location.y) location.y = 0;
    sprintf(numbuf, "%4.3f", location.y);
    fprintf(pf, "%7s ", numbuf);

    if (!location.z) location.z = 0;
    sprintf(numbuf, "%4.3f", location.z);
    fprintf(pf, "%7s ", numbuf);

    const char* esym = get_elem_sym();
    int esyml = strlen(esym);

    fprintf(pf, "  1.00001.00          %s%s%c\n", (esyml<2?" ":""), esym,
        (m_Z>1 && fabs(origchg) > hydrophilicity_cutoff) ? (origchg > 0 ? '+' : '-') : ' ' );
}

void Atom::stream_pdb_line(ostream& os, unsigned int atomno, bool fh)
{
    if (vanished) return;
    if (location.x < -9999.999 || location.x > 9999.999
        || location.y < -9999.999 || location.y > 9999.999
        || location.z < -9999.999 || location.z > 9999.999
        )
        return;

    os << ((residue && !fh) ? "ATOM   " : "HETATM ");
    os << setw(4) << atomno << " ";

    if (strlen(name) < 4)
        os << " ";

    os << name << " ";

    if (strlen(name) < 3) os << " ";
    if (strlen(name) < 2) os << " ";

    char AA[5];
    strcpy(AA, aa3let);
    int i;
    for (i=0; i<3; i++) AA[i] &= 0x5f;
    os << AA << "  ";

    os << setw(4) << residue << "    ";

    if (!location.x) location.x = 0;
    os << fixed << setprecision(3) << setw(8) << setfill(' ') << location.x;

    if (!location.y) location.y = 0;
    os << fixed << setprecision(3) << setw(8) << setfill(' ') << location.y;

    if (!location.z) location.z = 0;
    os << fixed << setprecision(3) << setw(8) << setfill(' ') << location.z;

    const char* esym = get_elem_sym();
    int esyml = strlen(esym);

    os << "  1.00001.00          " << (esyml<2?" ":"") << get_elem_sym();
    os << (fabs(charge) > hydrophilicity_cutoff ? (charge > 0 ? '+' : '-') : ' ');
    os << endl;
}

int Bond::count_moves_with_atom2()
{
    if (!check_moves_with_cache()) return 0;
    int i;
    for (i=0; moves_with_atom2[i]; i++);	// Get count.
    return i;
}

int Bond::count_moves_rigidly_with_atom2()
{
    if (!check_moves_with_cache() || !moves_rigidly_with_atom2) return 0;
    int i;
    for (i=0; moves_rigidly_with_atom2[i]; i++);	// Get count.
    return i;
}

int Bond::count_heavy_moves_with_atom2()
{
    // if (!check_moves_with_cache()) return 0;         TODO: Why does moves_with_atom2[0] keep getting overwritten with garbage? Deleted objects, values out of range...
    fill_moves_with_cache();
    int i, j=0;
    for (i=0; moves_with_atom2[i]; i++)
    {
        if (moves_with_atom2[i]->Z > 1) j++;
    }
    return j;
}

Bond* Bond::get_reversed()
{
    if (!atom1 || !atom2) return 0;
    if (!reversed)
    {
        reversed = atom2->get_bond_between(atom1);
    }
    return reversed;
}

void Bond::compute_flip_capability()
{
    if (!this || !atom1 || !atom2) return;
    if (atom1->Z == 1 || atom2->Z == 1) return;
    if (atom2->get_bonded_atoms_count() == 1) return;
    can_flip = !caged
        && !can_rotate
        && (!atom1->is_pi() || !atom2->is_pi() || !(atom1->in_same_ring_as(atom2)))
        && (cardinality == 1 || (atom1->get_family() != TETREL && atom2->get_family() != TETREL))
        && (!atom1->is_backbone || !atom2->is_backbone || atom1->get_family() != PNICTOGEN || atom2->get_family() != PNICTOGEN)
        ;
}

int Bond::count_heavy_moves_with_atom()
{
    Bond* rev = get_reversed();
    if (!rev) return 0;
    return rev->count_heavy_moves_with_atom2();
}

int Atom::num_rings()
{
    if (!member_of) return 0;
    int i;
    for (i=0; member_of[i]; i++);	// Get count.
    return i;
}

int Atom::num_conj_rings()
{
    if (!member_of) return 0;
    int i, j=0;
    for (i=0; member_of[i]; i++)
        if (member_of[i]->is_conjugated()) j++;
    return i;
}

Ring** Atom::get_rings()
{
    if (!member_of) return nullptr;
    int i;
    for (i=0; member_of[i]; i++);	// Get count.
    Ring** retval = new Ring*[i+4];

    for (i=0; member_of[i]; i++) retval[i] = member_of[i];
    retval[i] = nullptr;

    return retval;
}

Ring* Atom::in_same_ring_as(Atom* b, Ring* ignore)
{
    if (!member_of) return nullptr;

    int i;
    for (i=0; member_of[i]; i++)
    {
        if (member_of[i] == ignore) continue;
        if (b->is_in_ring(member_of[i])) return member_of[i];
    }

    return nullptr;
}

bool Atom::is_in_ring(Ring* ring)
{
    if (!ring) return false;

    // if (!strcmp(name, "NE1")) cout << "Checking if " << aaletter << residue << ":" << name << " is part of ring " << *ring << endl;

    Atom** ra = ring->get_atoms();
    int i;
    for (i=0; ra[i]; i++)
    {
        if (ra[i] == this)
        {
            // if (!strcmp(name, "NE1")) cout << "Yep!" << endl;
            int j, n=0;
            bool already = false;
            if (member_of) for (n=0; member_of[n]; n++) if (member_of[n] == ring) already = true;		// Determine length.
            if (!already)
            {
                Ring** array = new Ring*[4+n];
                for (j=0; j<n+4; j++) array[j] = nullptr;
                if (member_of)
                    for (j=0; j<n; j++)
                        array[j] = member_of[j];
                array[n++] = ring;
                array[n] = nullptr;
                if (member_of) delete[] member_of;
                member_of = array;
            }
        }
    }

    delete[] ra;

    /*if (!strcmp(name, "NE1"))
    {
    	cout << "----" << endl;
    	for (i=0; member_of[i]; i++) cout << *member_of[i] << endl;
    	cout << "----" << endl << endl;
    }*/

    if (!member_of) return false;
    for (i=0; member_of[i]; i++)
        if (member_of[i] == ring) return true;

    return false;
}

Ring* Atom::closest_arom_ring_to(Point target)
{
    int j, k;
    if (member_of)
    {
        k = -1;
        float brr = 99999;
        for (j=0; member_of[j]; j++)
        {
            Point rloc = member_of[j]->get_center();
            float rr = rloc.get_3d_distance(target);
            if (rr < brr)
            {
                k = j;
                brr = rr;
            }
        }

        if (k >= 0)
        {
            return member_of[k];
        }
    }

    return nullptr;
}

float Atom::is_conjugated_to_charge(Atom* bir, Atom* c)
{
    if (!this) return 0;
    if (Z < 2)
    {
        Atom* heavy = get_heavy_atom();
        if (heavy && heavy->Z > 1) return heavy->is_conjugated_to_charge(this, this);
    }
    if (!is_pi())
    {
        return charge;
    }
    if (conjugation && conj_get_charge) return conj_get_charge(reinterpret_cast<void*>(conjugation));
    else return 0;

    /*
    if (this == bir) return 0;
    if (!bir) bir = this;
    if (bir->recursion_counter > 10) return 0;

    bir->recursion_counter++;

    int i;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2
            &&
            bonded_to[i].atom2 != c
            &&
            bonded_to[i].atom2 != bir
            &&
            bonded_to[i].atom2->is_pi()
        )
        {
            float f = bonded_to[i].atom2->origchg;
            if (f)
            {
                bir->recursion_counter = 0;
                return f;
            }

            // DANGER: RECURSION.
            #if _dbg_infinite_loops
            cout << "Calling recursive Atom::is_conjugated_to_charge()..." << endl << flush;
            #endif
            f = bonded_to[i].atom2->is_conjugated_to_charge(bir, this);
            if (f)
            {
                bir->recursion_counter = 0;
                return f;
            }
        }
    }

    if (bir == this) recursion_counter = 0;
    else bir->recursion_counter--;

    return 0;
    */
}

bool Atom::is_conjugated_to(Atom* a, Atom* bir, Atom* c)
{
    if (a->m_Z < 2) return (is_conjugated_to(a->bonded_to[0].atom2));

    if (!this || !a) return false;
    if (!is_pi() || !a->is_pi()) return false;
    if (a == bir) return false;
    if (!bir)
    {
        bir = this;
        recursion_counter = 0;
    }
    if (bir->recursion_counter > 50) return false;

    bir->recursion_counter++;

    #if _dbg_conjugation
    cout << "Testing whether " << name << " is conjugated to " << a->name << "..." << endl;
    #endif

    if (is_bonded_to(a))
    {
        #if _dbg_conjugation
        cout << name << " is bonded to " << a->name << "." << endl << endl << endl;
        #endif
        return true;
    }
    else
    {
        int i;
        for (i=0; i<geometry; i++)
        {
            if (bonded_to[i].atom2
                &&
                (abs((__int64_t)(this) - (__int64_t)bonded_to[i].atom2) < memsanity)
                &&
                bonded_to[i].atom2 != c
                &&
                bonded_to[i].atom2 != bir
                &&
                bonded_to[i].atom2->is_pi()
                &&
                // DANGER: RECURSION.
                #if _dbg_infinite_loops
                // cout << "Calling recursive Atom::is_conjugated_to()..." << endl << flush;
                #endif
                bonded_to[i].atom2->is_conjugated_to(a, bir, this)
               )
            {
                bir->recursion_counter = 0;
                return true;
            }
        }
    }

    if (bir == this) recursion_counter = 0;
    else bir->recursion_counter--;

    #if _dbg_conjugation
    cout << endl;
    #endif

    return false;
}

std::vector<Atom*> casf;
std::vector<Atom*> Atom::get_conjugated_atoms(Atom* bir, Atom* c)
{
    if (!c)
    {
        casf.clear();
        casf.push_back(this);
    }
    if (!is_pi()) return casf;
    if (!bir) bir = this;
    if (bir->recursion_counter > 10) return casf;

    bir->recursion_counter++;

    int i;
    for (i=0; i<geometry; i++)
    {
        if (bonded_to[i].atom2
            &&
            bonded_to[i].atom2 != c
            &&
            bonded_to[i].atom2 != bir
            &&
            bonded_to[i].atom2->is_pi()
            )
        {
            int n = casf.size();
            casf.push_back(bonded_to[i].atom2);

            // DANGER: RECURSION.
            #if _dbg_infinite_loops
            cout << "Calling recursive Atom::get_conjugated_atoms()..." << endl << flush;
            #endif
            std::vector<Atom*> lcasf = bonded_to[i].atom2->get_conjugated_atoms(bir, this);
        }
    }

    if (bir == this) recursion_counter = 0;
    else bir->recursion_counter--;

    return casf;
}

void Ring::fill_with_atoms(Atom** from_atoms)
{
    if (!from_atoms) return;

    int i;
    for (i=0; from_atoms[i]; i++);	// Get count.
    atcount = i;

    for (i=0; i < atcount; i++)
    {
        atoms[i] = from_atoms[i];
        if (!atoms[i]->member_of)
        {
            atoms[i]->member_of = new Ring*[4];
            atoms[i]->member_of[0] = this;
            atoms[i]->member_of[1] = atoms[i]->member_of[2] = atoms[i]->member_of[3] = nullptr;
            /*if (atoms[i]->aaletter == 'W') cout << "Ring::Ring(Atom**): "
            	<< atoms[i]->aa3let << atoms[i]->residue << ":" << atoms[i]->name
            	<< " is a member of a ring. " << hex << this << dec << endl;*/
        }
        else
        {
            int j, n;
            for (n=0; atoms[i]->member_of[n]; n++);		// Determine length.
            Ring** array = new Ring*[4+n];
            for (j=0; j<n+4; j++) array[j] = nullptr;
            for (j=0; j<n; j++)
                array[n] = atoms[i]->member_of[n];
            array[n++] = this;
            array[n] = nullptr;
            delete[] atoms[i]->member_of;
            atoms[i]->member_of = array;
            /*if (atoms[i]->aaletter == 'W') cout << "Ring::Ring(Atom**): "
            	<< atoms[i]->aaletter << atoms[i]->residue << ":" << atoms[i]->name
            	<< " is a member of a ring. " << hex << this << dec << endl;*/
        }
    }

    for (i=0; i < atcount; i++)
    {
        if (i)
        {
            Bond* b = atoms[i]->get_bond_between(atoms[i-1]);
            if (b)
            {
                #if _ALLOW_FLEX_RINGS
                b->can_rotate = false;
                b->compute_flip_capability();
                #else
                b->can_rotate = b->can_flip = false;
                #endif
            }
            b = atoms[i-1]->get_bond_between(atoms[i]);
            if (b)
            {
                #if _ALLOW_FLEX_RINGS
                b->can_rotate = false;
                b->compute_flip_capability();
                #else
                b->can_rotate = b->can_flip = false;
                #endif
            }
        }
        else
        {
            Bond* b = atoms[i]->get_bond_between(atoms[atcount-1]);
            if (b)
            {
                #if _ALLOW_FLEX_RINGS
                b->can_rotate = false;
                b->compute_flip_capability();
                #else
                b->can_rotate = b->can_flip = false;
                #endif
            }
            b = atoms[atcount-1]->get_bond_between(atoms[i]);
            if (b)
            {
                #if _ALLOW_FLEX_RINGS
                b->can_rotate = false;
                b->compute_flip_capability();
                #else
                b->can_rotate = b->can_flip = false;
                #endif
            }
        }
    }

    atoms[atcount] = nullptr;
}

Ring::Ring(Atom** from_atoms)
{
    fill_with_atoms(from_atoms);
    determine_type();
}

Ring::Ring(Atom** from_atoms, RING_TYPE ltype)
{
    fill_with_atoms(from_atoms);
    type = ltype;
}

Atom* Ring::get_atom(int index)
{
    if (index < 0 || index >= atcount) return nullptr;
    return atoms[index];
}

Atom** Ring::get_atoms() const
{
    if (!atcount) return nullptr;
    Atom** retval = new Atom*[atcount+2];
    int i, i1=0, j, dir=1, first;

    for (i=0; i<atcount; i++)
    {
        j = atno_from_aname(atoms[i]->name);
        if (!i || j < first)
        {
            first = j;
            i1 = i;
        }
    }

    Atom* prev = atoms[(i1+atcount-1)%atcount];
    Atom* next = atoms[(i1+1)%atcount];

    dir = sgn(atno_from_aname(prev->name) - atno_from_aname(next->name));
    if (!dir) dir = sgn(prev - next);

    j=0;
    for (i=i1; j<atcount; i+=dir)
    {
        if (i>=atcount) i -= atcount;
        else if (i<0) i += atcount;
        retval[j++] = atoms[i];
    }
    retval[atcount] = nullptr;

    return retval;
}

Bond** Ring::get_bonds()
{
    if (!atcount) return nullptr;
    Bond** retval = new Bond*[atcount*2+8];

    int i, j, l=0;
    for (i=0; i<atcount; i++)
    {
        j = i+1;
        if (j >= atcount) j = 0;

        Bond* b = atoms[i]->get_bond_between(atoms[j]);
        if (b) retval[l++] = b;
        b = atoms[j]->get_bond_between(atoms[i]);
        if (b) retval[l++] = b;
    }

    retval[l] = nullptr;
    return retval;
}

int Ring::get_overlap_count(Ring* ringb)
{
    int i, j, m = get_atom_count(), n = ringb->get_atom_count(), result = 0;
    for (i=0; i<m; i++)
    {
        for (j=0; j<n; j++)
        {
            if (atoms[i] == ringb->atoms[j]) result++;
        }
    }
    return result;
}

int Ring::get_overlap_count(Atom** a)
{
    int i, j, m = get_atom_count(), n, result = 0;
    for (n=0; a[n]; n++);
    for (i=0; i<m; i++)
    {
        for (j=0; j<n; j++)
        {
            if (atoms[i] == a[j]) result++;
        }
    }
    return result;
}

RING_TYPE Ring::get_type()
{
    if (type == UNKNOWN) determine_type();
    return type;
}

Point Ring::get_center()
{
    Point _4avg[atcount+2];
    int i;
    for (i=0; i < atcount; i++)
    {
        _4avg[i] = atoms[i]->location;
    }

    return average_of_points(_4avg, atcount);
}

Vector Ring::get_normal()
{
    int i, j, k;
    float w=0, x=0, y=0, z=0;

    for (i=0; i < atcount; i++)
    {
        for (j=i+1; j < atcount; j++)
        {
            for (k=j+1; k < atcount; k++)
            {
                // Note if the atoms are not in sequence, this approach will fail.
                Point pt = compute_normal(atoms[i]->location, atoms[j]->location, atoms[k]->location);
                w += pt.weight ? pt.weight : 1;
                x += pt.x;
                y += pt.y;
                z += pt.z;
            }
        }
    }

    Point pt1(x/w, y/w, z/w);
    return (Vector)pt1;
}

Atom *Ring::get_nearest_atom(Point ref)
{
    int i;
    float rbest = Avogadro;
    Atom* result = nullptr;
    for (i=0; atoms[i]; i++)
    {
        float r = atoms[i]->loc.get_3d_distance(ref);
        if (r < rbest)
        {
            rbest = r;
            result = atoms[i];
        }
    }
    return result;
}

bool Ring::is_conjugated()
{
    if (!atoms) return false;
    return atoms_are_conjugated(atoms);
}

bool Ring::is_joined()
{
    if (!atoms) return false;
    int i;
    for (i=0; atoms[i]; i++)
    {
        if (atoms[i]->num_rings() > 1) return true;
    }
    return false;
}

bool Ring::is_coplanar()
{
    if (type != UNKNOWN)
    {
        return (type == AROMATIC || type == ANTIAROMATIC || type == COPLANAR);
    }
    else
    {
        if (!atoms) return false;
        if (!atcount) return false;
        if (atcount < 4) return true;

        int i;
        float anomaly;
        for (i=3; i<atcount; i++)
        {
            anomaly = are_points_planar(atoms[0]->loc,
                                        atoms[1]->loc,
                                        atoms[2]->loc,
                                        atoms[i]->loc
                                       );
        }

        return (anomaly < 0.1);
    }
}

LocatedVector Ring::get_center_and_normal()
{
    LocatedVector retval;
    retval.copy(get_normal());
    retval.origin = get_center();
    return retval;
}

bool Ring::Huckel()
{
    if (!atcount) return false;
    int i;
    int pi_electrons = 0;
    int wiggle_room = 0;

    for (i=0; atoms[i]; i++)
    {
        if (atoms[i]->is_pi())
        {
            pi_electrons++;
            #if _dbg_Huckel
            cout << "# " << atoms[i]->name << " adds 1 Hückel electron." << endl;
            #endif
        }

        switch (atoms[i]->get_family())
        {
        case PNICTOGEN:
            wiggle_room++;
            #if _dbg_Huckel
            cout << "# " << atoms[i]->name << " adds 1 more optional Hückel electron." << endl;
            #endif
            break;

        case CHALCOGEN:
            wiggle_room += 2;
            #if _dbg_Huckel
            cout << "# " << atoms[i]->name << " adds 2 more optional Hückel electrons." << endl;
            #endif
            break;

        default:
            ;
        }
    }

    #if _dbg_Huckel
    cout << "# " << pi_electrons << " pi electrons and " << wiggle_room << " optional electrons." << endl;
    #endif

    for (i=0; i<=wiggle_room; i++)
    {
        int n = pi_electrons + i;

        #if _dbg_Huckel
        cout << "# " << n << " pi electrons; ";
        #endif

        n -= 2;
        if (n && !(n % 4))
        {
            #if _dbg_Huckel
            cout << "Hückel number!" << endl;
            #endif

            return true;
        }
        #if _dbg_Huckel
        else cout << "not Hückel." << endl;
        #endif
    }
    return false;
}

bool atoms_are_conjugated(Atom** atoms)
{
    int i;

    for (i=0; atoms[i]; i++)
    {
        if (i && !atoms[i]->is_conjugated_to(atoms[i-1]))
        {
            #if _dbg_Huckel
            //cout << "# " << i << " " << atoms[i]->name << " is not conjugated to " << atoms[i-1]->name << endl;
            #endif

            return false;
        }
        #if _dbg_Huckel
        else
        {
            //if (i) cout << "# " << i << " " << atoms[i]->name << " is conjugated to " << atoms[i-1]->name << endl;
        }
        #endif
        /*switch (atoms[i]->get_family())
        {
        case TETREL:
            // cout << atoms[i]->name << "|" << atoms[i]->get_count_pi_bonds() << "|" << atoms[i]->get_charge() << endl;
            if (fabs(atoms[i]->get_sum_pi_bonds() - 2.65) > 0.4
                    &&
                    !atoms[i]->get_charge()
               )
                return false;
            break;

        case TRIEL:
        case PNICTOGEN:
        case CHALCOGEN:
            break;

        default:
            return false;
        }*/
    }

    return true;
}

void Ring::determine_type()
{
    // imidazole-like functionality.
    int i;
    if (atoms)
    {
        int numC = 0, numN = 0, numhCC = 0;             // Later, we'll add more atoms.
        for (i=0; atoms[i]; i++)
        {
            int Z = atoms[i]->Z;
            switch (Z)
            {
                case 6:
                numC++;
                numhCC += atoms[i]->num_bonded_to_in_ring("C", this);
                break;

                case 7:
                numN++;
                break;

                default:
                ;
            }
        }
        atcount = i;

        numhCC &= -1;
        int numCC = numhCC / 2;

        #if _dbg_imidazole_check
        cout << "# Ring has " << atcount << " atoms: " << numC << " carbons, " << numN << " nitrogens, "
             << numCC << " carbon-carbon bonds." << endl;
        #endif

        if (atcount == 5 && numC == 3 && numN == 2 && numCC == 1
            &&
            is_coplanar() && atoms_are_conjugated(atoms) && Huckel()
            )
        {
            for (i=0; i<atcount; i++)
            {
                if (atoms[i]->get_family() == PNICTOGEN) atoms[i]->is_imidazole_like = true;
            }

            #if _dbg_imidazole_check
            cout << "# Ring is imidazole-like." << endl;
            #endif
        }
    }

    if (!atoms_are_conjugated(atoms))
    {
        #if _dbg_Huckel
        cout << "# Ring is not conjugated." << endl;
        #endif

        type = OTHER;
        return;
    }

    if (!is_coplanar())
    {
        #if _dbg_Huckel
        cout << "# Ring is not coplanar." << endl;
        #endif

        type = OTHER;
        return;
    }

    if (Huckel()) type = AROMATIC;
    else if (0) type = ANTIAROMATIC;		// TODO
    else type = COPLANAR;
}

Atom* Atom::get_heaviest_bonded_atom_that_isnt(Atom* e)
{
    int i;
    float wt = 0;
    Atom* result = nullptr;

    for (i=0; i<geometry; i++)
    {
        if (!bonded_to[i].atom2) continue;
        if (abs((__int64_t)(bonded_to) - (__int64_t)bonded_to[i].atom2) > memsanity) continue;
        if (bonded_to[i].atom2 == e) continue;
        if (bonded_to[i].atom2->at_wt > wt)
        {
            wt = bonded_to[i].atom2->at_wt;
            result = bonded_to[i].atom2;
        }
    }

    return result;
}

std::ostream& operator<<(std::ostream& os, const Atom& a)
{
    if (a.residue) os << a.residue << ":";
    os << a.name;

    return os;
}

std::ostream& operator<<(std::ostream& os, const Bond& b)
{
    Bond lb = b;
    os << lb.atom1->name;
    os << cardinality_printable(b.cardinality);
    os << lb.atom2->name;

    return os;
}

std::ostream& operator<<(std::ostream& os, const Ring& r)
{
    Atom** a = r.get_atoms();
    if (!a) os << "[empty]";
    else
    {
        os << "[";
        int i;
        for (i=0; a[i]; i++) os << a[i]->name << " ";
        os << "]";
    }

    return os;
}

std::string to_string(intera_type it)
{
    switch (it)
    {
        case covalent: return (std::string)"covalent";
        case ionic: return (std::string)"ionic";
        case hbond: return (std::string)"hbond";
        case pi: return (std::string)"pi";
        case polarpi: return (std::string)"polarpi";
        case mcoord: return (std::string)"mcoord";
        case vdW: return (std::string)"vdW";
        default:
        return std::string();
    }
}

float Atom::similarity_to(Atom* b)
{
    float similarity = 0;

    // Criteria
    #define both_or_neither_abs_polarity_at_least_point2 13
    #define both_or_neither_abs_polarity_at_least_point333 13
    #define abs_delta_polarity_within_point333 15
    #define one_polar_one_sugarlike_nonpolar 13
    #define same_sgn_charge 16
    #define one_charged_one_neutral_polar 10
    #define opposite_charges -20
    #define both_or_neither_pi 13
    #define both_or_neither_pi_and_both_or_neither_polar 5
    #define neither_pi_one_polar_one_sugary 15
    #define one_polar_both_pi 13
    #define one_polar_only_one_pi 11
    #define neither_pi_or_conjugated_together 15
    #define one_pi_one_aliphatic -20
    #define abs_delta_elecn_within_point7 10

    #if both_or_neither_abs_polarity_at_least_point2 + both_or_neither_abs_polarity_at_least_point333 + abs_delta_polarity_within_point333\
        + same_sgn_charge + both_or_neither_pi + both_or_neither_pi_and_both_or_neither_polar + abs_delta_elecn_within_point7\
        + neither_pi_or_conjugated_together\
        != 100
        #error Atom similarity constants do not add up to 100%.
    #endif

    bool apb = (fabs(is_polar()) > .2), bpb = (fabs(b->is_polar()) > .2);
    if (apb == bpb) similarity += 0.01 * both_or_neither_abs_polarity_at_least_point2;

    apb = (fabs(is_polar()) > hydrophilicity_cutoff);
    bpb = (fabs(b->is_polar()) > hydrophilicity_cutoff);
    if (apb == bpb) similarity += 0.01 * both_or_neither_abs_polarity_at_least_point333;

    if (
        (!apb && bpb && (is_bonded_to("N") || is_bonded_to("O")))
        ||
        (!bpb && apb && (b->is_bonded_to("N") || b->is_bonded_to("O")) )
        )
    {
        similarity += 0.01 * one_polar_one_sugarlike_nonpolar;
        if (!is_pi() && !b->is_pi()) similarity += 0.01 * neither_pi_one_polar_one_sugary;
    }

    float delta = fabs(is_polar() - b->is_polar());
    if (delta < hydrophilicity_cutoff) similarity += 0.01 * abs_delta_polarity_within_point333;

    float achg = (fabs(charge) > hydrophilicity_cutoff) ? charge : 0;
    float bchg = (fabs(b->charge) > hydrophilicity_cutoff) ? b->charge : 0;

    if (sgn(achg) == sgn(bchg)) similarity += 0.01 * same_sgn_charge;
    else if (!achg && apb && bchg) similarity += 0.01 * one_charged_one_neutral_polar;
    else if (achg && bpb && !bchg) similarity += 0.01 * one_charged_one_neutral_polar;
    else if (sgn(achg) == -sgn(bchg)) similarity += 0.01 * opposite_charges;

    if (is_pi() == b->is_pi()) similarity += 0.01 * both_or_neither_pi;

    if (apb == bpb && is_pi() == b->is_pi()) similarity += 0.01 * both_or_neither_pi_and_both_or_neither_polar;
    else if (apb && is_pi() && b->is_pi()) similarity += 0.01 * one_polar_both_pi;
    else if (bpb && is_pi() && b->is_pi()) similarity += 0.01 * one_polar_both_pi;
    else if (apb && b->is_pi()) similarity += 0.01 * one_polar_only_one_pi;
    else if (bpb && is_pi()) similarity += 0.01 * one_polar_only_one_pi;

    if (!is_pi() && !b->is_pi()) similarity += 0.01 * neither_pi_or_conjugated_together;
    else if (is_conjugated_to(b)) similarity += 0.01 * neither_pi_or_conjugated_together;
    else if (is_pi() && !b->is_pi() && !bpb) similarity += 0.01 * one_pi_one_aliphatic;
    else if (!is_pi() && b->is_pi() && !apb) similarity += 0.01 * one_pi_one_aliphatic;

    delta = fabs(elecn - b->elecn);
    if (delta <= 0.7) similarity += 0.01 * abs_delta_elecn_within_point7;

    return similarity;
}

std::ostream& operator<<(std::ostream& os, const bond_rotation_fail_reason& bf)
{
    switch (bf)
    {
        case bf_bond_not_found:
        os << "Bond not found";
        break;

        case bf_disallowed_rotation:
        os << "Rotation not allowed";
        break;

        case bf_empty_atom:
        os << "No B atom";
        break;

        case bf_limited_rotation:
        os << "Limited rotation";
        break;

        case bf_none:
        os << "Success";
        break;

        case bf_sidechain_hierarchy:
        os << "Wrong direction on side chain";
        break;

        case bf_terminal_atom:
        os << "Atom B has no other bonded atoms";
        break;

        case bf_unknown:
        os << "Unknown failure";
        break;

        default:
        os << "Unimplemented failure code";
    }
    return os;
}


















