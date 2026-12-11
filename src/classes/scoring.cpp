
#include <iomanip>
#include <limits>
#include "scoring.h"
#include "pocket_occlusion.h"

float init_total_binding_by_type[_INTER_TYPES_LIMIT];
float fin_total_binding_by_type[_INTER_TYPES_LIMIT];

float* initial_binding;
#if compute_vdw_repulsion
float* initial_vdWrepl;
#endif

DockResult::DockResult()
{
    ;
}

void DockResult::capture_coordinates(Protein* prot, Molecule* lig, Molecule** waters)
{
    mprot = prot;
    mlig = lig;
    saved_coordinates.clear();
    saved_waters.clear();
    saved_metals.clear();
    auto save_metal = [&](Atom* a) {
        if (a && std::find(saved_metals.begin(), saved_metals.end(), a) == saved_metals.end())
        {
            saved_metals.push_back(a);
            saved_coordinates.emplace_back(a, a->loc);
        }
    };
    auto save = [&](Molecule* mol) {
        if (!mol) return;
        for (int i=0; i<mol->get_atom_count(); i++)
        {
            Atom* a = mol->get_atom(i);
            if (a) saved_coordinates.emplace_back(a, a->loc);
        }
    };
    if (prot)
    {
        for (int r=prot->get_start_resno(); r<=prot->get_end_resno(); r++)
        {
            AminoAcid* aa = prot->get_residue(r);
            save(aa);
            if (aa) save_metal(aa->coordmtl);
        }
        for (int i=0; i<_MAX_MCOORDS; i++)
            save_metal(prot->_mcoords[i].mtl);
        for(int i=0;i<prot->get_metals_count();++i)save_metal(prot->get_metal(i));
    }
    save(lig);
    if (lig) ligpos.copy_state(lig);
    if (waters) for (int i=0; waters[i]; i++)
    {
        saved_waters.push_back(waters[i]);
        save(waters[i]);
    }
}

void DockResult::restore_coordinates() const
{
    for (const auto& saved : saved_coordinates) saved.first->move(saved.second);
}

DockResult::DockResult(Protein* protein, Molecule* ligand, Point search_size,
    int* addl_resno, int drcount, Molecule** waters, bool is_movie)
{
    int end1 = SPHREACH_MAX+4;
    AminoAcid* reaches_spheroid[end1];
    int sphres = protein->get_residues_can_clash_ligand(reaches_spheroid, ligand, ligand->get_barycenter(), search_size, addl_resno);

    initialize(protein, ligand, sphres, reaches_spheroid, addl_resno, drcount, waters, is_movie);
}

DockResult::DockResult(Protein* protein, Molecule* ligand, int sphres, AminoAcid** reaches_spheroid,
    int* addl_resno, int drcount, Molecule** waters, bool is_movie)
{
    initialize(protein, ligand, sphres, reaches_spheroid, addl_resno, drcount, waters, is_movie);
}

void DockResult::initialize(Protein* protein, Molecule* ligand, int sphres, AminoAcid** reaches_spheroid,
    int* addl_resno, int drcount, Molecule** waters, bool is_movie)
{
    int i, li, j, k, l, n;
    if (!global_water.get_atom_count())
    {
        global_water.from_smiles("O{O1}");
        global_water.obtain_vdW_surface(vdw_surface_density);
    }

    // This step doesn't actually do anything useful, but without it, the compiler has some kind of weird bug where it optimizes
    // something out (yes even without -O) and we end up with a dock result that's all zeros and no PDB output.
    // Valgrind and -Wall -Wextra find nothing wrong.
    std::stringstream stst;
    stst << "DockResult::initialize(" << protein->get_name() << ", " << ligand->get_name() << ", " << sphres << ", [";
    for (i=0; i<sphres; i++) stst << (reaches_spheroid[i] ? reaches_spheroid[i]->get_name() : "(null)") << " ";
    stst << "]" << endl << flush;

    int end1 = SPHREACH_MAX+4;
    mprot = protein;
    mlig = ligand;
    std::unique_ptr<Molecule> metal_view(protein->metals_as_molecule());
    Molecule* met = metal_view.get();

    char metrics[end1][20];
    float lmkJmol[end1];
    float lmstab[end1];
    float limkJmol[end1];
    #if compute_vdw_repulsion
    float lmvdWrepl[end1];
    float limvdWrepl[end1];
    #endif
    int nmetrics = 0;
    float btot = 0;
    float btots = 0;
    float pstot = 0;
    char* lmba1n[end1];
    char* lmba2n[end1];
    char* lmca1n[end1];
    char* lmca2n[end1];
    float lmc[end1];
    bool lis_mcr[end1];

    energy_mult = kcal ? _kcal_per_kJ : 1;

    movie_mode = is_movie;
    if (!movie_mode)
    {
        ligpos.copy_state(ligand);
        ligvol = ligand->get_volume();
        stay_close_ligand = ligand->stay_close_mine;
        stay_close_protein = ligand->stay_close_other;
        stay_close2_ligand = ligand->stay_close2_mine;
        stay_close2_protein = ligand->stay_close2_other;
        ligand_solvation_energy = ligand->solvent_free_energy();
        ligand_pocket_wet_energy = ligand_solvation_energy;
        ligand_waters_energy = 0;
        Atom* polarH = global_water.get_atom(1);
        Atom* polarO = global_water.get_atom(0);

        #if compute_lsrb
        const Point* ligsurf = ligand->obtain_vdW_surface(vdw_surface_density);
        Atom** ligva = ligand->get_vdW_vertex_atoms();
        int nlsv = ligand->get_vdW_vertex_count();
        lsrb_points = new Point[nlsv+4];
        float lsrb_rawval[nlsv+4];
        for (i=0; i<nlsv; i++)
        {
            lsrb_rawval[i] = 0;
            lsrb_points[i] = ligsurf[i];
            lsrb_points[i].weight = 0;
        }
        for (i=0; i<nlsv; i++)
        {
            float polarity = fabs(ligva[i]->is_polar());
            Atom* a = protein->get_nearest_atom(ligsurf[i]);
            if (a)
            {
                Point pt = ligsurf[i];
                Point aloc = a->loc;
                float r = pt.get_3d_distance(aloc);
                float vdw = a->vdW_radius;

                float lsrbpart = 0;
                if (r < vdw*lsrb_vdw_multiplier)
                {
                    lsrbpart = 1;
                    #if _dbg_lsrb
                    cout << a->aaletter << a->residue << ":" << a->name << " at " << r << "Å, lsrb +" << lsrbpart << endl;
                    #endif
                }
                else if (r < vdw*lsrb_vdw_multiplier*2)
                {
                    r -= vdw*lsrb_vdw_multiplier;
                    r /= (vdw*lsrb_vdw_multiplier);
                    lsrbpart = 1.0-r;
                    #if _dbg_lsrb
                    cout << a->aaletter << a->residue << ":" << a->name << " at " << r << "Å, lsrb +" << lsrbpart << endl;
                    #endif
                }

                float theta = find_3d_angle(aloc, pt, ligva[i]->loc);
                float thcos = cos(theta);
                if (thcos < 0) continue;
                lsrbpart *= thcos;

                if (lsrbpart)
                {
                    pt.weight = lsrbpart;
                    lsrb_rawval[i] = lsrbpart;
                    lsrb_points[i] = pt;
                }
            }
        }
        for (i=0; i<nlsv; i++)
        {
            Point pt = ligsurf[i];
            for (j=0; j<nlsv; j++)
            {
                if (j==i) continue;
                float r = pt.get_3d_distance(ligsurf[j]);
                if (r > 0.5) continue;
                r = r*4+1;
                float f = 1.0 - lsrb_rawval[j] / (r*r);
                lsrb_points[i].weight = 1.0 - ((1.0 - lsrb_points[i].weight)*f);
            }
            lsrb_points[i].weight = sqrt(lsrb_points[i].weight);
            ligand_surface_receptor_binding += lsrb_points[i].weight;
        }
        if (nlsv)
        {
            ligand_surface_receptor_binding /= nlsv;

            #if _dbg_lsrb
            cout << endl << endl;
            #endif
        }
        nlsrb_points = nlsv;
        #endif

        if (waters) ligand_waters_energy += ligand->get_intermol_binding(waters).summed();
    }

    for (i=0; i<end1; i++)
    {
        #if compute_vdw_repulsion
        lmkJmol[i] = lmstab[i] = limkJmol[i] = lmvdWrepl[i] = limvdWrepl[i] = lmc[i] = 0;
        #else
        lmkJmol[i] = lmstab[i] = limkJmol[i] = lmc[i] = 0;
        #endif
    }

    worst_energy = worst_nrg_aa = 0;
    worst_clash_1 = worst_clash_2 = nullptr;

    // if (debug) *debug << "Pose " << pose << " pathnode " << nodeno /*<< " clashes " << clash*/ << endl;

    ligand->clear_atom_binding_energies();

    float final_binding[end1];
    #if compute_vdw_repulsion
    float final_vdWrepl[end1];
    for (i=0; i<end1; i++) final_binding[i] = final_vdWrepl[i] = 0;
    #else
    for (i=0; i<end1; i++) final_binding[i] = 0;
    #endif

    #if !AROMA_OPT_SKIP_UNUSED_SCORING_SCAN
    AminoAcid* allres[protein->get_end_resno()+16];
    int qpr = protein->fetch_residues_near(ligand->get_barycenter(), 100000, allres, false);
    Molecule* postaa[qpr+16];
    postaa[0] = ligand;
    for (i=0; i<qpr; i++)
    {
        postaa[i+1] = reinterpret_cast<Molecule*>(allres[i]);
    }
    #endif

    for (i=0; i<_INTER_TYPES_LIMIT; i++) fin_total_binding_by_type[i] = total_binding_by_type[i];

    #if _peratom_audit
    interaudit.clear();
    interauditing = true;
    #endif

    for (i=0; i<_INTER_TYPES_LIMIT; i++)
    {
        init_total_binding_by_type[i] = 0;
        fin_total_binding_by_type[i] = 0;
        total_binding_by_type[i] = 0;
    }

    int prot_seq_len = protein->get_end_resno();
    #if compute_clashdirs
    residue_clash = new float[prot_seq_len+8];
    res_clash_dir = new Vector[prot_seq_len+8];

    for (i=0; i<=prot_seq_len; i++)
    {
        residue_clash[i] = 0;
        res_clash_dir[i] = Vector(0,0,0);
    }
    #endif

    int mtlmetric = -1;
    mcoord_charge_repulsion = 0;
    ninterall = 0;
    interpot = 0;
    atomlvl = "";
    reaches_spheroid[sphres] = nullptr;

    Molecule* mol4occl[sphres+8];
    mol4occl[0] = ligand;
    for (i=0; i<sphres; i++)
        mol4occl[i+1] = reaches_spheroid[i];
    mol4occl[sphres+1] = nullptr;

    bool preserve_contact_geometry=false;
    for (i=0;i<sphres;i++)
        if (hbond_population_matches(ligand,reaches_spheroid[i])) preserve_contact_geometry=true;
    for (i=0; i<sphres; i++)
    {
        if (!reaches_spheroid[i]) continue;
        if (!protein->aa_ptr_in_range(reaches_spheroid[i])) continue;
        reaches_spheroid[i]->clear_atom_binding_energies();
        int resno = reaches_spheroid[i]->get_residue_no();

        if ((reaches_spheroid[i]->has_hbond_acceptors() && ligand->has_hbond_donors())
            || (reaches_spheroid[i]->has_hbond_donors() && ligand->has_hbond_acceptors())
           )
        {
            int aai, aan = reaches_spheroid[i]->get_atom_count(), ln = ligand->get_atom_count();
            for (li=0; li<ln; li++)
            {
                Atom* a = ligand->get_atom(li);
                if (!a) continue;
                int aZ = a->Z;

                #if make_thiolates_in_scoring
                // this stupid thing is thiolating here too
                if (aZ > 10 && a->get_family() == CHALCOGEN)
                {
                    if (met && !a->get_charge() && met->get_atom_count())
                    {
                        Atom* mtl = met->get_nearest_atom(a->loc);
                        if (mtl && mtl->is_metal() && mtl->distance_to(a) < _INTERA_R_CUTOFF)
                        {
                            Atom* H = a->is_bonded_to("H");
                            if (H)
                            {
                                ligand->delete_atom(H);
                                a->increment_charge(-1);
                            }
                        }
                    }
                }
                #endif

                if (preserve_contact_geometry) continue;
                float apol = a->is_polar();
                if (fabs(apol) < hydrophilicity_cutoff) continue;

                if (sgn(apol) > 0 && aZ > 1) continue;
                for (aai=0; aai<aan; aai++)
                {
                    Atom* b = reaches_spheroid[i]->get_atom(aai);
                    if (!b) continue;
                    float bpol = b->is_polar();
                    if (fabs(bpol) < hydrophilicity_cutoff) continue;
                    int bZ = b->Z;
                    if (sgn(bpol) > 0 && bZ > 1) continue;
                    if (sgn(apol) == sgn(bpol)) continue;
                    float r = a->distance_to(b);
                    if (r > 6) continue;

                    Atom* H = (aZ==1) ? a : b;
                    Atom* target = (aZ==1) ? b : a;
                    Atom* targetH = target->is_bonded_to("H");
                    Bond* bond = H->get_bond_by_idx(0);
                    if (!bond) continue;
                    Atom* heavy = bond->atom2;
                    if (!heavy) continue;
                    if (heavy->get_family() != CHALCOGEN) continue;
                    if (heavy->is_pi()) continue;

                    bond = heavy->get_bond_by_idx(0);
                    if (!bond || !bond->atom2 || !bond->can_rotate) continue;

                    Vector axis = heavy->loc.subtract(bond->atom2->loc);
                    float theta = find_angle_along_vector(H->loc, target->loc, heavy->loc, axis);
                    if (targetH && heavy->distance_to(targetH) < target->distance_to(H)) theta += M_PI;

                    Point newHloc1 = rotate3D(H->loc, heavy->loc, axis, theta);
                    Point newHloc2 = rotate3D(H->loc, heavy->loc, axis, -theta);

                    if (newHloc1.get_3d_distance(target->loc) < newHloc2.get_3d_distance(target->loc))
                        H->move(newHloc1);
                    else H->move(newHloc2);
                }
            }
        }

        lis_mcr[nmetrics] = false;
        mc_bpotential = 0;
        compute_interall = true;
        float was_hbond = total_binding_by_type[hbond] + total_binding_by_type[ionic];
        float hbond_before=total_binding_by_type[hbond];
        Interaction lb = ligand->get_intermol_binding(reaches_spheroid[i], false, false, nullptr, protein);
        AminoAcid* contact_residue=reaches_spheroid[i];
        if (hbond_population_matches(ligand,contact_residue) && contact_residue->contact_population<1)
        {
            float fraction=contact_residue->contact_population;
            float correction=-fmin(0.f,total_binding_by_type[hbond]-hbond_before)*(1-fraction);
            lb.repulsive+=correction;
            total_binding_by_type[hbond]+=correction;
            std::ostringstream line;
            line << "Sampled contact population " << contact_residue->get_name() << ": " << fraction
                 << "; contact-minus-alternative " << contact_residue->contact_energy_gap
                 << " kJ/mol; H-bond adjustment " << correction << " kJ/mol\n";
            contact_population_report+=line.str();
        }
        float new_hbond = total_binding_by_type[hbond] + total_binding_by_type[ionic] - was_hbond;

        if (lb.summed() <= 0 && new_hbond <= -1 && reaches_spheroid[i]->is_ic_res)
        {
            ic_disruption_energy += new_hbond;
            // cout << "IC disruption on " << reaches_spheroid[i]->get_name() << ": " << new_hbond << " of " << -lb.attractive << " kJ/mol." << endl;
        }

        #if _dbg_zero_contacts
        std::string zcmsg = (std::string)"Ligand binding to "+(std::string)reaches_spheroid[i]->get_name() + (std::string)": "+std::to_string(lb.summed());
        append_debug_file(zcmsg);
        #endif

        interpot -= ligand->get_intermol_potential(reaches_spheroid[i], false);
        compute_interall = false;
        float clash = lb.clash;
        if (ligand->get_worst_clash() > worst_energy)
        {
            worst_energy = ligand->get_worst_clash();
            worst_clash_1 = ligand->clash1;
            worst_clash_2 = ligand->clash2;
        }
        if (/* lb.summed() > 0 && */ clash > worst_nrg_aa)
        {
            worst_nrg_aa = clash;
            #if _dbg_worst_energy
            cout << reaches_spheroid[i]->get_name() << " binding strength " << lb << " clashes " << clash << " updates worst_nrg_aa to " << worst_nrg_aa << endl;
            #endif
        }

        if (fabs(lb.summed()) >= 0.1)
        {
            float aahfe = reaches_spheroid[i]->sc_hfe();
            // Because of the way the occlusion algorithm works, specifically that it looks at opposite sides of the object,
            // we have to holistically figure ligand and neighbors together. Ligand-only occlusion will always be zero
            // and ligand-only occlusion plus neighbors-only occlusion != ligand-and-neighbors occlusion.
            float occlusion_by_ligand_and_neighbors = reaches_spheroid[i]->occlusion(mol4occl);
            float occlusion_by_neighbors = reaches_spheroid[i]->occlusion((Molecule**)reaches_spheroid);
            float sfe = aahfe * fmax(0, 1.0 - occlusion_by_neighbors);
            pocket_apo_hydration_energy += sfe;
            float sbe = aahfe * fmax(0, 1.0 - occlusion_by_ligand_and_neighbors);
            #if _dbg_pocket_DeltaG_solv
            cout << reaches_spheroid[i]->get_name() << " sfe = " << sfe << " sbe = " << sbe << endl;
            #endif
            pocket_bound_hydration_energy += sbe;
            if (sfe < 0 && reaches_spheroid[i]->is_ic_res)
                pocket_ic_DeltaG_solvation += (sfe-sbe);     // if sfe is more negative than sbe, ligand stabilizes contact by reducing its solvation effect.
        }

        float waters_displaced = ligand->get_volume() / global_water.get_volume();
        #if _dbg_water_displacement
        cout << "Ligand displaces " << waters_displaced << " waters..." << endl;
        #endif
        float dwater_surf = global_water.get_surface_area() * waters_displaced;
        #if _dbg_water_displacement
        cout << "Surface area of displaced waters: " << dwater_surf << " sq. A..." << endl;
        #endif
        float surfarea_ratio = ligand->get_surface_area() / dwater_surf;
        #if _dbg_water_displacement
        cout << "Surface area of ligand " << ligand->get_surface_area() << " divided by that of displaced waters: " << surfarea_ratio << " sq. A..." << endl;
        #endif
        ligand_h2o_displacement_energy = global_water.solvent_free_energy() * waters_displaced * surfarea_ratio;
        #if _dbg_water_displacement
        cout << "Displacement energy = " << global_water.solvent_free_energy() 
            << " * " << waters_displaced 
            << " * " << surfarea_ratio
            << " = " << ligand_h2o_displacement_energy << " kJ/mol..." << endl << endl;
        #endif

        if (isnanf(ligand_h2o_displacement_energy)) ligand_h2o_displacement_energy = 0;

        #if compute_clashdirs
        if (lb > 0 && ligand->clash1 && ligand->clash2)
        {
            residue_clash[resno] += lb;
            Vector clashdir = ligand->clash2->loc.subtract(ligand->clash1->loc);
            clashdir.r = ligand->clash1->vdW_radius + ligand->clash2->vdW_radius - ligand->clash1->distance_to(ligand->clash2);
            res_clash_dir[resno] = res_clash_dir[resno].add(clashdir);
        }
        #endif

        #if include_residue_eclipses
        lb -= fmax(reaches_spheroid[i]->total_eclipses() - reaches_spheroid[i]->initial_eclipses, 0);
        #endif

        #if _dbg_51e2_ionic
        if (resno == 262)
        {
            cout << endl << resno << " charge " << reaches_spheroid[i]->get_charge()
                << " vs. ligand charge " << ligand->get_charge()
                << ": " << lb << endl << endl;
        }
        #endif

        if (lb.summed() < -500) lb = 0;
        lmkJmol[nmetrics] = lb.summed();
        lmstab[nmetrics] = reaches_spheroid[i]->estimated_stability((Molecule**)reaches_spheroid);
        lmc[nmetrics] = -mc_bpotential / missed_connection.r;

        lmba1n[nmetrics] = ligand->best_intera ? ligand->best_intera->name : nullptr;
        lmba2n[nmetrics] = ligand->best_other_intera ? ligand->best_other_intera->name : nullptr;
        lmca1n[nmetrics] = ligand->clash1 ? ligand->clash1->name : nullptr;
        lmca2n[nmetrics] = ligand->clash2 ? ligand->clash2->name : nullptr;

        BallesterosWeinstein bw = protein->get_bw_from_resno(resno);
        if (bw.helix_no)
            sprintf(metrics[nmetrics], "%s%d(%d.%d)", reaches_spheroid[i]->get_3letter(), resno, bw.helix_no, bw.member_no);
        else
            sprintf(metrics[nmetrics], "%s%d", reaches_spheroid[i]->get_3letter(), resno);
        // cout << metrics[metcount] << ": " << lb << " . ";

        #if compute_vdw_repulsion
        lmvdWrepl[metcount] = 0;
        lmvdWrepl[metcount] += ligand->get_vdW_repulsion(reaches_spheroid[i]);
        /*for (j=0; j<sphres; j++)
        {
            if (j == i) continue;
            mvdWrepl[metcount] += reaches_spheroid[i]->get_vdW_repulsion(reaches_spheroid[j]);
        }*/
        limvdWrepl[metcount] = 0;
        #endif
        limkJmol[nmetrics] = 0;
        if (reaches_spheroid[i]->coordmtl) lis_mcr[nmetrics] = true;

        nmetrics++;
        btot += lb.summed();
        btots += lb.summed() * reaches_spheroid[i]->estimated_stability((Molecule**)reaches_spheroid);
        // cout << *(reaches_spheroid[i]) << " adds " << lb << " to btot, making " << btot << endl;

        float lf = ligand->get_intermol_polar_sat(reaches_spheroid[i]);
        pstot -= lf;

        #if _dbg_polsat
        cout << *(reaches_spheroid[i]) << " adds " << lf << " to pstot, making " << pstot << endl;
        #endif

        float ichg;
        if (reaches_spheroid[i]->coordmtl && (ichg = reaches_spheroid[i]->get_charge()))
        {
            for (j=0; j<sphres; j++)
            {
                if (j==i) continue;
                if (reaches_spheroid[j]->coordmtl) continue;
                float jchg = reaches_spheroid[j]->get_charge();
                if (!jchg) continue;
                if (sgn(ichg) == sgn(jchg))
                {
                    float er = reaches_spheroid[i]->distance_to(reaches_spheroid[j]);
                    float eadd = 60.0 / pow(fmax(1, er / 2.0), 2);
                    mcoord_charge_repulsion += eadd;
                    #if 0
                    cout << endl << "Charge repulsion between " << reaches_spheroid[i]->get_name()
                        << " and " << reaches_spheroid[j]->get_name()
                        << ": " << eadd << " kJ/mol at " << er << "A separation." << endl;
                    #endif
                }
            }
        }
    }

    // Score the owned ion collection once, independently of the donor sphere.
    if(met && met->get_atom_count())
    {
        mtlmetric=nmetrics++;
        strcpy(metrics[mtlmetric],"Metals");
        compute_interall=true;
        float energy=ligand->get_intermol_binding(met,false,false,nullptr,protein).summed();
        compute_interall=false;
        lmkJmol[mtlmetric]=energy;
        lmstab[mtlmetric]=1;
        lis_mcr[mtlmetric]=true;
        lmba1n[mtlmetric]=lmba2n[mtlmetric]=nullptr;
        lmca1n[mtlmetric]=lmca2n[mtlmetric]=nullptr;
        btot+=energy;
        btots+=energy;
    }

    #if _dbg_pocket_DeltaG_solv
    cout << endl;
    #endif
    std::vector<Sphere> ligand_surface, protein_surface;
    for (i = 0; i < ligand->get_atom_count(); ++i)
    {
        Atom* atom = ligand->get_atom(i);
        if (atom && !atom->vanished && atom->vdW_radius > 0)
            ligand_surface.push_back(atom->get_sphere());
    }
    const Box bounds = pocket_occlusion_bounds(ligand_surface);
    const int first_resno = protein->get_start_resno();
    const int last_resno = protein->get_end_resno();
    std::vector<bool> occlusion_residues(std::max(0, last_resno - first_resno + 1));
    for (int resno = first_resno; resno <= last_resno; ++resno)
    {
        AminoAcid* residue = protein->get_residue(resno);
        if (!residue) continue;
        for (i = 0; i < residue->get_atom_count(); ++i)
        {
            Atom* atom = residue->get_atom(i);
            if (!atom || atom->vanished || atom->vdW_radius <= 0) continue;
            const Sphere sphere = atom->get_sphere();
            if (!intersects_pocket_occlusion_bounds(sphere, bounds)) continue;
            protein_surface.push_back(sphere);
            occlusion_residues[resno - first_resno] = true;
        }
    }
    const auto occlusion = measure_pocket_occlusion(ligand_surface, protein_surface);
    ligand_pocket_occlusion = occlusion.score;
    ligand_surface_exposed_fraction = occlusion.exposed_fraction;
    ligand_surface_packing = occlusion.packing;
    ligand_free_translation = occlusion.free_translation;
    ligand_pocket_wet_energy = ligand->solvent_free_energy(80, 0.316, false)
        * ligand_surface_exposed_fraction;

    char fmtbuff[256];      // OUT_PRECIS
    memset(fmtbuff, 0, 256*sizeof(char));
    for (l=0; l<ninterall; l++)
    {
        if (fabs(interall[l]) < 0.1) continue;
        if (!interall_a1[l] || !interall_a2[l]) continue;

        if (interall_a2[l]->residue)
        {
            if (mprot)
            {
                AminoAcid* aa = mprot->get_residue(interall_a2[l]->residue);
                if (aa) atomlvl += (std::string)(aa->get_name());
                else atomlvl += std::to_string(interall_a2[l]->residue);
            }
            else atomlvl += std::to_string(interall_a2[l]->residue);
        }
        else if (interall_a2[l]->mol) atomlvl += (std::string)(((Molecule*)interall_a2[l]->mol)->get_name());
        else atomlvl += (std::string)"(ligand)";
        atomlvl += (std::string)":" + (std::string)(interall_a2[l]->name);

        atomlvl += (std::string)"~";

        if (interall_a1[l]->residue)
        {
            if (mprot)
            {
                AminoAcid* aa = mprot->get_residue(interall_a1[l]->residue);
                if (aa) atomlvl += (std::string)(aa->get_name());
                else atomlvl += std::to_string(interall_a1[l]->residue);
            }
            else atomlvl += std::to_string(interall_a1[l]->residue);
        }
        else if (interall_a1[l]->mol) atomlvl += (std::string)(((Molecule*)interall_a1[l]->mol)->get_name());
        else atomlvl += (std::string)"(ligand)";
        atomlvl += (std::string)":" + (std::string)interall_a1[l]->name;
        atomlvl += (std::string)": ";
        sprintf(fmtbuff, "%.3f", interall[l] * energy_mult);
        atomlvl += (std::string)fmtbuff;
        atomlvl += (std::string)" " + ((interall[l]<0) ? to_string(interall_t[l]) : "clash");
        atomlvl += (std::string)"\n";
        fmtbuff[0] = 0;
    }

    #if include_mcr_in_dock_energy
    if (mtlmetric>=0)
    {
        // lmkJmol[mtlmetric] += mcoord_charge_repulsion;
        btot += mcoord_charge_repulsion;
        btots += mcoord_charge_repulsion;
    }
    // cout << btot << endl;
    #endif

    #if _peratom_audit
    cout << endl << "Interatomic Audit:" << endl;
    cout << "Total energy: " << btot << endl;
    int ian = interaudit.size(), iai;
    for (iai=0; iai<ian; iai++) cout << interaudit[iai] << endl;
    cout << endl << endl;
    interauditing = false;
    #endif

    btot += ligand_waters_energy;
    btots += ligand_waters_energy;
    if (btot < -100*ligand->get_atom_count()) btot = btots = 0;

    kJmol        = btots;
    kJmol_raw     = btot;
    ikJmol         = 0;
    polsat          = pstot;
    metric           = new char*[nmetrics+4];
    this->mkJmol      = new float[nmetrics];
    this->mstab        = new float[nmetrics];
    this->imkJmol       = new float[nmetrics];
    #if compute_vdw_repulsion
    this->mvdWrepl        = new float[metcount];
    this->imvdWrepl        = new float[metcount];
    #endif
    this->mb_atom1_name      = new const char*[nmetrics];
    this->mb_atom2_name       = new const char*[nmetrics];
    this->mc_atom1_name        = new const char*[nmetrics];
    this->mc_atom2_name         = new const char*[nmetrics];
    this->is_mcr = new bool[nmetrics];
    #if compute_missed_connections
    this->missed_connections = new float[nmetrics];
    #endif
    ligand_self = fmax(0, ligand->get_intermol_binding(ligand).summed() - ligand->get_base_clashes()
    #if include_eclipses
        + ligand->total_eclipses()
    #endif
                      );
    // cout << "Ligand base clashes " << ligand->get_base_clashes() << endl << "Ligand self " << ligand_self << endl << endl;
    A100 = protein->A100();
    if (mbbr) estimated_TDeltaS = mbbr->estimate_DeltaS() * temperature;
    // kJmol += ligand_self;
    #if _dbg_internal_energy
    cout << "Ligand internal = " << ligand_self << endl;
    #endif
    protclash = protein->get_rel_int_clashes();

    int itn;
    for (itn=0; itn<_INTER_TYPES_LIMIT; itn++)
    {
        i = itn;
        bytype[i] = total_binding_by_type[i];
        ibytype[i] = init_total_binding_by_type[i];
        ikJmol += init_total_binding_by_type[i];
        kJmol += fin_total_binding_by_type[i];
        kJmol_raw += fin_total_binding_by_type[i];
        // cout << drcount << "|" << i << " ";
    }

    // Populate the array.
    for (i=0; i<nmetrics; i++)
    {
        metric[i] = new char[max(8,(int)strlen(metrics[i])+4)];
        strcpy(metric[i], metrics[i]);
        mkJmol[i] = lmkJmol[i];
        mstab[i] = lmstab[i];
        imkJmol[i] = limkJmol[i];
        #if compute_vdw_repulsion
        mvdWrepl[i] = lmvdWrepl[i];
        imvdWrepl[i] = limvdWrepl[i];
        #endif
        is_mcr[i] = lis_mcr[i];
        mb_atom1_name[i] = lmba1n[i];
        mb_atom2_name[i] = lmba2n[i];
        mc_atom1_name[i] = lmca1n[i];
        mc_atom2_name[i] = lmca2n[i];
        #if compute_missed_connections
        missed_connections[i] = lmc[i];
        #endif
        // cout << "*" << metric[i] << ": " << mkJmol[i] << endl;
    }

    // Terminate with an empty string and a null pointer.
    metric[i] = new char[2];
    metric[i][0] = 0;
    metric[i+1] = 0;

    std::ostringstream lpdbdat;

    // Prepare a partial PDB of the ligand atoms and all involved residue sidechains.
    n = ligand->get_atom_count();
    int offset = n;
    int last_serial=9000+n;
    std::vector<Atom*> printed_metals;
    for (l=0; l<n; l++)
    {
        Atom* a = ligand->get_atom(l);
        if (!a) continue;
        a->residue = pose;
        a->stream_pdb_line(lpdbdat, 9000+l, true);
    }

    #if compute_lsrb
    for (l=0; l<nlsrb_points; l++)
    {
        if (lsrb_points[l].weight > 0.01)
            lpdbdat << "REMARK 503 " << lsrb_points[l].x << " " << lsrb_points[l].y << " " << lsrb_points[l].z << " " << lsrb_points[l].weight << endl;
    }
    #endif

    if (waters)
    {
        for (k=0; waters[k]; k++)
        {
            for (l=0; l<3; l++)
            {
                Atom* a = waters[k]->get_atom(l);
                if (!a) continue;
                a->residue = pose;
                a->stream_pdb_line(lpdbdat, 9000+offset+l+3*k, true);
                last_serial=std::max(last_serial,9000+offset+l+3*k);
            }
        }
    }

    int resno;
    for (resno = first_resno; resno <= last_resno; resno++)
    {
        AminoAcid* laa = protein->get_residue(resno);
        if (!laa) continue;
        if (ligand->glued_to_mol() == laa) laa->been_flexed = true;
        if (!occlusion_residues[resno - first_resno] && !laa->been_flexed && !laa->coordmtl && !laa->is_ic_res)
        {
            if (laa->distance_to(ligand) > 5) continue;
            for (k=0; reaches_spheroid[k]; k++)
            {
                if (!protein->aa_ptr_in_range(reaches_spheroid[k])) continue;
                if (reaches_spheroid[k] == laa) goto _afterall;
            }
            continue;
        }
        _afterall:
        n = laa->get_atom_count();
        for (l=0; l<n; l++)
        {
            Atom* a = laa->get_atom(l);
            if (a->mol == laa) a->residue = laa->get_residue_no();
            a->stream_pdb_line(lpdbdat,laa->atno_offset+l);
            last_serial=std::max(last_serial,laa->atno_offset+l);
        }

        if(laa->coordmtl && std::find(printed_metals.begin(),printed_metals.end(),laa->coordmtl)==printed_metals.end())
            printed_metals.push_back(laa->coordmtl);
    }
    for(int i=0;i<protein->get_metals_count();++i)
    {
        Atom* metal=protein->get_metal(i);
        if(std::find(printed_metals.begin(),printed_metals.end(),metal)==printed_metals.end())printed_metals.push_back(metal);
    }
    for(Atom* metal:printed_metals)metal->stream_pdb_line(lpdbdat,++last_serial,true);

    this->pdbdat = lpdbdat.str();

    capture_coordinates(protein, ligand, waters);

    for (i=0; i<end1; i++) stst << final_binding[i] << endl;
}

bool DockResult::clashes_with(DockResult *o)
{
    Molecule lig1(*mlig), ligA(*mlig);
    ligpos.restore_state(&lig1);
    o->ligpos.restore_state(&ligA);
    float clash = lig1.get_intermol_clashes(&ligA);
    if (clash > clash_limit_per_aa) return true;
    return false;
}

DockResult DockResult::merge(DockResult *other)
{
    // Have to identify residues by which copy of the ligand they're more interactive with,
    // and then position the residues according to the proper starting object.
    //
    // Drat.
    //
    // This is going to be much more involved than it seemed at first.
    //
    return DockResult();
}

float DockResult::total_pose_enthalpy()
{
    return kJmol
        + ligand_pocket_wet_energy-ligand_solvation_energy
        + pocket_bound_hydration_energy-pocket_apo_hydration_energy
        + ligand_h2o_displacement_energy
        + pocket_ic_DeltaG_solvation
        - ic_disruption_energy;
}

void DockResult::entropy(DockResult* dr, int rows, int cols)
{
    if (!dr || rows <= 0 || cols <= 0) return;
    std::vector<double> errors(rows);
    std::vector<double> weights(rows);
    std::vector<bool> valid(rows);
    for (int x=0; x<cols; x++)
    {
        double max_error = 0, total_weight = 0;
        int populated = 0;
        for (int y=0; y<rows; y++)
        {
            DockResult& result = dr[y*cols+x];
            result.estimated_TDeltaS = 0;
            double enthalpy = result.total_pose_enthalpy();
            valid[y] = result.ligpos.has_data() && !result.disqualified && std::isfinite(enthalpy);
            weights[y] = valid[y] ? std::abs(enthalpy) : 0;
            total_weight += weights[y];
            if (valid[y]) populated++;
            errors[y] = 0;
        }
        if (!populated) continue;
        for (int y=0; y<rows; y++)
        {
            if (!valid[y]) continue;
            double closest = std::numeric_limits<double>::infinity();
            for (int i=0; i<rows; i++)
            {
                if (i == y || !valid[i]) continue;
                double error = dr[y*cols+x].ligpos.position_error(&dr[i*cols+x].ligpos);
                if (error > 0 && std::isfinite(error)) closest = std::min(closest, error);
            }
            if (std::isfinite(closest)) errors[y] = closest;
            max_error = std::max(max_error, errors[y]);
        }
        double states = 0;
        if (max_error > 0)
            for (double error : errors) states += error / max_error;
        double delta_s = -kB_kJmol * std::lgamma(std::max(1.0, states));
        for (int y=0; y<rows; y++)
        {
            if (!valid[y]) continue;
            double share = total_weight > 0 ? weights[y] / total_weight : 1.0 / populated;
            double value = delta_s * temperature * share;
            if (std::isfinite(value)) dr[y*cols+x].estimated_TDeltaS = value;
        }
    }
}

std::ostream& operator<<(std::ostream& output, const DockResult& dr)
{
    int i, l;

    if (dr.isomer.length())
    {
        output << "Isomer: " << dr.isomer << endl << endl;
    }

    if (dr.mprot && dr.mprot->_mcoords[0].mtl)
    {
        for (l=0; l<_MAX_MCOORDS && dr.mprot->_mcoords[l].mtl; l++)
        {
            int mchg = dr.mprot->_mcoords[l].mtl->get_charge();
            output << "Metal coordination: "
                << dr.mprot->_mcoords[l].mtl->get_elem_sym()
                << (mchg > 0 ? "+" : "-")
                << fabs(mchg);
            for (i=0; dr.mprot->_mcoords[l].coordres[i].resno; i++)
            {
                AminoAcid *aa = dr.mprot->get_residue(dr.mprot->_mcoords[l].coordres[i].resno);
                if (aa)
                {
                    output << " " << aa->get_name();
                }
            }
            output << endl;
        }
    }

    if (dr.mbbr)
    {
        output << "Best-binding targets:" << endl;
        output << *(dr.mbbr) << endl << endl;
    }

    if (dr.out_per_res_e || dr.out_per_btyp_e)
    {
        output << "# Binding energies:" << endl;
    }

    if (dr.out_per_res_e)
    {
        output << "BENERG:" << endl;
        if (kcal) output << "# (kcal/mol)" << endl;
        else output << "# (kJ/mol)" << endl;
        for (	l=0;

                dr.mkJmol
                && dr.metric
                && dr.metric[l]
                && dr.metric[l][0]
                ;

                l++
            )
        {
            if (!dr.is_mcr[l] && fabs(dr.mkJmol[l]) < dr.out_itemized_e_cutoff) continue;

            if (dr.do_output_colors) colorize(dr.mkJmol[l]);
            output.precision(OUT_PRECIS);
            output << dr.metric[l] << ": " << dr.mkJmol[l]*dr.energy_mult << " {" << dr.mstab[l] << "}";
            if (dr.display_binding_atoms) output << " |";
            if (dr.display_binding_atoms) output << " " << (dr.mb_atom1_name[l] ? dr.mb_atom1_name[l] : "-");
            if (dr.display_binding_atoms) output << " " << (dr.mb_atom2_name[l] ? dr.mb_atom2_name[l] : "-");
            if (dr.display_clash_atoms) output << " |";
            if (dr.display_clash_atoms) output << " " << (dr.mc_atom1_name[l] ? dr.mc_atom1_name[l] : "-");
            if (dr.display_clash_atoms && dr.mc_atom1_name[l] && dr.mc_atom2_name[l]) output << " clash";
            if (dr.display_clash_atoms) output << " " << (dr.mc_atom2_name[l] ? dr.mc_atom2_name[l] : "-");
            output << endl;
            if (dr.do_output_colors) colorless();
        }
        output << endl;
        // output << "Worst energy: " << dr.worst_energy << endl;
    }

    if (dr.out_per_btyp_e) for (l=0; l<_INTER_TYPES_LIMIT; l++)
    {
        if (fabs(dr.bytype[l]) < dr.out_itemized_e_cutoff) continue;

        char lbtyp[64];
        switch (l+covalent)
        {
            case covalent:
                continue; /*strcpy(lbtyp, "Total covalent: ");		break;*/
            case ionic:
                strcpy(lbtyp, "Total ionic: ");
                break;
            case hbond:
                strcpy(lbtyp, "Total H-bond: ");
                break;
            case pi:
                strcpy(lbtyp, "Total pi stack: ");
                break;
            case polarpi:
                strcpy(lbtyp, "Total polar-pi and cation-pi: ");
                break;
            case mcoord:
                strcpy(lbtyp, "Total metal coordination: ");
                break;
            case vdW:
                strcpy(lbtyp, "Total van der Waals: ");
                break;
            default:
                goto _btyp_unassigned;
        }

        if (dr.do_output_colors) colorize(dr.bytype[l]);
        output.precision(OUT_PRECIS);
        output << lbtyp << dr.bytype[l]*dr.energy_mult << endl;
        if (dr.do_output_colors) colorless();
    }
    output << endl;

_btyp_unassigned:

    output << "# Atom-level energy units: " << (kcal ? "kcal/mol" : "kJ/mol") << endl;
    output << "Atom-level interactions:" << endl;
    output << dr.atomlvl;
    output << endl;

    // output << "Ligand volume: " << dr.ligvol << endl;
    if (dr.ligand_waters_energy) output << "Pocket ligand-water energy: " << dr.ligand_waters_energy << endl;
    if (dr.do_output_colors) colorize(dr.kJmol);
    output.precision(OUT_PRECIS);
    output << "Total: " << dr.kJmol*dr.energy_mult << endl;
    if (dr.do_output_colors) colorless();
    if (dr.do_output_colors) colorize(dr.kJmol_raw);
    output << "Total ignoring stability: " << dr.kJmol_raw*dr.energy_mult << endl;
    if (dr.do_output_colors) colorless();
    output << "Ligand pocket occlusion: " << dr.ligand_pocket_occlusion << endl;
    output << "Ligand surface exposed fraction: " << dr.ligand_surface_exposed_fraction << endl;
    output << "Ligand surface packing: " << dr.ligand_surface_packing << endl;
    output << "Ligand free translation: " << dr.ligand_free_translation << " A" << endl;
    output << "Ligand solvation energy: " << dr.ligand_solvation_energy*dr.energy_mult << endl;
    output << "Ligand pocket solvation energy: " << dr.ligand_pocket_wet_energy*dr.energy_mult << endl;
    output << "Pocket hydration energy: " << dr.pocket_apo_hydration_energy*dr.energy_mult << endl;
    output << "Pocket bound hydration energy: " << dr.pocket_bound_hydration_energy*dr.energy_mult << endl;
    output << "Estimated water displacement energy: " << dr.ligand_h2o_displacement_energy*dr.energy_mult << endl;
    output << "Solvation energy stabilizing internal contacts: " << dr.pocket_ic_DeltaG_solvation*dr.energy_mult << endl;
    output << "Internal contact disruption: " << dr.ic_disruption_energy*dr.energy_mult << endl;
    if (isfinite(dr.cavity_filling)) output << "Cavity filling: " << dr.cavity_filling << endl;
    #if compute_lsrb
    output << "Ligand surface receptor binding: " << dr.ligand_surface_receptor_binding << endl;
    #endif
    if (dr.mcoord_charge_repulsion) output << "Metal-coordinated charge repulsion: " << dr.mcoord_charge_repulsion * dr.energy_mult << endl;
    if (dr.stay_close_ligand)
    {
        float r = dr.stay_close_protein->distance_to(dr.stay_close_ligand);
        const char* maintained = (r < 0.5*_INTERA_R_CUTOFF) ? "Maintained " : "Failed to maintain ";
        output << maintained << dr.stay_close_ligand->name;
        Atom* heavy = nullptr;
        if (dr.stay_close_ligand->Z == 1 && dr.stay_close_ligand->get_bonded_heavy_atoms_count()) heavy = dr.stay_close_ligand->get_bond_by_idx(0)->atom2;
        if (heavy) output << " (" << heavy->name << ")"; 
        output << " ~ "
            << dr.stay_close_protein->aa3let << dr.stay_close_protein->residue << ":" << dr.stay_close_protein->name
            << " at " << r << " A." << endl;
        if (dr.stay_close2_ligand)
        {
            r = dr.stay_close2_protein->distance_to(dr.stay_close2_ligand);
            maintained = (r < 0.5*_INTERA_R_CUTOFF) ? "Maintained " : "Failed to maintain ";
            output << maintained << dr.stay_close2_ligand->name;
            Atom* heavy = nullptr;
            if (dr.stay_close2_ligand->Z == 1 && dr.stay_close2_ligand->get_bonded_heavy_atoms_count()) heavy = dr.stay_close2_ligand->get_bond_by_idx(0)->atom2;
            if (heavy) output << " (" << heavy->name << ")"; 
            output << " ~ "
                << dr.stay_close2_protein->aa3let << dr.stay_close2_protein->residue << ":" << dr.stay_close2_protein->name
                << " at " << r << " A." << endl;
        }
    }

    output.precision(OUT_PRECIS);
    output << "Worst atom clash: " << dr.worst_energy*dr.energy_mult << endl;

    if (dr.out_lig_int_e) output << "Ligand internal energy: " << dr.ligand_self*dr.energy_mult << endl;

    #if 0
    // this feature isn't working yet.
    if (dr.interpot)
    {
        output << "Potential enthalpy: " << dr.interpot << endl;
    }
    #endif

    if (dr.estimated_TDeltaS)
    {
        output << "Estimated T_Delta_S: " << dr.estimated_TDeltaS << endl;
    }

    output << endl;

    if (dr.contact_population_report.size()) output << dr.contact_population_report << endl;
    if (dr.miscdata.size())
    {
        output << dr.miscdata << endl;
    }
    output << "A100 score: " << dr.A100 << endl;
    output << endl;

    if (dr.out_lig_pol_sat)
    {
        output << "Ligand polar satisfaction: " << dr.polsat << endl;
        output << endl;
    }

    if (dr.out_prox) output << "Proximity: " << dr.proximity << endl << endl;

    if (dr.out_pro_clash) output << "Protein clashes: " << dr.protclash << endl << endl;

    #if compute_missed_connections
    if (dr.out_mc)
    {
        output << "# Missed Connections" << endl << "MC:" << endl;
        output << endl;
        
        for (	l=0;

                dr.metric
                && dr.metric[l]
                && dr.metric[l][0];

                l++
            )
        {
            if (fabs(dr.missed_connections[l]) < dr.out_itemized_e_cutoff) continue;
            output.precision(OUT_PRECIS);
            if (dr.metric[l]) output << dr.metric[l] << ": " << dr.missed_connections[l]*dr.energy_mult << endl;
        }
        output << endl;
    }
    #endif

    #if compute_vdw_repulsion
    if (dr.out_vdw_repuls)
    {
        output << "# van der Waals repulsion" << endl << "vdWRPL:" << endl;
        output << endl;
        
        for (	l=0;

                dr.metric
                && dr.metric[l]
                && dr.metric[l][0];

                l++
            )
        {
            if (fabs(dr.mvdWrepl[l]) < dr.out_itemized_e_cutoff) continue;
            output.precision(OUT_PRECIS);
            if (dr.metric[l]) output << dr.metric[l] << ": " << dr.mvdWrepl[l]*dr.energy_mult << endl;
        }
        output << endl;
    }
    #endif

    if (dr.disqualified)
    {
        if (dr.disqualify_reason.length()) output << "Disqualified because: " << dr.disqualify_reason << endl;
        else output << "Disqualified for reasons." << endl;
    }

    if (dr.include_pdb_data)
    {
        if (!dr.pdbdat.length())
        {
            output << "WARNING: Missing PDB data." << endl;
        }
        else
        {
            output << "# PDB Data" << endl << "PDBDAT:" << endl;

            output << dr.pdbdat << endl;

            output << "TER" << endl << "END" << endl << endl << endl;
        }
    }

    return output;
}
