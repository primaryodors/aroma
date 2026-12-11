OBJ=obj
BIN=bin
OUT=out
SDF=sdf
TMP=tmp

DIRS=$(OBJ) $(BIN) $(OUT) $(SDF) $(TMP)
OBJS=$(OBJ)/misc.o $(OBJ)/point.o $(OBJ)/atom.o $(OBJ)/space.o $(OBJ)/intera.o $(OBJ)/molecule.o $(OBJ)/aminoacid.o \
	$(OBJ)/protein.o $(OBJ)/moiety.o $(OBJ)/conj.o $(OBJ)/progress.o $(OBJ)/dock_worker.o
DOBJ=$(OBJ)/dynamic.o $(OBJ)/reshape.o $(OBJ)/scoring.o $(OBJ)/search.o $(OBJ)/cavity.o $(OBJ)/soft.o $(OBJ)/appear.o $(OBJ)/pocket_occlusion.o
TSTS=test/point_test test/atom_test test/molecule_test test/pi_stack_test test/mol_assem_test test/aniso_test test/amino_test \
	  test/protein_test test/backbone_test test/bond_rotation_test test/moiety_test test/ameliorate_test \
	  test/flexion_test test/histidine_test test/ring_test test/eclipsing_test test/mcoord_test test/vdw_vertex_test \
	  test/ageo_test test/chirality_test test/bb_test test/solvent_test test/multimer_test test/inte_test \
	  test/conj_test test/probability_test test/schiff_test test/moves_with_test test/occlusion_test test/flexibility_test
REGRESSION_TESTS=test/spatial_test test/pose_state_test test/allocation_test test/result_state_test test/metal_scoring_test test/ring_geometry_test \
    test/numeric_test test/clash_selection_test test/entropy_test test/pocket_search_test test/smiles_input_test test/cavity_residue_test test/soft_scoring_test test/protonation_test test/disulfide_test test/atom_target_test test/soft_disulfide_test test/target_rotation_test test/primary_target_test test/soft_covalent_test test/repack_state_test test/cavity_intersection_test test/cavity_storage_test test/space_containment_test test/space_atom_test test/space_bounds_test test/cavity_coverage_test test/pose_contact_test
TSTS+=$(REGRESSION_TESTS)
REGRESSION_TESTS+=test/planar_refinement_test test/binding_site_test
REGRESSION_TESTS+=test/internal_scoring_test
REGRESSION_TESTS+=test/shielding_test
REGRESSION_TESTS+=test/hydrogen_optimization_test
REGRESSION_TESTS+=test/hbond_refinement_test
REGRESSION_TESTS+=test/thiol_target_test
REGRESSION_TESTS+=test/contact_population_test
REGRESSION_TESTS+=test/callback_scoring_test
REGRESSION_TESTS+=test/residue_grid_test
REGRESSION_TESTS+=test/receptor_shielding_test
REGRESSION_TESTS+=test/config_text_test
REGRESSION_TESTS+=test/failure_reporting_test
REGRESSION_TESTS+=test/sdf_roundtrip_test test/amino_cache_test
REGRESSION_TESTS+=test/anchored_conformer_test

APPS=$(BIN)/aromadock $(BIN)/phew $(BIN)/ic $(BIN)/qc $(BIN)/protseq $(BIN)/molsurf $(BIN)/olfactophore \
	 $(BIN)/scorpion $(BIN)/ramachandran $(BIN)/ringflip $(BIN)/cavity_search $(BIN)/cavity_fit $(BIN)/molfix $(BIN)/poslig $(BIN)/reec
all: $(DIRS) \
	 $(OBJS) \
	 $(DOBJ) \
	 $(APPS)
code: $(DIRS) $(OBJS) $(DOBJ) $(TSTS) $(APPS)
apps: $(APPS)
tests: $(TSTS) $(BIN)/ringflip
aromadock: $(DIRS) $(OBJS) $(DOBJ) $(BIN)/aromadock
phew: $(DIRS) $(OBJS) $(DOBJ) $(BIN)/phew
ic: $(DIRS) $(OBJS) $(DOBJ) $(BIN)/ic

CPL=g++

# Common flags for all modes
CFLAGS=-O3 -flto=auto -fopenmp -Wwrite-strings -fextended-identifiers -std=c++14 -march=native

# Debug CFLAGS - allows gdb, valgrind
# CFLAGS+=-g

# Development CFLAGS for tracking down memory problems
# CFLAGS+=-fsanitize=address -fsanitize=undefined -Wall -Wextra

# For gprof
# example command line:
# gprof bin/aromadock gmon.out > aromadock.output
# CFLAGS+=-g -pg

# For code coverage instrumentation, switch to these CFLAGS (slower performance):
# CFLAGS+=-g -fprofile-arcs -ftest-coverage


clean:
	rm -f $(OBJ)/*.o $(BIN)/*

$(OBJ):
	if [ ! -f $(OBJ) ]; then mkdir -p $(OBJ); fi

$(BIN):
	if [ ! -f $(BIN) ]; then mkdir -p $(BIN); fi

$(OUT):
	if [ ! -f $(OUT) ]; then mkdir -p $(OUT); fi

$(SDF):
	if [ ! -f $(SDF) ]; then mkdir -p $(SDF); fi

$(TMP):
	if [ ! -f $(TMP) ]; then mkdir -p $(TMP); fi


# Classes

$(OBJS): | $(OBJ)

$(OBJ)/misc.o: src/classes/misc.h src/classes/misc.cpp src/classes/constants.h makefile
	$(CPL) -c src/classes/misc.cpp -o $(OBJ)/misc.o $(CFLAGS)

$(OBJ)/point.o: src/classes/point.h src/classes/point.cpp $(OBJ)/misc.o src/classes/constants.h makefile
	$(CPL) -c src/classes/point.cpp -o $(OBJ)/point.o $(CFLAGS)

$(OBJ)/atom.o: src/classes/atom.h src/classes/atom.cpp $(OBJ)/point.o makefile
	$(CPL) -c src/classes/atom.cpp -o $(OBJ)/atom.o $(CFLAGS)

$(OBJ)/space.o: src/classes/space.h src/classes/space.cpp $(OBJ)/atom.o makefile
	$(CPL) -c src/classes/space.cpp -o $(OBJ)/space.o $(CFLAGS)

$(OBJ)/conj.o: src/classes/conj.h src/classes/conj.cpp $(OBJ)/atom.o makefile
	$(CPL) -c src/classes/conj.cpp -o $(OBJ)/conj.o $(CFLAGS)

$(OBJ)/intera.o: src/classes/intera.h src/classes/intera.cpp $(OBJ)/conj.o makefile
	$(CPL) -c src/classes/intera.cpp -o $(OBJ)/intera.o $(CFLAGS)

$(OBJ)/dock_worker.o: src/classes/dock_worker.cpp src/classes/dock_worker.h src/classes/constants.h makefile
	$(CPL) -c src/classes/dock_worker.cpp -o $(OBJ)/dock_worker.o $(CFLAGS)

$(OBJ)/molecule.o: src/classes/molecule.h src/classes/molecule.cpp src/classes/dock_worker.h $(OBJ)/intera.o makefile
	$(CPL) -c src/classes/molecule.cpp -o $(OBJ)/molecule.o $(CFLAGS)

$(OBJ)/aminoacid.o: src/classes/aminoacid.h src/classes/aminoacid.cpp $(OBJ)/molecule.o makefile
	$(CPL) -c src/classes/aminoacid.cpp -o $(OBJ)/aminoacid.o $(CFLAGS)

$(OBJ)/protein.o: src/classes/protein.h src/classes/protein.cpp $(OBJ)/aminoacid.o makefile
	$(CPL) -c src/classes/protein.cpp -o $(OBJ)/protein.o $(CFLAGS)

$(OBJ)/reshape.o: src/classes/reshape.h src/classes/reshape.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/reshape.cpp -o $(OBJ)/reshape.o $(CFLAGS)

$(OBJ)/search.o: src/classes/search.h src/classes/search.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/search.cpp -o $(OBJ)/search.o $(CFLAGS)

$(OBJ)/cavity.o: src/classes/cavity.h src/classes/cavity.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/cavity.cpp -o $(OBJ)/cavity.o $(CFLAGS)

$(OBJ)/soft.o: src/classes/soft.h src/classes/soft.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/soft.cpp -o $(OBJ)/soft.o $(CFLAGS)

$(OBJ)/appear.o: src/classes/appear.h src/classes/appear.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/appear.cpp -o $(OBJ)/appear.o $(CFLAGS)

$(OBJ)/dynamic.o: src/classes/dynamic.h src/classes/dynamic.cpp $(OBJ)/protein.o makefile
	$(CPL) -c src/classes/dynamic.cpp -o $(OBJ)/dynamic.o $(CFLAGS)

$(OBJ)/moiety.o: src/classes/moiety.h src/classes/moiety.cpp $(OBJ)/molecule.o makefile
	$(CPL) -c src/classes/moiety.cpp -o $(OBJ)/moiety.o $(CFLAGS)

$(OBJ)/scoring.o: src/classes/scoring.h src/classes/scoring.cpp src/classes/pocket_occlusion.h $(OBJ)/search.o makefile
	$(CPL) -c src/classes/scoring.cpp -o $(OBJ)/scoring.o $(CFLAGS)

$(OBJ)/pocket_occlusion.o: src/classes/pocket_occlusion.cpp src/classes/pocket_occlusion.h $(OBJ)/point.o makefile
	$(CPL) -c src/classes/pocket_occlusion.cpp -o $@ $(CFLAGS)

$(OBJ)/progress.o: src/classes/progress.h src/classes/progress.cpp $(OBJ)/misc.o makefile
	$(CPL) -c src/classes/progress.cpp -o $(OBJ)/progress.o $(CFLAGS)


# Tests

test/point_test: src/test/point_test.cpp $(OBJ)/point.o
	$(CPL) src/test/point_test.cpp $(OBJ)/point.o $(OBJ)/misc.o -o test/point_test $(CFLAGS)

test/atom_test: src/test/atom_test.cpp $(OBJ)/point.o $(OBJ)/atom.o
	$(CPL) src/test/atom_test.cpp $(OBJ)/misc.o $(OBJ)/atom.o $(OBJ)/point.o -o test/atom_test $(CFLAGS)

test/molecule_test: src/test/molecule_test.cpp $(OBJS)
	$(CPL) src/test/molecule_test.cpp $(OBJS) -o test/molecule_test $(CFLAGS)

test/ring_test: src/test/ring_test.cpp $(OBJS)
	$(CPL) src/test/ring_test.cpp $(OBJS) -o test/ring_test $(CFLAGS)

test/pi_stack_test: src/test/pi_stack_test.cpp $(OBJS)
	$(CPL) src/test/pi_stack_test.cpp $(OBJS) -o test/pi_stack_test $(CFLAGS)

test/aniso_test: src/test/aniso_test.cpp $(OBJS)
	$(CPL) src/test/aniso_test.cpp $(OBJS) -o test/aniso_test $(CFLAGS)

test/inte_test: src/test/inte_test.cpp $(OBJS)
	$(CPL) src/test/inte_test.cpp $(OBJS) -o test/inte_test $(CFLAGS)

test/conj_test: src/test/conj_test.cpp $(OBJS)
	$(CPL) src/test/conj_test.cpp $(OBJS) -o test/conj_test $(CFLAGS)

test/moiety_test: src/test/moiety_test.cpp $(OBJS)
	$(CPL) src/test/moiety_test.cpp $(OBJS) -o test/moiety_test $(CFLAGS)

test/ameliorate_test: src/test/ameliorate_test.cpp $(OBJS)
	$(CPL) src/test/ameliorate_test.cpp $(OBJS) -o test/ameliorate_test $(CFLAGS)

test/mol_assem_test: src/test/mol_assem_test.cpp $(OBJS)
	$(CPL) src/test/mol_assem_test.cpp $(OBJS) -o test/mol_assem_test $(CFLAGS)

test/eclipsing_test: src/test/eclipsing_test.cpp $(OBJS)
	$(CPL) src/test/eclipsing_test.cpp $(OBJS) -o test/eclipsing_test $(CFLAGS)

test/amino_test: src/test/amino_test.cpp $(OBJS) $(OBJ)/aminoacid.o
	$(CPL) src/test/amino_test.cpp $(OBJS) -o test/amino_test $(CFLAGS)

test/protein_test: src/test/protein_test.cpp $(OBJS) $(OBJ)/aminoacid.o $(OBJ)/protein.o
	$(CPL) src/test/protein_test.cpp $(OBJS) -o test/protein_test $(CFLAGS)

test/ageo_test: src/test/ageo_test.cpp $(OBJS) $(OBJ)/aminoacid.o $(OBJ)/protein.o
	$(CPL) src/test/ageo_test.cpp $(OBJS) -o test/ageo_test $(CFLAGS)

test/chirality_test: src/test/chirality_test.cpp $(OBJS)
	$(CPL) src/test/chirality_test.cpp $(OBJS) -o test/chirality_test $(CFLAGS)

test/backbone_test: src/test/backbone_test.cpp $(OBJS) $(OBJ)/aminoacid.o $(OBJ)/protein.o
	$(CPL) src/test/backbone_test.cpp $(OBJS) -o test/backbone_test $(CFLAGS)

test/bond_rotation_test: src/test/bond_rotation_test.cpp $(OBJS) $(OBJ)/molecule.o
	$(CPL) src/test/bond_rotation_test.cpp $(OBJS) -o test/bond_rotation_test $(CFLAGS)

test/flexion_test: src/test/flexion_test.cpp $(OBJS)
	$(CPL) src/test/flexion_test.cpp $(OBJS) -o test/flexion_test $(CFLAGS)

test/flexibility_test: src/test/flexibility_test.cpp $(OBJS)
	$(CPL) src/test/flexibility_test.cpp $(OBJS) -o test/flexibility_test $(CFLAGS)

test/histidine_test: src/test/histidine_test.cpp $(OBJS)
	$(CPL) src/test/histidine_test.cpp $(OBJS) -o test/histidine_test $(CFLAGS)

test/bb_test: src/test/bb_test.cpp $(OBJS) $(DOBJ)
	$(CPL) src/test/bb_test.cpp $(OBJS) $(DOBJ) -o test/bb_test $(CFLAGS)

test/solvent_test: src/test/solvent_test.cpp $(OBJS)
	$(CPL) src/test/solvent_test.cpp $(OBJS) -o test/solvent_test $(CFLAGS)

test/multimer_test: src/test/multimer_test.cpp $(OBJS)
	$(CPL) src/test/multimer_test.cpp $(OBJS) -o test/multimer_test $(CFLAGS)

test/mcoord_test: src/test/mcoord_test.cpp $(OBJS)
	$(CPL) src/test/mcoord_test.cpp $(OBJS) -o test/mcoord_test $(CFLAGS)

test/vdw_vertex_test: src/test/vdw_vertex_test.cpp $(OBJS)
	$(CPL) src/test/vdw_vertex_test.cpp $(OBJS) -o test/vdw_vertex_test $(CFLAGS)

test/eclipse: src/test/eclipse.cpp $(OBJS) $(DOBJ)
	$(CPL) src/test/eclipse.cpp $(OBJS) -o test/eclipse $(CFLAGS)

test/probability_test: src/test/probability_test.cpp $(OBJS) $(DOBJ)
	$(CPL) src/test/probability_test.cpp $(OBJS) -o test/probability_test $(CFLAGS)

test/schiff_test: src/test/schiff_test.cpp $(OBJS)
	$(CPL) src/test/schiff_test.cpp $(OBJS) -o test/schiff_test $(CFLAGS)

test/moves_with_test: src/test/moves_with_test.cpp $(OBJS)
	$(CPL) src/test/moves_with_test.cpp $(OBJS) -o test/moves_with_test $(CFLAGS)

test/occlusion_test: src/test/occlusion_test.cpp $(OBJ)/pocket_occlusion.o $(OBJ)/atom.o $(OBJ)/point.o $(OBJ)/misc.o makefile
	$(CPL) $(filter-out makefile,$^) -o $@ $(CFLAGS)

$(REGRESSION_TESTS): test/%: src/test/%.cpp $(OBJS) $(DOBJ) makefile
	$(CPL) $< $(OBJS) $(DOBJ) -o $@ $(CFLAGS)

test/callback_scoring_test: src/aromadock.cpp src/classes/callback_scoring.h src/classes/configtext.h src/classes/failure_reporting.h

test/failure_reporting_test: src/classes/failure_reporting.h

$(OBJ)/protein.o: src/classes/residuegrid.h src/classes/spatialgrid.h

# Apps

$(BIN)/aromadock: src/aromadock.cpp src/classes/pose_contact.h src/classes/rotamer_repair.h src/classes/callback_scoring.h src/classes/configtext.h src/classes/failure_reporting.h src/classes/dock_worker.h $(OBJS) $(DOBJ)
	$(CPL) src/aromadock.cpp $(OBJS) $(DOBJ) -o $(BIN)/aromadock $(CFLAGS)

$(BIN)/phew: src/phew.cpp $(OBJS) $(DOBJ)
	$(CPL) src/phew.cpp $(OBJS) $(DOBJ) -o $(BIN)/phew $(CFLAGS)

$(BIN)/cavity_search: src/cavity_search.cpp $(OBJS) $(DOBJ)
	$(CPL) src/cavity_search.cpp $(OBJS) $(DOBJ) -o $(BIN)/cavity_search $(CFLAGS)

$(BIN)/cavity_fit: src/cavity_fit.cpp $(OBJS) $(DOBJ)
	$(CPL) src/cavity_fit.cpp $(OBJS) $(DOBJ) -o $(BIN)/cavity_fit $(CFLAGS)

$(BIN)/protseq: src/protseq.cpp $(OBJS) $(DOBJ)
	$(CPL) src/protseq.cpp $(OBJS) $(DOBJ) -o $(BIN)/protseq $(CFLAGS)

$(BIN)/ic: src/ic.cpp $(OBJS) $(DOBJ)
	$(CPL) src/ic.cpp $(OBJS) $(DOBJ) -o $(BIN)/ic $(CFLAGS)

$(BIN)/qc: src/qc.cpp $(OBJS) $(DOBJ)
	$(CPL) src/qc.cpp $(OBJS) $(DOBJ) -o $(BIN)/qc $(CFLAGS)

$(BIN)/scorpion: src/scorpion.cpp $(OBJS) $(DOBJ)
	$(CPL) src/scorpion.cpp $(OBJS) $(DOBJ) -o $(BIN)/scorpion $(CFLAGS)

$(BIN)/olfactophore: src/olfactophore.cpp $(OBJS) $(DOBJ)
	$(CPL) src/olfactophore.cpp $(OBJS) $(DOBJ) -o $(BIN)/olfactophore $(CFLAGS)

$(BIN)/ramachandran: src/ramachandran.cpp $(OBJS) $(DOBJ)
	$(CPL) src/ramachandran.cpp $(OBJS) $(DOBJ) -o $(BIN)/ramachandran $(CFLAGS)

$(BIN)/ringflip: src/ringflip.cpp $(OBJS)
	$(CPL) src/ringflip.cpp $(OBJS) -o $(BIN)/ringflip $(CFLAGS)

$(BIN)/molsurf: src/molsurf.cpp $(OBJS)
	$(CPL) src/molsurf.cpp $(OBJS) -o $(BIN)/molsurf $(CFLAGS)

$(BIN)/molfix: src/molfix.cpp $(OBJS)
	$(CPL) src/molfix.cpp $(OBJS) -o $(BIN)/molfix $(CFLAGS)

$(BIN)/poslig: src/poslig.cpp $(OBJS)
	$(CPL) src/poslig.cpp $(OBJS) -o $(BIN)/poslig $(CFLAGS)

test/pose_contact_test: src/classes/pose_contact.h

reec: $(BIN)/reec

$(BIN)/reec: src/reec.cpp $(OBJS) | $(BIN)
	$(CPL) src/reec.cpp $(OBJS) -o $(BIN)/reec $(CFLAGS)

test/bw_indel_test: src/test/bw_indel_test.cpp $(OBJS)
	$(CPL) src/test/bw_indel_test.cpp $(OBJS) -o $@ $(CFLAGS)

test/metal_fit_test: src/test/metal_fit_test.cpp $(OBJS)
	$(CPL) src/test/metal_fit_test.cpp $(OBJS) -o $@ $(CFLAGS)

test/reec_test: src/test/reec_test.cpp src/reec.cpp $(OBJS)
	$(CPL) src/test/reec_test.cpp $(OBJS) -o $@ $(CFLAGS)

$(BIN)/reec_steric_audit: src/test/reec_steric_audit.cpp src/reec.cpp $(OBJS)
	$(CPL) src/test/reec_steric_audit.cpp $(OBJS) -o $@ $(CFLAGS)

test/reec_backbone_sampling_test: src/test/reec_backbone_sampling_test.cpp src/reec.cpp $(OBJS)
	$(CPL) src/test/reec_backbone_sampling_test.cpp $(OBJS) -o $@ $(CFLAGS)

test/reec_cg_test: src/test/reec_cg_test.cpp src/reec.cpp $(OBJS)
	$(CPL) src/test/reec_cg_test.cpp $(OBJS) -o $@ $(CFLAGS)

test/schiff_repair_test: src/test/schiff_repair_test.cpp $(OBJS)
	$(CPL) src/test/schiff_repair_test.cpp $(OBJS) -o $@ $(CFLAGS)

check-reec: $(BIN)/reec $(BIN)/reec_steric_audit test/reec_test test/reec_backbone_sampling_test test/reec_cg_test test/schiff_repair_test $(BIN)/phew $(BIN)/ic
	./test/reec_test
	./test/reec_backbone_sampling_test
	./test/reec_cg_test
	python3 test/reec_cli_test.py
	python3 test/reec_backend_test.py
	python3 test/final_sterics_test.py
	python3 test/reec_workflow_baseline_test.py
	python3 test/dohm_recovery_test.py
	python3 test/fixfail_reshape_test.py
	python3 test/fixfail_retry_test.py
	python3 test/schiff_repair_test.py
	python3 test/reec_reports_test.py

.PHONY: check-metal
.PHONY: check-failure-reporting
.PHONY: check-ligand-preparation
.PHONY: check-workflows
.PHONY: check-docking-contacts
WORKFLOW_PY_TESTS=bw_numbering_test config_input_test cooling_test disulfides_test dock_launcher_test docklist_fallback_test dohm_recovery_test final_sterics_test fixfail_reshape_test fixfail_retry_test harness_test hm_workflow_test nofail_test odorant_cache_test odorant_identity_test odorant_process_test output_comparison_test preparation_test reec_backend_test reec_baseline_test reec_cli_test reec_refresh_test reec_reports_test reec_thermal_test reec_workflow_baseline_test run_config_test taar5_activity_test viewer_process_test workflow_audit_test
check-workflows: $(BIN)/aromadock $(BIN)/reec $(BIN)/reec_steric_audit $(BIN)/phew $(BIN)/ic $(BIN)/cavity_search $(BIN)/cavity_fit $(BIN)/poslig $(BIN)/ringflip test/moiety_test test/bw_indel_test test/sdf_roundtrip_test test/amino_cache_test test/smiles_input_test test/failure_reporting_test
	./test/bw_indel_test
	./test/sdf_roundtrip_test
	./test/amino_cache_test
	./test/smiles_input_test
	./test/failure_reporting_test
	PYTHONPATH=test:.:hm python3 -m unittest $(WORKFLOW_PY_TESTS)

check-docking-contacts: $(BIN)/aromadock $(BIN)/ic $(BIN)/cavity_search test/moiety_test
	python3 test/docking_contacts_test.py

check-ligand-preparation: $(BIN)/ringflip
	python3 -m unittest discover -s test -p 'odorant_cache_test.py'
	python3 -m unittest discover -s test -p 'dock_launcher_test.py'

check-failure-reporting: $(BIN)/aromadock test/failure_reporting_test
	./test/failure_reporting_test
	python3 -m unittest discover -s test -p 'nofail_test.py'
	python3 -m unittest discover -s test -p 'docklist_fallback_test.py'

check-metal: $(BIN)/aromadock $(BIN)/phew $(BIN)/ic $(BIN)/cavity_search test/metal_fit_test test/result_state_test test/metal_scoring_test
	./test/result_state_test
	python3 -m unittest discover -s test -p 'metal_coordination_test.py'
