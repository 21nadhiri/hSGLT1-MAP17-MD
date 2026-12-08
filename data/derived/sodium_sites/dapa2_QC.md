# dapa-hSGLT2-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 163740 |
| net charge (PSF) | +0.0000 e |
| segid HETA | 1 atoms, 1 residues |
| segid HETB | 54 atoms, 1 residues |
| segid IONS | 202 atoms, 202 residues |
| segid MEMB | 48106 atoms, 359 residues |
| segid PROA | 9031 atoms, 582 residues |
| segid PROB | 467 atoms, 29 residues |
| segid TIP3 | 105879 atoms, 35293 residues |
| water (TIP3) | 35293 molecules |
| lipids | POPC 359  (total 359) |
| bulk ions | CLA 107, SOD 95 |
| approx. [NaCl] | 168 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 replica1.log | seed 20241; steps None-50000000; finished True; warnings 466; errors 0 |
| r1 replica1a.log | seed 20241; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r1 replica1b.log | seed 20241; steps 150000000-250000000; finished True; warnings 466; errors 0 |
| r2 replica2a.log | seed 20242; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r2 replica2b.log | seed 20242; steps 150000000-181270000; finished False; warnings 466; errors 0 |
| r2 replica2c.log | seed 20242; steps 181265000-216040000; finished False; warnings 466; errors 0 |
| r2 replica2d.log | seed 20242; steps 181265000-215230000; finished True; warnings 466; errors 0 |
| r2 replica2e.log | seed 20242; steps 215230000-250000000; finished True; warnings 466; errors 0 |
| r3 replica3a.log | seed 20243; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r3 replica3b.log | seed 20243; steps 150000000-245910000; finished False; warnings 466; errors 0 |
| r3 replica3c.log | seed 20243; steps 245910000-250000000; finished True; warnings 466; errors 0 |
| cfg timestep | ['2.0'] |
| cfg rigidbonds | ['all'] |
| cfg nonbondedfreq | ['1'] |
| cfg fullelectfrequency | ['1'] |
| cfg cutoff | ['12.0'] |
| cfg switching | ['on'] |
| cfg switchdist | ['10.0'] |
| cfg vdwforceswitching | ['on'] |
| cfg pairlistdist | ['16.0'] |
| cfg pme | ['yes'] |
| cfg pmegridspacing | ['1.0'] |
| cfg pmeinterporder | ['6'] |
| cfg langevin | ['on'] |
| cfg langevindamping | ['1.0'] |
| cfg langevintemp | ['303.15'] |
| cfg langevinhydrogen | ['off'] |
| cfg langevinpiston | ['on'] |
| cfg langevinpistontarget | ['1.01325'] |
| cfg langevinpistonperiod | ['50.0'] |
| cfg langevinpistondecay | ['25.0'] |
| cfg langevinpistontemp | ['303.15'] |
| cfg usegrouppressure | ['yes'] |
| cfg useflexiblecell | ['yes'] |
| cfg useconstantratio | ['yes'] |
| cfg exclude | ['scaled1-4'] |
| cfg 1-4scaling | ['1.0'] |
| cfg wrapall | ['off'] |
| cfg wrapwater | ['off'] |
| cfg wrapnearest | ['off'] |
| cfg dcdfreq | ['50000'] |
| log software | ['NAMD 3.0.2 for Linux-x86_64-multicore-CUDA'] |
| log timestep | ['TIMESTEP               2'] |
| log cutoff | ['HYDROGEN GROUP CUTOFF  2.5'] |
| log switching | ['SWITCHING ACTIVE'] |
| log switchdist | ['SWITCHING ON           10'] |
| log vdw force switching | ['VDW FORCE SWITCHING ACTIVE'] |
| log pairlist | ['PAIRLIST DISTANCE      16'] |
| log PME | ['PARTICLE MESH EWALD (PME) ACTIVE'] |
| log rigid bonds | ['RIGID BONDS TO HYDROGEN : ALL'] |
| log rigid water | ['RIGID WATER USING SETTLE ALGORITHM'] |
| log thermostat | ['LANGEVIN DYNAMICS ACTIVE'] |
| log damping | ['LANGEVIN DAMPING COEFFICIENT IS 1 INVERSE PS'] |
| log barostat | ['LANGEVIN PISTON PRESSURE CONTROL ACTIVE'] |
| log target P | ['TARGET PRESSURE IS 1.01325 BAR'] |
| log piston period | ['OSCILLATION PERIOD IS 50 FS'] |
| log piston decay | ['DECAY TIME IS 25 FS'] |
| force-field files | par_all36m_prot.prm; par_all36_na.prm; par_all36_carb.prm; par_all36_lipid.prm; par_all36_cgenff.prm; par_interface.prm; toppar_all36_moreions.str; toppar_all36_nano_lig.str; toppar_all36_nano_lig_patch.str; toppar_all36_synthetic_polymer.str; toppar_all36_synthetic_polymer_patch.str; toppar_all36_polymer_solvent.str; toppar_water_ions.str; toppar_dum_noble_gases.str; toppar_ions_won.str; cam.str; toppar_all36_prot_arg0.str; toppar_all36_prot_c36m_d_aminoacids.str; toppar_all36_prot_fluoro_alkanes.str; toppar_all36_prot_heme.str; toppar_all36_prot_na_combined.str; toppar_all36_prot_retinol.str; toppar_all36_prot_model.str; toppar_all36_prot_modify_res.str; toppar_all36_na_nad_ppi.str; toppar_all36_na_rna_modified.str; toppar_all36_lipid_sphingo.str; toppar_all36_lipid_archaeal.str; toppar_all36_lipid_bacterial.str; toppar_all36_lipid_cardiolipin.str; toppar_all36_lipid_cholesterol.str; toppar_all36_lipid_dag.str; toppar_all36_lipid_inositol.str; toppar_all36_lipid_lnp.str; toppar_all36_lipid_lps.str; toppar_all36_lipid_mycobacterial.str; toppar_all36_lipid_miscellaneous.str; toppar_all36_lipid_model.str; toppar_all36_lipid_prot.str; toppar_all36_lipid_tag.str; toppar_all36_lipid_yeast.str; toppar_all36_lipid_hmmm.str; toppar_all36_lipid_detergent.str; toppar_all36_lipid_ether.str; toppar_all36_lipid_oxidized.str; toppar_all36_carb_glycolipid.str; toppar_all36_carb_glycopeptide.str; toppar_all36_carb_imlab.str; toppar_all36_label_spin.str; toppar_all36_label_fluorophore.str; le6.prm |
| r1 TEMP | 302.297 +/- 0.724; trend +4.49e-06/ns |
| r1 PRESSAVG | 1.074 +/- 1.862; trend +2.14e-05/ns |
| r1 VOLUME | 1589296.289 +/- 1948.070; trend -0.969/ns |
| r1 POTENTIAL | -366462.410 +/- 351.578; trend -0.38/ns |
| r2 TEMP | 302.291 +/- 0.717; trend -1.06e-05/ns |
| r2 PRESSAVG | 1.051 +/- 1.916; trend +0.000132/ns |
| r2 VOLUME | 1589211.591 +/- 1963.219; trend -0.618/ns |
| r2 POTENTIAL | -366481.524 +/- 349.349; trend -0.258/ns |
| r3 TEMP | 302.299 +/- 0.723; trend +2.94e-05/ns |
| r3 PRESSAVG | 1.077 +/- 1.907; trend -9.32e-05/ns |
| r3 VOLUME | 1589143.507 +/- 1958.543; trend -0.00846/ns |
| r3 POTENTIAL | -366524.421 +/- 348.663; trend -0.298/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 1.705 A |
| r1-r3 first saved frame | 2.005 A |
| r2-r3 first saved frame | 1.326 A |
| r1-r2 at 10 ns | 3.999 A |
| r1-r3 at 10 ns | 11.350 A |
| r2-r3 at 10 ns | 11.557 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r2 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r3 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) across replicas | 0.000 +/- 0.000 SEM, 95% CI [0.000, 0.000] (t, df=2) |
| Na2 bound (0/1) r1 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r3 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) across replicas | 1.000 +/- 0.000 SEM, 95% CI [1.000, 1.000] (t, df=2) |
| CA RMSD (A) r1 | 2.477 +/- 0.264; g=670.5; DRIFT |
| CA RMSD (A) r2 | 2.231 +/- 0.122; g=459.2; DRIFT |
| CA RMSD (A) r3 | 2.186 +/- 0.204; g=531.8; DRIFT |
| CA RMSD (A) across replicas | 2.298 +/- 0.091 SEM, 95% CI [1.908, 2.688] (t, df=2) |
| box volume (A^3) r1 | 1589399.169 +/- 92.667; g=1.2; stationary |
| box volume (A^3) r2 | 1589478.447 +/- 104.371; g=1.6; DRIFT |
| box volume (A^3) r3 | 1589152.171 +/- 135.738; g=1.3; DRIFT |
| box volume (A^3) across replicas | 1589343.262 +/- 98.248 SEM, 95% CI [1588920.500, 1589766.024] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| replica1.inp | 0.01 MB sha256:949b80c32155a3c6 |
| replica1/replica1b_prod.restart.coor | 3.93 MB sha256:4c782fe7a56092a3 |
| replica1/replica1b_prod.vel | 3.93 MB sha256:e4fa434acf1b8d05 |
| replica1/replica1b_prod.xsc | 0.00 MB sha256:1fef7eee045a9cd7 |
| replica1a.inp | 0.01 MB sha256:7ffb4e027150a457 |
| replica1b.inp | 0.01 MB sha256:985452704f83cac9 |
| replica2.inp | 0.01 MB sha256:79b2b5c4a244f1c4 |
| replica2/replica2e_prod.restart.coor | 3.93 MB sha256:45aa72dc026f85e6 |
| replica2/replica2e_prod.vel | 3.93 MB sha256:414cd9bd49ac2a2a |
| replica2/replica2e_prod.xsc | 0.00 MB sha256:001a5bdf7d4bc800 |
| replica2a.inp | 0.01 MB sha256:5f737dd243e0c71e |
| replica2b.inp | 0.01 MB sha256:5c241ea9a4fb38f3 |
| replica2c.inp | 0.01 MB sha256:d9ae81b20549718b |
| replica2d.inp | 0.01 MB sha256:c1c2d02ef717b6c3 |
| replica2e.inp | 0.01 MB sha256:6a810e1d0c89bd1d |
| replica3.inp | 0.01 MB sha256:443f96f682a06211 |
| replica3/replica3c_prod.restart.coor | 3.93 MB sha256:b93d2773c9e9975b |
| replica3/replica3c_prod.vel | 3.93 MB sha256:0ab1a4d26d5840b6 |
| replica3/replica3c_prod.xsc | 0.00 MB sha256:27cf3e35c84f3612 |
| replica3a.inp | 0.01 MB sha256:d8cc83e1d93269eb |
| replica3b.inp | 0.01 MB sha256:b58816d70b5a0af6 |
| replica3c.inp | 0.01 MB sha256:270b9eda7cb5c3a4 |
| step5_input.pdb | 12.94 MB sha256:d8a94377bca2fcfa |
| step5_input.psf | 30.61 MB sha256:840cf2090fc27ce7 |
| step5_input.str | 0.00 MB sha256:0c3407a6bbf0b26c |
| toppar/cam.str | 0.00 MB sha256:c424082a06933ee9 |
| toppar/le6.prm | 0.00 MB sha256:a1953d9e1ea62c6f |
| toppar/par_all36_carb.prm | 0.16 MB sha256:75419f2fc5d34727 |
| toppar/par_all36_cgenff.prm | 3.61 MB sha256:726b5e6030d34996 |
| toppar/par_all36_lipid.prm | 0.03 MB sha256:008d95a46fa171c8 |
| toppar/par_all36_na.prm | 0.06 MB sha256:61e2a35a3992f66b |
| toppar/par_all36m_prot.prm | 0.18 MB sha256:07a7a63ddef90e46 |
| toppar/par_interface.prm | 0.13 MB sha256:abdbd39c4e6e70f1 |
| toppar/toppar_all36_carb_glycolipid.str | 0.02 MB sha256:3b80240edecf207b |
| toppar/toppar_all36_carb_glycopeptide.str | 0.01 MB sha256:a45f55c6579633e8 |
| toppar/toppar_all36_carb_imlab.str | 0.16 MB sha256:bf8226661b847fa8 |
| toppar/toppar_all36_label_fluorophore.str | 0.23 MB sha256:2fb034289a7f7903 |
| toppar/toppar_all36_label_spin.str | 0.10 MB sha256:fbd5efdb0b4e9912 |
| toppar/toppar_all36_lipid_archaeal.str | 0.01 MB sha256:2359ff7f34efeee8 |
| toppar/toppar_all36_lipid_bacterial.str | 0.01 MB sha256:52f88716a08aa9a1 |
| toppar/toppar_all36_lipid_cardiolipin.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_lipid_cholesterol.str | 0.05 MB sha256:3303e533cef54207 |
| toppar/toppar_all36_lipid_dag.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_lipid_detergent.str | 0.01 MB sha256:63d0a66c0b89ae6a |
| toppar/toppar_all36_lipid_ether.str | 0.01 MB sha256:f942bc459ab6c51e |
| toppar/toppar_all36_lipid_hmmm.str | 0.00 MB sha256:5603bb931bad9041 |
| toppar/toppar_all36_lipid_inositol.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_lipid_lnp.str | 0.01 MB sha256:7498ec0decf922d3 |
| toppar/toppar_all36_lipid_lps.str | 0.02 MB sha256:317c0974f72a26cf |
| toppar/toppar_all36_lipid_miscellaneous.str | 0.00 MB sha256:0257a558fb25f57d |
| toppar/toppar_all36_lipid_model.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_lipid_mycobacterial.str | 0.01 MB sha256:101b5b75635d149a |
| toppar/toppar_all36_lipid_oxidized.str | 0.02 MB sha256:96560099ac05d6e6 |
| toppar/toppar_all36_lipid_prot.str | 0.00 MB sha256:395994f4ddccc86b |
| toppar/toppar_all36_lipid_sphingo.str | 0.03 MB sha256:9f97efe76aa39806 |
| toppar/toppar_all36_lipid_tag.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_lipid_yeast.str | 0.00 MB sha256:07cdd5950d83e164 |
| toppar/toppar_all36_moreions.str | 0.00 MB sha256:86ae302e0bf8c25d |
| toppar/toppar_all36_na_nad_ppi.str | 0.01 MB sha256:029fec5663106150 |
| toppar/toppar_all36_na_rna_modified.str | 0.51 MB sha256:a64a9988f41f3892 |
| toppar/toppar_all36_nano_lig.str | 0.00 MB sha256:186898a5c7bc3aaa |
| toppar/toppar_all36_nano_lig_patch.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_all36_polymer_solvent.str | 0.00 MB sha256:532833e667e77fc7 |
| toppar/toppar_all36_prot_arg0.str | 0.01 MB sha256:5d4314d3eae1f4df |
| toppar/toppar_all36_prot_c36m_d_aminoacids.str | 0.07 MB sha256:4af1d6a11ec457ff |
| toppar/toppar_all36_prot_fluoro_alkanes.str | 0.00 MB sha256:8fb9698da149127b |
| toppar/toppar_all36_prot_heme.str | 0.01 MB sha256:5373fb18b6b037eb |
| toppar/toppar_all36_prot_model.str | 0.00 MB sha256:f80bce80d7d84e96 |
| toppar/toppar_all36_prot_modify_res.str | 0.28 MB sha256:bf1ceeb35fa2469f |
| toppar/toppar_all36_prot_na_combined.str | 0.01 MB sha256:8745b34f74fa5c0f |
| toppar/toppar_all36_prot_retinol.str | 0.02 MB sha256:d0f01f854e3475b9 |
| toppar/toppar_all36_synthetic_polymer.str | 0.11 MB sha256:f07023c2d4275c4b |
| toppar/toppar_all36_synthetic_polymer_patch.str | 0.00 MB sha256:e3b0c44298fc1c14  <-- EMPTY FILE |
| toppar/toppar_dum_noble_gases.str | 0.00 MB sha256:7f4ab341076b0e57 |
| toppar/toppar_ions_won.str | 0.01 MB sha256:65542bd38d8df8da |
| toppar/toppar_water_ions.str | 0.01 MB sha256:d338b8342929d99a |

