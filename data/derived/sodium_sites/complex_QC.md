# hSGLT1-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 123418 |
| net charge (PSF) | +0.0000 e |
| segid HETB | 2 atoms, 2 residues |
| segid IONS | 153 atoms, 153 residues |
| segid MEMB | 30940 atoms, 260 residues |
| segid PROA | 9497 atoms, 602 residues |
| segid PROB | 539 atoms, 34 residues |
| segid TIP3 | 82287 atoms, 27429 residues |
| water (TIP3) | 27429 molecules |
| lipids | CHL1 65, POPC 195  (total 260) |
| bulk ions | CLA 79, SOD 74 |
| approx. [NaCl] | 160 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 replica1.log | seed 20251; steps None-50000000; finished True; warnings 465; errors 0 |
| r1 replica1a.log | seed 20251; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r1 replica1b.log | seed 20251; steps 150000000-220405000; finished False; warnings 465; errors 0 |
| r1 replica1c.log | seed 20251; steps 220405000-250000000; finished True; warnings 465; errors 0 |
| r1 replica1d.log | seed 20251; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r1 replica1e.log | seed 20251; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r1 replica1f.log | seed 20251; steps 450000000-500000000; finished True; warnings 465; errors 0 |
| r2 replica2.log | seed 20252; steps None-50000000; finished True; warnings 465; errors 0 |
| r2 replica2a.log | seed 20252; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r2 replica2b.log | seed 20252; steps 150000000-221245000; finished False; warnings 465; errors 0 |
| r2 replica2c.log | seed 20252; steps 221245000-250000000; finished True; warnings 465; errors 0 |
| r2 replica2d.log | seed 20252; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r2 replica2e.log | seed 20252; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r2 replica2f.log | seed 20252; steps 450000000-500000000; finished True; warnings 465; errors 0 |
| r3 replica3.log | seed 20253; steps None-50000000; finished True; warnings 465; errors 0 |
| r3 replica3a.log | seed 20253; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r3 replica3b.log | seed 20253; steps 150000000-221915000; finished False; warnings 465; errors 0 |
| r3 replica3c.log | seed 20253; steps 221915000-250000000; finished True; warnings 465; errors 0 |
| r3 replica3d.log | seed 20253; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r3 replica3e.log | seed 20253; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r3 replica3f.log | seed 20253; steps 450000000-500000000; finished True; warnings 465; errors 0 |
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
| force-field files | par_all36m_prot.prm; par_all36_na.prm; par_all36_carb.prm; par_all36_lipid.prm; par_all36_cgenff.prm; par_interface.prm; toppar_all36_moreions.str; toppar_all36_nano_lig.str; toppar_all36_nano_lig_patch.str; toppar_all36_synthetic_polymer.str; toppar_all36_synthetic_polymer_patch.str; toppar_all36_polymer_solvent.str; toppar_water_ions.str; toppar_dum_noble_gases.str; toppar_ions_won.str; cam.str; toppar_all36_prot_arg0.str; toppar_all36_prot_c36m_d_aminoacids.str; toppar_all36_prot_fluoro_alkanes.str; toppar_all36_prot_heme.str; toppar_all36_prot_na_combined.str; toppar_all36_prot_retinol.str; toppar_all36_prot_model.str; toppar_all36_prot_modify_res.str; toppar_all36_na_nad_ppi.str; toppar_all36_na_rna_modified.str; toppar_all36_lipid_sphingo.str; toppar_all36_lipid_archaeal.str; toppar_all36_lipid_bacterial.str; toppar_all36_lipid_cardiolipin.str; toppar_all36_lipid_cholesterol.str; toppar_all36_lipid_dag.str; toppar_all36_lipid_inositol.str; toppar_all36_lipid_lnp.str; toppar_all36_lipid_lps.str; toppar_all36_lipid_mycobacterial.str; toppar_all36_lipid_miscellaneous.str; toppar_all36_lipid_model.str; toppar_all36_lipid_prot.str; toppar_all36_lipid_tag.str; toppar_all36_lipid_yeast.str; toppar_all36_lipid_hmmm.str; toppar_all36_lipid_detergent.str; toppar_all36_lipid_ether.str; toppar_all36_lipid_oxidized.str; toppar_all36_carb_glycolipid.str; toppar_all36_carb_glycopeptide.str; toppar_all36_carb_imlab.str; toppar_all36_label_spin.str; toppar_all36_label_fluorophore.str |
| r1 TEMP | 302.316 +/- 0.835; trend +3.59e-06/ns |
| r1 PRESSAVG | 1.085 +/- 1.275; trend -8.7e-06/ns |
| r1 VOLUME | 1195243.974 +/- 1669.105; trend -0.186/ns |
| r1 POTENTIAL | -284468.774 +/- 303.999; trend -0.134/ns |
| r2 TEMP | 302.315 +/- 0.833; trend -7.93e-07/ns |
| r2 PRESSAVG | 1.082 +/- 1.396; trend -1.09e-05/ns |
| r2 VOLUME | 1195259.765 +/- 1676.246; trend -0.706/ns |
| r2 POTENTIAL | -284453.647 +/- 307.006; trend -0.194/ns |
| r3 TEMP | 302.310 +/- 0.836; trend +3.87e-06/ns |
| r3 PRESSAVG | 1.083 +/- 1.543; trend -1.53e-06/ns |
| r3 VOLUME | 1195162.448 +/- 1707.822; trend -1.1/ns |
| r3 POTENTIAL | -284473.233 +/- 305.297; trend -0.188/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 1.297 A |
| r1-r3 first saved frame | 0.979 A |
| r2-r3 first saved frame | 1.084 A |
| r1-r2 at 10 ns | 8.711 A |
| r1-r3 at 10 ns | 8.297 A |
| r2-r3 at 10 ns | 3.378 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.825 +/- 0.175; g=473.0; stationary |
| Na3 bound (0/1) r2 | 0.999 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r3 | 0.162 +/- 0.148; g=379.4; stationary |
| Na3 bound (0/1) across replicas | 0.662 +/- 0.255 SEM, 95% CI [-0.435, 1.760] (t, df=2) |
| Na2 bound (0/1) r1 | 0.643 +/- 0.183; g=602.4; DRIFT |
| Na2 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r3 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) across replicas | 0.881 +/- 0.119 SEM, 95% CI [0.369, 1.393] (t, df=2) |
| CA RMSD (A) r1 | 1.626 +/- 0.118; g=732.5; DRIFT |
| CA RMSD (A) r2 | 1.451 +/- 0.071; g=546.9; DRIFT |
| CA RMSD (A) r3 | 1.602 +/- 0.128; g=674.8; DRIFT |
| CA RMSD (A) across replicas | 1.560 +/- 0.055 SEM, 95% CI [1.324, 1.795] (t, df=2) |
| box volume (A^3) r1 | 1195355.205 +/- 65.876; g=1.1; DRIFT |
| box volume (A^3) r2 | 1195552.940 +/- 72.336; g=1.4; stationary |
| box volume (A^3) r3 | 1195591.159 +/- 45.490; g=2.1; stationary |
| box volume (A^3) across replicas | 1195499.768 +/- 73.119 SEM, 95% CI [1195185.139, 1195814.398] (t, df=2) |
| Thr395 OG1-Na3 (A, bound frames) r1 | 2.630 +/- 0.051; g=52.3; stationary |
| Thr395 OG1-Na3 (A, bound frames) r2 | 3.327 +/- 0.439; g=541.9; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) r3 | 2.940 +/- 0.342; g=48.4; stationary |
| Thr395 OG1-Na3 (A, bound frames) across replicas | 2.966 +/- 0.202 SEM, 95% CI [2.099, 3.833] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| replica1.inp | 0.01 MB sha256:05c6d1f13a49dad4 |
| replica1/replica1f_prod.restart.coor | 2.96 MB sha256:5ddcae19dcb844dc |
| replica1/replica1f_prod.vel | 2.96 MB sha256:9f87e43ec3bc1937 |
| replica1/replica1f_prod.xsc | 0.00 MB sha256:66bcf90846378d25 |
| replica1a.inp | 0.01 MB sha256:d1c7f5bd8f7f2b09 |
| replica1b.inp | 0.01 MB sha256:e029fe354c35167d |
| replica1c.inp | 0.01 MB sha256:998b2c4b087ecaed |
| replica1d.inp | 0.01 MB sha256:56967706a1e23bce |
| replica1e.inp | 0.01 MB sha256:a63b390669835c80 |
| replica1f.inp | 0.01 MB sha256:ac4f6bf95d39bf13 |
| replica2.inp | 0.01 MB sha256:a17f9445b40b963d |
| replica2/replica2f_prod.restart.coor | 2.96 MB sha256:a55e20b352bf5b7b |
| replica2/replica2f_prod.vel | 2.96 MB sha256:2b9cf03880338b1d |
| replica2/replica2f_prod.xsc | 0.00 MB sha256:5b42fe6729631393 |
| replica2a.inp | 0.01 MB sha256:c34abec534dc931b |
| replica2b.inp | 0.01 MB sha256:f5cc8eb7b7a3fdea |
| replica2c.inp | 0.01 MB sha256:9a40993888ead407 |
| replica2d.inp | 0.01 MB sha256:25efdf0498a2cc3d |
| replica2e.inp | 0.01 MB sha256:22aaba3a2bebbff2 |
| replica2f.inp | 0.01 MB sha256:570a10dea8929baf |
| replica3.inp | 0.01 MB sha256:1240640ef08adafd |
| replica3/replica3f_prod.restart.coor | 2.96 MB sha256:c05666962c353b0d |
| replica3/replica3f_prod.vel | 2.96 MB sha256:c9d4ae16ba30ea60 |
| replica3/replica3f_prod.xsc | 0.00 MB sha256:5fde9b4dde841c6b |
| replica3a.inp | 0.01 MB sha256:43f6a15b89443144 |
| replica3b.inp | 0.01 MB sha256:8895ddbd4ac68210 |
| replica3c.inp | 0.01 MB sha256:b8a77008042ebb43 |
| replica3d.inp | 0.01 MB sha256:5de3563b56ad819e |
| replica3e.inp | 0.01 MB sha256:0c807191499f9d53 |
| replica3f.inp | 0.01 MB sha256:9f220120bafd6d1e |
| step5_assembly.str | 0.00 MB sha256:247e7f27081c8c28 |
| step5_input.colvar.str | 0.00 MB sha256:201b42bbbcf6529e |
| step5_input.crd | 17.40 MB sha256:f0bdf97bd457be48 |
| step5_input.pdb | 9.75 MB sha256:3621ef963ee76058 |
| step5_input.psf | 22.91 MB sha256:ba83d91ee1815ef9 |
| step5_input.str | 0.00 MB sha256:e80aca91c03e1d7a |
| toppar/cam.str | 0.00 MB sha256:c424082a06933ee9 |
| toppar/par_all36_carb.prm | 0.16 MB sha256:75419f2fc5d34727 |
| toppar/par_all36_cgenff.prm | 3.61 MB sha256:726b5e6030d34996 |
| toppar/par_all36_lipid.prm | 0.03 MB sha256:008d95a46fa171c8 |
| toppar/par_all36_na.prm | 0.06 MB sha256:61e2a35a3992f66b |
| toppar/par_all36m_prot.prm | 0.18 MB sha256:07a7a63ddef90e46 |
| toppar/par_interface.prm | 0.13 MB sha256:abdbd39c4e6e70f1 |
| toppar/size_the_funnel.py | 0.01 MB sha256:b374aeb3af140f27 |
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

