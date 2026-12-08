# dapa-hSGLT1-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 122744 |
| net charge (PSF) | +0.0000 e |
| segid HETA | 54 atoms, 1 residues |
| segid HETC | 2 atoms, 2 residues |
| segid IONS | 154 atoms, 154 residues |
| segid MEMB | 30954 atoms, 231 residues |
| segid PROA | 7311 atoms, 465 residues |
| segid PROB | 1485 atoms, 93 residues |
| segid PROC | 711 atoms, 44 residues |
| segid PROD | 533 atoms, 34 residues |
| segid TIP3 | 81540 atoms, 27180 residues |
| water (TIP3) | 27180 molecules |
| lipids | POPC 231  (total 231) |
| bulk ions | CLA 81, SOD 73 |
| approx. [NaCl] | 165 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 replica1.log | seed 20241; steps None-50000000; finished True; warnings 466; errors 0 |
| r1 replica1a.log | seed 20241; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r1 replica1b.log | seed 20241; steps 150000000-250000000; finished True; warnings 466; errors 0 |
| r2 replica2.log | seed 20242; steps None-50000000; finished True; warnings 466; errors 0 |
| r2 replica2a.log | seed 20242; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r2 replica2b.log | seed 20242; steps 150000000-250000000; finished True; warnings 466; errors 0 |
| r3 replica3.log | seed 20243; steps None-50000000; finished True; warnings 466; errors 0 |
| r3 replica3a.log | seed 20243; steps 50000000-150000000; finished True; warnings 466; errors 0 |
| r3 replica3b.log | seed 20243; steps 150000000-250000000; finished True; warnings 466; errors 0 |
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
| force-field files | par_all36m_prot.prm; par_all36_na.prm; par_all36_carb.prm; par_all36_lipid.prm; par_all36_cgenff.prm; par_interface.prm; toppar_all36_moreions.str; toppar_all36_nano_lig.str; toppar_all36_nano_lig_patch.str; toppar_all36_synthetic_polymer.str; toppar_all36_synthetic_polymer_patch.str; toppar_all36_polymer_solvent.str; toppar_water_ions.str; toppar_dum_noble_gases.str; toppar_ions_won.str; cam.str; toppar_all36_prot_arg0.str; toppar_all36_prot_c36m_d_aminoacids.str; toppar_all36_prot_fluoro_alkanes.str; toppar_all36_prot_heme.str; toppar_all36_prot_na_combined.str; toppar_all36_prot_retinol.str; toppar_all36_prot_model.str; toppar_all36_prot_modify_res.str; toppar_all36_na_nad_ppi.str; toppar_all36_na_rna_modified.str; toppar_all36_lipid_sphingo.str; toppar_all36_lipid_archaeal.str; toppar_all36_lipid_bacterial.str; toppar_all36_lipid_cardiolipin.str; toppar_all36_lipid_cholesterol.str; toppar_all36_lipid_dag.str; toppar_all36_lipid_inositol.str; toppar_all36_lipid_lnp.str; toppar_all36_lipid_lps.str; toppar_all36_lipid_mycobacterial.str; toppar_all36_lipid_miscellaneous.str; toppar_all36_lipid_model.str; toppar_all36_lipid_prot.str; toppar_all36_lipid_tag.str; toppar_all36_lipid_yeast.str; toppar_all36_lipid_hmmm.str; toppar_all36_lipid_detergent.str; toppar_all36_lipid_ether.str; toppar_all36_lipid_oxidized.str; toppar_all36_carb_glycolipid.str; toppar_all36_carb_glycopeptide.str; toppar_all36_carb_imlab.str; toppar_all36_label_spin.str; toppar_all36_label_fluorophore.str; dap.prm |
| r1 TEMP | 302.318 +/- 0.837; trend -1.22e-05/ns |
| r1 PRESSAVG | 1.091 +/- 1.154; trend -3e-05/ns |
| r1 VOLUME | 1192759.012 +/- 1679.166; trend -0.0812/ns |
| r1 POTENTIAL | -282232.790 +/- 306.221; trend -0.244/ns |
| r2 TEMP | 302.315 +/- 0.836; trend +2.15e-05/ns |
| r2 PRESSAVG | 1.074 +/- 1.029; trend +1.6e-05/ns |
| r2 VOLUME | 1192767.656 +/- 1677.876; trend +0.245/ns |
| r2 POTENTIAL | -282237.258 +/- 303.433; trend -0.307/ns |
| r3 TEMP | 302.323 +/- 0.834; trend +2.51e-05/ns |
| r3 PRESSAVG | 1.069 +/- 1.914; trend +6.79e-06/ns |
| r3 VOLUME | 1192879.974 +/- 1682.365; trend +0.0191/ns |
| r3 POTENTIAL | -282184.965 +/- 305.293; trend -0.301/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 1.231 A |
| r1-r3 first saved frame | 1.422 A |
| r2-r3 first saved frame | 1.604 A |
| r1-r2 at 10 ns | 8.693 A |
| r1-r3 at 10 ns | 7.552 A |
| r2-r3 at 10 ns | 10.785 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.999 +/- 0.001; g=1.0; stationary |
| Na3 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r3 | 1.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) across replicas | 1.000 +/- 0.000 SEM, 95% CI [0.998, 1.001] (t, df=2) |
| Na2 bound (0/1) r1 | 0.999 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r3 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) across replicas | 1.000 +/- 0.000 SEM, 95% CI [0.999, 1.001] (t, df=2) |
| CA RMSD (A) r1 | 2.440 +/- 0.165; g=476.2; DRIFT |
| CA RMSD (A) r2 | 2.238 +/- 0.122; g=295.3; stationary |
| CA RMSD (A) r3 | 2.086 +/- 0.198; g=684.5; DRIFT |
| CA RMSD (A) across replicas | 2.255 +/- 0.103 SEM, 95% CI [1.813, 2.696] (t, df=2) |
| box volume (A^3) r1 | 1192736.570 +/- 83.209; g=2.1; stationary |
| box volume (A^3) r2 | 1192671.556 +/- 41.004; g=1.1; stationary |
| box volume (A^3) r3 | 1192817.306 +/- 71.250; g=1.2; stationary |
| box volume (A^3) across replicas | 1192741.810 +/- 42.156 SEM, 95% CI [1192560.413, 1192923.207] (t, df=2) |
| Thr395 OG1-Na3 (A, bound frames) r1 | 3.634 +/- 0.332; g=326.9; stationary |
| Thr395 OG1-Na3 (A, bound frames) r2 | 2.583 +/- 0.030; g=40.8; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) r3 | 2.586 +/- 0.031; g=90.9; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) across replicas | 2.935 +/- 0.350 SEM, 95% CI [1.429, 4.440] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| replica1.inp | 0.01 MB sha256:f274b015a278d5d2 |
| replica1/replica1b_prod.restart.coor | 2.95 MB sha256:239d92d6b35d5b2c |
| replica1/replica1b_prod.vel | 2.95 MB sha256:91d4441156c0c9cb |
| replica1/replica1b_prod.xsc | 0.00 MB sha256:4152bb164c4d6f29 |
| replica1a.inp | 0.01 MB sha256:1fe0c147fd637c81 |
| replica1b.inp | 0.01 MB sha256:1f7454a15bb056c4 |
| replica2.inp | 0.01 MB sha256:e6b8f713bab0b5ec |
| replica2/replica2b_pro.restart.coor | 2.95 MB sha256:27fa9437ac1a524c |
| replica2/replica2b_pro.vel | 2.95 MB sha256:dd19e8d1ec2b2794 |
| replica2/replica2b_pro.xsc | 0.00 MB sha256:f9ab897f11a19217 |
| replica2a.inp | 0.01 MB sha256:ca2d59199b6f6b72 |
| replica2b.inp | 0.01 MB sha256:257b2187a248e7a3 |
| replica3.inp | 0.01 MB sha256:bb9ce854246a6cd8 |
| replica3/replica3b_pro.restart.coor | 2.95 MB sha256:64f5ff4a03204f32 |
| replica3/replica3b_pro.vel | 2.95 MB sha256:9ed47082ce2ec9ca |
| replica3/replica3b_pro.xsc | 0.00 MB sha256:a3e128055d7beeed |
| replica3a.inp | 0.01 MB sha256:ab346d444327a326 |
| replica3b.inp | 0.01 MB sha256:eaae8ed48e58bacd |
| step5_input.pdb | 9.70 MB sha256:afde4860b711b71b |
| step5_input.psf | 22.63 MB sha256:6d6529f2932280b9 |
| step5_input.str | 0.00 MB sha256:9e136bf1d2d1c032 |
| toppar/cam.str | 0.00 MB sha256:c424082a06933ee9 |
| toppar/dap.prm | 0.00 MB sha256:6a80789b471a2c4d |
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

