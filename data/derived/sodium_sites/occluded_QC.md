# occluded hSGLT1-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 120409 |
| net charge (PSF) | +0.0000 e |
| segid CARA | 23 atoms, 1 residues |
| segid HETA | 2 atoms, 2 residues |
| segid IONS | 153 atoms, 153 residues |
| segid MEMB | 31416 atoms, 264 residues |
| segid PROA | 9115 atoms, 574 residues |
| segid PROB | 458 atoms, 28 residues |
| segid TIP3 | 79242 atoms, 26414 residues |
| water (TIP3) | 26414 molecules |
| lipids | CHL1 66, POPC 198  (total 264) |
| bulk ions | CLA 81, SOD 72 |
| approx. [NaCl] | 170 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 prod_r1.out | seed 913447; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r1 prod2_r1.out | seed 1791454510; steps 150000000-155485000; finished False; warnings 465; errors 0 |
| r1 prod2e_r1.out | seed 1791669497; steps 155485000-200000000; finished True; warnings 465; errors 0 |
| r2 prod_r2.out | seed 356190; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r2 prod2_r2.out | seed 1791454511; steps 150000000-200000000; finished True; warnings 465; errors 0 |
| r3 prod_r3.out | seed 704733; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r3 prod2_r3.out | seed 1791454511; steps 150000000-200000000; finished True; warnings 465; errors 0 |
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
| r1 TEMP | 302.301 +/- 0.841; trend +3.8e-05/ns |
| r1 PRESSAVG | 1.068 +/- 1.117; trend -6.23e-06/ns |
| r1 VOLUME | 1165167.161 +/- 1637.875; trend -0.763/ns |
| r1 POTENTIAL | -273734.157 +/- 297.985; trend -0.389/ns |
| r2 TEMP | 302.315 +/- 0.845; trend +4.03e-05/ns |
| r2 PRESSAVG | 1.093 +/- 2.130; trend -6.53e-05/ns |
| r2 VOLUME | 1165445.575 +/- 1645.027; trend -0.429/ns |
| r2 POTENTIAL | -273710.007 +/- 298.555; trend -0.37/ns |
| r3 TEMP | 302.311 +/- 0.840; trend +2.71e-05/ns |
| r3 PRESSAVG | 1.085 +/- 0.934; trend -0.000141/ns |
| r3 VOLUME | 1165263.131 +/- 1669.533; trend -1.95/ns |
| r3 POTENTIAL | -273740.675 +/- 303.388; trend -0.642/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 33.511 A |
| r1-r3 first saved frame | 19.279 A |
| r2-r3 first saved frame | 15.562 A |
| r1-r2 at 10 ns | 34.009 A |
| r1-r3 at 10 ns | 17.659 A |
| r2-r3 at 10 ns | 18.695 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.466 +/- 0.187; g=608.9; DRIFT |
| Na3 bound (0/1) r2 | 0.913 +/- 0.066; g=81.9; stationary |
| Na3 bound (0/1) r3 | 0.586 +/- 0.131; g=168.3; DRIFT |
| Na3 bound (0/1) across replicas | 0.655 +/- 0.134 SEM, 95% CI [0.080, 1.230] (t, df=2) |
| Na2 bound (0/1) r1 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r3 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) across replicas | 1.000 +/- 0.000 SEM, 95% CI [1.000, 1.000] (t, df=2) |
| CA RMSD (A) r1 | 2.109 +/- 0.192; g=705.7; DRIFT |
| CA RMSD (A) r2 | 1.813 +/- 0.135; g=728.5; DRIFT |
| CA RMSD (A) r3 | 1.754 +/- 0.172; g=706.6; DRIFT |
| CA RMSD (A) across replicas | 1.892 +/- 0.110 SEM, 95% CI [1.420, 2.364] (t, df=2) |
| box volume (A^3) r1 | 1165114.263 +/- 40.907; g=1.5; stationary |
| box volume (A^3) r2 | 1165475.678 +/- 60.325; g=1.4; stationary |
| box volume (A^3) r3 | 1165265.960 +/- 99.799; g=2.2; stationary |
| box volume (A^3) across replicas | 1165285.300 +/- 104.779 SEM, 95% CI [1164834.437, 1165736.163] (t, df=2) |
| Thr395 OG1-Na3 (A, bound frames) r1 | 4.813 +/- 0.015; g=2.5; stationary |
| Thr395 OG1-Na3 (A, bound frames) r2 | 4.905 +/- 0.216; g=268.3; stationary |
| Thr395 OG1-Na3 (A, bound frames) r3 | 4.758 +/- 0.104; g=79.5; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) across replicas | 4.826 +/- 0.043 SEM, 95% CI [4.641, 5.010] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| prod2_r1.inp | 0.01 MB sha256:e134c58bc7155f18 |
| prod2_r2.inp | 0.01 MB sha256:44d4826225e8efe7 |
| prod2_r3.inp | 0.01 MB sha256:123746a5720d458f |
| prod2e_r1.inp | 0.01 MB sha256:567804e713840c2b |
| prod_r1.inp | 0.01 MB sha256:03bf1d232e888d7d |
| prod_r2.inp | 0.01 MB sha256:55174e3c4933c8e2 |
| prod_r3.inp | 0.01 MB sha256:3cec4bf716d79008 |
| r1/step6.7_r1.restart.coor | 2.89 MB sha256:926d8966aaa20265 |
| r1/step6.7_r1.vel | 2.89 MB sha256:61089a73c8ceac47 |
| r1/step6.7_r1.xsc | 0.00 MB sha256:9959be6561e20935 |
| r2/step6.7_r2.restart.coor | 2.89 MB sha256:86dab37ca279f52e |
| r2/step6.7_r2.vel | 2.89 MB sha256:23effff50882a7b6 |
| r2/step6.7_r2.xsc | 0.00 MB sha256:e3eb1b138e149793 |
| r3/step6.7_r3.restart.coor | 2.89 MB sha256:52d3dfab5c0ccba4 |
| r3/step6.7_r3.vel | 2.89 MB sha256:ef377ded1d2fea70 |
| r3/step6.7_r3.xsc | 0.00 MB sha256:551f3ae4dda241c4 |
| step5_assembly.str | 0.00 MB sha256:f481aac90553214b |
| step5_input.colvar.str | 0.00 MB sha256:201b42bbbcf6529e |
| step5_input.crd | 16.98 MB sha256:4c2612e90a7b4964 |
| step5_input.pdb | 9.51 MB sha256:c96b04520ca1b406 |
| step5_input.psf | 22.52 MB sha256:52d4f3f84aa60bd3 |
| step5_input.str | 0.00 MB sha256:be8bbb7f581fea1a |
| toppar/cam.str | 0.00 MB sha256:c424082a06933ee9 |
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
| toppar/toppar_all36_lipid_mycobacterial.str | 0.01 MB sha256:146b9af6f6252353 |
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

