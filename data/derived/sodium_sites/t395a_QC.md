# T395A hSGLT1-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 123682 |
| net charge (PSF) | +0.0000 e |
| segid HETA | 1 atoms, 1 residues |
| segid HETB | 1 atoms, 1 residues |
| segid IONS | 156 atoms, 156 residues |
| segid MEMB | 30940 atoms, 260 residues |
| segid PROA | 9497 atoms, 602 residues |
| segid PROB | 533 atoms, 34 residues |
| segid TIP3 | 82554 atoms, 27518 residues |
| water (TIP3) | 27518 molecules |
| lipids | CHL1 65, POPC 195  (total 260) |
| bulk ions | CLA 82, SOD 74 |
| approx. [NaCl] | 165 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 prod_r1.out | seed 1791040417; steps None-50000000; finished True; warnings 465; errors 0 |
| r1 prod2_r1.out | seed 1791240671; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r1 prod3_r1.out | seed 1791456627; steps 100000000-150000000; finished True; warnings 465; errors 0 |
| r2 prod_r2.out | seed 1791040417; steps None-50000000; finished True; warnings 465; errors 0 |
| r2 prod2_r2.out | seed 1791240913; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r2 prod3_r2.out | seed 1791456627; steps 100000000-150000000; finished True; warnings 465; errors 0 |
| r3 prod_r3.out | seed 1791040417; steps None-50000000; finished True; warnings 465; errors 0 |
| r3 prod2_r3.out | seed 1791241061; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r3 prod3_r3.out | seed 1791456627; steps 100000000-150000000; finished True; warnings 465; errors 0 |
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
| r1 TEMP | 302.311 +/- 0.834; trend -6.37e-05/ns |
| r1 PRESSAVG | 1.078 +/- 1.204; trend +1.54e-05/ns |
| r1 VOLUME | 1198056.277 +/- 1671.328; trend -1.1/ns |
| r1 POTENTIAL | -285422.892 +/- 309.970; trend -0.668/ns |
| r2 TEMP | 302.317 +/- 0.835; trend +1.67e-05/ns |
| r2 PRESSAVG | 1.064 +/- 1.681; trend +0.000208/ns |
| r2 VOLUME | 1197920.934 +/- 1717.697; trend -4.46/ns |
| r2 POTENTIAL | -285409.927 +/- 303.453; trend -0.631/ns |
| r3 TEMP | 302.313 +/- 0.834; trend +9.48e-06/ns |
| r3 PRESSAVG | 1.076 +/- 1.202; trend -3.01e-05/ns |
| r3 VOLUME | 1197922.355 +/- 1679.129; trend -0.244/ns |
| r3 POTENTIAL | -285476.781 +/- 306.664; trend -0.615/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 3.627 A |
| r1-r3 first saved frame | 5.537 A |
| r2-r3 first saved frame | 3.667 A |
| r1-r2 at 10 ns | 5.265 A |
| r1-r3 at 10 ns | 8.172 A |
| r2-r3 at 10 ns | 4.075 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.844 +/- 0.156; g=431.1; stationary |
| Na3 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r3 | 0.497 +/- 0.223; g=877.2; DRIFT |
| Na3 bound (0/1) across replicas | 0.781 +/- 0.149 SEM, 95% CI [0.141, 1.420] (t, df=2) |
| Na2 bound (0/1) r1 | 0.644 +/- 0.097; g=117.4; stationary |
| Na2 bound (0/1) r2 | 1.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) r3 | 0.151 +/- 0.070; g=139.3; stationary |
| Na2 bound (0/1) across replicas | 0.599 +/- 0.246 SEM, 95% CI [-0.460, 1.657] (t, df=2) |
| CA RMSD (A) r1 | 1.619 +/- 0.064; g=530.3; DRIFT |
| CA RMSD (A) r2 | 1.741 +/- 0.094; g=497.3; DRIFT |
| CA RMSD (A) r3 | 1.815 +/- 0.123; g=591.9; DRIFT |
| CA RMSD (A) across replicas | 1.725 +/- 0.057 SEM, 95% CI [1.479, 1.971] (t, df=2) |
| box volume (A^3) r1 | 1198047.688 +/- 81.165; g=3.2; stationary |
| box volume (A^3) r2 | 1197923.684 +/- 190.813; g=16.7; DRIFT |
| box volume (A^3) r3 | 1197901.438 +/- 62.418; g=4.9; stationary |
| box volume (A^3) across replicas | 1197957.604 +/- 45.498 SEM, 95% CI [1197761.827, 1198153.380] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| prod2_r1.inp | 0.01 MB sha256:a6e5de0450d96ef4 |
| prod2_r2.inp | 0.01 MB sha256:df5bcd78136306a0 |
| prod2_r3.inp | 0.01 MB sha256:1d2bb11cf8fc05ef |
| prod3_r1.inp | 0.01 MB sha256:f2231d0844626aca |
| prod3_r2.inp | 0.01 MB sha256:79fffb291b096db3 |
| prod3_r3.inp | 0.01 MB sha256:fad34652bf1cb7a0 |
| prod_r1.inp | 0.01 MB sha256:e1a0b1de1a0c065e |
| prod_r2.inp | 0.01 MB sha256:ef712d4d7c1139d3 |
| prod_r3.inp | 0.01 MB sha256:0122b398ab74d316 |
| r1/step6.7_r1.restart.coor | 2.97 MB sha256:b01f5aa177514e68 |
| r1/step6.7_r1.vel | 2.97 MB sha256:4785dc4298d90aed |
| r1/step6.7_r1.xsc | 0.00 MB sha256:ff8a48b9601564b8 |
| r2/step6.7_r2.restart.coor | 2.97 MB sha256:cb7a55ef212dd3c8 |
| r2/step6.7_r2.vel | 2.97 MB sha256:ae2ea734d2fb3d22 |
| r2/step6.7_r2.xsc | 0.00 MB sha256:ee04187e1ba4a20d |
| r3/step6.7_r3.restart.coor | 2.97 MB sha256:41c0b74a263eb83c |
| r3/step6.7_r3.vel | 2.97 MB sha256:8ed8f3bb13d87a9f |
| r3/step6.7_r3.xsc | 0.00 MB sha256:ec48e89752310da0 |
| step5_assembly.str | 0.00 MB sha256:dd0dcc3ce9e4ecab |
| step5_input.colvar.str | 0.00 MB sha256:201b42bbbcf6529e |
| step5_input.crd | 17.44 MB sha256:4f1d2338972ae99f |
| step5_input.pdb | 9.77 MB sha256:b07ded744825f2b3 |
| step5_input.psf | 22.94 MB sha256:5a66de4107e9c6bb |
| step5_input.str | 0.00 MB sha256:1bdd2f59bda096e2 |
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

