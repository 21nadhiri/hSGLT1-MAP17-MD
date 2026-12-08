# inward hSGLT1-MAP17 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 121354 |
| net charge (PSF) | +0.0000 e |
| segid HETA | 1 atoms, 1 residues |
| segid IONS | 153 atoms, 153 residues |
| segid MEMB | 30464 atoms, 256 residues |
| segid PROA | 9173 atoms, 577 residues |
| segid PROB | 533 atoms, 34 residues |
| segid TIP3 | 81030 atoms, 27010 residues |
| water (TIP3) | 27010 molecules |
| lipids | CHL1 64, POPC 192  (total 256) |
| bulk ions | CLA 81, SOD 72 |
| approx. [NaCl] | 166 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 prod_r1.out | seed 1791019222; steps None-50000000; finished True; warnings 465; errors 0 |
| r1 prod2_r1.out | seed 1791236127; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r1 prod3_r1.out | seed 1791456264; steps 100000000-150000000; finished True; warnings 465; errors 0 |
| r2 prod_r2.out | seed 1791019222; steps None-50000000; finished True; warnings 465; errors 0 |
| r2 prod2_r2.out | seed 1791236141; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r2 prod3_r2.out | seed 1791456265; steps 100000000-105045000; finished False; warnings 465; errors 0 |
| r3 prod_r3.out | seed 1791019222; steps None-50000000; finished True; warnings 465; errors 0 |
| r3 prod2_r3.out | seed 1791236141; steps 50000000-100000000; finished True; warnings 465; errors 0 |
| r3 prod3_r3.out | seed 1791456265; steps 100000000-105045000; finished False; warnings 465; errors 0 |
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
| r1 TEMP | 302.319 +/- 0.839; trend +6.11e-05/ns |
| r1 PRESSAVG | 1.098 +/- 1.033; trend -0.000111/ns |
| r1 VOLUME | 1175388.566 +/- 1654.806; trend -1.75/ns |
| r1 POTENTIAL | -279658.227 +/- 300.704; trend -0.406/ns |
| r2 TEMP | 302.312 +/- 0.838; trend -2.75e-06/ns |
| r2 PRESSAVG | 1.073 +/- 1.760; trend +0.000112/ns |
| r2 VOLUME | 1175067.982 +/- 1677.989; trend -3.79/ns |
| r2 POTENTIAL | -279663.991 +/- 301.784; trend -0.647/ns |
| r3 TEMP | 302.315 +/- 0.845; trend +3.52e-05/ns |
| r3 PRESSAVG | 1.086 +/- 1.168; trend -0.000275/ns |
| r3 VOLUME | 1175239.233 +/- 1666.646; trend -3.97/ns |
| r3 POTENTIAL | -279675.242 +/- 301.100; trend -0.362/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 7.750 A |
| r1-r3 first saved frame | 8.333 A |
| r2-r3 first saved frame | 3.293 A |
| r1-r2 at 10 ns | 8.165 A |
| r1-r3 at 10 ns | 8.921 A |
| r2-r3 at 10 ns | 2.401 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r2 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) r3 | 0.000 +/- 0.000; g=1.0; stationary |
| Na3 bound (0/1) across replicas | 0.000 +/- 0.000 SEM, 95% CI [0.000, 0.000] (t, df=2) |
| Na2 bound (0/1) r1 | 0.867 +/- 0.120; g=300.7; stationary |
| Na2 bound (0/1) r2 | 0.001 +/- 0.001; g=1.0; stationary |
| Na2 bound (0/1) r3 | 0.000 +/- 0.000; g=1.0; stationary |
| Na2 bound (0/1) across replicas | 0.289 +/- 0.289 SEM, 95% CI [-0.953, 1.532] (t, df=2) |
| CA RMSD (A) r1 | 1.668 +/- 0.114; g=684.7; DRIFT |
| CA RMSD (A) r2 | 1.593 +/- 0.071; g=311.8; stationary |
| CA RMSD (A) r3 | 1.715 +/- 0.061; g=411.4; stationary |
| CA RMSD (A) across replicas | 1.659 +/- 0.036 SEM, 95% CI [1.506, 1.812] (t, df=2) |
| box volume (A^3) r1 | 1175349.385 +/- 140.851; g=6.9; stationary |
| box volume (A^3) r2 | 1175112.161 +/- 114.187; g=5.2; stationary |
| box volume (A^3) r3 | 1175237.045 +/- 102.078; g=1.7; stationary |
| box volume (A^3) across replicas | 1175232.864 +/- 68.513 SEM, 95% CI [1174938.053, 1175527.674] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| prod2_r1.inp | 0.01 MB sha256:6cff66f74e5bd705 |
| prod2_r2.inp | 0.01 MB sha256:ffd71b207071c950 |
| prod2_r3.inp | 0.01 MB sha256:8ca8f1ab67965d30 |
| prod3_r1.inp | 0.01 MB sha256:76000298d2abf307 |
| prod3_r2.inp | 0.01 MB sha256:9750f2b4e914360c |
| prod3_r3.inp | 0.01 MB sha256:5aec435f1a414586 |
| prod_r1.inp | 0.01 MB sha256:781f1dc77ff83501 |
| prod_r2.inp | 0.01 MB sha256:44759fdd04c4b989 |
| prod_r3.inp | 0.01 MB sha256:e1010f7576f30371 |
| r1/step6.7_r1.restart.coor | 2.91 MB sha256:d05c1647d8efd49f |
| r1/step6.7_r1.vel | 2.91 MB sha256:5104bd71cc986e72 |
| r1/step6.7_r1.xsc | 0.00 MB sha256:60facd7cf438acde |
| r2/step6.7_r2.restart.coor | 2.91 MB sha256:0959ddaf39416bf0 |
| r2/step6.7_r2.vel | 2.91 MB sha256:ce56ae926213ce1c |
| r2/step6.7_r2.xsc | 0.00 MB sha256:dce5f455e26204bd |
| r3/step6.7_r3.restart.coor | 2.91 MB sha256:5fa3b97e855777e1 |
| r3/step6.7_r3.vel | 2.91 MB sha256:214a4f27fc71b418 |
| r3/step6.7_r3.xsc | 0.00 MB sha256:10f039ad74b196a3 |
| step5_assembly.str | 0.00 MB sha256:4562c0a8f1e107f1 |
| step5_input.colvar.str | 0.00 MB sha256:201b42bbbcf6529e |
| step5_input.crd | 17.11 MB sha256:4e2d1ed7d9c869dc |
| step5_input.pdb | 9.59 MB sha256:9805a4eeddaf1948 |
| step5_input.psf | 22.50 MB sha256:5f1fb6539b3866a7 |
| step5_input.str | 0.00 MB sha256:b03f97a38c42f0b2 |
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

