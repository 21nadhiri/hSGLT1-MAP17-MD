# apo hSGLT1 -- MD quality report

Checked against: Soares et al., J. Chem. Inf. Model. 2023 (doi:10.1021/acs.jcim.3c00599); Commun. Biol. 6, 268 (2023) (doi:10.1038/s42003-023-04653-0).

## System composition

| item | value |
|---|---|
| atoms | 122485 |
| net charge (PSF) | +0.0000 e |
| segid HETB | 2 atoms, 2 residues |
| segid IONS | 153 atoms, 153 residues |
| segid MEMB | 31416 atoms, 264 residues |
| segid PROA | 9497 atoms, 602 residues |
| segid TIP3 | 81417 atoms, 27139 residues |
| water (TIP3) | 27139 molecules |
| lipids | CHL1 66, POPC 198  (total 264) |
| bulk ions | CLA 79, SOD 74 |
| approx. [NaCl] | 162 mM (from Cl- count / water count; ignores excluded volume) |

## Simulation conditions (all segments)

| item | value |
|---|---|
| r1 replica1.log | seed 20241; steps None-50000000; finished True; warnings 465; errors 0 |
| r1 replica1a.log | seed 20241; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r1 replica1b.log | seed 20241; steps 150000000-222420000; finished False; warnings 465; errors 0 |
| r1 replica1c.log | seed 20241; steps 222420000-250000000; finished True; warnings 465; errors 0 |
| r1 replica1d.log | seed 20241; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r1 replica1e.log | seed 20241; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r1 replica1f.log | seed 20241; steps 450000000-500000000; finished True; warnings 465; errors 0 |
| r2 replica2.log | seed 20242; steps None-50000000; finished True; warnings 465; errors 0 |
| r2 replica2a.log | seed 20242; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r2 replica2b.log | seed 20242; steps 150000000-222000000; finished False; warnings 465; errors 0 |
| r2 replica2c.log | seed 20242; steps 222000000-250000000; finished True; warnings 465; errors 0 |
| r2 replica2d.log | seed 20242; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r2 replica2e.log | seed 20242; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r2 replica2f.log | seed 20242; steps 450000000-500000000; finished True; warnings 465; errors 0 |
| r3 replica3.log | seed 20243; steps None-50000000; finished True; warnings 465; errors 0 |
| r3 replica3a.log | seed 20243; steps 50000000-150000000; finished True; warnings 465; errors 0 |
| r3 replica3b.log | seed 20243; steps 150000000-222520000; finished False; warnings 465; errors 0 |
| r3 replica3c.log | seed 20243; steps 222520000-250000000; finished True; warnings 465; errors 0 |
| r3 replica3d.log | seed 20243; steps 250000000-350000000; finished True; warnings 465; errors 0 |
| r3 replica3e.log | seed 20243; steps 350000000-450000000; finished True; warnings 465; errors 0 |
| r3 replica3f.log | seed 20243; steps 450000000-500000000; finished True; warnings 465; errors 0 |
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
| r1 TEMP | 302.309 +/- 0.836; trend +3.77e-06/ns |
| r1 PRESSAVG | 1.071 +/- 1.125; trend -1.76e-05/ns |
| r1 VOLUME | 1185624.229 +/- 1658.365; trend -0.092/ns |
| r1 POTENTIAL | -281868.994 +/- 301.040; trend -0.112/ns |
| r2 TEMP | 302.314 +/- 0.835; trend +3.38e-06/ns |
| r2 PRESSAVG | 1.085 +/- 1.351; trend -1.87e-05/ns |
| r2 VOLUME | 1185585.286 +/- 1668.194; trend -0.708/ns |
| r2 POTENTIAL | -281888.529 +/- 300.620; trend -0.123/ns |
| r3 TEMP | 302.316 +/- 0.838; trend +1.17e-05/ns |
| r3 PRESSAVG | 1.082 +/- 1.513; trend -3.1e-06/ns |
| r3 VOLUME | 1185727.429 +/- 1672.640; trend -0.517/ns |
| r3 POTENTIAL | -281898.689 +/- 301.479; trend -0.117/ns |

## Replica independence

| item | value |
|---|---|
| r1-r2 first saved frame | 1.067 A |
| r1-r3 first saved frame | 0.901 A |
| r2-r3 first saved frame | 1.206 A |
| r1-r2 at 10 ns | 5.929 A |
| r1-r3 at 10 ns | 8.556 A |
| r2-r3 at 10 ns | 7.639 A |
| starting coordinates | state in Methods whether replicas share one equilibrated structure |

## Convergence statistics

| item | value |
|---|---|
| Na3 bound (0/1) r1 | 0.994 +/- 0.002; g=3.3; stationary |
| Na3 bound (0/1) r2 | 0.260 +/- 0.194; g=656.8; DRIFT |
| Na3 bound (0/1) r3 | 0.118 +/- 0.118; g=335.0; stationary |
| Na3 bound (0/1) across replicas | 0.457 +/- 0.272 SEM, 95% CI [-0.711, 1.626] (t, df=2) |
| Na2 bound (0/1) r1 | 0.006 +/- 0.003; g=4.7; stationary |
| Na2 bound (0/1) r2 | 0.737 +/- 0.194; g=656.4; DRIFT |
| Na2 bound (0/1) r3 | 0.876 +/- 0.114; g=299.9; stationary |
| Na2 bound (0/1) across replicas | 0.540 +/- 0.270 SEM, 95% CI [-0.622, 1.701] (t, df=2) |
| CA RMSD (A) r1 | 1.281 +/- 0.053; g=362.8; stationary |
| CA RMSD (A) r2 | 1.445 +/- 0.074; g=667.2; DRIFT |
| CA RMSD (A) r3 | 1.396 +/- 0.073; g=554.1; DRIFT |
| CA RMSD (A) across replicas | 1.374 +/- 0.048 SEM, 95% CI [1.166, 1.582] (t, df=2) |
| box volume (A^3) r1 | 1185715.622 +/- 38.050; g=2.2; stationary |
| box volume (A^3) r2 | 1185849.562 +/- 83.679; g=2.3; DRIFT |
| box volume (A^3) r3 | 1185967.395 +/- 57.103; g=2.8; stationary |
| box volume (A^3) across replicas | 1185844.193 +/- 72.730 SEM, 95% CI [1185531.235, 1186157.151] (t, df=2) |
| Thr395 OG1-Na3 (A, bound frames) r1 | 7.162 +/- 0.084; g=75.3; stationary |
| Thr395 OG1-Na3 (A, bound frames) r2 | 7.079 +/- 0.184; g=95.8; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) r3 | 7.469 +/- 0.214; g=57.9; DRIFT |
| Thr395 OG1-Na3 (A, bound frames) across replicas | 7.237 +/- 0.119 SEM, 95% CI [6.727, 7.747] (t, df=2) |

## Deposition manifest

| item | value |
|---|---|
| replica1.inp | 0.01 MB sha256:2603a9ef0f5a1ada |
| replica1/replica1f_prod.restart.coor | 2.94 MB sha256:d0e0b3d2b39b4c95 |
| replica1/replica1f_prod.vel | 2.94 MB sha256:869e731529dd3265 |
| replica1/replica1f_prod.xsc | 0.00 MB sha256:e9ba9702846429f0 |
| replica1a.inp | 0.01 MB sha256:ac1dca5e58f27e34 |
| replica1b.inp | 0.01 MB sha256:9df40ef260592400 |
| replica1c.inp | 0.01 MB sha256:8c0fb511c8ca8bc9 |
| replica1d.inp | 0.01 MB sha256:dfab77456bc9c0dc |
| replica1e.inp | 0.01 MB sha256:2bcca32da3854887 |
| replica1f.inp | 0.01 MB sha256:9d7e3f5eb1aadf64 |
| replica2.inp | 0.01 MB sha256:748716e0ca0f464f |
| replica2/replica2f_prod.restart.coor | 2.94 MB sha256:0fba32c2bcb99bc4 |
| replica2/replica2f_prod.vel | 2.94 MB sha256:a48b3d73db11699a |
| replica2/replica2f_prod.xsc | 0.00 MB sha256:6c794cea830bf483 |
| replica2a.inp | 0.01 MB sha256:217da56c3c932c69 |
| replica2b.inp | 0.01 MB sha256:8de42d4a160bdb45 |
| replica2c.inp | 0.01 MB sha256:0e3562304639ad3a |
| replica2d.inp | 0.01 MB sha256:f355b7c639f763cd |
| replica2e.inp | 0.01 MB sha256:1290c01912e842de |
| replica2f.inp | 0.01 MB sha256:4d7f192f4aff2d9b |
| replica3.inp | 0.01 MB sha256:4212135437926499 |
| replica3/replica3f_prod.restart.coor | 2.94 MB sha256:9707aa35a59d6c81 |
| replica3/replica3f_prod.vel | 2.94 MB sha256:367afe6937c85514 |
| replica3/replica3f_prod.xsc | 0.00 MB sha256:b68694225bae185e |
| replica3a.inp | 0.01 MB sha256:4815ab58143abd3b |
| replica3b.inp | 0.01 MB sha256:b3a22e2838a0a1ec |
| replica3c.inp | 0.01 MB sha256:8fa5df04d08ff049 |
| replica3d.inp | 0.01 MB sha256:34f2b40fb1d65bb7 |
| replica3e.inp | 0.01 MB sha256:de555360660ccd39 |
| replica3f.inp | 0.01 MB sha256:6b0ff34c84a4cc1b |
| step5_assembly.str | 0.00 MB sha256:38fa47c9e4215a25 |
| step5_input.colvar.str | 0.00 MB sha256:201b42bbbcf6529e |
| step5_input.crd | 17.27 MB sha256:31881736e08397d0 |
| step5_input.pdb | 9.68 MB sha256:3c5af3a6376b704c |
| step5_input.psf | 22.77 MB sha256:480c94d7a2dfc397 |
| step5_input.str | 0.00 MB sha256:051b7a51f3c98229 |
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

